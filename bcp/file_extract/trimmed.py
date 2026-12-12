"""trimmed_fastq mode: SequenceFile rows for the FASTQs in ``{GroupID}/trimmed/``.

The Biohub STARsolo pipeline trims each raw CRAM into FASTQs and, when it
does, aligns those instead of the raw reads::

    {order}/{GroupID}/raw/{stem}.cram
    {order}/{GroupID}/trimmed/{stem}_S1_L001_R1_001.fastq.gz
    {order}/{GroupID}/trimmed/{stem}_S1_L001_R2_001.fastq.gz

Trimmed FASTQs are a product of the raw CRAM, not a new sequencing run, so
they get SequenceFile rows whose ``derived_from`` is that CRAM's alias and no
SequenceFileSet of their own. Each FASTQ is enriched like a raw one: CRC64NVME
from S3, ``read_count`` from its ``-metadata.json``.
"""

from __future__ import annotations

import json
import re
from collections import Counter
from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any

from .constants import SEQUENCE_FILE_COLUMNS, TRIMMED_FASTQ_COLUMNS
from .cram import is_target_file as is_target_cram
from .enrich import fetch_results
from .models import ListedObject, RunSummary
from .s3_utils import s3_uri_for
from .sheets import (
    LabIdentity,
    SequenceFileRecord,
    build_fastq_record,
    enrich_record,
    sequence_file_row,
    validate_plan,
    write_sheet,
)
from .tsv_writer import TsvWriter

TRIMMED_SEGMENT = "/trimmed/"
RAW_SEGMENT = "/raw/"

# ``{stem}_S1_L001_R1_001.fastq.gz`` -> ``{stem}``, the raw CRAM's stem.
_TRIMMED_NAME_RE = re.compile(
    r"^(?P<stem>.+)_S\d+_L\d{3}_(?:R[123]|I[12])_\d{3}\.fastq\.gz$"
)


def is_trimmed_fastq(key: str) -> bool:
    """A deliverable FASTQ sitting directly in a GroupID's ``trimmed/`` folder.

    Not the fastq mode's filter: a library stem may well contain ``_sample``.
    A ``trimmed/`` inside ``processed/`` is pipeline output, not the GroupID's.
    """
    if TRIMMED_SEGMENT not in key or "/processed/" in key:
        return False
    filename = key.rsplit(TRIMMED_SEGMENT, 1)[1]
    if "/" in filename or not filename.endswith(".fastq.gz"):
        return False
    return "unmatched" not in filename.lower()


def group_dir_for(key: str) -> str:
    """The GroupID folder holding ``trimmed/`` or ``raw/``."""
    for segment in (TRIMMED_SEGMENT, RAW_SEGMENT):
        if segment in key:
            return key.rsplit(segment, 1)[0]
    return key.rsplit("/", 1)[0]


def cram_stem_for(filename: str) -> str | None:
    """The raw CRAM stem a trimmed FASTQ was made from, or None."""
    match = _TRIMMED_NAME_RE.match(filename)
    return match.group("stem") if match else None


def default_trimmed_output_names(
    prefix: str, *, out_dir: str | Path | None = None
) -> tuple[str, Path]:
    """``<order>_trimmed_fastq_info.tsv`` and ``<order>_trimmed_SequenceFile.tsv``.

    Named apart from the fastq mode's outputs, so running both on one order
    overwrites neither.
    """
    order = prefix.rstrip("/").rsplit("/", 1)[-1] if prefix else "output"
    info = f"{order}_trimmed_fastq_info.tsv"
    directory = Path(out_dir) if out_dir is not None else Path(".")
    return info, directory / f"{order}_trimmed_SequenceFile.tsv"


@dataclass(frozen=True)
class TrimmedListing:
    """One traversal: the trimmed FASTQs, and the raw CRAMs per GroupID folder."""

    targets: tuple[ListedObject, ...] = ()
    # GroupID folder -> CRAM basename -> key.
    crams: dict[str, dict[str, str]] = field(default_factory=dict)


def scan_trimmed_listing(s3_client: Any, bucket: str, prefix: str) -> TrimmedListing:
    targets: list[ListedObject] = []
    crams: dict[str, dict[str, str]] = {}
    paginator = s3_client.get_paginator("list_objects_v2")
    for page in paginator.paginate(Bucket=bucket, Prefix=prefix):
        for obj in page.get("Contents", []):
            key = obj["Key"]
            if is_trimmed_fastq(key):
                targets.append(ListedObject(key=key, size_bytes=obj["Size"]))
            elif is_target_cram(key, require_raw=True):
                crams.setdefault(group_dir_for(key), {})[key.rsplit("/", 1)[-1]] = key
    return TrimmedListing(targets=tuple(targets), crams=crams)


def derived_from_for(
    record: SequenceFileRecord, listing: TrimmedListing, namespace: str
) -> list[str]:
    """``["{lab}:{stem}.cram"]`` when the GroupID's raw/ holds that CRAM."""
    stem = cram_stem_for(record.filename)
    if stem is None:
        return []
    cram = f"{stem}.cram"
    if cram not in listing.crams.get(group_dir_for(record.key), {}):
        return []
    return [f"{namespace}:{cram}"]


def no_raw_cram_warning(record: SequenceFileRecord) -> str:
    stem = cram_stem_for(record.filename)
    expected = f"{stem}.cram" if stem else "a CRAM matching its name"
    return (
        f"derived_from is empty for {record.filename}: no {expected} in "
        f"{group_dir_for(record.key)}/raw/"
    )


def extract_trimmed_fastq(
    s3_client: Any,
    bucket: str,
    prefix: str,
    output_path: str,
    sequence_file_path: str | Path,
    *,
    lab: LabIdentity,
    workers: int | None = None,
    retries: int = 5,
    show_progress: bool = True,
    inline: bool = False,
    listing: TrimmedListing | None = None,
) -> RunSummary:
    """List trimmed FASTQs, enrich them, write the info TSV and SequenceFile TSV.

    Nothing is written when no trimmed FASTQ matches. Alias collisions are
    refused before any per-file request, as in the fastq mode.
    """
    if listing is None:
        listing = scan_trimmed_listing(s3_client, bucket, prefix)
    if not listing.targets:
        return RunSummary(total=0)

    namespace = lab.namespace
    records = sorted(
        (
            build_fastq_record(
                key=obj.key,
                s3_uri=s3_uri_for(bucket, obj.key),
                file_size=obj.size_bytes,
            )
            for obj in listing.targets
        ),
        key=lambda record: record.sort_key,
    )
    validate_plan(records, namespace=namespace)

    results = fetch_results(
        s3_client,
        bucket,
        [record.key for record in records],
        retries=retries,
        workers=workers,
        show_progress=show_progress,
        inline=inline,
    )

    summary = RunSummary(total=len(records))
    read_tally: Counter[str] = Counter()
    writer = TsvWriter(output_path, TRIMMED_FASTQ_COLUMNS)
    enriched: list[SequenceFileRecord] = []
    for record in records:
        result = results[record.key]
        crc_err = str(result["crc_error"])
        meta_err = str(result["metadata_error"])
        read_tally[record.slot or "(none)"] += 1
        if not crc_err:
            summary.crc_ok += 1
        if not crc_err and not meta_err:
            summary.enrichment_ok += 1
        if crc_err or meta_err:
            summary.failures.append((record.key, crc_err, meta_err))

        derived = derived_from_for(record, listing, namespace)
        if not derived:
            summary.warnings.append(no_raw_cram_warning(record))
        crc = result["crc"] if isinstance(result["crc"], str) else None
        read_count = (
            result["read_count"] if isinstance(result["read_count"], int) else None
        )
        writer.append_row(
            [
                record.filename,
                record.s3_uri,
                record.slot,
                record.file_size,
                crc or "",
                read_count if read_count is not None else "",
                crc_err,
                meta_err,
                group_dir_for(record.key).rsplit("/", 1)[-1],
                json.dumps(derived),
            ]
        )
        enriched.append(
            replace(
                enrich_record(record, crc=crc, read_count=read_count),
                derived_from=tuple(derived),
            )
        )

    summary.read_tally = dict(read_tally)
    write_sheet(
        sequence_file_path,
        SEQUENCE_FILE_COLUMNS,
        (sequence_file_row(record, lab=lab) for record in enriched),
    )
    return summary
