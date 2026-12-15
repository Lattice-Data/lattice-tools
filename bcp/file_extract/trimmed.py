"""trimmed_fastq mode: SequenceFile rows for the FASTQs in ``{GroupID}/trimmed/``.

The Biohub STARsolo pipeline trims each raw CRAM into FASTQs and, when it
does, aligns those instead of the raw reads::

    {order}/{GroupID}/raw/{stem}.cram
    {order}/{GroupID}/trimmed/{stem}_S1_L001_R1_001.fastq.gz
    {order}/{GroupID}/trimmed/{stem}_S1_L001_R2_001.fastq.gz

The trimmed FASTQs are what gets submitted (and sent to SRA); the raw
unaligned CRAMs are not wrangled, so ``derived_from`` is left blank and no
SequenceFileSet is written. Each FASTQ is enriched like a raw one: CRC64NVME
from S3, ``read_count`` from its ``-metadata.json``.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from .constants import SEQUENCE_FILE_COLUMNS, TRIMMED_FASTQ_COLUMNS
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
    """The GroupID folder holding ``trimmed/``."""
    if TRIMMED_SEGMENT in key:
        return key.rsplit(TRIMMED_SEGMENT, 1)[0]
    return key.rsplit("/", 1)[0]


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
    """One traversal: the trimmed FASTQs."""

    targets: tuple[ListedObject, ...] = ()


def scan_trimmed_listing(s3_client: Any, bucket: str, prefix: str) -> TrimmedListing:
    targets: list[ListedObject] = []
    paginator = s3_client.get_paginator("list_objects_v2")
    for page in paginator.paginate(Bucket=bucket, Prefix=prefix):
        for obj in page.get("Contents", []):
            if is_trimmed_fastq(obj["Key"]):
                targets.append(ListedObject(key=obj["Key"], size_bytes=obj["Size"]))
    return TrimmedListing(targets=tuple(targets))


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
    validate_plan(records, namespace=lab.namespace)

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
            ]
        )
        enriched.append(enrich_record(record, crc=crc, read_count=read_count))

    summary.read_tally = dict(read_tally)
    write_sheet(
        sequence_file_path,
        SEQUENCE_FILE_COLUMNS,
        (sequence_file_row(record, lab=lab) for record in enriched),
    )
    return summary
