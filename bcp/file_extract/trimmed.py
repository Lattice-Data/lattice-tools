"""trimmed_fastq mode: the fastq mode, run on ``{GroupID}/trimmed/`` FASTQs.

The Biohub STARsolo pipeline trims each raw CRAM into FASTQs and, when it
does, aligns those instead of the raw reads::

    {order}/{GroupID}/raw/{stem}.cram
    {order}/{GroupID}/trimmed/{stem}_S1_L001_R1_001.fastq.gz
    {order}/{GroupID}/trimmed/{stem}_S1_L001_R2_001.fastq.gz

The trimmed FASTQs are wrangled the way the fastq mode wrangles a Cell Ranger
delivery's raw/ FASTQs: SequenceFile rows plus one SequenceFileSet per folder
and read stem. The raw unaligned CRAMs are not wrangled, so ``derived_from``
stays blank. Only the file filter and the output names differ.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

from .fastq import FastqListing
from .models import ListedObject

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


def default_trimmed_output_name(prefix: str) -> str:
    """``<order>_trimmed_fastq_info.tsv``, named apart from the fastq mode's."""
    order = prefix.rstrip("/").rsplit("/", 1)[-1] if prefix else "output"
    return f"{order}_trimmed_fastq_info.tsv"


def default_trimmed_sheet_names(
    cro_order: str, *, out_dir: str | Path
) -> tuple[Path, Path]:
    """``<cro_order>_trimmed_SequenceFile.tsv`` and ``..._SequenceFileSet.tsv``.

    Named apart from the fastq mode's sheets, so running both on one order
    overwrites neither.
    """
    directory = Path(out_dir)
    return (
        directory / f"{cro_order}_trimmed_SequenceFile.tsv",
        directory / f"{cro_order}_trimmed_SequenceFileSet.tsv",
    )


def scan_trimmed_listing(s3_client: Any, bucket: str, prefix: str) -> FastqListing:
    """The trimmed FASTQs under ``prefix``, as a listing the fastq mode takes."""
    targets: list[ListedObject] = []
    paginator = s3_client.get_paginator("list_objects_v2")
    for page in paginator.paginate(Bucket=bucket, Prefix=prefix):
        for obj in page.get("Contents", []):
            if is_trimmed_fastq(obj["Key"]):
                targets.append(ListedObject(key=obj["Key"], size_bytes=obj["Size"]))
    return FastqListing(targets=tuple(targets))
