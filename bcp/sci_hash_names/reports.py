"""Write the output tables. Every file is tab-separated UTF-8."""

from __future__ import annotations

import csv
from collections import defaultdict
from pathlib import Path
from typing import Iterable, Sequence

from . import ENCODING
from .core import (
    COUNTS_NOT_READ_NOTE,
    NO_HASH_TABLE_NOTE,
    Checked,
    Repeat,
    Leftover,
    Resolved,
    Unresolved,
)
from .hash_sheets import SheetCopy
from .metadata import BbiDefect, SampleRow
from .names import dot_name, has_non_ascii

NON_ASCII_MARK = "non-ASCII"


# Every file a run can write. They are removed at the start of a run, so a
# run that stops early cannot leave an earlier run's mapping next to its own
# reports.
OUTPUT_PATTERNS = (
    "mapping.sheet*.tsv",
    "review.*.tsv",
    "leftovers.tsv",
    "unresolved_rows.tsv",
    "repeated_lines.tsv",
    "hash_sheet_copies.tsv",
    "bbi_id_defects.tsv",
)


def clear_outputs(out_dir: Path) -> list[Path]:
    """Delete this tool's output files from ``out_dir``; nothing else is touched."""
    removed: list[Path] = []
    if not out_dir.is_dir():
        return removed
    for pattern in OUTPUT_PATTERNS:
        for path in sorted(out_dir.glob(pattern)):
            if path.is_file():
                path.unlink()
                removed.append(path)
    return removed


def write_tsv(path: Path, header: Sequence[str], rows: Iterable[Sequence]) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding=ENCODING, newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)
    return path


def write_mapping(
    out_dir: Path,
    sheet_rows: Sequence[Sequence[SampleRow]],
    resolved: Sequence[Resolved],
) -> list[Path]:
    """One file per metadata sheet, one row per sample, in sheet row order."""
    identifier = {id(item.row): item.identifier for item in resolved}
    paths = []
    for number, rows in enumerate(sheet_rows, start=1):
        paths.append(
            write_tsv(
                out_dir / f"mapping.sheet{number}.tsv",
                ["sample_name", "hash_identifier"],
                [(row.sample_name, identifier.get(id(row), "")) for row in rows],
            )
        )
    return paths


def write_reviews(
    out_dir: Path,
    resolved: Sequence[Resolved],
    checked: Checked,
    *,
    compare_to_sample_name: bool,
) -> list[Path]:
    """One review table per experiment, for SeaHub."""
    by_experiment: dict[str, list[Resolved]] = defaultdict(list)
    for item in resolved:
        by_experiment[item.experiment].append(item)
    header = [
        "sample_name",
        "pseudosample",
        "nuclear_hash_oligo",
        "hash_identifier",
        "cells_in_hash_tables",
        "cells_note",
        "non_ascii",
    ]
    if compare_to_sample_name:
        header.append("equals_sample_name_with_dots")
    paths = []
    for experiment, items in by_experiment.items():
        table = []
        for item in items:
            key = (experiment, item.pseudosample)
            counts = checked.cells.get(key)
            if counts is not None:
                note = ""
            elif key in checked.tables_not_read:
                note = COUNTS_NOT_READ_NOTE
            else:
                note = NO_HASH_TABLE_NOTE
            line = [
                item.row.sample_name,
                item.pseudosample,
                item.row.oligo,
                item.identifier,
                "" if counts is None else counts.get(item.identifier, 0),
                note,
                NON_ASCII_MARK if has_non_ascii(item.identifier) else "",
            ]
            if compare_to_sample_name:
                same = item.identifier == dot_name(item.row.sample_name)
                line.append("yes" if same else "no")
            table.append(line)
        paths.append(write_tsv(out_dir / f"review.{experiment}.tsv", header, table))
    return paths


def write_bbi_defects(out_dir: Path, defects: Sequence[BbiDefect]) -> Path:
    return write_tsv(
        out_dir / "bbi_id_defects.tsv",
        [
            "sheet",
            "column",
            "row",
            "sample_name",
            "value_as_written",
            "likely_intended_GUESS",
        ],
        [
            (
                d.sheet,
                d.column,
                d.row_no,
                d.sample_name,
                d.value_as_written,
                d.likely_intended_guess,
            )
            for d in defects
        ],
    )


def write_repeats(out_dir: Path, repeats: Sequence[Repeat]) -> Path:
    return write_tsv(
        out_dir / "repeated_lines.tsv",
        [
            "experiment",
            "pseudosample",
            "oligo",
            "file_a",
            "line_a",
            "name_a",
            "file_b",
            "line_b",
            "name_b",
            "names_agree",
            "kind",
        ],
        [
            (
                d.first.experiment,
                d.first.pseudosample,
                d.first.oligo,
                d.first.uri,
                d.first.line_no,
                d.first.name,
                d.other.uri,
                d.other.line_no,
                d.other.name,
                "yes" if d.names_agree else "no",
                d.kind,
            )
            for d in repeats
        ],
    )


def write_copies(out_dir: Path, copies: Sequence[SheetCopy]) -> Path:
    return write_tsv(
        out_dir / "hash_sheet_copies.tsv",
        ["experiment", "file_read", "identical_copy_not_read_again"],
        [(c.experiment, c.kept_uri, c.copy_uri) for c in copies],
    )


def write_unresolved(out_dir: Path, unresolved: Sequence[Unresolved]) -> Path:
    return write_tsv(
        out_dir / "unresolved_rows.tsv",
        [
            "sheet",
            "row",
            "sample_name",
            "BBI_ID",
            "pseudosample",
            "nuclear_hash_oligo",
            "reason",
        ],
        [
            (
                u.row.sheet,
                u.row.row_no,
                u.row.sample_name,
                u.row.bbi_id,
                u.row.pseudosample,
                u.row.oligo,
                u.reason,
            )
            for u in unresolved
        ],
    )


def write_leftovers(out_dir: Path, leftovers: Sequence[Leftover]) -> Path:
    return write_tsv(
        out_dir / "leftovers.tsv",
        ["experiment", "pseudosample", "what", "name"],
        [(x.experiment, x.pseudosample, x.side, x.name) for x in leftovers],
    )
