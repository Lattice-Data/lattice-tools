"""Parse the lab's hash sample sheets and attach each to a pseudosample.

A hash sample sheet is tab-separated, with no header, in one of two shapes::

    name <tab> oligo <tab> 1                      (3 columns)
    pseudosample <tab> name <tab> oligo <tab> 1   (4 columns)

Pure by design: nothing in this module talks to S3.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Iterable, Sequence

HASH_SHEET_BASENAME_RE = re.compile(r"^hash_sample_?sheet", re.IGNORECASE)


class HashSheetError(ValueError):
    """A hash sample sheet cannot be read or placed."""


@dataclass(frozen=True)
class RawLine:
    line_no: int
    first_column: str | None  # the pseudosample column of a 4-column line
    name: str
    oligo: str


@dataclass(frozen=True)
class HashLine:
    experiment: str
    uri: str
    line_no: int
    columns: int
    pseudosample: str
    name: str
    oligo: str


def is_hash_sheet_key(key: str) -> bool:
    return bool(HASH_SHEET_BASENAME_RE.match(key.rsplit("/", 1)[-1]))


def parse_hash_sheet(text: str, *, source: str) -> list[RawLine]:
    """Split a hash sample sheet into lines, keeping 1-based line numbers.

    Line endings may be ``\\n`` or ``\\r\\n`` and may be mixed within a file.
    """
    lines: list[RawLine] = []
    for line_no, raw in enumerate(text.split("\n"), start=1):
        line = raw.rstrip("\r")
        if not line.strip():
            continue
        cells = [cell.strip() for cell in line.split("\t")]
        if len(cells) == 3:
            first, (name, oligo) = None, cells[:2]
        elif len(cells) == 4:
            first, name, oligo = cells[:3]
        else:
            raise HashSheetError(
                f"{source} line {line_no}: expected 3 or 4 tab-separated columns, "
                f"found {len(cells)}"
            )
        if not name or not oligo:
            raise HashSheetError(f"{source} line {line_no}: empty name or oligo")
        lines.append(RawLine(line_no, first, name, oligo))
    return lines


def _match_pseudosample(label: str, known: Sequence[str]) -> str | None:
    """Find the known pseudosample that ``label`` is, or ends with."""
    hits = [ps for ps in known if label == ps or label.endswith(("_" + ps, "-" + ps))]
    return max(hits, key=len) if hits else None


def place_lines(
    raw_lines: Iterable[RawLine],
    *,
    experiment: str,
    uri: str,
    known_pseudosamples: Sequence[str],
) -> list[HashLine]:
    """Give every line its pseudosample.

    The pseudosample comes, in this order, from the first column of a 4-column
    line, from the end of the file name, or, when the experiment has only one
    pseudosample, from that. The name on the line is never used for this.
    """
    basename = uri.rsplit("/", 1)[-1]
    stem = basename[:-4] if basename.lower().endswith(".txt") else basename
    from_file_name = _match_pseudosample(stem, known_pseudosamples)
    placed: list[HashLine] = []
    for raw in raw_lines:
        if raw.first_column is not None:
            pseudosample = _match_pseudosample(raw.first_column, known_pseudosamples)
            if pseudosample is None:
                raise HashSheetError(
                    f"{uri} line {raw.line_no}: pseudosample {raw.first_column!r} "
                    f"is not one of {sorted(known_pseudosamples)}"
                )
            columns = 4
        else:
            columns = 3
            if from_file_name is not None:
                pseudosample = from_file_name
            elif len(known_pseudosamples) == 1:
                pseudosample = known_pseudosamples[0]
            else:
                raise HashSheetError(
                    f"{uri}: a 3-column sheet whose file name does not end with a "
                    f"pseudosample, in an experiment that has "
                    f"{len(known_pseudosamples)} pseudosamples"
                )
        placed.append(
            HashLine(
                experiment, uri, raw.line_no, columns, pseudosample, raw.name, raw.oligo
            )
        )
    return placed


@dataclass(frozen=True)
class SheetCopy:
    experiment: str
    kept_uri: str
    copy_uri: str


def collapse_copies(
    files: Sequence[tuple[str, list[HashLine]]], *, experiment: str
) -> tuple[list[HashLine], list[SheetCopy]]:
    """Keep one of each set of files whose parsed lines are identical.

    The lab uploads the same hash sample sheet under every library folder.
    Those are copies of one file, not duplicated lines, so only the first (by
    URI) is kept and the others are listed.
    """
    kept: dict[tuple, str] = {}
    lines: list[HashLine] = []
    copies: list[SheetCopy] = []
    for uri, file_lines in sorted(files, key=lambda item: item[0]):
        signature = tuple(
            (ln.line_no, ln.columns, ln.pseudosample, ln.name, ln.oligo)
            for ln in file_lines
        )
        if signature in kept:
            copies.append(SheetCopy(experiment, kept[signature], uri))
            continue
        kept[signature] = uri
        lines.extend(file_lines)
    return lines, copies
