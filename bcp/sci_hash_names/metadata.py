"""Read the sample rows of a Lattice metadata sheet (first tab, live)."""

from __future__ import annotations

import csv
import io
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Callable
from urllib.error import HTTPError
from urllib.request import Request, urlopen

from . import ENCODING

SAMPLE_NAME = "sample_name"
OLIGO = "nuclear_hash_oligo"
BBI_ID = "BBI_ID"
PSEUDOSAMPLE = "pseudosample"
EXPERIMENT_NAME = "experiment_name"

_SHEET_ID_RE = re.compile(r"/spreadsheets/d/([A-Za-z0-9_-]+)")
# A BBI_ID is written NN.NNNN. A value with fewer than four decimals is what a
# number cell shows after dropping trailing zeros (26.015 for 26.0150).
_SHORT_BBI_RE = re.compile(r"^(\d+)(?:\.(\d{0,3}))?$")


class MetadataSheetError(ValueError):
    """The metadata sheet cannot be fetched or does not have the needed columns."""


@dataclass(frozen=True)
class SampleRow:
    sheet: str
    row_no: int  # 1-based row number in the sheet
    sample_name: str
    oligo: str
    bbi_id: str  # BBI_ID column, exactly as written; never repaired
    pseudosample: str  # pseudosample column, exactly as written
    experiment_name: str  # experiment_name column, exactly as written
    block: str  # last "_" token of sample_name, e.g. Bl1


@dataclass(frozen=True)
class BbiDefect:
    sheet: str
    column: str
    row_no: int
    sample_name: str
    value_as_written: str
    likely_intended_guess: str


def fetch_sheet_csv(link: str, *, opener: Callable = urlopen) -> str:
    """Download the first tab of a Google Sheet as CSV text.

    With no ``gid`` the export endpoint returns the first tab. A local ``.csv``
    path is read as is, for offline runs and tests.
    """
    if not link.startswith(("http://", "https://")):
        return Path(link).read_text(encoding=ENCODING)
    match = _SHEET_ID_RE.search(link)
    if not match:
        raise MetadataSheetError(f"not a Google Sheets link: {link}")
    url = f"https://docs.google.com/spreadsheets/d/{match.group(1)}/export?format=csv"
    req = Request(url, headers={"User-Agent": "Magic Browser"})
    try:
        with opener(req) as resp:
            body = resp.read()
            content_type = resp.headers.get("Content-Type", "")
    except HTTPError as exc:
        raise MetadataSheetError(
            f"sheet is not readable by link (HTTP {exc.code}): {link}"
        ) from exc
    if "text/csv" not in content_type:
        raise MetadataSheetError(
            f"sheet is not readable by link (got {content_type or 'no content type'}, "
            f"which is a sign-in page, not the sheet): {link}"
        )
    return body.decode(ENCODING)


def parse_metadata_csv(
    csv_text: str, *, sheet: str, example_sample_names: frozenset[str] = frozenset()
) -> list[SampleRow]:
    """Return the sample rows below the header row.

    The header row is the first row that has a ``sample_name`` cell. Rows whose
    first cell starts with ``#``, rows with an empty ``sample_name`` and rows
    whose ``sample_name`` is in ``example_sample_names`` are skipped.
    """
    table = list(csv.reader(io.StringIO(csv_text, newline="")))
    header_index = next(
        (i for i, row in enumerate(table) if SAMPLE_NAME in [c.strip() for c in row]),
        None,
    )
    if header_index is None:
        raise MetadataSheetError(f"{sheet}: no row with a {SAMPLE_NAME} column")
    header = [cell.strip() for cell in table[header_index]]
    if OLIGO not in header:
        raise MetadataSheetError(f"{sheet}: no {OLIGO} column")
    name_col, oligo_col = header.index(SAMPLE_NAME), header.index(OLIGO)
    bbi_col = header.index(BBI_ID) if BBI_ID in header else None
    ps_col = header.index(PSEUDOSAMPLE) if PSEUDOSAMPLE in header else None
    exp_col = header.index(EXPERIMENT_NAME) if EXPERIMENT_NAME in header else None

    def cell(row: list[str], index: int | None) -> str:
        return row[index].strip() if index is not None and index < len(row) else ""

    rows: list[SampleRow] = []
    for offset, row in enumerate(table[header_index + 1 :], start=header_index + 2):
        if row and row[0].strip().startswith("#"):
            continue
        sample_name = cell(row, name_col)
        if not sample_name or sample_name in example_sample_names:
            continue
        rows.append(
            SampleRow(
                sheet=sheet,
                row_no=offset,
                sample_name=sample_name,
                oligo=cell(row, oligo_col),
                bbi_id=cell(row, bbi_col),
                pseudosample=cell(row, ps_col),
                experiment_name=cell(row, exp_col),
                block=sample_name.rsplit("_", 1)[-1],
            )
        )
    return rows


def find_bbi_defects(rows: list[SampleRow]) -> list[BbiDefect]:
    """List BBI IDs that have lost trailing zeros. Nothing is repaired.

    Both the ``BBI_ID`` column and the ``pseudosample`` column are looked at,
    since a sheet can carry the BBI ID in either.
    """
    defects: list[BbiDefect] = []
    for row in rows:
        for column, value in ((BBI_ID, row.bbi_id), (PSEUDOSAMPLE, row.pseudosample)):
            match = _SHORT_BBI_RE.match(value)
            if not match:
                continue
            guess = f"{match.group(1)}.{(match.group(2) or '').ljust(4, '0')}"
            defects.append(
                BbiDefect(row.sheet, column, row.row_no, row.sample_name, value, guess)
            )
    return defects
