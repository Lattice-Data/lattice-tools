"""Look up the hash identifier of each sample row and check it against S3.

The rule, for every lab: take the row's pseudosample and ``nuclear_hash_oligo``,
find the line with that oligo in the hash sample sheet of that pseudosample,
and apply the dot rule to the name on that line.
"""

from __future__ import annotations

import re
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from typing import Protocol, Sequence

from .hash_sheets import (
    HashLine,
    HashSheetError,
    SheetCopy,
    collapse_copies,
    is_hash_sheet_key,
    parse_hash_sheet,
    place_lines,
)
from .metadata import SampleRow
from .names import dot_name

# analyze_out/<pseudosample>-001/<pseudosample>-001.hashumis/..._hashes.txt
_NAME_FILE_RE = re.compile(r"/([^/]+)-\d+\.hashumis_hashes\.txt$")
_HASH_TABLE_RE = re.compile(r"/([^/]+)-\d+_hash_table\.raw\.csv$")
HASH_TABLE_NAME_COLUMN = "top_oligo"
NO_HASH_TABLE_NOTE = "no hash table uploaded"
COUNTS_NOT_READ_NOTE = "cell counts not read"
_READ_THREADS = 8


class Store(Protocol):
    def list_uris(self, prefix_uri: str) -> list[str]: ...
    def read_text(self, uri: str) -> str: ...
    def count_column(self, uri: str, column: str) -> Counter: ...


@dataclass
class Experiment:
    name: str
    uri: str
    pseudosamples: list[str]
    lines: list[HashLine]
    copies: list[SheetCopy]
    name_files: dict[str, list[str]]
    table_files: dict[str, list[str]]
    # When set, only sample rows with this experiment_name belong here.
    sheet_name: str | None = None


SAME_IN_TWO_FILES = "same name in two files"
DIFFERENT_NAMES = "DUPLICATE: different names"
TWICE_IN_ONE_FILE = "DUPLICATE: twice in one file"


@dataclass(frozen=True)
class Repeat:
    """Two hash sample sheet lines with the same experiment, pseudosample and oligo.

    ``kind`` is decided for the whole group of lines that share the oligo.
    Two different files that give the same name are not a duplicate: the
    lookup is unambiguous. A duplicate is an oligo with two different names,
    or an oligo written twice in one file.
    """

    first: HashLine
    other: HashLine
    kind: str

    @property
    def names_agree(self) -> bool:
        return self.first.name == self.other.name

    @property
    def is_duplicate(self) -> bool:
        return self.kind != SAME_IN_TWO_FILES


@dataclass(frozen=True)
class Resolved:
    row: SampleRow
    experiment: str
    pseudosample: str
    line: HashLine
    identifier: str


@dataclass(frozen=True)
class Unresolved:
    row: SampleRow
    reason: str


@dataclass(frozen=True)
class Leftover:
    experiment: str
    pseudosample: str
    side: str
    name: str
    detail: str = ""


@dataclass
class Checked:
    """What the S3 name files and hash tables say about the resolved rows."""

    leftovers: list[Leftover] = field(default_factory=list)
    # (experiment, pseudosample) -> cells per identifier, for hash tables read
    cells: dict[tuple[str, str], Counter] = field(default_factory=dict)
    # (experiment, pseudosample) that have a hash table which was not read
    tables_not_read: set[tuple[str, str]] = field(default_factory=set)
    # experiment -> number of distinct (pseudosample, identifier) pairs
    identifier_totals: dict[str, int] = field(default_factory=dict)


def _group_by_pseudosample(uris: Sequence[str], pattern: re.Pattern) -> dict:
    grouped: dict[str, list[str]] = defaultdict(list)
    for uri in uris:
        match = pattern.search(uri)
        if match:
            grouped[match.group(1)].append(uri)
    return dict(grouped)


def load_experiment(
    store: Store, experiment_uri: str, *, sheet_name: str | None = None
) -> Experiment:
    """List one experiment folder and read all of its hash sample sheets."""
    uri = experiment_uri.rstrip("/") + "/"
    name = uri.rstrip("/").rsplit("/", 1)[-1]
    uris = store.list_uris(uri)
    name_files = _group_by_pseudosample(uris, _NAME_FILE_RE)
    table_files = _group_by_pseudosample(uris, _HASH_TABLE_RE)
    pseudosamples = sorted(set(name_files) | set(table_files))
    if not pseudosamples:
        raise HashSheetError(
            f"{uri}: no *.hashumis_hashes.txt or *_hash_table.raw.csv found, so the "
            "pseudosamples of this experiment are not known"
        )
    sheet_uris = [u for u in uris if is_hash_sheet_key(u)]
    if not sheet_uris:
        raise HashSheetError(f"{uri}: no hash sample sheet found")
    files = [
        (
            sheet_uri,
            place_lines(
                parse_hash_sheet(store.read_text(sheet_uri), source=sheet_uri),
                experiment=name,
                uri=sheet_uri,
                known_pseudosamples=pseudosamples,
            ),
        )
        for sheet_uri in sheet_uris
    ]
    lines, copies = collapse_copies(files, experiment=name)
    return Experiment(
        name, uri, pseudosamples, lines, copies, name_files, table_files, sheet_name
    )


def find_repeats(experiments: Sequence[Experiment]) -> list[Repeat]:
    """Every pair of lines that share experiment, pseudosample and oligo.

    Identical copies of one file were already collapsed. Each later line of a
    group is paired with the first.
    """
    repeats: list[Repeat] = []
    for experiment in experiments:
        groups: dict[tuple[str, str], list[HashLine]] = defaultdict(list)
        for line in experiment.lines:
            groups[(line.pseudosample, line.oligo)].append(line)
        for group in groups.values():
            if len(group) < 2:
                continue
            if len({line.name for line in group}) > 1:
                kind = DIFFERENT_NAMES
            elif len({line.uri for line in group}) < len(group):
                kind = TWICE_IN_ONE_FILE
            else:
                kind = SAME_IN_TWO_FILES
            repeats.extend(Repeat(group[0], other, kind) for other in group[1:])
    return repeats


def _pseudosample_of(row: SampleRow, experiment: Experiment) -> str | None:
    """The first of BBI_ID, the pseudosample column and the block of
    sample_name that the experiment has as a pseudosample. Values are compared
    exactly as written."""
    for candidate in (row.bbi_id, row.pseudosample, row.block):
        if candidate and candidate in experiment.pseudosamples:
            return candidate
    return None


def _accepts(experiment: Experiment, row: SampleRow) -> bool:
    return experiment.sheet_name is None or experiment.sheet_name == row.experiment_name


def split_by_scope(
    rows: Sequence[SampleRow], experiments: Sequence[Experiment]
) -> tuple[list[SampleRow], list[SampleRow]]:
    """Rows some experiment accepts, and rows that belong to none.

    A row is out of scope only when every experiment given is tied to an
    ``experiment_name`` and none is the row's.
    """
    inside = [r for r in rows if any(_accepts(exp, r) for exp in experiments)]
    kept = {id(r) for r in inside}
    return inside, [r for r in rows if id(r) not in kept]


def resolve(
    rows: Sequence[SampleRow], experiments: Sequence[Experiment]
) -> tuple[list[Resolved], list[Unresolved]]:
    """Find the one hash sample sheet line of every row.

    Call only when ``find_repeats`` has no duplicate. A row can belong to more than
    one experiment (a pseudosample shared between experiments); it then gets
    one ``Resolved`` per experiment and the identifiers must be equal.
    """
    # Where two files give the same name for an oligo, the line of the first
    # file (by URI) is the one recorded.
    indexes: dict[str, dict[tuple[str, str], HashLine]] = {}
    for exp in experiments:
        index = indexes.setdefault(exp.name, {})
        for ln in exp.lines:
            index.setdefault((ln.pseudosample, ln.oligo), ln)
    resolved: list[Resolved] = []
    unresolved: list[Unresolved] = []
    for row in rows:
        hits: list[Resolved] = []
        problem = None
        for exp in experiments:
            if not _accepts(exp, row):
                continue
            pseudosample = _pseudosample_of(row, exp)
            if pseudosample is None:
                continue
            line = indexes[exp.name].get((pseudosample, row.oligo))
            if line is None:
                problem = (
                    f"no line with oligo {row.oligo!r} in the hash sample sheet of "
                    f"{exp.name} {pseudosample}"
                )
                break
            hits.append(
                Resolved(row, exp.name, pseudosample, line, dot_name(line.name))
            )
        if problem is None and not hits:
            problem = (
                f"pseudosample not found: BBI_ID {row.bbi_id!r}, pseudosample "
                f"{row.pseudosample!r} and block {row.block!r} are in none of the "
                "experiments given"
            )
        if problem is None and len({hit.identifier for hit in hits}) > 1:
            problem = "experiments disagree on the name: " + "; ".join(
                f"{hit.experiment} {hit.identifier}" for hit in hits
            )
        if problem is not None:
            unresolved.append(Unresolved(row, problem))
        else:
            resolved.extend(hits)
    return _drop_shared(resolved, unresolved)


def _drop_shared(
    resolved: list[Resolved], unresolved: list[Unresolved]
) -> tuple[list[Resolved], list[Unresolved]]:
    """Two samples must not share a line, nor an identifier in one pseudosample."""
    by_line: dict[tuple, list[Resolved]] = defaultdict(list)
    by_identifier: dict[tuple, list[Resolved]] = defaultdict(list)
    for item in resolved:
        by_line[(item.experiment, item.pseudosample, item.row.oligo)].append(item)
        by_identifier[(item.experiment, item.pseudosample, item.identifier)].append(
            item
        )
    bad: dict[int, str] = {}
    for label, groups in (("oligo", by_line), ("identifier", by_identifier)):
        for (experiment, pseudosample, value), items in groups.items():
            if len(items) < 2:
                continue
            where = ", ".join(f"{i.row.sheet} row {i.row.row_no}" for i in items)
            for item in items:
                bad.setdefault(
                    id(item.row),
                    f"{len(items)} samples share {label} {value!r} in {experiment} "
                    f"{pseudosample}: {where}",
                )
    if not bad:
        return resolved, unresolved
    seen: set[int] = set()
    for item in resolved:
        if id(item.row) in bad and id(item.row) not in seen:
            seen.add(id(item.row))
            unresolved.append(Unresolved(item.row, bad[id(item.row)]))
    return [item for item in resolved if id(item.row) not in bad], unresolved


def _read_names(store: Store, uris: Sequence[str]) -> set[str]:
    names: set[str] = set()
    for uri in uris:
        names.update(
            ln.strip() for ln in store.read_text(uri).split("\n") if ln.strip()
        )
    return names


def check_against_s3(
    store: Store,
    resolved: Sequence[Resolved],
    experiments: Sequence[Experiment],
    *,
    count_cells: bool = True,
) -> Checked:
    """Compare calculated identifiers with the hash matrix names and hash tables.

    Both directions are checked. A pseudosample that has no sample row in the
    sheets given is reported once, not name by name.
    """
    checked = Checked()
    calculated: dict[tuple[str, str], set[str]] = defaultdict(set)
    for item in resolved:
        calculated[(item.experiment, item.pseudosample)].add(item.identifier)

    for exp in experiments:
        checked.identifier_totals[exp.name] = sum(
            len(names) for (name, _), names in calculated.items() if name == exp.name
        )
        for pseudosample in exp.pseudosamples:
            key = (exp.name, pseudosample)
            ours = calculated.get(key)
            if not ours:
                checked.leftovers.append(
                    Leftover(
                        exp.name,
                        pseudosample,
                        "pseudosample has no sample row in the sheets given",
                        "",
                    )
                )
                continue
            name_uris = exp.name_files.get(pseudosample, [])
            if not name_uris:
                checked.leftovers.append(
                    Leftover(exp.name, pseudosample, "no hash matrix name file", "")
                )
            else:
                theirs = _read_names(store, name_uris)
                _compare(checked, key, ours, theirs, "the hash matrix names")
            table_uris = exp.table_files.get(pseudosample, [])
            if not table_uris:
                continue
            if not count_cells:
                checked.tables_not_read.add(key)
            else:
                with ThreadPoolExecutor(_READ_THREADS) as pool:
                    counters = list(
                        pool.map(
                            lambda uri: store.count_column(uri, HASH_TABLE_NAME_COLUMN),
                            table_uris,
                        )
                    )
                total = sum(counters, Counter())
                checked.cells[key] = total
                _compare(checked, key, ours, set(total), "the hash table")
    return checked


def _compare(
    checked: Checked, key: tuple[str, str], ours: set[str], theirs: set[str], what: str
) -> None:
    experiment, pseudosample = key
    for name in sorted(ours - theirs):
        checked.leftovers.append(
            Leftover(experiment, pseudosample, f"calculated, not in {what}", name)
        )
    for name in sorted(theirs - ours):
        checked.leftovers.append(
            Leftover(experiment, pseudosample, f"in {what}, not calculated", name)
        )
