"""Command line for the sci hash identifier mapping of one order."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import Callable, Sequence

from . import reports
from .core import (
    Store,
    check_against_s3,
    find_repeats,
    load_experiment,
    resolve,
    split_by_scope,
)
from .hash_sheets import HashSheetError
from .metadata import (
    MetadataSheetError,
    fetch_sheet_csv,
    find_bbi_defects,
    parse_metadata_csv,
)
from .s3io import DEFAULT_PROFILE, S3AccessError, S3Store

EXIT_OK = 0
EXIT_ERROR = 1
EXIT_CHECK_FAILED = 2  # outputs written; a check did not pass
EXIT_DUPLICATES = 3  # aborted; no mapping written
EXIT_UNRESOLVED = 4  # aborted; no mapping written


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="python -m bcp.sci_hash_names",
        description=(
            "For the sci samples of one order, map sample_name to the hash "
            "identifier used in the hash matrix."
        ),
    )
    parser.add_argument(
        "--sheet",
        action="append",
        required=True,
        metavar="LINK",
        help="Google Sheets link of a metadata sheet of the order (first tab is "
        "read). Repeat for every sheet of the order.",
    )
    parser.add_argument(
        "--experiment",
        action="append",
        required=True,
        metavar="[NAME=]S3_URI",
        help="S3 folder of an experiment the order belongs to, e.g. "
        "s3://{bucket}/{lab}-seahub-bcp/{ExperimentID}/. Repeat if the order "
        "spans several experiments. Write NAME=S3_URI to take only the sheet "
        "rows whose experiment_name is NAME; needed when two experiments of "
        "the order use the same pseudosample names (Bl1).",
    )
    parser.add_argument("--out", required=True, type=Path, help="Output folder.")
    parser.add_argument(
        "--profile",
        default=DEFAULT_PROFILE,
        help=f"AWS profile for S3 (default: {DEFAULT_PROFILE}). The default "
        "credentials are never used.",
    )
    parser.add_argument(
        "--example-sample-name",
        action="append",
        default=[],
        metavar="NAME",
        help="sample_name of a template example row to skip. Repeatable.",
    )
    parser.add_argument(
        "--expect",
        action="append",
        default=[],
        metavar="EXPERIMENT=N",
        help="Expected number of identifiers for an experiment; a different "
        "number fails the run. Repeatable.",
    )
    parser.add_argument(
        "--compare-to-sample-name",
        action="store_true",
        help="Also report whether each identifier equals sample_name under the "
        "dot rule (labs that name hashes after sample_name). A check, not the "
        "method.",
    )
    parser.add_argument(
        "--no-cell-counts",
        action="store_true",
        help="Skip reading the hash tables; the cell count column stays empty "
        "and the note says the counts were not read.",
    )
    return parser


def _parse_expect(values: Sequence[str]) -> dict[str, int]:
    expected: dict[str, int] = {}
    for value in values:
        name, sep, number = value.partition("=")
        if not sep or not number.isdigit():
            raise ValueError(f"--expect needs EXPERIMENT=N, got {value!r}")
        expected[name] = int(number)
    return expected


def run(
    args: argparse.Namespace,
    *,
    store: Store,
    fetch: Callable[[str], str] = fetch_sheet_csv,
    say: Callable[[str], None] = print,
) -> int:
    out_dir: Path = args.out
    stale = reports.clear_outputs(out_dir)
    if stale:
        say(f"Removed {len(stale)} output files of an earlier run from {out_dir}")
    expected = _parse_expect(args.expect)
    examples = frozenset(args.example_sample_name)

    sheet_rows = []
    for number, link in enumerate(args.sheet, start=1):
        rows = parse_metadata_csv(
            fetch(link), sheet=f"sheet{number}", example_sample_names=examples
        )
        say(f"sheet{number}: {len(rows)} sample rows  ({link})")
        sheet_rows.append(rows)
    all_rows = [row for rows in sheet_rows for row in rows]

    defects = find_bbi_defects(all_rows)
    path = reports.write_bbi_defects(out_dir, defects)
    say(f"BBI_ID values that lost trailing zeros: {len(defects)}  -> {path}")

    experiments = []
    for spec in args.experiment:
        sheet_name, sep, uri = spec.partition("=")
        if not sep or not uri.startswith("s3://"):
            sheet_name, uri = None, spec
        experiments.append(load_experiment(store, uri, sheet_name=sheet_name))
    copies = [copy for exp in experiments for copy in exp.copies]
    reports.write_copies(out_dir, copies)
    for exp in experiments:
        say(
            f"{exp.name}: {len(exp.pseudosamples)} pseudosamples, "
            f"{len(exp.lines)} hash sample sheet lines "
            f"({len(exp.copies)} identical file copies set aside)"
        )

    repeats = find_repeats(experiments)
    path = reports.write_repeats(out_dir, repeats)
    duplicates = [r for r in repeats if r.is_duplicate]
    if len(repeats) > len(duplicates):
        say(
            f"{len(repeats) - len(duplicates)} oligos are in two files with the "
            f"same name (not duplicates, listed in {path})"
        )
    if duplicates:
        say(
            f"ABORTED: {len(duplicates)} duplicated hash sample sheet lines (an "
            "oligo with two different names, or written twice in one file). No "
            f"mapping written. See {path}"
        )
        return EXIT_DUPLICATES

    in_scope, out_of_scope = split_by_scope(all_rows, experiments)
    if out_of_scope:
        names = sorted({row.experiment_name for row in out_of_scope})
        say(
            f"{len(out_of_scope)} sample rows left out: their experiment_name "
            f"({', '.join(names)}) is not one given with --experiment. Their "
            "hash_identifier is empty in the mapping."
        )
    resolved, unresolved = resolve(in_scope, experiments)
    path = reports.write_unresolved(out_dir, unresolved)
    if unresolved:
        say(
            f"ABORTED: {len(unresolved)} of {len(in_scope)} sample rows did not "
            f"find exactly one name. No mapping written. See {path}"
        )
        return EXIT_UNRESOLVED

    checked = check_against_s3(
        store, resolved, experiments, count_cells=not args.no_cell_counts
    )
    failed = False
    reports.write_mapping(out_dir, sheet_rows, resolved)
    reports.write_reviews(
        out_dir, resolved, checked, compare_to_sample_name=args.compare_to_sample_name
    )
    path = reports.write_leftovers(out_dir, checked.leftovers)
    if checked.leftovers:
        failed = True
        say(f"CHECK FAILED: {len(checked.leftovers)} leftovers. See {path}")

    for exp in experiments:
        total = checked.identifier_totals.get(exp.name, 0)
        line = f"{exp.name}: {total} identifiers"
        if exp.name in expected:
            ok = total == expected[exp.name]
            line += f", expected {expected[exp.name]}: {'OK' if ok else 'MISMATCH'}"
            failed = failed or not ok
        say(line)
    for name in sorted(set(expected) - {exp.name for exp in experiments}):
        failed = True
        say(f"--expect names {name}, which is not one of the experiments given")

    if args.compare_to_sample_name:
        from .names import dot_name

        differ = [r for r in resolved if r.identifier != dot_name(r.row.sample_name)]
        say(f"identifiers that differ from sample_name with dots: {len(differ)}")
        failed = failed or bool(differ)

    say(f"Outputs in {out_dir}")
    return EXIT_CHECK_FAILED if failed else EXIT_OK


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        return run(args, store=S3Store(args.profile))
    except (S3AccessError, MetadataSheetError, HashSheetError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return EXIT_ERROR
