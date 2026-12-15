from __future__ import annotations

import argparse
import logging
import sys
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Callable, Mapping, NoReturn, Sequence

import boto3
import botocore.httpchecksum
from botocore.config import Config

from .constants import (
    CRAM_SLOT_COLUMNS,
    DEFAULT_H5_TARGET_FILENAMES,
    PIPELINE_LABELS,
    PIPELINES,
)
from .cram import (
    default_cram_output_name,
    extract_cram,
    extract_cram_sets,
    only_unmatched_cram_warning,
    scan_cram_listing,
    ucram_found_warning,
)
from .fastq import (
    default_fastq_output_name,
    extract_fastq,
    extract_fastq_sets,
    is_target_file,
    r1_r2_mismatch_warning,
    scan_fastq_listing,
)
from .h5 import (
    PipelineError,
    ambiguous_pipelines_error,
    choose_pipelines,
    default_h5_output_name,
    describe_target_filenames,
    target_filenames,
    extract_h5,
    fastq_basenames,
    filter_pipeline_targets,
    h5_older_than_fastq_warnings,
    h5_worker_ceiling,
    missing_pipeline_warning,
)
from .h5_introspect import check_introspection_deps
from .models import RunSummary
from .orders import (
    PROCESSED_LAYOUT,
    RAW_LAYOUT,
    STRUCTURAL_FOLDERS,
    OrderError,
    OrderFolders,
    OrderPrefix,
    OutputSet,
    Routing,
    check_layout,
    h5_group_ids_in_main,
    parse_order_prefixes,
    pipelines_by_group,
    resolve_h5s,
    scope_to_pipelines,
    route,
    scan_order_folders,
)
from .s3_utils import list_objects_with_size, parse_s3_uri, s3_uri_for
from .sequence_sets import OutputTarget
from .scale_flags import validate_raw_subdirs
from .scale_h5ad import DEFAULT_WORKERS as SCALE_DEFAULT_WORKERS
from .scale_h5ad import default_scale_h5ad_output_name, extract_scale_h5ad
from .scale_wells import ScaleExtractError
from .trimmed import (
    default_trimmed_output_name,
    default_trimmed_sheet_names,
    scan_trimmed_listing,
)
from .sheets import (
    LabIdentity,
    SheetBuildError,
    SheetOptions,
    cro_order_mismatch_warning,
    default_sheet_output_names,
    validate_cro_order,
)

log = logging.getLogger(__name__)


def _configure_logging(verbose: bool) -> None:
    level = logging.DEBUG if verbose else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%H:%M:%S",
    )


PRINT_LIMIT = 50


def _print_failures(
    failures: list[tuple[str, str, str]], limit: int = PRINT_LIMIT
) -> None:
    if not failures:
        return
    print(f"\nFailures (first {limit}):")
    for key, err1, err2 in failures[:limit]:
        print(f"  - {key}")
        if err1:
            print(f"      crc: {err1}")
        if err2:
            print(f"      detail: {err2}")
    if len(failures) > limit:
        print(f"  ... and {len(failures) - limit} more")


def _print_errors(errors: list[str], limit: int = PRINT_LIMIT) -> None:
    """ERROR lines for files skipped by a rule; the run goes on."""
    for error in errors[:limit]:
        print(f"  ERROR: {error}")
    if len(errors) > limit:
        print(f"  ... and {len(errors) - limit} more error(s)")


def _print_warnings(warnings: list[str], limit: int = PRINT_LIMIT) -> None:
    for warning in warnings[:limit]:
        print(f"  WARNING: {warning}")
    if len(warnings) > limit:
        print(f"  ... and {len(warnings) - limit} more warning(s)")


def _outside_raw_lines(
    kind: str,
    groups: Sequence[tuple[str | None, Sequence[str]]],
    *,
    hint: bool,
    limit: int = PRINT_LIMIT,
) -> list[str]:
    """The warning block for deliverables skipped for being outside raw/.

    ``groups`` pairs an order label with its skipped S3 URIs; a single-order
    run passes one group labelled None and the URIs are listed flat. ``hint``
    adds the --no-require-raw suggestion, which a re-sequencing run cannot use.
    """
    total = sum(len(uris) for _label, uris in groups)
    if not total:
        return []
    lines = [
        "",
        f"WARNING: {total} {kind} file(s) were SKIPPED because they are not in "
        "a raw/ folder.",
        "These files are NOT in any output:",
    ]
    shown = 0
    for label, uris in groups:
        if not uris or shown >= limit:
            continue
        indent = "  "
        if label is not None:
            lines.append(f"  {label} ({len(uris)}):")
            indent = "    "
        for uri in uris[: limit - shown]:
            lines.append(f"{indent}{uri}")
            shown += 1
    if total > shown:
        lines.append(f"  ... and {total - shown} more")
    if hint:
        lines.append("To include them, re-run with --no-require-raw.")
    return lines


def _print_outside_raw(
    kind: str,
    groups: Sequence[tuple[str | None, Sequence[str]]],
    *,
    hint: bool,
) -> int:
    """Print the outside-raw/ block, returning how many files it reported."""
    for line in _outside_raw_lines(kind, groups, hint=hint):
        print(line)
    return sum(len(uris) for _label, uris in groups)


def _print_outside_raw_reminder(count: int) -> None:
    if count:
        print(f"  WARNING: {count} file(s) outside raw/ were skipped; see above")


def _positive_int(value: str) -> int:
    """argparse type for a count of at least 1: threads, attempts."""
    try:
        parsed = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"invalid value {value!r}: expected a positive integer"
        ) from exc
    if parsed < 1:
        raise argparse.ArgumentTypeError(
            f"invalid value {value!r}: expected a positive integer"
        )
    return parsed


def _pilot_flag(value: str) -> bool:
    lowered = value.strip().lower()
    if lowered == "true":
        return True
    if lowered == "false":
        return False
    raise argparse.ArgumentTypeError(
        f"invalid value {value!r}: expected 'true' or 'false'"
    )


def _sheet_options(args: argparse.Namespace, *, output: str) -> SheetOptions:
    """Build the submission-sheet options from the required CLI inputs."""
    lab = LabIdentity.parse(args.lab, namespace=args.alias_namespace)
    cro_order = validate_cro_order(args.cro_order)
    if args.out_dir:
        out_dir = Path(args.out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
    else:
        out_dir = Path(output).parent
    sequence_file_path, sequence_file_set_path = default_sheet_output_names(
        cro_order, out_dir=out_dir
    )
    return SheetOptions(
        lab=lab,
        cro_order=cro_order,
        is_pilot_order=args.is_pilot_order,
        sequencing_platform=args.sequencing_platform,
        sequence_file_path=sequence_file_path,
        sequence_file_set_path=sequence_file_set_path,
        cram_slot=getattr(args, "cram_slot", None),
    )


def _print_sheet_outputs(options: SheetOptions) -> None:
    print(f"  SequenceFile sheet: {options.sequence_file_path}")
    print(f"  SequenceFileSet sheet: {options.sequence_file_set_path}")


def _run_fastq(args: argparse.Namespace) -> int:
    if getattr(args, "orders", None):
        return _run_sequence_orders(args, FASTQ_MODE)
    location = parse_s3_uri(args.s3_uri)
    output = args.output or default_fastq_output_name(location.prefix)
    require_raw = not args.no_require_raw
    sheet_options = _sheet_options(args, output=output)

    print(f"Bucket: {location.bucket}")
    print(f"Prefix: {location.prefix}")
    print(f"Require /raw/: {require_raw}")
    print(
        f"Lab: {sheet_options.lab.path} | alias namespace: "
        f"{sheet_options.lab.namespace}"
    )
    print(
        f"CRO order: {sheet_options.cro_order} | pilot: "
        f"{'TRUE' if sheet_options.is_pilot_order else 'FALSE'} | platform: "
        f"{sheet_options.sequencing_platform}"
    )
    order_warning = cro_order_mismatch_warning(sheet_options.cro_order, location.prefix)
    if order_warning:
        print(f"  WARNING: {order_warning}")
    print("Listing fastq.gz files ...")

    s3_client = boto3.client("s3")
    # One traversal feeds both the outside-raw/ warning and the work, so the
    # warning is printed before any per-file request is spent.
    listing = scan_fastq_listing(
        s3_client, location.bucket, location.prefix, require_raw=require_raw
    )
    skipped = _print_outside_raw(
        "FASTQ",
        [(None, [s3_uri_for(location.bucket, k) for k in listing.outside_raw])],
        hint=True,
    )
    summary = extract_fastq(
        s3_client,
        location.bucket,
        location.prefix,
        output,
        require_raw=require_raw,
        workers=args.workers,
        retries=args.retries,
        show_progress=not args.quiet,
        sheets=sheet_options,
        listing=listing,
    )

    print(f"Found {summary.total} matching files")
    if summary.total == 0:
        print("Nothing to do. (If this order doesn't use /raw/, try --no-require-raw.)")
        return 0

    print(f"\nDone. Total: {summary.total}")
    print(
        f"  CRC64NVME retrieved: {summary.crc_ok} | failed: {summary.total - summary.crc_ok}"
    )
    print(
        f"  read_count retrieved: {summary.enrichment_ok} | "
        f"failed: {summary.total - summary.enrichment_ok}"
    )
    if summary.read_tally:
        tally = ", ".join(f"{k}={v}" for k, v in sorted(summary.read_tally.items()))
        print(f"  By read: {tally}")
    warning = r1_r2_mismatch_warning(summary.read_tally)
    if warning:
        print(f"  WARNING: {warning}")
    print(f"  SequenceFileSets: {summary.set_count}")
    print(f"  Output: {output}")
    _print_sheet_outputs(sheet_options)

    _print_warnings(summary.warnings)
    _print_outside_raw_reminder(skipped)
    _print_failures(summary.failures)
    if args.strict and summary.has_failures:
        return 1
    return 0


def _run_trimmed_fastq(args: argparse.Namespace) -> int:
    """The fastq mode over {GroupID}/trimmed/: the same sheets, its own names."""
    location = parse_s3_uri(args.s3_uri)
    output = args.output or default_trimmed_output_name(location.prefix)
    sheet_options = _sheet_options(args, output=output)
    sequence_file_path, sequence_file_set_path = default_trimmed_sheet_names(
        sheet_options.cro_order, out_dir=sheet_options.sequence_file_path.parent
    )
    sheet_options = replace(
        sheet_options,
        sequence_file_path=sequence_file_path,
        sequence_file_set_path=sequence_file_set_path,
    )

    print(f"Bucket: {location.bucket}")
    print(f"Prefix: {location.prefix}")
    print(
        f"Lab: {sheet_options.lab.path} | alias namespace: "
        f"{sheet_options.lab.namespace}"
    )
    print(
        f"CRO order: {sheet_options.cro_order} | pilot: "
        f"{'TRUE' if sheet_options.is_pilot_order else 'FALSE'} | platform: "
        f"{sheet_options.sequencing_platform}"
    )
    order_warning = cro_order_mismatch_warning(sheet_options.cro_order, location.prefix)
    if order_warning:
        print(f"  WARNING: {order_warning}")
    print("Listing {GroupID}/trimmed/ fastq.gz files ...")

    s3_client = boto3.client("s3")
    listing = scan_trimmed_listing(s3_client, location.bucket, location.prefix)
    summary = extract_fastq(
        s3_client,
        location.bucket,
        location.prefix,
        output,
        workers=args.workers,
        retries=args.retries,
        show_progress=not args.quiet,
        sheets=sheet_options,
        listing=listing,
    )

    print(f"Found {summary.total} matching files")
    if summary.total == 0:
        print("Nothing to do. (No FASTQs directly inside a {GroupID}/trimmed/.)")
        return 0

    print(f"\nDone. Total: {summary.total}")
    print(
        f"  CRC64NVME retrieved: {summary.crc_ok} | failed: "
        f"{summary.total - summary.crc_ok}"
    )
    print(
        f"  read_count retrieved: {summary.enrichment_ok} | "
        f"failed: {summary.total - summary.enrichment_ok}"
    )
    if summary.read_tally:
        tally = ", ".join(f"{k}={v}" for k, v in sorted(summary.read_tally.items()))
        print(f"  By read: {tally}")
    warning = r1_r2_mismatch_warning(summary.read_tally)
    if warning:
        print(f"  WARNING: {warning}")
    print(f"  SequenceFileSets: {summary.set_count}")
    print(f"  Output: {output}")
    _print_sheet_outputs(sheet_options)

    _print_warnings(summary.warnings)
    _print_failures(summary.failures)
    if args.strict and summary.has_failures:
        return 1
    return 0


def _run_cram(args: argparse.Namespace) -> int:
    if getattr(args, "orders", None):
        return _run_sequence_orders(args, CRAM_MODE)
    location = parse_s3_uri(args.s3_uri)
    output = args.output or default_cram_output_name(location.prefix)
    require_raw = not args.no_require_raw
    sheet_options = _sheet_options(args, output=output)

    print(f"Bucket: {location.bucket}")
    print(f"Prefix: {location.prefix}")
    print(f"Require /raw/: {require_raw}")
    print(
        f"Lab: {sheet_options.lab.path} | alias namespace: "
        f"{sheet_options.lab.namespace}"
    )
    print(
        f"CRO order: {sheet_options.cro_order} | pilot: "
        f"{'TRUE' if sheet_options.is_pilot_order else 'FALSE'} | platform: "
        f"{sheet_options.sequencing_platform}"
    )
    print(f"CRAM slot: {CRAM_SLOT_COLUMNS[sheet_options.cram_slot]}")
    order_warning = cro_order_mismatch_warning(sheet_options.cro_order, location.prefix)
    if order_warning:
        print(f"  WARNING: {order_warning}")
    print("Listing cram files ...")

    s3_client = boto3.client("s3")
    # One traversal feeds both the guardrail warnings printed here and the work
    # extract_cram does, so the two cannot disagree about what the prefix holds.
    listing = scan_cram_listing(
        s3_client, location.bucket, location.prefix, require_raw=require_raw
    )

    ucram_warning = ucram_found_warning(listing.warnings.ucram_count)
    if ucram_warning:
        print(f"  WARNING: {ucram_warning}")

    print(f"Found {len(listing.targets)} matching files")
    skipped = _print_outside_raw(
        "CRAM",
        [(None, [s3_uri_for(location.bucket, k) for k in listing.outside_raw])],
        hint=require_raw,
    )
    if not listing.targets:
        print("Nothing to do. (If this order doesn't use /raw/, try --no-require-raw.)")
        unmatched_warning = only_unmatched_cram_warning(
            listing.warnings.unmatched_cram_count,
            require_raw=require_raw,
        )
        if unmatched_warning:
            print(f"  WARNING: {unmatched_warning}")
        return 0

    summary = extract_cram(
        s3_client,
        location.bucket,
        location.prefix,
        output,
        require_raw=require_raw,
        workers=args.workers,
        retries=args.retries,
        show_progress=not args.quiet,
        sheets=sheet_options,
        listing=listing,
    )

    print(f"\nDone. Total: {summary.total}")
    print(
        f"  CRC64NVME retrieved: {summary.crc_ok} | failed: {summary.total - summary.crc_ok}"
    )
    print(
        f"  read_count retrieved: {summary.enrichment_ok} | "
        f"failed: {summary.total - summary.enrichment_ok}"
    )
    print(f"  SequenceFileSets: {summary.set_count}")
    print(f"  Output: {output}")
    _print_sheet_outputs(sheet_options)

    _print_warnings(summary.warnings)
    _print_outside_raw_reminder(skipped)
    _print_failures(summary.failures)
    if args.strict and summary.has_failures:
        return 1
    return 0


@dataclass(frozen=True)
class _SequenceMode:
    """What differs between fastq and cram in a re-sequencing run."""

    kind: str
    noun: str
    scan: Callable[..., Any]
    extract_sets: Callable[..., list[RunSummary]]
    default_output_name: Callable[[str], str]


# The lambdas look the functions up at call time, so tests can patch them here.
FASTQ_MODE = _SequenceMode(
    kind="FASTQ",
    noun="fastq.gz",
    scan=lambda *a, **k: scan_fastq_listing(*a, **k),
    extract_sets=lambda *a, **k: extract_fastq_sets(*a, **k),
    default_output_name=default_fastq_output_name,
)
CRAM_MODE = _SequenceMode(
    kind="CRAM",
    noun="cram",
    scan=lambda *a, **k: scan_cram_listing(*a, **k),
    extract_sets=lambda *a, **k: extract_cram_sets(*a, **k),
    default_output_name=default_cram_output_name,
)


def _group_counts(counts: dict[str, int]) -> str:
    """A count summary: how many GroupIDs and files, never the GroupID names."""
    return f"{len(counts)} GroupID(s), {sum(counts.values())} file(s)"


def _print_routing(routing: Routing) -> None:
    """Say, per order, how many files were found and where they went."""
    main = routing.reports[0].order
    print("\nOrders:")
    for report in routing.reports:
        order = report.order
        print(f"  {order.cro_order} ({order.role}) {order.uri}")
        if order.is_primary:
            print(f"    {report.matched} file(s); {len(report.group_ids)} GroupID(s)")
            continue
        print(f"    {report.matched} file(s)")
        if report.reads_only_shared:
            print(
                f"    Reads only: adds FASTQs to derived_from for "
                f"{report.reads_only_shared} GroupID(s) shared with {main.cro_order}"
            )
        if report.added_to_main:
            print(
                f"    Added to {main.cro_order}: {_group_counts(report.added_to_main)}"
            )
        if report.new_groups and routing.include_new:
            print(
                f"    New GroupIDs, written to {order.cro_order} outputs: "
                f"{_group_counts(report.new_groups)}"
            )
        elif report.new_groups:
            print(
                "    New GroupIDs, NOT written (--resequencing-contains-new "
                f"false: re-sequencing for a separate order): "
                f"{_group_counts(report.new_groups)}"
            )


def _run_sequence_orders(args: argparse.Namespace, mode: _SequenceMode) -> int:
    """fastq or cram over a main order plus --resequencing-orders."""
    orders: list[OrderPrefix] = args.orders
    main = orders[0]
    output = args.output or mode.default_output_name(main.prefix)
    sheet_options = _sheet_options(args, output=output)
    # _sheet_options places both sheets in the output directory.
    out_dir = sheet_options.sequence_file_path.parent

    print(f"Bucket: {main.bucket}")
    print(f"Main order: {main.cro_order} ({main.uri})")
    print(
        "Re-sequencing orders: "
        + ", ".join(f"{o.cro_order} ({o.uri})" for o in orders[1:])
    )
    print(
        f"Lab: {sheet_options.lab.path} | alias namespace: "
        f"{sheet_options.lab.namespace}"
    )
    print(
        f"CRO order: {sheet_options.cro_order} | pilot: "
        f"{'TRUE' if sheet_options.is_pilot_order else 'FALSE'} | platform: "
        f"{sheet_options.sequencing_platform}"
    )
    if sheet_options.cram_slot is not None:
        print(f"CRAM slot: {CRAM_SLOT_COLUMNS[sheet_options.cram_slot]}")
    order_warning = cro_order_mismatch_warning(sheet_options.cro_order, main.prefix)
    if order_warning:
        print(f"  WARNING: {order_warning}")
    print(f"Listing {mode.noun} files in {len(orders)} orders ...")

    s3_client = boto3.client("s3")
    listings = [
        (order, mode.scan(s3_client, main.bucket, order.prefix, require_raw=True))
        for order in orders
    ]
    for order, listing in listings:
        counts = getattr(listing, "warnings", None)
        if counts is None:
            continue
        ucram_warning = ucram_found_warning(counts.ucram_count)
        if ucram_warning:
            print(f"  WARNING: {order.cro_order}: {ucram_warning}")
        if not listing.targets:
            unmatched = only_unmatched_cram_warning(counts.unmatched_cram_count)
            if unmatched:
                print(f"  WARNING: {order.cro_order}: {unmatched}")

    # Refuse anything but the 10x layout before a single file is fetched.
    check_layout([(o, listing.targets) for o, listing in listings], RAW_LAYOUT)
    routing = route(
        [(o, listing.targets) for o, listing in listings],
        include_new=args.resequencing_contains_new,
    )
    _print_routing(routing)
    skipped = _print_outside_raw(
        mode.kind,
        [
            (o.cro_order, [s3_uri_for(o.bucket, k) for k in listing.outside_raw])
            for o, listing in listings
        ],
        hint=False,
    )
    _print_warnings(routing.warnings)

    sets = [s for s in routing.output_sets if s.files]
    targets: list[OutputTarget] = []
    for output_set in sets:
        owner = output_set.owner
        if owner.is_primary:
            set_output, set_sheets = output, sheet_options
        else:
            set_output = str(out_dir / mode.default_output_name(owner.prefix))
            sequence_file, sequence_file_set = default_sheet_output_names(
                owner.cro_order, out_dir=out_dir
            )
            set_sheets = replace(
                sheet_options,
                cro_order=owner.cro_order,
                sequence_file_path=sequence_file,
                sequence_file_set_path=sequence_file_set,
            )
        targets.append(
            OutputTarget(
                output_path=set_output,
                sheets=set_sheets,
                files=[(r.obj, r.order.cro_order) for r in output_set.files],
            )
        )

    total = sum(len(t.files) for t in targets)
    print(f"\nFound {total} matching files across {len(orders)} orders")
    _print_left_out(routing)
    if not targets:
        print("Nothing to do.")
        return 1 if args.strict and routing.empty_orders else 0

    summaries = mode.extract_sets(
        s3_client,
        main.bucket,
        targets,
        source_order_column=True,
        workers=args.workers,
        retries=args.retries,
        show_progress=not args.quiet,
    )

    for output_set, target, summary in zip(sets, targets, summaries):
        owner = output_set.owner
        if owner.is_primary:
            added = sum(1 for r in output_set.files if not r.order.is_primary)
            extra = f", plus {added} re-sequenced file(s)" if added else ""
            print(f"\nOutput set {owner.cro_order} (main order{extra})")
        else:
            print(
                f"\nOutput set {owner.cro_order} (new GroupIDs from "
                "re-sequencing order)"
            )
        print(f"  Total: {summary.total}")
        print(
            f"  CRC64NVME retrieved: {summary.crc_ok} | "
            f"failed: {summary.total - summary.crc_ok}"
        )
        print(
            f"  read_count retrieved: {summary.enrichment_ok} | "
            f"failed: {summary.total - summary.enrichment_ok}"
        )
        if mode is FASTQ_MODE:
            if summary.read_tally:
                tally = ", ".join(
                    f"{k}={v}" for k, v in sorted(summary.read_tally.items())
                )
                print(f"  By read: {tally}")
            warning = r1_r2_mismatch_warning(summary.read_tally)
            if warning:
                print(f"  WARNING: {warning}")
        print(f"  SequenceFileSets: {summary.set_count}")
        print(f"  Output: {target.output_path}")
        if target.sheets is not None:
            _print_sheet_outputs(target.sheets)
        _print_warnings(summary.warnings)
        _print_failures(summary.failures)

    print()
    _print_outside_raw_reminder(skipped)
    has_failures = any(summary.has_failures for summary in summaries)
    if args.strict and (has_failures or routing.empty_orders):
        return 1
    return 0


def _run_h5(args: argparse.Namespace) -> int:
    if getattr(args, "orders", None):
        return _run_h5_orders(args)
    location = parse_s3_uri(args.s3_uri)
    output = args.output or default_h5_output_name(location.prefix)
    do_introspect = not args.no_introspect
    do_md5 = not args.no_md5

    if do_introspect:
        check_introspection_deps()

    lab = LabIdentity.parse(args.lab)

    print(f"Bucket: {location.bucket}")
    print(f"Prefix: {location.prefix}")
    print(f"Lab: {lab.name}")
    _print_pipeline_settings(args)
    print(
        f"Introspect: {do_introspect} | genome: {args.genome} | "
        f"metrics: {args.metrics} | md5: {do_md5}"
    )
    _print_md5_warning(do_md5)
    print("Listing matching h5 files ...")

    pool_size = h5_worker_ceiling(
        do_introspect=do_introspect, do_md5=do_md5, workers=args.workers
    )
    s3_client = boto3.client("s3", config=Config(max_pool_connections=pool_size))
    summary = extract_h5(
        s3_client,
        location.bucket,
        location.prefix,
        output,
        lab=lab.name,
        target_filename=args.target_filename,
        pipeline=args.pipeline,
        do_introspect=do_introspect,
        do_genome=args.genome,
        do_metrics=args.metrics,
        do_md5=do_md5,
        workers=args.workers,
        retries=args.retries,
        show_progress=not args.quiet,
    )

    print(f"Found {summary.total} matching files")
    if summary.total == 0:
        _print_warnings(summary.warnings)
        print("Nothing to do.")
        return 0

    print(f"\nDone. Total: {summary.total} | checksum OK: {summary.crc_ok}", end="")
    if do_md5:
        print(f" | md5 OK: {summary.md5_ok}", end="")
    if do_introspect:
        print(f" | introspect OK: {summary.enrichment_ok}", end="")
    print(f"\nOutput: {output}")

    _print_warnings(summary.warnings)
    _print_failures(summary.failures)
    if args.strict and summary.has_failures:
        return 1
    return 0


def _print_pipeline_settings(args: argparse.Namespace) -> None:
    if args.pipeline:
        print(f"Pipeline: {PIPELINE_LABELS[args.pipeline]}")
    else:
        print("Pipeline: per GroupID, the only one under processed/")
    print(f"Target filename: {describe_target_filenames(args.target_filename)}")


def _select_order_targets(
    args: argparse.Namespace,
    everything: Sequence[tuple[OrderPrefix, Sequence[Any]]],
    folders: Sequence[OrderFolders],
) -> tuple[list[tuple[OrderPrefix, list[Any]]], dict[str, str], list[str]]:
    """Choose one pipeline per GroupID across every order, then its h5s.

    A GroupID's pipelines are pooled over the orders holding it, so STARsolo
    output in the main order and Cell Ranger output in a re-sequencing order
    is a choice --pipeline must make. Raises PipelineError, before any file is
    read, when that choice is needed and was not given.
    """
    present = pipelines_by_group(folders)
    choice = choose_pipelines(present, args.pipeline)
    if not args.resequencing_contains_new:
        # GroupIDs new to the main order are left out unread, so their
        # pipeline needs no choice. Any one keeps their files counted.
        main_groups = folders[0].group_ids
        for gid, pipelines in list(choice.ambiguous.items()):
            if gid not in main_groups:
                del choice.ambiguous[gid]
                choice.chosen[gid] = pipelines[0]
    if choice.ambiguous:

        def describe(gid: str) -> str:
            where = [
                f"{f.order.cro_order}: "
                + "+".join(PIPELINE_LABELS[p] for p in sorted(f.pipelines[gid]))
                for f in folders
                if gid in f.pipelines
            ]
            return f"GroupID {gid} ({'; '.join(where)})"

        raise ambiguous_pipelines_error(choice.ambiguous, describe)
    warnings = []
    if choice.missing and args.pipeline:
        warnings.append(missing_pipeline_warning(len(choice.missing), args.pipeline))

    def group_of(order: OrderPrefix) -> Callable[[str], str | None]:
        # Only {GroupID}/processed/... has a GroupID here. Anything else (a
        # folder that is never a GroupID, processed/ deeper down) gives None,
        # so its h5s are kept for check_layout to refuse, not dropped here.
        def gid(key: str) -> str | None:
            parts = key[len(order.prefix) :].split("/")
            found = parts[0]
            if len(parts) < 3 or parts[1] != "processed" or not found:
                return None
            if found in STRUCTURAL_FOLDERS:
                return None
            return found

        return gid

    listings = [
        (
            order,
            filter_pipeline_targets(
                objects,
                choice.chosen,
                group_of(order),
                target_filename=args.target_filename,
                requested=args.pipeline,
            ),
        )
        for order, objects in everything
    ]
    return listings, choice.chosen, warnings


def _looked_for(args: argparse.Namespace, chosen: Mapping[str, str]) -> str:
    """The h5 name resolve_h5s's ERROR lines say was looked for."""
    pipelines = {args.pipeline} if args.pipeline else set(chosen.values())
    if len(pipelines) == 1:
        return target_filenames(args.target_filename)[pipelines.pop()]
    return describe_target_filenames(args.target_filename)


def _other_pipeline_orders(
    args: argparse.Namespace,
    listings: Sequence[tuple[OrderPrefix, Sequence[Any]]],
    folders: Sequence[OrderFolders],
) -> dict[str, str]:
    """Orders left with no h5 only because --pipeline chose the other pipeline.

    An order with any output of the chosen pipeline is not one of them, even
    when none of it matched: that order really is empty for this run.
    """
    if not args.pipeline:
        return {}
    found: dict[str, str] = {}
    for (order, selected), f in zip(listings, folders):
        present = {p for ps in f.pipelines.values() for p in ps}
        others = present - {args.pipeline}
        if not selected and others and args.pipeline not in present:
            found[order.cro_order] = sorted(others)[0]
    return found


def _print_left_out(routing: Routing) -> None:
    """With --resequencing-contains-new false, say how many files were left out."""
    if routing.left_out:
        print(
            f"Left out {len(routing.left_out)} file(s) with GroupIDs new to the "
            "main order (--resequencing-contains-new false)"
        )


def _shared_raw_prefixes(
    output_set: OutputSet, folders: Sequence[OrderFolders]
) -> dict[str, list[str]]:
    """Per h5 in the main set, the {GroupID}/raw/ of every order with that GroupID.

    A GroupID shared with a re-sequencing order is re-processed from both runs'
    reads, so its ``derived_from`` lists the FASTQs of each order (as one
    sorted list; see derived_from_cells). Prefixes are listed main first.
    """
    return {
        r.obj.key: [
            f"{f.order.prefix}{r.group_id}/raw/"
            for f in folders
            if r.group_id in f.group_ids
        ]
        for r in output_set.files
    }


def _run_h5_orders(args: argparse.Namespace) -> int:
    """h5 over a main order plus --resequencing-orders."""
    orders: list[OrderPrefix] = args.orders
    main = orders[0]
    output = args.output or default_h5_output_name(main.prefix)
    out_dir = Path(output).parent
    do_introspect = not args.no_introspect
    do_md5 = not args.no_md5

    if do_introspect:
        check_introspection_deps()

    lab = LabIdentity.parse(args.lab)

    print(f"Bucket: {main.bucket}")
    print(f"Main order: {main.cro_order} ({main.uri})")
    print(
        "Re-sequencing orders: "
        + ", ".join(f"{o.cro_order} ({o.uri})" for o in orders[1:])
    )
    print(f"Lab: {lab.name}")
    _print_pipeline_settings(args)
    print(
        f"Introspect: {do_introspect} | genome: {args.genome} | "
        f"metrics: {args.metrics} | md5: {do_md5}"
    )
    _print_md5_warning(do_md5)
    print(f"Listing matching h5 files in {len(orders)} orders ...")

    pool_size = h5_worker_ceiling(
        do_introspect=do_introspect, do_md5=do_md5, workers=args.workers
    )
    s3_client = boto3.client("s3", config=Config(max_pool_connections=pool_size))
    # One listing of every key per order: the h5s to write, and the GroupID
    # folders, so a GroupID the main order holds only as raw/ is still its.
    everything = [
        (order, list_objects_with_size(s3_client, main.bucket, order.prefix))
        for order in orders
    ]
    folders = [
        scan_order_folders(order, objects, is_fastq=is_target_file)
        for order, objects in everything
    ]
    # One pipeline per GroupID, chosen across orders, before any file is read.
    listings, chosen, pipeline_warnings = _select_order_targets(
        args, everything, folders
    )
    # Refuse anything but the 10x layout before a single file is read.
    check_layout(listings, PROCESSED_LAYOUT)
    # One h5 per GroupID across orders, among the chosen pipeline's h5s: keep
    # the newest within an order, the re-sequencing order's over the main's,
    # and stop if two re-sequencing orders have one. Skips are ERROR lines and
    # fail --strict.
    resolution = resolve_h5s(
        listings,
        scope_to_pipelines(folders, chosen, args.pipeline),
        include_new=args.resequencing_contains_new,
        target_filename=_looked_for(args, chosen),
    )
    main_group_ids = resolution.main_group_ids
    _print_errors(resolution.errors)
    _print_warnings(pipeline_warnings + resolution.warnings)
    # A re-sequencing order's FASTQs are used only for GroupIDs with a row in
    # the main TSV, so only those make a reads-only top-up.
    in_main = h5_group_ids_in_main(resolution.listings, main_group_ids)
    routing = route(
        resolution.listings,
        main_group_ids=main_group_ids,
        include_new=args.resequencing_contains_new,
        reads_only_shared={
            f.order.cro_order: len(f.with_fastqs & in_main) for f in folders[1:]
        },
        other_pipeline_orders=_other_pipeline_orders(args, listings, folders),
    )
    # Every order's FASTQs, for the check that STAR's inputs were found.
    known_fastq_names = fastq_basenames(
        obj for _order, objects in everything for obj in objects
    )
    _print_routing(routing)
    _print_warnings(routing.warnings)
    # A warning only: the operator decides. Nothing is dropped, and the exit
    # code is unchanged, even under --strict.
    _print_warnings(
        h5_older_than_fastq_warnings(routing.output_sets[0].files, everything)
    )

    sets = [s for s in routing.output_sets if s.files]
    total = sum(len(s.files) for s in sets)
    print(f"\nFound {total} matching files across {len(orders)} orders")
    _print_left_out(routing)
    if resolution.skipped:
        print(
            f"Skipped {resolution.skipped} h5 file(s); see the ERROR lines above"
            + (" (fails --strict)" if args.strict else "")
        )
    strict_fail = bool(routing.empty_orders or resolution.skipped)
    if not sets:
        print("Nothing to do.")
        return 1 if args.strict and strict_fail else 0

    has_failures = False
    for output_set in sets:
        owner = output_set.owner
        if owner.is_primary:
            set_output = output
            added = sum(1 for r in output_set.files if not r.order.is_primary)
            extra = f", plus {added} re-sequenced file(s)" if added else ""
            heading = f"Output set {owner.cro_order} (main order{extra})"
        else:
            set_output = str(out_dir / default_h5_output_name(owner.prefix))
            heading = (
                f"Output set {owner.cro_order} (new GroupIDs from re-sequencing order)"
            )
        summary = extract_h5(
            s3_client,
            main.bucket,
            main.prefix,
            set_output,
            lab=lab.name,
            target_filename=args.target_filename,
            do_introspect=do_introspect,
            do_genome=args.genome,
            do_metrics=args.metrics,
            do_md5=do_md5,
            workers=args.workers,
            retries=args.retries,
            show_progress=not args.quiet,
            targets=[r.obj for r in output_set.files],
            source_order_by_key={
                r.obj.key: r.order.cro_order for r in output_set.files
            },
            raw_prefixes_by_key=(
                _shared_raw_prefixes(output_set, folders) if owner.is_primary else None
            ),
            known_fastq_names=known_fastq_names,
        )
        print(f"\n{heading}")
        print(f"  Total: {summary.total} | checksum OK: {summary.crc_ok}", end="")
        if do_md5:
            print(f" | md5 OK: {summary.md5_ok}", end="")
        if do_introspect:
            print(f" | introspect OK: {summary.enrichment_ok}", end="")
        print(f"\n  Output: {set_output}")
        _print_warnings(summary.warnings)
        _print_failures(summary.failures)
        has_failures = has_failures or summary.has_failures

    if args.strict and (has_failures or strict_fail):
        return 1
    return 0


def _run_scale_h5ad(args: argparse.Namespace) -> int:
    location = parse_s3_uri(args.s3_uri)
    output = args.output or default_scale_h5ad_output_name(location.prefix)
    raw_subdirs = validate_raw_subdirs(args.raw_subdirs)
    metadata_gid = (args.metadata_gid or "").strip()
    if not metadata_gid:
        raise ScaleExtractError("--metadata-gid must not be empty")
    metadata_experiment = (args.metadata_experiment or "").strip()
    if not metadata_experiment:
        raise ScaleExtractError("--metadata-experiment must not be empty")
    lab = LabIdentity.parse(args.lab)
    do_md5 = not args.no_md5
    workers = args.workers or SCALE_DEFAULT_WORKERS

    print(f"Bucket: {location.bucket}")
    print(f"Prefix: {location.prefix}")
    print(f"Lab: {lab.name}")
    print(f"Metadata sheet: {metadata_gid}")
    print(f"Metadata experiment: {metadata_experiment}")
    print(f"Raw subdirs: {', '.join(raw_subdirs)}")
    print(f"md5: {do_md5}")
    _print_md5_warning(do_md5)
    check_introspection_deps()
    print("Listing samples/*.h5ad, scaleplex/*.mtx, and raw *.cram ...")

    # Each worker holds one S3 connection at a time, the md5 stream for a whole
    # file, so the pool matches the thread count.
    s3_client = boto3.client("s3", config=Config(max_pool_connections=workers))
    summary = extract_scale_h5ad(
        s3_client,
        location.bucket,
        location.prefix,
        output,
        metadata_gid=metadata_gid,
        metadata_experiment=metadata_experiment,
        lab=lab.name,
        raw_subdirs=raw_subdirs,
        do_md5=do_md5,
        workers=workers,
        retries=args.retries,
        show_progress=not args.quiet,
    )

    _print_warnings(summary.warnings)
    print(f"Found {summary.total} matching files")
    if summary.total == 0:
        print("Nothing to do.")
        return 1 if args.strict and summary.empty_raw_subdirs else 0

    md5_part = f" | md5 OK: {summary.md5_ok}" if do_md5 else ""
    print(
        f"\nDone. Total: {summary.total} | checksum OK: {summary.crc_ok}"
        f"{md5_part} | introspect OK: {summary.enrichment_ok}"
    )
    print(f"Output: {output}")
    _print_failures(summary.failures)
    if args.strict and (summary.has_failures or summary.empty_raw_subdirs):
        return 1
    return 0


def _print_md5_warning(do_md5: bool) -> None:
    """Say before a long hashing run that downloads are checked by length only."""
    warning = _checksum_support_warning() if do_md5 else None
    if warning:
        _print_warnings([warning])


def _checksum_support_warning() -> str | None:
    """A warning when botocore cannot verify CRC64NVME, S3's default checksum.

    botocore registers that algorithm only with awscrt 0.23.4+ installed and
    otherwise skips the verification silently, so the operator is told that
    each download is checked by length alone.
    """
    supported = getattr(botocore.httpchecksum, "_SUPPORTED_CHECKSUM_ALGORITHMS", None)
    if supported is None:
        # The name is botocore's private one. If a release drops it, fail
        # toward the warning rather than toward silence.
        return (
            "botocore no longer lists its checksum algorithms, so CRC64NVME "
            "verification cannot be confirmed; each download may be checked by "
            "length only"
        )
    if "crc64nvme" in supported:
        return None
    return (
        "botocore cannot verify CRC64NVME here (awscrt>=0.23.4 is not "
        "installed); each download is checked by length only"
    )


def _invalid_uri_exit(message: str) -> NoReturn:
    print(f"error: {message}", file=sys.stderr)
    raise SystemExit(2)


def _parse_orders(args: argparse.Namespace) -> None:
    """Check --resequencing-orders before any S3 call; store them on args."""
    values = getattr(args, "resequencing_orders", None)
    contains_new = getattr(args, "resequencing_contains_new", None)
    args.orders = None
    if values is None:
        if contains_new is not None:
            _invalid_uri_exit("--resequencing-contains-new needs --resequencing-orders")
        return
    # Default false: new GroupIDs are re-sequencing for a separate order.
    args.resequencing_contains_new = bool(contains_new)
    if getattr(args, "no_require_raw", False):
        _invalid_uri_exit(
            "--no-require-raw cannot be combined with --resequencing-orders: "
            "routing by GroupID needs every file in the 10x layout "
            f"{{order}}/{RAW_LAYOUT.description}"
        )
    try:
        args.orders = parse_order_prefixes(
            args.s3_uri,
            values,
            main_cro_order=getattr(args, "cro_order", None),
            validate_order_id=validate_cro_order,
        )
    except (OrderError, SheetBuildError) as exc:
        _invalid_uri_exit(str(exc))


def _add_sheet_arguments(parser: argparse.ArgumentParser) -> None:
    """Add the inputs the Lattice submission sheets cannot derive from S3."""
    parser.add_argument(
        "--lab",
        required=True,
        help="Lab name or path, e.g. example-lab or /labs/example-lab/",
    )
    parser.add_argument(
        "--cro-order",
        required=True,
        help="CRO order identifier, e.g. NVUS0000000000-15",
    )
    parser.add_argument(
        "--is-pilot-order",
        required=True,
        type=_pilot_flag,
        metavar="{true,false}",
        help="Whether this order is a pilot (written to SequenceFileSet)",
    )
    parser.add_argument(
        "--sequencing-platform",
        required=True,
        help='Sequencing platform, e.g. "Ultima Genomics UG 100"',
    )
    parser.add_argument(
        "--alias-namespace",
        default=None,
        help="Alias namespace (default: the lab name)",
    )
    parser.add_argument(
        "--out-dir",
        default=None,
        help="Directory for the sheet TSVs (default: alongside --output)",
    )


def _add_resequencing_argument(parser: argparse.ArgumentParser, layout: str) -> None:
    """Add --resequencing-orders. Not on the shared parent: scale_h5ad lacks it."""
    parser.add_argument(
        "--resequencing-orders",
        nargs="+",
        default=None,
        metavar="S3_URI",
        help=(
            "Re-sequencing order folders in the same bucket, space- and/or "
            "comma-separated. A file whose GroupID (first folder below its "
            "order) the main order also has is added to the main order's "
            "outputs. Files with GroupIDs new to the main order are left out "
            "unless --resequencing-contains-new is true. 10x layout only: "
            f"{{order}}/{layout}"
        ),
    )
    parser.add_argument(
        "--resequencing-contains-new",
        type=_pilot_flag,
        default=None,
        metavar="{true,false}",
        help=(
            "Only with --resequencing-orders (default: false). true: GroupIDs "
            "new to the main order get outputs named after their re-sequencing "
            "order. false: they are re-sequencing for a separate order and are "
            "left out of every output"
        ),
    )


def build_parser() -> argparse.ArgumentParser:
    parent = argparse.ArgumentParser(add_help=False)
    parent.add_argument(
        "-v",
        "--verbose",
        action="store_true",
        help="Enable debug logging.",
    )
    parent.add_argument(
        "-q",
        "--quiet",
        action="store_true",
        help="Disable progress bars.",
    )

    parser = argparse.ArgumentParser(
        description=(
            "Extract S3 metadata for FASTQ.gz, CRAM, trimmed FASTQ, Cell "
            "Ranger and STARsolo h5, and Scale h5ad deliverables."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        parents=[parent],
    )

    subparsers = parser.add_subparsers(dest="command", required=True)

    fastq = subparsers.add_parser(
        "fastq",
        help="Extract FASTQ.gz metadata under an S3 order prefix.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        parents=[parent],
    )
    fastq.add_argument("s3_uri", help="s3://bucket/path/order")
    fastq.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output TSV (default: <order>_fastq_info.tsv)",
    )
    fastq.add_argument(
        "--no-require-raw",
        action="store_true",
        help="Don't require a /raw/ subfolder in the key",
    )
    fastq.add_argument("--workers", type=int, default=None, help="Process count")
    fastq.add_argument(
        "--retries",
        type=_positive_int,
        default=5,
        help="Max attempts per transient operation (default: 5)",
    )
    fastq.add_argument(
        "--strict",
        action="store_true",
        help=(
            "Exit 1 if any per-file enrichment fails, or if a "
            "--resequencing-orders entry matches no files"
        ),
    )
    _add_sheet_arguments(fastq)
    _add_resequencing_argument(fastq, RAW_LAYOUT.description)

    cram = subparsers.add_parser(
        "cram",
        help="Extract CRAM metadata under an S3 order prefix.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        parents=[parent],
    )
    cram.add_argument("s3_uri", help="s3://bucket/path/order")
    cram.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output TSV (default: <order>_cram_info.tsv)",
    )
    cram.add_argument(
        "--no-require-raw",
        action="store_true",
        help="Don't require a /raw/ subfolder in the key",
    )
    cram.add_argument("--workers", type=int, default=None, help="Process count")
    cram.add_argument(
        "--retries",
        type=_positive_int,
        default=5,
        help="Max attempts per transient operation (default: 5)",
    )
    cram.add_argument(
        "--strict",
        action="store_true",
        help=(
            "Exit 1 if any per-file enrichment fails, or if a "
            "--resequencing-orders entry matches no files"
        ),
    )
    _add_sheet_arguments(cram)
    cram.add_argument(
        "--cram-slot",
        required=True,
        choices=sorted(CRAM_SLOT_COLUMNS),
        help="SequenceFileSet slot the deliverable CRAM fills",
    )
    _add_resequencing_argument(cram, RAW_LAYOUT.description)

    h5 = subparsers.add_parser(
        "h5",
        help="Extract Cell Ranger or STARsolo h5 matrix metadata.",
        description=(
            "List Cell Ranger or STARsolo h5 matrices and write a TSV.\n"
            "The pipeline is the folder below processed/: starsolo/ is\n"
            "STARsolo, anything else Cell Ranger. One is chosen per GroupID:\n"
            "--pipeline, else the only one present (both stops the run).\n"
            "sample is the directory under per_sample_outs/ (Cell Ranger) or\n"
            "the GroupID (STARsolo).\n"
            "derived_from is a JSON list of {lab}:{fastq_filename} aliases:\n"
            "for Cell Ranger, the selected FASTQs in the sibling raw/ of each\n"
            "h5's processed/ parent; for STARsolo, the FASTQs its run's\n"
            "star/resolved_run.txt says STAR read.\n"
            "md5sum is the lowercase-hex MD5 of each h5, read in full from S3;\n"
            "--no-md5 skips it and drops the column."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        parents=[parent],
    )
    h5.add_argument(
        "s3_uri",
        help="s3://bucket/proj/order or s3://bucket/proj/order/library",
    )
    h5.add_argument(
        "--lab",
        required=True,
        help=(
            "Lab name, or /labs/<lab>/ path. Prefixes FASTQ aliases in "
            "derived_from as <lab>:<filename>"
        ),
    )
    h5.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output TSV (default: <last-segment>_h5_info.tsv)",
    )
    h5.add_argument(
        "--pipeline",
        choices=PIPELINES,
        default=None,
        help=(
            "Which pipeline's h5 to extract: processed/starsolo/ is STARsolo, "
            "anything else under processed/ is Cell Ranger. Default: per "
            "GroupID, the only one present; a GroupID with both stops the run"
        ),
    )
    h5.add_argument(
        "--target-filename",
        default=None,
        help=(
            "h5 basename to match, for either pipeline (default: "
            + ", ".join(
                f"{name} for {PIPELINE_LABELS[p]}"
                for p, name in DEFAULT_H5_TARGET_FILENAMES.items()
            )
            + ")"
        ),
    )
    h5.add_argument(
        "--no-introspect",
        action="store_true",
        help="Skip opening the h5 for counts; checksums are still written",
    )
    h5.add_argument(
        "--no-md5",
        action="store_true",
        help="Skip md5sum, which reads every h5 in full; drops the column",
    )
    h5.add_argument(
        "--genome",
        action="store_true",
        help="Add per-genome Gene Expression counts",
    )
    h5.add_argument(
        "--metrics",
        action="store_true",
        help="Cross-check cell count against sibling metrics_summary.csv",
    )
    h5.add_argument(
        "--workers",
        type=_positive_int,
        default=None,
        help=(
            "Positive thread count, also the S3 connection pool size "
            "(default: 8; 64 with --no-introspect --no-md5)"
        ),
    )
    h5.add_argument(
        "--retries",
        type=_positive_int,
        default=5,
        help="Max attempts per transient operation (default: 5)",
    )
    h5.add_argument(
        "--strict",
        action="store_true",
        help=(
            "Exit 1 if any per-file enrichment fails, or, with "
            "--resequencing-orders, if an entry matches no files or any h5 "
            "is skipped"
        ),
    )
    _add_resequencing_argument(h5, PROCESSED_LAYOUT.description)

    trimmed = subparsers.add_parser(
        "trimmed_fastq",
        help="Extract the STARsolo pipeline's trimmed/ FASTQs.",
        description=(
            "The fastq mode, run on the FASTQs directly inside each\n"
            "{GroupID}/trimmed/ folder: SequenceFile rows (CRC64NVME,\n"
            "read_count from the companion -metadata.json, file_size) and one\n"
            "SequenceFileSet per folder and read stem. The raw unaligned CRAMs\n"
            "are not wrangled, so derived_from is left blank. Sheets are named\n"
            "<cro_order>_trimmed_SequenceFile.tsv and\n"
            "<cro_order>_trimmed_SequenceFileSet.tsv."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        parents=[parent],
    )
    trimmed.add_argument("s3_uri", help="s3://bucket/path/order")
    trimmed.add_argument(
        "-o",
        "--output",
        default=None,
        help="Diagnostic TSV (default: <order>_trimmed_fastq_info.tsv)",
    )
    trimmed.add_argument("--workers", type=int, default=None, help="Process count")
    trimmed.add_argument(
        "--retries",
        type=_positive_int,
        default=5,
        help="Max attempts per transient operation (default: 5)",
    )
    trimmed.add_argument(
        "--strict",
        action="store_true",
        help="Exit 1 if any per-file CRC or metadata fetch fails",
    )
    _add_sheet_arguments(trimmed)

    scale_h5ad = subparsers.add_parser(
        "scale_h5ad",
        help="Extract Scale processed AnnData (.h5ad) metadata.",
        description=(
            "List QSR *.h5ad files under {rundate}/samples/ and ScalePlex\n"
            "matrix.mtx.gz under {rundate}/scaleplex/, then write a TSV.\n"
            "Pairs samples.csv barcodes to the Google Sheet 'sample template'\n"
            "RT_index wells. Control samples with no pairing are omitted.\n\n"
            "TSV columns: filename, s3_uri, crc64nvme_base64, md5sum, sample,\n"
            "samples, file_size, observation_count, feature_counts, derived_from.\n"
            "md5sum is the lowercase-hex MD5 of each file, read in full from\n"
            "S3; --no-md5 skips it and drops the column.\n"
            "samples is a JSON list of correlating sample_name values, each\n"
            "prefixed with {lab}: from --lab. file_size is the S3 object size.\n"
            "observation_count is n_obs from the h5ad obs table, or barcodes\n"
            "in a ScalePlex filtered.matrix directory.\n"
            "feature_counts is a JSON list of {feature_type, feature_count}:\n"
            "QSR h5ad uses gene / n_vars; ScalePlex mtx uses hash oligo / the\n"
            "features sibling or MTX header first dimension.\n"
            "derived_from is a JSON list of {lab}:{cram_filename} values\n"
            "whose well and QSR# match the row, taken from --raw-subdirs."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
        parents=[parent],
    )
    scale_h5ad.add_argument(
        "s3_uri",
        help="s3://bucket/project/order/processed/run_date/",
    )
    scale_h5ad.add_argument(
        "--lab",
        required=True,
        help=(
            "Lab name, or /labs/<lab>/ path. Prefixes samples as <lab>:<sample_name>"
        ),
    )
    scale_h5ad.add_argument(
        "--metadata-gid",
        required=True,
        help="Google Sheet UUID (spreadsheet id in the Sheets URL)",
    )
    scale_h5ad.add_argument(
        "--metadata-experiment",
        required=True,
        help=("Keep only sample template rows whose experiment_name equals this value"),
    )
    scale_h5ad.add_argument(
        "--raw-subdirs",
        nargs="+",
        required=True,
        help=(
            "Comma-separated directories holding the CRAMs: a group "
            "directory whose raw/{numeric}/ folders hold them, or the "
            "numeric run folder itself. An s3:// URI must name a "
            "directory, not a bucket alone"
        ),
    )
    scale_h5ad.add_argument(
        "-o",
        "--output",
        default=None,
        help="Output TSV (default: <run_date>_scale_h5ad_info.tsv)",
    )
    scale_h5ad.add_argument(
        "--no-md5",
        action="store_true",
        help="Skip md5sum, which reads every file in full; drops the column",
    )
    scale_h5ad.add_argument(
        "--workers",
        type=_positive_int,
        default=None,
        help=(
            f"Positive thread count, also the S3 connection pool size "
            f"(default: min({SCALE_DEFAULT_WORKERS}, n_files))"
        ),
    )
    scale_h5ad.add_argument(
        "--retries",
        type=_positive_int,
        default=5,
        help="Max attempts per transient operation (default: 5)",
    )
    scale_h5ad.add_argument(
        "--strict",
        action="store_true",
        help=(
            "Exit 1 if any per-file CRC or observation-count fetch fails, or "
            "if a --raw-subdirs entry matched no crams"
        ),
    )

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    _configure_logging(args.verbose)

    try:
        parse_s3_uri(args.s3_uri)
    except ValueError as exc:
        _invalid_uri_exit(str(exc))
    _parse_orders(args)

    try:
        if args.command == "fastq":
            return _run_fastq(args)
        if args.command == "cram":
            return _run_cram(args)
        if args.command == "trimmed_fastq":
            return _run_trimmed_fastq(args)
        if args.command == "h5":
            return _run_h5(args)
        if args.command == "scale_h5ad":
            return _run_scale_h5ad(args)
    except SheetBuildError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except ScaleExtractError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except OrderError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    except PipelineError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1
    parser.error(f"Unknown command: {args.command}")
    return 2
