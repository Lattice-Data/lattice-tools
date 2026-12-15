from __future__ import annotations

import csv
import io
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from datetime import datetime, timezone
from typing import Any, Callable, Collection, Iterable, Mapping, Sequence

from tqdm import tqdm

from .constants import (
    CR_TO_LATTICE_FEATURE_TYPE,
    DEFAULT_H5_TARGET_FILENAMES,
    H5_BASE_COLUMNS,
    H5_GENOME_COLUMN,
    H5_INTROSPECT_COLUMNS,
    H5_METRICS_COLUMNS,
    MD5_COLUMN,
    PIPELINE_CELLRANGER,
    PIPELINE_COLUMN,
    PIPELINE_LABELS,
    PIPELINE_STARSOLO,
    SOURCE_ORDER_COLUMN,
    STARSOLO_RESOLVED_RUN,
)
from .fastq import is_target_file
from .h5_introspect import introspect_h5
from .models import NO_ERROR_MESSAGE, ListedObject, RunSummary, failure_detail
from .orders import OrderPrefix, RoutedFile, extract_sample_name
from .retry import retry_with_backoff
from .s3_utils import (
    fetch_crc64nvme,
    get_object_text,
    list_objects_with_size,
    s3_uri_for,
    stream_md5,
)
from .sheets import LabIdentity
from .tsv_writer import TsvWriter


def extract_library(key: str) -> str:
    """Best-effort library/GEM-well folder: segment before 'processed' or 'outs'."""
    parts = key.split("/")
    for anchor in ("processed", "outs"):
        if anchor in parts:
            idx = parts.index(anchor)
            if idx > 0:
                return parts[idx - 1]
    return ""


def sample_for_key(key: str) -> str:
    """The ``sample`` column: the per_sample_outs/ folder, else the GroupID.

    A multiplexed Cell Ranger run (``cellranger multi``) has one h5 per sample
    under ``per_sample_outs/{sample}/``. A run that is not multiplexed (Cell
    Ranger count, or STARsolo) is one sample per GroupID folder, so ``sample``
    is the GroupID, the same as ``library``: the folder before ``processed/``
    or ``outs/``. Blank only when neither is in the key.
    """
    return extract_sample_name(key) or extract_library(key)


def fastq_basenames(objects: Iterable[ListedObject]) -> set[str]:
    """Basenames of every ``*.fastq.gz`` listed: where STAR's inputs may be."""
    return {o.key.rsplit("/", 1)[-1] for o in objects if o.key.endswith(".fastq.gz")}


def parse_metrics_cells(bucket: str, key: str, s3_client: Any) -> int:
    """
    Parse sibling per_sample_outs/<sample>/metrics_summary.csv and return cell count.
    """
    if "per_sample_outs/" not in key:
        raise RuntimeError("key not under per_sample_outs; metrics cross-check N/A")
    head, _, tail = key.partition("per_sample_outs/")
    sample = tail.split("/", 1)[0]
    metrics_key = f"{head}per_sample_outs/{sample}/metrics_summary.csv"

    text = get_object_text(s3_client, bucket, metrics_key)
    fields = csv.DictReader(io.StringIO(text)).fieldnames or []

    if "Metric Name" in fields and "Metric Value" in fields:
        for row in csv.DictReader(io.StringIO(text)):
            if (row.get("Metric Name") or "").strip() == "Cells":
                return int(
                    float((row.get("Metric Value") or "").replace(",", "").strip())
                )
        raise RuntimeError("'Cells' metric not found in metrics_summary.csv")

    for row in csv.DictReader(io.StringIO(text)):
        for col in ("Estimated Number of Cells", "Cells"):
            val = row.get(col)
            if val:
                return int(float(val.replace(",", "").strip()))
        break
    raise RuntimeError("could not locate a cell-count column in metrics_summary.csv")


def parse_metrics_cells_from_text(text: str) -> int:
    """Parse metrics_summary.csv content (for unit tests)."""
    fields = csv.DictReader(io.StringIO(text)).fieldnames or []

    if "Metric Name" in fields and "Metric Value" in fields:
        for row in csv.DictReader(io.StringIO(text)):
            if (row.get("Metric Name") or "").strip() == "Cells":
                return int(
                    float((row.get("Metric Value") or "").replace(",", "").strip())
                )
        raise RuntimeError("'Cells' metric not found in metrics_summary.csv")

    for row in csv.DictReader(io.StringIO(text)):
        for col in ("Estimated Number of Cells", "Cells"):
            val = row.get(col)
            if val:
                return int(float(val.replace(",", "").strip()))
        break
    raise RuntimeError("could not locate a cell-count column in metrics_summary.csv")


# How many offending GroupIDs an error names before summarising the rest.
MAX_REPORTED_GROUPS = 5


class PipelineError(ValueError):
    """Raised when the pipeline to extract cannot be chosen for a GroupID."""


def _processed_index(parts: Sequence[str]) -> int | None:
    try:
        return list(parts).index("processed")
    except ValueError:
        return None


def pipeline_for_key(key: str) -> str | None:
    """The pipeline that wrote ``key``: the folder right below ``processed/``.

    ``processed/starsolo/...`` is STARsolo; any other folder there, or a file
    sitting directly in ``processed/``, is Cell Ranger. None when the key has
    no ``processed/`` segment, and for a folder marker (a key ending in ``/``,
    as the S3 console writes), which is no pipeline's output.
    """
    if key.endswith("/"):
        return None
    parts = key.split("/")
    idx = _processed_index(parts)
    if idx is None:
        return None
    # The segment must be a folder, not the file itself.
    below = parts[idx + 1] if idx + 2 < len(parts) else ""
    if below.lower() == PIPELINE_STARSOLO:
        return PIPELINE_STARSOLO
    return PIPELINE_CELLRANGER


def processed_parent(key: str) -> str | None:
    """The folder holding ``processed/`` (the GroupID folder), or None."""
    parts = key.split("/")
    idx = _processed_index(parts)
    if not idx:
        return None
    return "/".join(parts[:idx])


def target_filenames(target_filename: str | None) -> dict[str, str]:
    """The h5 basename each pipeline matches: its default, or the override."""
    if target_filename:
        return {pipeline: target_filename for pipeline in DEFAULT_H5_TARGET_FILENAMES}
    return dict(DEFAULT_H5_TARGET_FILENAMES)


def describe_target_filenames(target_filename: str | None) -> str:
    if target_filename:
        return target_filename
    return ", ".join(
        f"{name} ({PIPELINE_LABELS[pipeline]})"
        for pipeline, name in DEFAULT_H5_TARGET_FILENAMES.items()
    )


def pipelines_present(
    objects: Iterable[ListedObject],
    group_of: Callable[[str], str | None],
) -> dict[str, set[str]]:
    """GroupID -> pipelines with any file under its ``processed/``.

    Judged by every file, not only the h5s that match a name, so a GroupID
    whose second pipeline wrote no matching h5 is still seen to have two.
    """
    present: dict[str, set[str]] = {}
    for obj in objects:
        pipeline = pipeline_for_key(obj.key)
        if pipeline is None:
            continue
        group = group_of(obj.key)
        if group:
            present.setdefault(group, set()).add(pipeline)
    return present


@dataclass
class PipelineChoice:
    """The pipeline chosen per GroupID, and the GroupIDs left without one."""

    chosen: dict[str, str] = field(default_factory=dict)
    # Two pipelines and no --pipeline: the run must stop.
    ambiguous: dict[str, tuple[str, ...]] = field(default_factory=dict)
    # --pipeline names a pipeline this GroupID does not have.
    missing: list[str] = field(default_factory=list)


def choose_pipelines(
    present: Mapping[str, Collection[str]], requested: str | None
) -> PipelineChoice:
    """One pipeline per GroupID: the requested one, else the only one present."""
    choice = PipelineChoice()
    for group in sorted(present):
        pipelines = tuple(p for p in DEFAULT_H5_TARGET_FILENAMES if p in present[group])
        if requested:
            if requested in pipelines:
                choice.chosen[group] = requested
            else:
                choice.missing.append(group)
        elif len(pipelines) == 1:
            choice.chosen[group] = pipelines[0]
        elif pipelines:
            choice.ambiguous[group] = pipelines
    return choice


def ambiguous_pipelines_error(
    ambiguous: Mapping[str, Sequence[str]],
    describe: Callable[[str], str] = lambda group: group,
) -> PipelineError:
    """The error for GroupIDs that hold both pipelines' output."""
    groups = sorted(ambiguous)
    shown = groups[:MAX_REPORTED_GROUPS]
    lines = [
        f"{len(groups)} GroupID(s) have both Cell Ranger and STARsolo output "
        "under processed/, so which matrix to extract cannot be chosen; pass "
        "--pipeline cellranger or --pipeline starsolo:"
    ]
    lines.extend(f"  {describe(group)}" for group in shown)
    if len(groups) > len(shown):
        lines.append(f"  ... and {len(groups) - len(shown)} more")
    return PipelineError("\n".join(lines))


def missing_pipeline_warning(count: int, pipeline: str) -> str:
    return (
        f"{count} GroupID(s) have processed/ output but none from "
        f"{PIPELINE_LABELS[pipeline]} (--pipeline {pipeline}); they get no rows"
    )


def filter_pipeline_targets(
    objects: Iterable[ListedObject],
    chosen: Mapping[str, str],
    group_of: Callable[[str], str | None],
    *,
    target_filename: str | None,
    requested: str | None,
) -> list[ListedObject]:
    """The h5s to write: the chosen pipeline's, under that pipeline's name.

    An h5 with no GroupID (no ``processed/`` segment, or ``group_of`` gives
    None) is kept when it carries its pipeline's name and ``--pipeline`` does
    not rule that pipeline out, as before pipelines were told apart. That keeps
    a misplaced matrix visible: the single-order run warns about its empty
    ``derived_from``, and a re-sequencing run refuses its layout.
    """
    names = target_filenames(target_filename)
    selected: list[ListedObject] = []
    for obj in objects:
        basename = obj.key.rsplit("/", 1)[-1]
        pipeline = pipeline_for_key(obj.key)
        group = group_of(obj.key) if pipeline is not None else None
        if not group:
            own = pipeline or PIPELINE_CELLRANGER
            if requested in (None, own) and basename == names[own]:
                selected.append(obj)
            continue
        if chosen.get(group) == pipeline and basename == names[pipeline]:
            selected.append(obj)
    return selected


def select_single_order_targets(
    objects: Sequence[ListedObject],
    *,
    pipeline: str | None,
    target_filename: str | None,
    summary: RunSummary | None = None,
) -> list[ListedObject]:
    """Choose a pipeline per GroupID folder, then the h5s to write.

    Raises PipelineError, before any file is read, when a GroupID folder has
    both pipelines and ``pipeline`` is None.
    """
    choice = choose_pipelines(pipelines_present(objects, processed_parent), pipeline)
    if choice.ambiguous:
        raise ambiguous_pipelines_error(choice.ambiguous, lambda g: f"{g}/processed/")
    if choice.missing and pipeline and summary is not None:
        summary.warnings.append(missing_pipeline_warning(len(choice.missing), pipeline))
    return filter_pipeline_targets(
        objects,
        choice.chosen,
        processed_parent,
        target_filename=target_filename,
        requested=pipeline,
    )


def starsolo_run_prefix(key: str) -> str | None:
    """``.../processed/starsolo/Run_x/`` for an h5 inside a STARsolo run."""
    parts = key.split("/")
    idx = _processed_index(parts)
    if idx is None or pipeline_for_key(key) != PIPELINE_STARSOLO:
        return None
    if len(parts) < idx + 4:
        return None
    return "/".join(parts[: idx + 3]) + "/"


def multiple_starsolo_runs_warnings(keys: Iterable[str]) -> list[str]:
    """A warning per GroupID with STARsolo h5s from more than one run folder."""
    runs: dict[str, set[str]] = {}
    for key in keys:
        run = starsolo_run_prefix(key)
        parent = processed_parent(key)
        if run and parent:
            runs.setdefault(parent, set()).add(run)
    return [
        f"{parent}/processed/starsolo/ holds {len(found)} STARsolo runs; each "
        "run's h5 gets its own row, so keep only the one to submit"
        for parent, found in sorted(runs.items())
        if len(found) > 1
    ]


def parse_resolved_run_fastqs(text: str) -> list[str]:
    """FASTQ basenames on the ``r1_files`` and ``r2_files`` lines, in order.

    Same format ``qa_starsolo.parse_resolved_run`` reads: ``key=value`` lines,
    values comma-separated. Whitespace also separates, so a space-separated
    list cannot collapse into one entry. A path is reduced to its basename,
    which is what the FASTQ's alias is built from.
    """
    fields: dict[str, str] = {}
    for line in text.splitlines():
        if "=" in line:
            name, value = line.split("=", 1)
            fields[name.strip()] = value.strip()
    names: list[str] = []
    for field_name in ("r1_files", "r2_files"):
        for entry in fields.get(field_name, "").replace(",", " ").split():
            base = entry.rsplit("/", 1)[-1]
            if base:
                names.append(base)
    return names


def map_feature_counts(
    raw_counts: dict[str, int],
) -> tuple[list[dict[str, int | str]], dict[str, int]]:
    """Map Cell Ranger feature_type counts to the Lattice feature_counts schema."""
    lattice_sums: dict[str, int] = {}
    unmapped: dict[str, int] = {}

    for raw_type, count in raw_counts.items():
        lattice_type = CR_TO_LATTICE_FEATURE_TYPE.get(raw_type.strip())
        if lattice_type is not None:
            lattice_sums[lattice_type] = lattice_sums.get(lattice_type, 0) + count
        else:
            unmapped[raw_type] = count

    lattice_fc = [
        {"feature_type": feature_type, "feature_count": lattice_sums[feature_type]}
        for feature_type in sorted(lattice_sums)
    ]
    return lattice_fc, unmapped


def h5_worker_ceiling(
    *, do_introspect: bool, do_md5: bool, workers: int | None = None
) -> int:
    """Thread count, also the S3 connection-pool size those threads share.

    Introspection opens each h5 with many range reads, and md5 holds one
    streaming GET open for the whole file, so either keeps to 8. The CRC alone
    is one small request per file.
    """
    if workers is not None:
        if workers < 1:
            raise ValueError("workers must be a positive integer")
        return workers
    return 8 if do_introspect or do_md5 else 64


def process_one_h5(
    s3_client: Any,
    bucket: str,
    key: str,
    *,
    do_introspect: bool,
    do_metrics: bool,
    do_genome: bool,
    do_md5: bool,
    retries: int,
    pool_size: int,
) -> dict[str, object]:
    """Enrich a single h5 key with CRC, optional md5, introspection and metrics."""
    result: dict[str, object] = {
        "crc": None,
        "crc_error": "",
        "md5": None,
        "md5_error": "",
        "observation_count": "",
        "feature_counts": "",
        "feature_count_total": "",
        "unmapped_feature_types": "",
        "gene_counts_by_genome": "",
        "h5_error": "",
        "metrics_cells": "",
        "metrics_cells_match": "",
        "metrics_error": "",
    }

    crc, crc_err = retry_with_backoff(
        fetch_crc64nvme, s3_client, bucket, key, retries=retries
    )
    result["crc"] = crc
    result["crc_error"] = crc_err or ""

    if do_md5:
        hashed, md5_err = retry_with_backoff(
            stream_md5, s3_client, bucket, key, retries=retries
        )
        # A failed read leaves the cell empty, never a partial digest.
        if hashed is None:
            result["md5_error"] = md5_err or NO_ERROR_MESSAGE
        else:
            result["md5"] = hashed[0]

    if do_introspect:
        intro, h5_err = retry_with_backoff(
            introspect_h5, bucket, key, pool_size=pool_size, retries=retries
        )
        if h5_err:
            result["h5_error"] = h5_err
        else:
            obs, type_counts, genome_counts = intro  # type: ignore[misc]
            result["observation_count"] = obs
            lattice_fc, unmapped = map_feature_counts(type_counts)
            result["feature_counts"] = json.dumps(lattice_fc)
            result["feature_count_total"] = sum(type_counts.values())
            result["unmapped_feature_types"] = json.dumps(unmapped) if unmapped else ""
            if do_genome and genome_counts is not None:
                result["gene_counts_by_genome"] = json.dumps(genome_counts)

    if do_metrics and pipeline_for_key(key) == PIPELINE_STARSOLO:
        result["metrics_error"] = (
            "metrics cross-check is Cell Ranger only; STARsolo writes no "
            "metrics_summary.csv"
        )
    elif do_metrics:
        cells, m_err = retry_with_backoff(
            parse_metrics_cells, bucket, key, s3_client, retries=retries
        )
        if m_err:
            result["metrics_error"] = m_err
        elif cells is not None:
            result["metrics_cells"] = cells
            if result["observation_count"] != "":
                result["metrics_cells_match"] = str(
                    cells == result["observation_count"]
                )

    return result


def raw_prefix_for_h5(key: str) -> str | None:
    """Sibling ``raw/`` of the first ``processed/`` segment, or None.

    ``proj/order/LIB/processed/.../matrix.h5`` maps to ``proj/order/LIB/raw/``.
    The full parent path is the grouping key, so two folders that share a
    basename stay separate. A key with no directory before ``processed``
    returns None.
    """
    parts = key.split("/")
    try:
        idx = parts.index("processed")
    except ValueError:
        return None
    parent = "/".join(parts[:idx])
    if not parent:
        return None
    return f"{parent}/raw/"


def fastq_aliases_for_raw_prefix(
    s3_client: Any,
    bucket: str,
    raw_prefix: str,
    namespace: str,
) -> list[str]:
    """Sorted unique ``{lab}:{filename}`` aliases of selected FASTQs."""
    objects = list_objects_with_size(
        s3_client,
        bucket,
        raw_prefix,
        predicate=lambda key: is_target_file(key, require_raw=True),
    )
    return sorted({f"{namespace}:{obj.key.rsplit('/', 1)[-1]}" for obj in objects})


def missing_processed_warning(key: str) -> str:
    return f"derived_from is empty for {key!r}; key has no processed/ segment"


def empty_raw_fastq_warning(raw_prefix: str) -> str:
    return (
        f"derived_from is empty for h5 files paired with {raw_prefix!r}; "
        "no selected FASTQs in that directory"
    )


def empty_raw_fastqs_warning(raw_prefixes: Sequence[str]) -> str:
    joined = ", ".join(repr(p) for p in raw_prefixes)
    return (
        f"derived_from is empty for h5 files paired with {joined}; "
        "no selected FASTQs in those directories"
    )


def missing_resolved_run_warning(run_prefix: str, reason: str) -> str:
    return (
        f"derived_from is empty for the STARsolo h5 files in {run_prefix!r}: "
        f"{STARSOLO_RESOLVED_RUN} {reason}"
    )


def unlisted_star_inputs_warning(run_prefix: str, names: Sequence[str]) -> str:
    shown = ", ".join(names[:MAX_REPORTED_GROUPS])
    more = len(names) - MAX_REPORTED_GROUPS
    if more > 0:
        shown += f", ... and {more} more"
    return (
        f"{len(names)} FASTQ(s) that STAR read for {run_prefix!r} are not in any "
        f"order searched ({shown}); they stay in derived_from. If STAR pooled "
        "reads from another order, pass it with --resequencing-orders to check"
    )


def _starsolo_aliases(
    s3_client: Any,
    bucket: str,
    run_prefix: str,
    namespace: str,
    *,
    retries: int,
    known_fastq_names: Collection[str] | None,
) -> tuple[list[str], str | None, str | None]:
    """(aliases, error, warning) for one STARsolo run, from resolved_run.txt."""
    text, err = retry_with_backoff(
        get_object_text,
        s3_client,
        bucket,
        f"{run_prefix}{STARSOLO_RESOLVED_RUN}",
        retries=retries,
    )
    if err or text is None:
        reason = f"could not be read ({err or NO_ERROR_MESSAGE})"
        return [], reason, missing_resolved_run_warning(run_prefix, reason)
    names = parse_resolved_run_fastqs(text)
    if not names:
        reason = "lists no r1_files or r2_files"
        return [], reason, missing_resolved_run_warning(run_prefix, reason)
    warning = None
    if known_fastq_names is not None:
        unlisted = sorted({n for n in names if n not in known_fastq_names})
        if unlisted:
            warning = unlisted_star_inputs_warning(run_prefix, unlisted)
    return sorted({f"{namespace}:{name}" for name in names}), None, warning


def derived_from_cells(
    s3_client: Any,
    bucket: str,
    keys: Sequence[str],
    namespace: str,
    summary: RunSummary,
    raw_prefixes_by_key: Mapping[str, Sequence[str]] | None = None,
    *,
    retries: int = 5,
    known_fastq_names: Collection[str] | None = None,
) -> dict[str, str]:
    """JSON alias lists for each h5 key, listing each sibling raw/ once.

    ``raw_prefixes_by_key`` replaces the sibling raw/ for the keys it names
    with several raw/ folders, whose FASTQs are combined: a re-sequencing run
    passes every order's ``{GroupID}/raw/`` for a GroupID shared with the main
    order, since a re-processed matrix is built from both runs' reads.

    A STARsolo h5 takes neither: its list is the FASTQs its run's
    ``star/resolved_run.txt`` says STAR read, which are ``trimmed/`` ones when
    the pipeline trimmed, and include FASTQs pooled from sibling orders. An
    unreadable or empty file leaves ``[]`` and records a failure, so
    ``--strict`` exits 1. ``known_fastq_names`` (basenames of the FASTQs the
    run listed) turns on a warning for STAR inputs found in no listed order.
    """
    aliases_by_raw: dict[str, list[str]] = {}
    warned_raw: set[str] = set()
    warned_sets: set[tuple[str, ...]] = set()
    cells: dict[str, str] = {}
    by_run: dict[str, tuple[list[str], str | None, str | None]] = {}

    def aliases_for(raw_prefix: str) -> list[str]:
        if raw_prefix not in aliases_by_raw:
            aliases_by_raw[raw_prefix] = fastq_aliases_for_raw_prefix(
                s3_client, bucket, raw_prefix, namespace
            )
        return aliases_by_raw[raw_prefix]

    for key in keys:
        run_prefix = starsolo_run_prefix(key)
        if run_prefix is None and pipeline_for_key(key) == PIPELINE_STARSOLO:
            # No Run_* folder, so no resolved_run.txt: never guess from raw/.
            reason = "sits directly in processed/starsolo/, not in a run folder"
            summary.warnings.append(
                f"derived_from is empty for STARsolo h5 {key!r}: it {reason}"
            )
            summary.failures.append((key, "", f"derived_from: {reason}"))
            cells[key] = json.dumps([])
            continue
        if run_prefix is not None:
            if run_prefix not in by_run:
                by_run[run_prefix] = _starsolo_aliases(
                    s3_client,
                    bucket,
                    run_prefix,
                    namespace,
                    retries=retries,
                    known_fastq_names=known_fastq_names,
                )
                _aliases, _err, warning = by_run[run_prefix]
                if warning:
                    summary.warnings.append(warning)
            aliases, err, _warning = by_run[run_prefix]
            if err:
                summary.failures.append((key, "", f"derived_from: {err}"))
            cells[key] = json.dumps(aliases)
            continue
        prefixes = (raw_prefixes_by_key or {}).get(key)
        if prefixes:
            combined = sorted({a for p in prefixes for a in aliases_for(p)})
            if not combined and tuple(prefixes) not in warned_sets:
                warned_sets.add(tuple(prefixes))
                summary.warnings.append(empty_raw_fastqs_warning(prefixes))
            cells[key] = json.dumps(combined)
            continue
        raw_prefix = raw_prefix_for_h5(key)
        if raw_prefix is None:
            summary.warnings.append(missing_processed_warning(key))
            cells[key] = json.dumps([])
            continue
        aliases = aliases_for(raw_prefix)
        if not aliases and raw_prefix not in warned_raw:
            warned_raw.add(raw_prefix)
            summary.warnings.append(empty_raw_fastq_warning(raw_prefix))
        cells[key] = json.dumps(aliases)
    return cells


def _utc(when: datetime) -> str:
    if when.tzinfo is not None:
        when = when.astimezone(timezone.utc)
    return when.strftime("%Y-%m-%d %H:%M UTC")


def h5_older_than_fastq_warnings(
    main_files: Sequence[RoutedFile],
    listings: Sequence[tuple[OrderPrefix, Sequence[ListedObject]]],
) -> list[str]:
    """Warn when a main-set h5 predates FASTQs another order adds to it.

    For a GroupID shared by several orders, ``derived_from`` lists the FASTQs
    from every order's ``{GroupID}/raw/``. An h5 written to S3 before some of
    those FASTQs cannot have been built from them, so for each GroupID and
    each other order whose raw/ FASTQs are newer than the oldest h5, return one
    warning naming the GroupID and both dates. Uses the listings' LastModified
    (when each object was written to S3); nothing is dropped and no request
    is made. Objects without a LastModified are skipped.
    """
    newest_fastq: dict[tuple[str, str], datetime] = {}
    for order, objects in listings:
        for obj in objects:
            if obj.last_modified is None or not is_target_file(obj.key):
                continue
            parts = obj.key[len(order.prefix) :].split("/")
            if len(parts) < 3 or parts[1] != "raw":
                continue
            slot = (order.cro_order, parts[0])
            if slot not in newest_fastq or obj.last_modified > newest_fastq[slot]:
                newest_fastq[slot] = obj.last_modified

    oldest_h5: dict[tuple[str, str], datetime] = {}
    for routed in main_files:
        when = routed.obj.last_modified
        if when is None:
            continue
        slot = (routed.group_id, routed.order.cro_order)
        if slot not in oldest_h5 or when < oldest_h5[slot]:
            oldest_h5[slot] = when

    warnings: list[str] = []
    for (gid, h5_order), h5_when in sorted(oldest_h5.items()):
        for order, _objects in listings:
            if order.cro_order == h5_order:
                continue
            fastq_when = newest_fastq.get((order.cro_order, gid))
            if fastq_when is None or fastq_when <= h5_when:
                continue
            warnings.append(
                f"GroupID {gid}: the h5 from {h5_order} (last modified "
                f"{_utc(h5_when)}) is older than the FASTQs in {order.cro_order}'s "
                f"{gid}/raw/ (newest last modified {_utc(fastq_when)}). "
                "derived_from lists those FASTQs, but this h5 may not have been "
                "built from them; check before submitting"
            )
    return warnings


def h5_columns(
    *,
    do_introspect: bool,
    do_genome: bool,
    do_metrics: bool,
    do_md5: bool,
    source_order: bool = False,
) -> list[str]:
    cols = [col for col in H5_BASE_COLUMNS if do_md5 or col != MD5_COLUMN]
    if do_introspect:
        cols.extend(H5_INTROSPECT_COLUMNS)
        if do_genome:
            cols.append(H5_GENOME_COLUMN)
    if do_metrics:
        cols.extend(H5_METRICS_COLUMNS)
    cols.append("crc_error")
    if do_md5:
        cols.append("md5_error")
    if do_introspect:
        cols.append("h5_error")
    if do_metrics:
        cols.append("metrics_error")
    cols.append(PIPELINE_COLUMN)
    if source_order:
        cols.append(SOURCE_ORDER_COLUMN)
    return cols


def default_h5_output_name(prefix: str) -> str:
    order_name = prefix.rstrip("/").rsplit("/", 1)[-1] if prefix else "output"
    return f"{order_name}_h5_info.tsv"


def extract_h5(
    s3_client: Any,
    bucket: str,
    prefix: str,
    output_path: str,
    *,
    lab: str,
    target_filename: str | None = None,
    pipeline: str | None = None,
    do_introspect: bool = True,
    do_genome: bool = False,
    do_metrics: bool = False,
    do_md5: bool = True,
    workers: int | None = None,
    retries: int = 5,
    show_progress: bool = True,
    targets: Sequence[ListedObject] | None = None,
    source_order_by_key: dict[str, str] | None = None,
    raw_prefixes_by_key: Mapping[str, Sequence[str]] | None = None,
    known_fastq_names: Collection[str] | None = None,
) -> RunSummary:
    """List h5 matrices, enrich metadata, write TSV.

    Pass ``targets`` to write files a caller already listed and routed -- a
    re-sequencing run does, once per output set. ``source_order_by_key`` adds
    the ``source_order`` column, naming the order each h5 came from.
    ``raw_prefixes_by_key`` lists, per h5, the raw/ folders whose FASTQs make
    up its ``derived_from``; see :func:`derived_from_cells`.

    Without ``targets`` the prefix is listed whole and a pipeline chosen per
    GroupID folder (``pipeline``, else the only one there; see
    :func:`select_single_order_targets`). ``target_filename`` replaces each
    pipeline's default h5 name. ``known_fastq_names`` is the FASTQ basenames
    a caller listed, for the STARsolo input check.
    """
    warnings: list[str] = []
    if targets is None:
        listed = list_objects_with_size(s3_client, bucket, prefix)
        probe = RunSummary()
        targets = select_single_order_targets(
            listed,
            pipeline=pipeline,
            target_filename=target_filename,
            summary=probe,
        )
        warnings.extend(probe.warnings)
        if known_fastq_names is None:
            # A prefix below the GroupID (e.g. its processed/) lists no FASTQs;
            # then nothing can be checked, rather than every input "missing".
            known_fastq_names = fastq_basenames(listed) or None
    summary = RunSummary(total=len(targets), warnings=warnings)
    if not targets:
        return summary
    summary.warnings.extend(multiple_starsolo_runs_warnings(o.key for o in targets))

    namespace = LabIdentity.parse(lab).name
    derived = derived_from_cells(
        s3_client,
        bucket,
        [obj.key for obj in targets],
        namespace,
        summary,
        raw_prefixes_by_key=raw_prefixes_by_key,
        retries=retries,
        known_fastq_names=known_fastq_names,
    )
    # One Failures entry per h5: a derived_from failure joins the file's own.
    derived_failures = {key: detail for key, _crc, detail in summary.failures}
    summary.failures.clear()
    columns = h5_columns(
        do_introspect=do_introspect,
        do_genome=do_genome,
        do_metrics=do_metrics,
        do_md5=do_md5,
        source_order=source_order_by_key is not None,
    )
    writer = TsvWriter(output_path, columns)
    size_by_key = {obj.key: obj.size_bytes for obj in targets}
    pool_size = h5_worker_ceiling(
        do_introspect=do_introspect, do_md5=do_md5, workers=workers
    )
    max_workers = min(pool_size, len(targets))

    with ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {
            executor.submit(
                process_one_h5,
                s3_client,
                bucket,
                obj.key,
                do_introspect=do_introspect,
                do_metrics=do_metrics,
                do_genome=do_genome,
                do_md5=do_md5,
                retries=retries,
                pool_size=pool_size,
            ): obj.key
            for obj in targets
        }
        iterator = as_completed(futures)
        if show_progress:
            iterator = tqdm(iterator, total=len(targets), desc="Processing")

        try:
            for fut in iterator:
                key = futures[fut]
                r = fut.result()
                row: list[object] = [
                    extract_library(key),
                    sample_for_key(key),
                    s3_uri_for(bucket, key),
                    size_by_key[key],
                    r["crc"] if r["crc"] is not None else "",
                ]
                if do_md5:
                    row.append(r["md5"] if r["md5"] is not None else "")
                row.append(derived[key])
                if do_introspect:
                    row.extend(
                        [
                            r["observation_count"],
                            r["feature_counts"],
                            r["feature_count_total"],
                            r["unmapped_feature_types"],
                        ]
                    )
                    if do_genome:
                        row.append(r["gene_counts_by_genome"])
                if do_metrics:
                    row.extend([r["metrics_cells"], r["metrics_cells_match"]])
                row.append(r["crc_error"])
                if do_md5:
                    row.append(r["md5_error"])
                if do_introspect:
                    row.append(r["h5_error"])
                if do_metrics:
                    row.append(r["metrics_error"])
                row.append(pipeline_for_key(key) or PIPELINE_CELLRANGER)
                if source_order_by_key is not None:
                    row.append(source_order_by_key[key])

                writer.append_row(row)

                crc_err = str(r["crc_error"])
                h5_err = str(r["h5_error"]) if do_introspect else ""
                md5_err = str(r["md5_error"]) if do_md5 else ""
                if not crc_err:
                    summary.crc_ok += 1
                if do_md5 and not md5_err:
                    summary.md5_ok += 1
                if do_introspect and not h5_err and not crc_err:
                    summary.enrichment_ok += 1
                detail = failure_detail(h5_err, md5_err)
                derived_err = derived_failures.pop(key, "")
                if derived_err:
                    detail = f"{detail}; {derived_err}" if detail else derived_err
                if crc_err or detail:
                    summary.failures.append((key, crc_err, detail))
        except BaseException:
            # Ctrl-C must not drain the queue: the executor's __exit__ would
            # run every queued file, md5 streams included, to completion. Only
            # the files already in flight finish; a thread cannot be stopped.
            executor.shutdown(wait=False, cancel_futures=True)
            raise

    return summary
