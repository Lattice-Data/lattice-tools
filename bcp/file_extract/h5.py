from __future__ import annotations

import csv
import io
import json
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from typing import Any, Mapping, Sequence

from tqdm import tqdm

from .constants import (
    CR_TO_LATTICE_FEATURE_TYPE,
    DEFAULT_H5_TARGET_FILENAME,
    H5_BASE_COLUMNS,
    H5_GENOME_COLUMN,
    H5_INTROSPECT_COLUMNS,
    H5_METRICS_COLUMNS,
    MD5_COLUMN,
    SOURCE_ORDER_COLUMN,
)
from .fastq import is_target_file
from .h5_introspect import introspect_h5
from .models import NO_ERROR_MESSAGE, ListedObject, RunSummary, failure_detail
from .orders import OrderPrefix, RoutedFile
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


def extract_sample_name(key: str) -> str:
    """Directory immediately under ``per_sample_outs/``, or empty."""
    _head, marker, tail = key.partition("per_sample_outs/")
    if not marker:
        return ""
    sample, slash, _rest = tail.partition("/")
    if not slash or not sample:
        return ""
    return sample


def extract_library(key: str) -> str:
    """Best-effort library/GEM-well folder: segment before 'processed' or 'outs'."""
    parts = key.split("/")
    for anchor in ("processed", "outs"):
        if anchor in parts:
            idx = parts.index(anchor)
            if idx > 0:
                return parts[idx - 1]
    return ""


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


def _matches_target_filename(key: str, target_filename: str) -> bool:
    return key.rsplit("/", 1)[-1] == target_filename


def list_h5_targets(
    s3_client: Any,
    bucket: str,
    prefix: str,
    target_filename: str = DEFAULT_H5_TARGET_FILENAME,
) -> list[ListedObject]:
    """List the h5 matrices named ``target_filename`` under the prefix."""
    return list_objects_with_size(
        s3_client,
        bucket,
        prefix,
        predicate=lambda k: _matches_target_filename(k, target_filename),
    )


def select_h5_targets(
    objects: Sequence[ListedObject],
    target_filename: str = DEFAULT_H5_TARGET_FILENAME,
) -> list[ListedObject]:
    """The h5 matrices named ``target_filename`` among already-listed objects."""
    return [o for o in objects if _matches_target_filename(o.key, target_filename)]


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

    if do_metrics:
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


def derived_from_cells(
    s3_client: Any,
    bucket: str,
    keys: Sequence[str],
    namespace: str,
    summary: RunSummary,
    raw_prefixes_by_key: Mapping[str, Sequence[str]] | None = None,
) -> dict[str, str]:
    """JSON alias lists for each h5 key, listing each sibling raw/ once.

    ``raw_prefixes_by_key`` replaces the sibling raw/ for the keys it names
    with several raw/ folders, whose FASTQs are combined: a re-sequencing run
    passes every order's ``{GroupID}/raw/`` for a GroupID shared with the main
    order, since a re-processed matrix is built from both runs' reads.
    """
    aliases_by_raw: dict[str, list[str]] = {}
    warned_raw: set[str] = set()
    warned_sets: set[tuple[str, ...]] = set()
    cells: dict[str, str] = {}

    def aliases_for(raw_prefix: str) -> list[str]:
        if raw_prefix not in aliases_by_raw:
            aliases_by_raw[raw_prefix] = fastq_aliases_for_raw_prefix(
                s3_client, bucket, raw_prefix, namespace
            )
        return aliases_by_raw[raw_prefix]

    for key in keys:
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
    target_filename: str = DEFAULT_H5_TARGET_FILENAME,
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
) -> RunSummary:
    """List h5 matrices, enrich metadata, write TSV.

    Pass ``targets`` to write files a caller already listed and routed -- a
    re-sequencing run does, once per output set. ``source_order_by_key`` adds
    the ``source_order`` column, naming the order each h5 came from.
    ``raw_prefixes_by_key`` lists, per h5, the raw/ folders whose FASTQs make
    up its ``derived_from``; see :func:`derived_from_cells`.
    """
    if targets is None:
        targets = list_h5_targets(s3_client, bucket, prefix, target_filename)
    summary = RunSummary(total=len(targets))
    if not targets:
        return summary

    namespace = LabIdentity.parse(lab).name
    derived = derived_from_cells(
        s3_client,
        bucket,
        [obj.key for obj in targets],
        namespace,
        summary,
        raw_prefixes_by_key=raw_prefixes_by_key,
    )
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
                    extract_sample_name(key),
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
                if crc_err or h5_err or md5_err:
                    summary.failures.append(
                        (key, crc_err, failure_detail(h5_err, md5_err))
                    )
        except BaseException:
            # Ctrl-C must not drain the queue: the executor's __exit__ would
            # run every queued file, md5 streams included, to completion. Only
            # the files already in flight finish; a thread cannot be stopped.
            executor.shutdown(wait=False, cancel_futures=True)
            raise

    return summary
