"""
QA data gathering: S3 traversal and file collection for the QA pipeline.

Extracts the data-gathering logic (notebook Cell 2) into testable classes so
the notebook shrinks to a single function call.  Pure validation lives in
qa_checks; parsing in qa_mods.
"""

from __future__ import annotations

import json
import tempfile

import s3fs
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass, field
from pathlib import Path
from threading import Lock
from typing import Any
import re

from qa_mods import (
    QARunContext,
    finalize_merged_wafer_stats,
    apply_seahub_trim_fail_blocks,
    parse_seahub_trim_fail_csv,
    is_s3_folder_marker,
    grab_trimmer_stats,
    grab_trimmer_failure_codes_wafer_metrics,
    ingest_merged_trimmer_from_s3,
    merge_partial_wafer_stats,
    parse_seahub_raw_path,
    seahub_file_stem,
    seahub_stem_and_family,
    seahub_trimmer_failure_storage_key,
    seahub_trimmer_group_storage_key,
    trimmer_failure_storage_key,
    trimmer_group_storage_key,
    is_order_level_processed_folder,
    is_valid_cellranger_run_dir_name,
    load_files_from_manifest,
    parse_pct_pf_q30_from_lines,
    parse_planned_reads,
    parse_raw_filename,
    parse_scale_samples_csv,
    parse_scale_workflow_info,
    valid_assays,
)
from qa_constants import (
    ILLUMINA_DEFAULT_PLANNED_READS,
    ILLUMINA_FASTQ_LOOSE_RE,
    ILLUMINA_FASTQ_RE,
    ILLUMINA_RUN_PARAMETERS_SUFFIX,
    SEAHUB_FAIL_SUFFIXES,
    SEAHUB_PLATE_SIZES,
    SEAHUB_SUBLIBRARY_TYPES,
    SEAHUB_UNTYPED_LABEL,
)
from qa_seahub_sop import sop_violation_summary, validate_seahub_stems
from qa_starsolo import (
    STARSOLO_GROUP_FOLDERS,
    STARSOLO_ORDER_FOLDER,
    STARSOLO_PER_CELL_FILE,
    STARSOLO_SAMPLE_MAP,
    STARSOLO_TEXT_FILES,
    TRIMMED_R1_SUFFIX,
    TRIMMED_R2_SUFFIX,
    choose_processed_pipeline,
    count_csv_rows,
    is_starsolo_order_level_folder,
    parse_resolved_run,
    parse_run_summary,
    parse_sample_map,
    parse_stats_q30,
    parse_trimmer_stats,
    trimmed_stems,
)

METADATA_DOWNLOAD_MAX_WORKERS = 16
TRIM_FAIL_DOWNLOAD_MAX_WORKERS = 16
METADATA_DOWNLOAD_PROGRESS_INTERVAL = 250
PCT_Q30_READ_MAX_WORKERS = 16
STARSOLO_READ_MAX_WORKERS = 16
PCT_Q30_READ_PROGRESS_INTERVAL = 250
_RAW_ASSAYS_SKIP_PCT_Q30_ERRORS = frozenset(
    {"scale", "sci_jumbo", "sci_plex", "seahub_sci"}
)


def _normalize_group_id_for_compare(group_id: str) -> str:
    """Normalize group IDs for equality checks.

    Group identifiers may be represented with either hyphens or underscores
    across directory names and raw filenames (for example ``CUIMC-001`` vs
    ``CUIMC_001``). For validation, treat these as equivalent while preserving
    original values in logs and gathered output.
    """
    return group_id.replace("-", "_").upper()


@dataclass
class QAGatheredData:
    """All data collected during the gathering phase of QA."""

    all_raw_files: list[str] = field(default_factory=list)
    all_proc_files: dict[str, list[str]] = field(default_factory=dict)
    fastq_log: dict[str, dict[str, list[str]]] = field(default_factory=dict)
    read_metadata: dict[str, dict] = field(default_factory=dict)
    trimmer_failure_stats: dict[str, dict[str, list[float]]] = field(
        default_factory=dict
    )
    group_failure_stats: dict[str, dict[str, list[float]]] = field(default_factory=dict)
    exp_to_run_map: dict[str, str] = field(default_factory=dict)
    merged_wafer_stats: dict[str, dict] = field(default_factory=dict)
    scale_workflow_infos: dict[str, dict] = field(default_factory=dict)
    scale_samples_info: dict[str, dict] = field(default_factory=dict)
    scale_proc_files: dict[str, list[str]] = field(default_factory=dict)
    pct_q30_values: dict[str, float] = field(default_factory=dict)
    has_raw: bool = False
    has_processed: bool = False
    gathering_errors: list[str] = field(default_factory=list)
    gathering_warnings: list[str] = field(default_factory=list)
    # SeaHub-only: every wafer folder seen under raw/{sublibrary}/{wafer}/, so
    # the wafer table can list wafers that produced no parsable failure CSV.
    discovered_wafers: set[str] = field(default_factory=set)
    # SeaHub-only: SOP path/filename violations, one entry per stem+rule.
    sop_violations: list[dict[str, str]] = field(default_factory=list)
    # SeaHub-only: absolute per-format trimmer failed/total counts keyed by stem.
    # Keyed by (raw_dir, stem): a bare stem is not unique across folders.
    seahub_fail_counts: dict[tuple[str, str], dict[str, dict[str, int]]] = field(
        default_factory=dict
    )
    # SeaHub-only, S3 mode only: object sizes by key, for the trimmed-vs-vendor
    # size check.  Empty in manifest mode, where the manifest supplies only URIs;
    # a missing size reads as "unknown" and the check stays silent.
    raw_file_sizes: dict[str, int] = field(default_factory=dict)
    # Illumina-only: planned read tokens per flowcell, read out of that
    # flowcell's RunParameters.xml (e.g. {"22YKTVLT4": ["R1", "I1", "I2", "R2"]}).
    # A flowcell whose XML was missing or unreadable is absent, which is how the
    # completeness check knows to fall back rather than assume two reads.
    illumina_planned_reads: dict[str, list[str]] = field(default_factory=dict)
    # Every sample group folder in the order (order-level folders excluded).
    sample_groups: list[str] = field(default_factory=list)
    # Pipelines found under each group's processed/ ("cellranger", "starsolo").
    processed_pipelines: dict[str, list[str]] = field(default_factory=dict)
    # STARsolo: one entry per group routed to STARsolo; the shape
    # qa_starsolo.validate_starsolo_group documents.
    starsolo_runs: dict[str, dict[str, Any]] = field(default_factory=dict)
    # trimmed/ folders, one entry per group that has one; the shape
    # qa_starsolo.validate_trimmed_group documents, plus "q30".
    trimmed_info: dict[str, dict[str, Any]] = field(default_factory=dict)
    # Order-level STARSolo/ folder and starsolo_sample_map.csv; the shape
    # qa_starsolo.validate_starsolo_order documents.
    starsolo_order: dict[str, Any] = field(default_factory=dict)


class QADataGatherer:
    """Collects QA data from S3 or a manifest file.

    Usage::

        gatherer = QADataGatherer(ctx, s3_client)
        data = gatherer.gather()
    """

    def __init__(self, ctx: QARunContext, s3_client: Any) -> None:
        self.ctx = ctx
        self.s3 = s3_client
        self.paginator = s3_client.get_paginator("list_objects")
        self.bucket = ctx.bucket
        self.raw_assay = ctx.raw_assay
        self.sequencing_type = ctx.sequencing_type
        self._data = QAGatheredData()
        self._metadata_lock = Lock()
        self._pct_q30_lock = Lock()
        # Collected during the walk and fetched as one batch afterwards; see
        # _download_seahub_trim_fail_batch.
        self._seahub_trim_fail_pending: list[str] = []
        # Illumina flowcells already given a RUN PARAMETERS MISSING warning. A
        # flowcell is usually shared by every GroupID in an order, and each
        # GroupID is gathered separately, so without this it warned once per group.
        self._run_parameters_warned: set[str] = set()
        s3_fs_kwargs: dict[str, Any] = {}
        region = getattr(getattr(s3_client, "meta", None), "region_name", None)
        if region:
            s3_fs_kwargs["client_kwargs"] = {"region_name": region}
        self._s3_fs = s3fs.S3FileSystem(**s3_fs_kwargs)

    def gather(self) -> QAGatheredData:
        """Run the full gathering pipeline and return collected data."""
        if self.ctx.allow_truncated_stats_name:
            self._data.gathering_warnings.append(
                "RELAXED NAMING: allow_truncated_stats_name=True; "
                "*_stats.csv accepted as alias of *_trimmer-stats.csv"
            )
        if self.ctx.data_source == "manifest":
            self._gather_from_manifest()
        elif self.ctx.data_source == "s3":
            self._gather_from_s3()
        else:
            raise ValueError(f"Invalid data_source: {self.ctx.data_source}")
        self._gather_pct_q30()
        finalize_merged_wafer_stats(self._data.merged_wafer_stats)
        return self._data

    # ------------------------------------------------------------------
    # Manifest mode
    # ------------------------------------------------------------------

    def _gather_from_manifest(self) -> None:
        all_raw, all_proc, _bucket = load_files_from_manifest(
            manifest_path=self.ctx.manifest_path,
            delimiter=self.ctx.manifest_delimiter,
            s3_column=self.ctx.manifest_s3_column,
            has_header=self.ctx.manifest_has_header,
        )
        if _bucket != self.ctx.bucket:
            raise ValueError(
                f"Manifest bucket {_bucket!r} does not match "
                f"context ({self.ctx.bucket!r})."
            )
        all_proc = self._route_manifest_processed(all_proc)
        self._data.all_raw_files = all_raw
        self._data.all_proc_files = all_proc
        self._data.has_raw = len(all_raw) > 0
        # STARsolo keys were routed out of all_proc above, so an order that only
        # STARsolo processed has an empty all_proc and still has processed output.
        self._data.has_processed = bool(all_proc) or bool(self._data.starsolo_runs)
        if self.raw_assay == "seahub_sci" and self._data.has_raw:
            self._enrich_seahub_raw_files(self.ctx.order)
        self._finish_starsolo()

    # ------------------------------------------------------------------
    # S3 mode — top-level
    # ------------------------------------------------------------------

    def _gather_from_s3(self) -> None:
        if self.raw_assay == "seahub_sci":
            self._gather_from_s3_seahub()
            return
        o = self.ctx.listing_prefix
        r_order = self.s3.list_objects(Bucket=self.bucket, Prefix=o, Delimiter="/")

        if "CommonPrefixes" not in r_order:
            return

        groups = [e["Prefix"] for e in r_order["CommonPrefixes"]]
        order_files = {
            c["Key"][len(o) :]: c.get("Size") for c in r_order.get("Contents", [])
        }

        # First pass: what each group holds. Done before anything is downloaded
        # so that a group with both pipelines and no processed_pipeline stops the
        # run in seconds rather than after the raw sidecars have been fetched.
        layout: dict[str, dict[str, Any]] = {}
        starsolo_folder: str | None = None
        ambiguous: list[str] = []
        for g in groups:
            if is_order_level_processed_folder(o, g):
                self._data.gathering_warnings.append(
                    f"WARNING: order-level `processed/` folder found at `{g}` — skipping."
                )
                continue
            group_name = g.replace(o, "").rstrip("/")
            if is_starsolo_order_level_folder(group_name):
                # STARSolo/ and pipeline_info/ are the pipeline's order-level
                # output, not sample groups.
                if group_name.lower() == STARSOLO_ORDER_FOLDER.lower():
                    starsolo_folder = g
                continue

            r_group = self.s3.list_objects(Bucket=self.bucket, Prefix=g, Delimiter="/")
            subdirs = [e["Prefix"] for e in r_group.get("CommonPrefixes", [])]
            pipelines: list[str] = []
            if f"{g}processed/" in subdirs and self.raw_assay != "scale":
                r_proc = self.s3.list_objects(
                    Bucket=self.bucket, Prefix=f"{g}processed/", Delimiter="/"
                )
                pipelines = [
                    e["Prefix"].rstrip("/").rsplit("/", 1)[-1]
                    for e in r_proc.get("CommonPrefixes", [])
                ]
            choice = choose_processed_pipeline(pipelines, self.ctx.processed_pipeline)
            if choice is None:
                ambiguous.append(group_name)
            layout[g] = {
                "name": group_name,
                "subdirs": subdirs,
                "pipelines": pipelines,
                "choice": choice,
            }
            self._data.sample_groups.append(group_name)
            self._data.processed_pipelines[group_name] = pipelines

        if ambiguous:
            raise ValueError(
                f"{len(ambiguous)} group(s) have both cellranger/ and starsolo/ "
                f"under processed/: {', '.join(ambiguous)}. Set "
                "processed_pipeline to 'cellranger' or 'starsolo' to say which "
                "one to validate."
            )

        for g, entry in layout.items():
            group_name = entry["name"]
            subdirs = entry["subdirs"]
            self._data.fastq_log[group_name] = {}

            # trimmed/ and fastqc/ belong to a STARsolo delivery, so they do not
            # count toward the two folders a group is expected to have.
            counted = [
                d
                for d in subdirs
                if d.rstrip("/").rsplit("/", 1)[-1] not in STARSOLO_GROUP_FOLDERS
            ]
            if len(counted) > 2:
                self._data.gathering_warnings.append(f"EXTRA subdirs {g}")

            if f"{g}raw/" not in subdirs:
                self._data.gathering_warnings.append(f"raw/ MISSING {g}")
            else:
                self._gather_group_raw(g, group_name)

            if f"{g}processed/" not in subdirs:
                self._data.gathering_warnings.append(f"processed/ MISSING {g}")
            elif entry["choice"] == "starsolo":
                if "starsolo" in entry["pipelines"]:
                    self._gather_group_processed_starsolo(g, group_name)
                else:
                    self._data.gathering_warnings.append(f"starsolo/ MISSING {g}")
            else:
                self._gather_group_processed(g, group_name)

            self._gather_group_trimmed(g, group_name, subdirs)

        self._gather_starsolo_order(o, starsolo_folder, order_files)
        self._finish_starsolo()

        if (
            self.raw_assay in ("10x", "10x_cram", "10x_viral_ORF")
            and self.sequencing_type != "Illumina"
        ):
            # Merged trimmer CSVs are Ultima trimmer output; under Illumina this
            # is a full-order listing that can only ever find nothing.
            self._gather_order_level_merged_trimmers()

    def _gather_from_s3_seahub(self) -> None:
        """SeaHub layout: {proj}/{ExperimentID}/raw/{sublibrary}/{wafer}/.

        Everything under ``raw/`` is collected recursively, at whatever depth it
        sits. Walking the delimiter tree and keeping only the wafer-level
        ``Contents`` dropped exactly the objects the SOP wants to hear about: an
        object directly in ``raw/`` or in a sublibrary folder never entered
        ``all_raw_files``, so ``bad_path_depth`` could only ever fire for keys too
        *deep*, never too shallow, and S3 mode disagreed with manifest mode --
        whose rule is simply ``"/raw/" in key`` -- about the bucket's contents.
        The delimiter walk is kept, but only for ``discovered_wafers``, which is a
        question about folders rather than objects.
        """
        o = self.ctx.listing_prefix
        experiment_id = self.ctx.order
        # No fastq_log seed here. _process_raw_file keys that by sublibrary and
        # creates the entry it needs, so an ExperimentID key only ever stayed
        # empty -- and manifest mode, which reaches the same wells, never made
        # one.

        r_top = self._list_folders(o, "the experiment folder")
        top_subdirs = [e["Prefix"] for e in r_top.get("CommonPrefixes", [])]
        if f"{o}processed/" in top_subdirs:
            self._data.has_processed = True
            self._data.gathering_warnings.append(
                "processed/ present for seahub_sci; processed validation is skipped"
            )

        raw_prefix = f"{o}raw/"
        raw_files: list[str] = []
        for page in self.paginator.paginate(Bucket=self.bucket, Prefix=raw_prefix):
            for content in page.get("Contents", []):
                key = content["Key"]
                if is_s3_folder_marker(key):
                    continue
                raw_files.append(key)
                self._data.raw_file_sizes[key] = int(content.get("Size", 0) or 0)

        self._discover_seahub_wafers(raw_prefix)

        if not raw_files:
            # Emptiness is now a statement about objects, not about folders: a
            # raw/ holding only loose objects used to be reported as missing.
            self._data.gathering_warnings.append(f"raw/ MISSING or empty at {o}")
            return

        self._data.has_raw = True
        self._data.all_raw_files = raw_files
        self._enrich_seahub_raw_files(experiment_id)

    def _list_folders(self, prefix: str, what: str) -> dict:
        """One delimiter listing, saying so if S3 cut it short.

        ``list_objects`` returns at most 1000 entries and reports the fact only
        in ``IsTruncated``, which nothing was reading: past the cap the folders
        beyond it simply did not exist as far as QA was concerned, and the run
        still looked clean. Unreachable with anything observed so far -- REF3 has
        7 sublibraries and GENE7 has 9 -- but silence is the wrong failure mode
        for a limit nobody would think to check.

        Only folder enumeration goes through here. Objects are paginated, so a
        truncated listing now costs ``discovered_wafers`` entries or the
        ``processed/`` notice, never a raw file.
        """
        result = self.s3.list_objects(Bucket=self.bucket, Prefix=prefix, Delimiter="/")
        if result.get("IsTruncated"):
            self._data.gathering_warnings.append(
                f"LISTING TRUNCATED: {what} under {prefix} returned only the "
                "first 1000 entries; wafer discovery and the processed/ check "
                "are incomplete for this run"
            )
        return result

    def _discover_seahub_wafers(self, raw_prefix: str) -> None:
        """Record the wafer folders under ``raw/{sublibrary}/``.

        A wafer is a directory, so this is the one part of the walk that has to
        ask about ``CommonPrefixes`` rather than keys: a wafer folder holding no
        objects still counts as discovered.
        """
        r_raw = self._list_folders(raw_prefix, "the sublibrary folders")
        for sublib_entry in r_raw.get("CommonPrefixes", []):
            r_wafers = self._list_folders(sublib_entry["Prefix"], "the wafer folders")
            for wafer_entry in r_wafers.get("CommonPrefixes", []):
                wafer = wafer_entry["Prefix"].rstrip("/").split("/")[-1]
                if wafer:
                    self._data.discovered_wafers.add(wafer)

    def _enrich_seahub_raw_files(self, experiment_id: str) -> None:
        """Parse SeaHub trim artifacts, metadata, and plate-size warnings."""
        metadata_files: list[str] = []
        plate_counts: dict[tuple[str, str], set[str]] = {}
        cram_stems: dict[str, str] = {}
        metadata_stems: set[str] = set()
        wrong_experiment: list[tuple[str, str]] = []

        if not experiment_id:
            self._data.gathering_warnings.append(
                "EXPERIMENT UNKNOWN: no ExperimentID resolved for this run, so the "
                "cross-experiment check did not run; objects from another "
                "ExperimentID would not be reported"
            )

        for rf in self._data.all_raw_files:
            name = rf.split("/")[-1]
            path_info = parse_seahub_raw_path(rf)
            if path_info is not None:
                if experiment_id and path_info["experiment_id"] != experiment_id:
                    wrong_experiment.append((path_info["experiment_id"], rf))
                parsed_stem = seahub_stem_and_family(name)
                if parsed_stem is not None:
                    stem, suffix, _family = parsed_stem
                    key = (path_info["sublibrary"], path_info["wafer"])
                    plate_counts.setdefault(key, set()).add(stem)
                    stem_key = "/".join(rf.split("/")[:-1]) + "/" + stem
                    if suffix.endswith(".cram-metadata.json"):
                        metadata_stems.add(stem_key)
                    elif suffix.endswith(".cram"):
                        # Keep the delivered spelling: both families reach here,
                        # so the warning must not name a ".trim.*" file that a
                        # bare-family well never had.
                        cram_stems[stem_key] = suffix

            if self._should_download_metadata_json(rf):
                metadata_files.append(rf)
                continue
            self._process_raw_file(rf, experiment_id, is_10x=False)

        self._download_metadata_json_batch(metadata_files)
        self._download_seahub_trim_fail_batch(self._seahub_trim_fail_pending)
        self._append_seahub_wrong_experiment_errors(experiment_id, wrong_experiment)
        self._append_seahub_plate_warnings(plate_counts)
        self._append_seahub_missing_metadata_warnings(cram_stems, metadata_stems)
        self._append_seahub_sop_violations()

    def _append_seahub_sop_violations(self) -> None:
        """Validate the listing against the SOP, one entry per stem and rule.

        Kept out of ``gathering_warnings`` deliberately: a wholly misnamed
        upload produces one entry per well, which would bury every other
        warning.  Only a summary line goes to the warnings list; the detail is
        reported as its own table.
        """
        violations = validate_seahub_stems(self.bucket, self._data.all_raw_files)
        if not violations:
            return
        self._data.sop_violations = [v.as_dict() for v in violations]
        summary = sop_violation_summary(violations)
        breakdown = ", ".join(f"{name}={count}" for name, count in summary.items())
        self._data.gathering_warnings.append(
            f"SOP VIOLATIONS: {len(violations)} across "
            f"{len(summary)} rule(s): {breakdown} "
            f"— per-rule examples in the SOP violations cell below; full detail in "
            f"{self.ctx.output_label}_raw_sop_violations.csv"
        )

    def _append_seahub_wrong_experiment_errors(
        self, experiment_id: str, wrong: list[tuple[str, str]]
    ) -> None:
        """Report objects from another ExperimentID once, not once per object.

        A prefix holding the wrong experiment holds *all* of it, so the per-object
        form wrote thousands of copies of one fact into ``{order}_errors.txt`` and
        buried everything else — the same reason
        :meth:`_append_seahub_sop_violations` summarises rather than enumerates.
        The count and the offending ExperimentIDs are what identify the mixup;
        two keys are enough to point at it.
        """
        if not wrong:
            return
        found = sorted({eid for eid, _ in wrong})
        examples = [key for _, key in wrong[:2]]
        detail = "; ".join(examples)
        if len(wrong) > len(examples):
            detail += f"; and {len(wrong) - len(examples)} more"
        self._data.gathering_errors.append(
            f"WRONG EXPERIMENT: {len(wrong)} object(s) belong to "
            f"{', '.join(found)}, not {experiment_id}: {detail}"
        )

    def _append_seahub_plate_warnings(
        self, plate_counts: dict[tuple[str, str], set[str]]
    ) -> None:
        for (sublibrary, wafer), stems in sorted(plate_counts.items()):
            count = len(stems)
            if count not in SEAHUB_PLATE_SIZES:
                self._data.gathering_warnings.append(
                    f"PLATE SIZE: {sublibrary}/{wafer} has {count} wells "
                    f"(expected one of {sorted(SEAHUB_PLATE_SIZES)})"
                )

    def _append_seahub_missing_metadata_warnings(
        self, cram_stems: dict[str, str], metadata_stems: set[str]
    ) -> None:
        """Warn once for the CRAMs lacking their metadata sidecar.

        The metadata sidecar is classified as optional (its absence is not a
        hard inventory failure), but a missing sidecar means read-count QA
        cannot run for that well, so surface it as an informational warning.

        One warning, not one per well. CZI generates these sidecars for the
        whole upload, so when they are absent they are absent for every well at
        once: the per-well form printed 336 identical lines on REF3 and 864 on
        GENE7, which is the "one fact reported N times" the SOP ``scope``
        machinery exists to prevent.

        ``cram_stems`` carries the suffix each well was delivered with, so the
        examples name ``.cram`` / ``.cram-metadata.json`` for a bare-family well
        rather than ``.trim.*`` files it never had. Both spellings can appear in
        one upload, so the count is broken down by suffix.
        """
        missing = sorted(set(cram_stems) - metadata_stems)
        if not missing:
            return
        by_suffix = Counter(cram_stems[stem] for stem in missing)
        breakdown = ", ".join(
            f"{count}x {suffix}-metadata.json"
            for suffix, count in sorted(by_suffix.items())
        )
        examples = "; ".join(f"{stem}{cram_stems[stem]}" for stem in missing[:2])
        if len(missing) > 2:
            examples += f"; and {len(missing) - 2} more"
        self._data.gathering_warnings.append(
            f"METADATA MISSING: {len(missing)} CRAM(s) have no matching "
            f"metadata sidecar ({breakdown}); read-count QA cannot run for "
            f"them: {examples}"
        )

    # ------------------------------------------------------------------
    # S3 mode — raw files
    # ------------------------------------------------------------------

    def _gather_group_raw(self, group_prefix: str, group_name: str) -> None:
        r_raw: dict[str, list] = {"Contents": [], "CommonPrefixes": []}
        for page in self.paginator.paginate(
            Bucket=self.bucket, Prefix=f"{group_prefix}raw/", Delimiter="/"
        ):
            r_raw["Contents"].extend(page.get("Contents", []))
            r_raw["CommonPrefixes"].extend(page.get("CommonPrefixes", []))

        raw_files: list[str] = []
        is_10x = False

        if r_raw["CommonPrefixes"]:
            non_10x_runs = [e["Prefix"] for e in r_raw["CommonPrefixes"]]
            for run in non_10x_runs:
                for page in self.paginator.paginate(
                    Bucket=self.bucket, Prefix=run, Delimiter="/"
                ):
                    raw_files.extend(
                        c["Key"]
                        for c in page.get("Contents", [])
                        if not is_s3_folder_marker(c["Key"])
                    )
            is_10x = False

        # Flat files take precedence (preserves original notebook behaviour)
        if r_raw["Contents"]:
            raw_files = [
                c["Key"] for c in r_raw["Contents"] if not is_s3_folder_marker(c["Key"])
            ]
            is_10x = True

        if not raw_files:
            return

        self._data.has_raw = True
        self._data.all_raw_files.extend(raw_files)

        if self.sequencing_type == "Illumina":
            self._gather_illumina_run_info(raw_files)

        metadata_files: list[str] = []
        for rf in raw_files:
            if self._should_download_metadata_json(rf):
                metadata_files.append(rf)
                continue
            self._process_raw_file(rf, group_name, is_10x)
        self._download_metadata_json_batch(metadata_files)

    def _gather_illumina_run_info(self, raw_files: list[str]) -> None:
        """Record planned reads and observed lanes for each flowcell in this group.

        An Illumina ``raw/`` directory holds one set of flowcell files per
        flowcell, so a group that was sequenced across two flowcells yields two
        entries here. The planned reads come from each flowcell's own
        RunParameters.xml rather than from a shared assumption, because a run
        with no index reads plans two and a dual-indexed run plans four.
        """
        group_flowcells: set[str] = set()
        for rf in raw_files:
            m = ILLUMINA_FASTQ_RE.match(rf.split("/")[-1])
            if m is not None:
                group_flowcells.add(m.group("flowcell"))

        for rf in raw_files:
            if not rf.endswith(ILLUMINA_RUN_PARAMETERS_SUFFIX):
                continue
            flowcell = rf.split("/")[-1][: -len(ILLUMINA_RUN_PARAMETERS_SUFFIX)]
            xml_text = self._read_illumina_run_parameters(rf)
            reads = parse_planned_reads(xml_text) if xml_text is not None else None
            if reads is None:
                # Not an error: completeness falls back to the default read
                # types and says so, more useful than failing the whole order.
                self._data.gathering_warnings.append(
                    f"RUN PARAMETERS UNREADABLE: {rf} — planned reads unknown, "
                    f"expecting {'/'.join(ILLUMINA_DEFAULT_PLANNED_READS)} for completeness"
                )
                continue
            self._data.illumina_planned_reads[flowcell] = reads

        # This group's flowcells only, and each flowcell once per order: this
        # runs once per GroupID, and flowcells are normally shared across groups.
        for flowcell in sorted(group_flowcells):
            if (
                flowcell not in self._data.illumina_planned_reads
                and flowcell not in self._run_parameters_warned
            ):
                self._run_parameters_warned.add(flowcell)
                self._data.gathering_warnings.append(
                    f"RUN PARAMETERS MISSING: no readable "
                    f"{flowcell}{ILLUMINA_RUN_PARAMETERS_SUFFIX} for flowcell "
                    f"{flowcell} — expecting "
                    f"{'/'.join(ILLUMINA_DEFAULT_PLANNED_READS)} for completeness"
                )

    def _read_illumina_run_parameters(self, rf: str) -> str | None:
        """Download one RunParameters.xml and return its text, or None if unreadable.

        Returned as text so the planned reads and their lengths are both parsed
        from a single download.
        """
        with tempfile.NamedTemporaryFile(mode="w+b", delete=False, suffix=".xml") as tf:
            local = tf.name
        try:
            self.s3.download_file(self.bucket, rf, local)
            with open(local, encoding="utf-8") as fh:
                return fh.read()
        except Exception:  # noqa: BLE001 - unreadable is unreadable
            return None
        finally:
            Path(local).unlink(missing_ok=True)

    def _process_raw_file(self, rf: str, group_name: str, is_10x: bool) -> None:
        parsed = parse_raw_filename(
            rf, self.raw_assay, sequencing_type=self.sequencing_type
        )
        if parsed is not None:
            _run, group, assay, _ug, _barcode = parsed
            # SeaHub allows a narrower vocabulary than valid_assays, and a
            # missing type is already reported as invalid_sublibrary_type by the
            # SOP validator, so it must not also raise a WRONG ASSAY error.
            if self.raw_assay == "seahub_sci":
                allowed_assays: tuple[str, ...] | list[str] = SEAHUB_SUBLIBRARY_TYPES
                assay_is_wrong = assay is not None and assay not in allowed_assays
            elif self.sequencing_type == "Illumina":
                # ILLUMINA_FASTQ_RE only matches ILLUMINA_MODALITIES, so a
                # parsed name is always right; an unknown modality is caught
                # below, where the name fails to parse.
                assay_is_wrong = False
            else:
                assay_is_wrong = assay not in valid_assays
            if assay_is_wrong:
                self._data.gathering_errors.append(f"WRONG ASSAY: {assay} {rf}")
            if (
                _normalize_group_id_for_compare(group)
                != _normalize_group_id_for_compare(group_name)
                and is_10x
            ):
                self._data.gathering_errors.append(
                    f"WRONG GROUP: {group} {group_name} {rf}"
                )
            if self._should_count_for_fastq_log(rf, assay):
                fl = self._data.fastq_log
                if group not in fl:
                    fl[group] = {}
                assay_key = assay if assay is not None else SEAHUB_UNTYPED_LABEL
                fl[group].setdefault(assay_key, []).append(rf.split("/")[-1])
        elif self.sequencing_type == "Illumina" and ILLUMINA_FASTQ_LOOSE_RE.match(
            rf.split("/")[-1]
        ):
            self._data.gathering_errors.append(
                f"WRONG ASSAY: unrecognized Illumina modality {rf}"
            )

        if self._should_download_metadata_json(rf):
            self._download_metadata_json(rf)
        elif rf.endswith(
            ("trimmer-failure_codes.csv", "trimmer-failure-codes.csv")
        ) and not rf.endswith("merged_trimmer-failure_codes.csv"):
            self._download_trimmer_failure_codes(rf)
        elif self.raw_assay == "seahub_sci" and self._is_seahub_trim_fail(rf):
            # Deferred, not fetched: one per well, and serially that is one
            # round-trip per well against S3.
            self._seahub_trim_fail_pending.append(rf)
        elif _is_merged_trimmer_file(rf):
            ingest_merged_trimmer_from_s3(
                self.bucket, rf, self._data.merged_wafer_stats, self.s3
            )

    def _is_seahub_trim_fail(self, rf: str) -> bool:
        """Is this a per-well trim failure CSV whose numbers QA should ingest?

        The suffix alone is not enough. ``_fail.csv`` is generic, so the bare
        family is only recognised when the stem before it parses -- the same
        gate ``seahub_stem_and_family`` applies, and the reason a 480-well
        upload did not report as 960. Without it here, a file the SOP table
        calls ``unexpected_suffix`` still fed its numbers into the wafer and
        sublibrary trimmer-fail histograms.

        ``.trim_fail.csv`` stays ungated, deliberately: ``.trim.*`` is
        distinctive enough that a malformed stem is a stem defect rather than a
        different kind of file. ``seahub_file_stem`` already draws that line.
        """
        return rf.endswith(SEAHUB_FAIL_SUFFIXES) and seahub_file_stem(rf) is not None

    def _should_download_metadata_json(self, rf: str) -> bool:
        """Return True for raw metadata sidecars that QA parses."""
        if rf.endswith("fastq.gz-metadata.json") and not rf.endswith(
            "_sample.fastq.gz-metadata.json"
        ):
            return True
        if (
            rf.endswith(".cram-metadata.json")
            and self.raw_assay in ("scale", "10x_cram", "sci_plex", "seahub_sci")
            and "-unmatched.cram-metadata.json" not in rf
            and "_unmatched.cram-metadata.json" not in rf
        ):
            return True
        return False

    def _download_metadata_json_batch(self, metadata_files: list[str]) -> None:
        """Download raw metadata sidecars, using concurrency for large Scale runs."""
        if not metadata_files:
            return

        total = len(metadata_files)
        if total == 1:
            self._append_unreadable_warning(
                [(metadata_files[0], why)]
                if (why := self._download_metadata_json(metadata_files[0]))
                else [],
                "METADATA UNREADABLE",
                "their read counts cannot be validated",
            )
            return

        if total >= METADATA_DOWNLOAD_PROGRESS_INTERVAL:
            print(f"Downloading {total} raw metadata JSON file(s)...")

        workers = min(METADATA_DOWNLOAD_MAX_WORKERS, total)
        with ThreadPoolExecutor(max_workers=workers) as executor:
            future_to_path = {
                executor.submit(self._download_metadata_json, rf): rf
                for rf in metadata_files
            }
            unreadable: list[tuple[str, str]] = []
            for completed, future in enumerate(as_completed(future_to_path), start=1):
                why = future.result()
                if why:
                    unreadable.append((future_to_path[future], why))
                if total >= METADATA_DOWNLOAD_PROGRESS_INTERVAL and (
                    completed % METADATA_DOWNLOAD_PROGRESS_INTERVAL == 0
                    or completed == total
                ):
                    print(f"  downloaded {completed}/{total} metadata JSON file(s)")
        self._append_unreadable_warning(
            sorted(unreadable),
            "METADATA UNREADABLE",
            "their read counts cannot be validated",
        )

    def _should_count_for_fastq_log(self, rf: str, assay: str | None) -> bool:
        if rf.endswith(".fastq.gz") and not rf.endswith("_sample.fastq.gz"):
            return True
        if rf.endswith(".cram") and assay == "viral_ORF":
            return True
        if (
            rf.endswith(".cram")
            and self.raw_assay == "scale"
            and not rf.endswith("_unmatched.cram")
        ):
            return True
        if rf.endswith(".cram") and self.raw_assay == "10x_cram":
            return False
        # Both SeaHub families count: bare ".cram" here is a trim output whose
        # ".trim" infix was dropped, not vendor data, so excluding it would hide
        # most of a misnamed upload from the per-sublibrary counts.
        if rf.endswith(".cram") and self.raw_assay == "seahub_sci":
            return True
        return False

    # ------------------------------------------------------------------
    # S3 mode — processed files (dispatch)
    # ------------------------------------------------------------------

    def _gather_group_processed(self, group_prefix: str, group_name: str) -> None:
        if self.raw_assay == "scale":
            self._gather_group_processed_scale(group_prefix, group_name)
        else:
            self._gather_group_processed_cellranger(group_prefix, group_name)

    # ------------------------------------------------------------------
    # S3 mode — Scale processed
    # ------------------------------------------------------------------

    def _gather_group_processed_scale(self, group_prefix: str, group_name: str) -> None:
        r_proc = self.s3.list_objects(
            Bucket=self.bucket,
            Prefix=f"{group_prefix}processed/",
            Delimiter="/",
        )
        proc_subdirs = [e["Prefix"] for e in r_proc.get("CommonPrefixes", [])]

        for psd in proc_subdirs:
            r_psd = self.s3.list_objects(Bucket=self.bucket, Prefix=psd, Delimiter="/")
            psd_files = [c["Key"] for c in r_psd.get("Contents", [])]
            wf_keys = [k for k in psd_files if k.endswith("workflow_info.json")]
            if not wf_keys:
                continue

            self._data.has_processed = True

            with tempfile.NamedTemporaryFile(delete=False, suffix=".json") as tf:
                local_wf = tf.name
            try:
                self.s3.download_file(self.bucket, wf_keys[0], local_wf)
                self._data.scale_workflow_infos[group_name] = parse_scale_workflow_info(
                    local_wf
                )
            finally:
                Path(local_wf).unlink(missing_ok=True)

            csv_keys = [k for k in psd_files if k.endswith("samples.csv")]
            if csv_keys:
                with tempfile.NamedTemporaryFile(delete=False, suffix=".csv") as tf:
                    local_csv = tf.name
                try:
                    self.s3.download_file(self.bucket, csv_keys[0], local_csv)
                    self._data.scale_samples_info[group_name] = parse_scale_samples_csv(
                        local_csv
                    )
                finally:
                    Path(local_csv).unlink(missing_ok=True)

            samples_files: list[str] = []
            for page in self.paginator.paginate(
                Bucket=self.bucket, Prefix=f"{psd}samples/"
            ):
                if "Contents" in page:
                    for obj in page["Contents"]:
                        samples_files.append(obj["Key"])
            self._data.scale_proc_files[group_name] = samples_files

    # ------------------------------------------------------------------
    # S3 mode — CellRanger processed
    # ------------------------------------------------------------------

    def _gather_group_processed_cellranger(
        self, group_prefix: str, group_name: str
    ) -> None:
        proc_prefix = f"{group_prefix}processed/"
        r_proc = self.s3.list_objects(
            Bucket=self.bucket, Prefix=proc_prefix, Delimiter="/"
        )

        if "Contents" in r_proc:
            self._data.gathering_warnings.append(f"UNEXPECTED FILES {proc_prefix}")

        cr_prefix = f"{proc_prefix}cellranger/"
        if cr_prefix not in [e["Prefix"] for e in r_proc.get("CommonPrefixes", [])]:
            self._data.gathering_warnings.append(f"cellranger/ MISSING {group_prefix}")
            return

        self._data.has_processed = True

        r_cr = self.s3.list_objects(Bucket=self.bucket, Prefix=cr_prefix, Delimiter="/")
        if "Contents" in r_cr:
            self._data.gathering_warnings.append(f"UNEXPECTED FILES {cr_prefix}")

        run_dates = [e["Prefix"] for e in r_cr.get("CommonPrefixes", [])]
        for rd in run_dates:
            date = rd.split("/")[-2]
            if not is_valid_cellranger_run_dir_name(date):
                self._data.gathering_errors.append(
                    f"INCORRECT DATE FORMAT: {date} {rd}"
                )

            r_date = self.s3.list_objects(Bucket=self.bucket, Prefix=rd, Delimiter="/")
            if "Contents" in r_date:
                for c in r_date["Contents"]:
                    self._data.gathering_warnings.append(f"UNEXPECTED FILES {c['Key']}")

            outsdirs = [e["Prefix"] for e in r_date.get("CommonPrefixes", [])]
            if len(outsdirs) > 1:
                self._data.gathering_warnings.append(f"EXTRA subdirs {rd}")
            if f"{rd}outs/" not in outsdirs:
                self._data.gathering_warnings.append(f"NO outs/ {rd}")
            else:
                files: list[str] = []
                for page in self.paginator.paginate(
                    Bucket=self.bucket, Prefix=f"{rd}outs/"
                ):
                    if "Contents" in page:
                        for obj in page["Contents"]:
                            files.append(obj["Key"])
                self._data.all_proc_files[group_name] = files

    # ------------------------------------------------------------------
    # STARsolo (see qa_starsolo for what is done with what is gathered here)
    # ------------------------------------------------------------------

    def _list_files(self, prefix: str) -> dict[str, int | None]:
        """Every object under ``prefix``: path relative to it -> size."""
        files: dict[str, int | None] = {}
        for page in self.paginator.paginate(Bucket=self.bucket, Prefix=prefix):
            for obj in page.get("Contents", []):
                if is_s3_folder_marker(obj["Key"]):
                    continue
                files[obj["Key"][len(prefix) :]] = obj.get("Size")
        return files

    def _read_s3_text(
        self, key: str, bucket: str | None = None
    ) -> tuple[str | None, str]:
        """(text, "") or (None, why). Never raises; runs in worker threads."""
        with tempfile.NamedTemporaryFile(mode="w+b", delete=False) as tf:
            local = tf.name
        try:
            self.s3.download_file(bucket or self.bucket, key, local)
            with open(local, errors="replace") as fh:
                return fh.read(), ""
        except Exception as exc:  # noqa: BLE001 - unreadable is unreadable
            return None, f"{type(exc).__name__}: {exc}"
        finally:
            Path(local).unlink(missing_ok=True)

    def _read_sidecar_count(self, key: str, bucket: str | None = None) -> int | None:
        """``read_count`` out of a ``-metadata.json`` sidecar, or ``None``."""
        text, _why = self._read_s3_text(key, bucket)
        if text is None:
            return None
        try:
            count = json.loads(text).get("read_count")
            return int(count) if count is not None else None
        except (ValueError, TypeError, AttributeError):
            return None

    @staticmethod
    def _new_starsolo_run(group_prefix: str, run_dir: str, run_dirs: list[str]) -> dict:
        return {
            "group_prefix": group_prefix,
            "run_dir": run_dir,
            "run_dirs": run_dirs,
            "files": {},
            "texts": {},
            "unreadable": {},
            "group_fastqc": [],
            "inputs": {},
            "per_cell_rows": None,
        }

    def _gather_group_processed_starsolo(
        self, group_prefix: str, group_name: str
    ) -> None:
        ss_prefix = f"{group_prefix}processed/starsolo/"
        r_ss = self.s3.list_objects(Bucket=self.bucket, Prefix=ss_prefix, Delimiter="/")
        if "Contents" in r_ss:
            self._data.gathering_warnings.append(f"UNEXPECTED FILES {ss_prefix}")
        run_dirs = sorted(
            e["Prefix"].rstrip("/").rsplit("/", 1)[-1]
            for e in r_ss.get("CommonPrefixes", [])
        )
        if not run_dirs:
            self._data.gathering_warnings.append(f"NO starsolo run folder {ss_prefix}")
            return
        self._data.has_processed = True
        # Run folders sort by date, so the last one is the newest.
        run_dir = run_dirs[-1]
        if len(run_dirs) > 1:
            self._data.gathering_warnings.append(
                f"MULTIPLE starsolo runs {ss_prefix}: {', '.join(run_dirs)}; "
                f"validating {run_dir}"
            )
        run = self._new_starsolo_run(group_prefix, run_dir, run_dirs)
        run["files"] = self._list_files(f"{ss_prefix}{run_dir}/")
        self._data.starsolo_runs[group_name] = run

    def _route_manifest_processed(
        self, all_proc: dict[str, list[str]]
    ) -> dict[str, list[str]]:
        """Split a manifest's processed keys between Cell Ranger and STARsolo.

        A manifest supplies keys only, so STARsolo files carry no size and the
        size checks stay silent; trimmed/ keys are not in ``all_proc`` at all
        (the manifest loader keeps raw/ and processed/), so the trimmed checks
        need S3 mode.
        """
        if self.raw_assay == "scale":
            return all_proc
        routed: dict[str, list[str]] = {}
        ambiguous: list[str] = []
        marker = "/processed/starsolo/"
        for group, keys in all_proc.items():
            solo = [k for k in keys if marker in k]
            other = [k for k in keys if marker not in k]
            pipelines = (["cellranger"] if other else []) + (
                ["starsolo"] if solo else []
            )
            self._data.sample_groups.append(group)
            self._data.processed_pipelines[group] = pipelines
            choice = choose_processed_pipeline(pipelines, self.ctx.processed_pipeline)
            if choice is None:
                ambiguous.append(group)
                continue
            if choice != "starsolo":
                if other:
                    routed[group] = other
                continue
            if not solo:
                self._data.gathering_warnings.append(f"starsolo/ MISSING {group}")
                continue
            run_dirs = sorted({k.split(marker, 1)[1].split("/", 1)[0] for k in solo})
            run_dir = run_dirs[-1]
            if len(run_dirs) > 1:
                self._data.gathering_warnings.append(
                    f"MULTIPLE starsolo runs for {group}: {', '.join(run_dirs)}; "
                    f"validating {run_dir}"
                )
            group_prefix = solo[0].split("/processed/", 1)[0] + "/"
            run = self._new_starsolo_run(group_prefix, run_dir, run_dirs)
            run_prefix = f"{group_prefix}processed/starsolo/{run_dir}/"
            run["files"] = {
                k[len(run_prefix) :]: None for k in solo if k.startswith(run_prefix)
            }
            # The manifest loader drops the group's fastqc/ folder, so whether
            # FastQC sits there is unknown rather than "no".
            run["group_fastqc"] = None
            self._data.starsolo_runs[group] = run
        if self._data.starsolo_runs:
            # Likewise STARSolo/ and starsolo_sample_map.csv are not in a
            # manifest's raw/ and processed/ keys: say so rather than let the
            # order-level checks read their absence as a defect.
            self._data.starsolo_order = {"available": False}
        if ambiguous:
            raise ValueError(
                f"{len(ambiguous)} group(s) have both cellranger/ and starsolo/ "
                f"under processed/: {', '.join(ambiguous)}. Set "
                "processed_pipeline to 'cellranger' or 'starsolo' to say which "
                "one to validate."
            )
        return routed

    def _gather_group_trimmed(
        self, group_prefix: str, group_name: str, subdirs: list[str]
    ) -> None:
        """List a group's trimmed/ and fastqc/ folders, where it has them."""
        if (
            f"{group_prefix}fastqc/" in subdirs
            and group_name in self._data.starsolo_runs
        ):
            self._data.starsolo_runs[group_name]["group_fastqc"] = sorted(
                self._list_files(f"{group_prefix}fastqc/")
            )
        if f"{group_prefix}trimmed/" not in subdirs:
            return
        self._data.trimmed_info[group_name] = {
            "group_prefix": group_prefix,
            "files": self._list_files(f"{group_prefix}trimmed/"),
            "read_counts": {},
            "raw_read_counts": {},
            "trimmer_stats": {},
            "q30": {},
            "star_inputs": [],
        }

    def _gather_starsolo_order(
        self, order_prefix: str, starsolo_folder: str | None, order_files: dict
    ) -> None:
        """The order-level STARSolo/ folder and starsolo_sample_map.csv."""
        info: dict[str, Any] = {
            "run_dirs": [],
            "files": {},
            "run_summary": {},
            "sample_map": None,
        }
        if STARSOLO_SAMPLE_MAP in order_files:
            text, why = self._read_s3_text(f"{order_prefix}{STARSOLO_SAMPLE_MAP}")
            if text is None:
                self._data.gathering_warnings.append(
                    f"UNREADABLE {order_prefix}{STARSOLO_SAMPLE_MAP} ({why})"
                )
            else:
                info["sample_map"] = parse_sample_map(text)
        if starsolo_folder:
            r_runs = self.s3.list_objects(
                Bucket=self.bucket, Prefix=starsolo_folder, Delimiter="/"
            )
            for e in r_runs.get("CommonPrefixes", []):
                run_dir = e["Prefix"].rstrip("/").rsplit("/", 1)[-1]
                info["run_dirs"].append(run_dir)
                info["files"][run_dir] = self._list_files(e["Prefix"])
                if "run_summary.csv" not in info["files"][run_dir]:
                    continue
                text, why = self._read_s3_text(f"{e['Prefix']}run_summary.csv")
                if text is None:
                    self._data.gathering_warnings.append(
                        f"UNREADABLE {e['Prefix']}run_summary.csv ({why})"
                    )
                else:
                    info["run_summary"][run_dir] = parse_run_summary(text)
        self._data.starsolo_order = info

    def _finish_starsolo(self) -> None:
        """Read the small files the STARsolo and trimmed checks need.

        Runs once, after every group has been listed, so the reads share one
        thread pool: a 149-group order is about 1,500 small objects.
        """
        runs = self._data.starsolo_runs
        trimmed = self._data.trimmed_info
        if not runs and not trimmed:
            return

        jobs: list[tuple[str, str, str]] = []  # (kind, group, key-or-name)
        for group, run in runs.items():
            base = f"{run['group_prefix']}processed/starsolo/{run['run_dir']}/"
            wanted = [t.format(sample=group) for t in STARSOLO_TEXT_FILES]
            if self.ctx.starsolo_deep_checks:
                wanted.append(STARSOLO_PER_CELL_FILE.format(sample=group))
            for rel in wanted:
                if rel in run["files"]:
                    jobs.append(("text", group, base + rel))
        for group, info in trimmed.items():
            for stem in trimmed_stems(info["files"]):
                for name in (
                    stem + TRIMMED_R1_SUFFIX,
                    stem + TRIMMED_R2_SUFFIX,
                    stem + "_unmatched.cram",
                ):
                    if name + "-metadata.json" in info["files"]:
                        jobs.append(("count", group, name))
                for name in (stem + "_trimmer-stats.csv",):
                    if name in info["files"]:
                        jobs.append(("stats", group, name))
                for name in (
                    stem + "_S1_L001_R1_001.csv",
                    stem + "_S1_L001_R2_001.csv",
                ):
                    if name in info["files"]:
                        jobs.append(("q30", group, name))
                jobs.append(("raw", group, stem + ".cram"))

        total = len(jobs)
        if total >= METADATA_DOWNLOAD_PROGRESS_INTERVAL:
            print(f"Reading {total} STARsolo/trimmed stats file(s)...")

        def work(job: tuple[str, str, str]) -> None:
            kind, group, target = job
            if kind == "text":
                run = runs[group]
                base = f"{run['group_prefix']}processed/starsolo/{run['run_dir']}/"
                rel = target[len(base) :]
                text, why = self._read_s3_text(target)
                per_cell = STARSOLO_PER_CELL_FILE.format(sample=group)
                with self._metadata_lock:
                    if text is None:
                        run["unreadable"][rel] = why
                    elif rel == per_cell:
                        run["per_cell_rows"] = count_csv_rows(text)
                    else:
                        run["texts"][rel] = text
                return
            info = trimmed[group]
            folder = f"{info['group_prefix']}trimmed/"
            if kind == "count":
                count = self._read_sidecar_count(f"{folder}{target}-metadata.json")
                if count is not None:
                    with self._metadata_lock:
                        info["read_counts"][target] = count
            elif kind == "raw":
                count = self._read_sidecar_count(
                    f"{info['group_prefix']}raw/{target}-metadata.json"
                )
                if count is not None:
                    with self._metadata_lock:
                        info["raw_read_counts"][target] = count
            elif kind == "stats":
                text, _why = self._read_s3_text(folder + target)
                parsed = parse_trimmer_stats(text) if text else None
                if parsed:
                    with self._metadata_lock:
                        info["trimmer_stats"][target[: -len("_trimmer-stats.csv")]] = (
                            parsed
                        )
            elif kind == "q30":
                text, _why = self._read_s3_text(folder + target)
                q30 = parse_stats_q30(text) if text else None
                if q30 is not None:
                    with self._metadata_lock:
                        info["q30"][f"{group}/trimmed/{target}"] = q30

        if jobs:
            with ThreadPoolExecutor(
                max_workers=min(STARSOLO_READ_MAX_WORKERS, total)
            ) as executor:
                list(executor.map(work, jobs))

        # Second round: which FASTQs did STAR read, and where are their sidecars?
        located: list[tuple[str, str]] = []
        for group, run in runs.items():
            text = run["texts"].get("star/resolved_run.txt")
            if text is None:
                continue
            resolved = parse_resolved_run(text)
            if group in trimmed:
                trimmed[group]["star_inputs"] = (
                    resolved["r1_files"] + resolved["r2_files"]
                )
            located.extend((group, name) for name in resolved["r1_files"])
        if located:
            raw_keys = set(self._data.all_raw_files)
            children: dict[str, list[str]] = {}

            def locate(item: tuple[str, str]) -> None:
                group, name = item
                hit = self._locate_starsolo_input(group, name, raw_keys, children)
                with self._metadata_lock:
                    runs[group]["inputs"][name] = hit

            with ThreadPoolExecutor(
                max_workers=min(STARSOLO_READ_MAX_WORKERS, len(located))
            ) as executor:
                list(executor.map(locate, located))

    def _locate_starsolo_input(
        self,
        group: str,
        name: str,
        raw_keys: set[str],
        children: dict[str, list[str]],
    ) -> dict[str, Any]:
        """Find the sidecar of one FASTQ that STAR read; runs in a worker thread.

        Looks in the group's own trimmed/ and raw/ first, then in the same group
        folder under each search root. A root with one path segment is a project
        and is expanded to its orders; a deeper root is taken as an order.
        """
        run = self._data.starsolo_runs[group]
        group_prefix = run["group_prefix"]
        subs = (
            [self.ctx.read_count_source]
            if self.ctx.read_count_source
            else ["trimmed", "raw"]
        )
        sidecar = f"{name}-metadata.json"
        trimmed_files = self._data.trimmed_info.get(group, {}).get("files")
        s3_mode = self.ctx.data_source == "s3"
        for sub in subs:
            key = f"{group_prefix}{sub}/{sidecar}"
            if s3_mode:
                # Listings are in hand, so do not issue a GET that must fail.
                if sub == "trimmed" and sidecar not in (trimmed_files or {}):
                    continue
                if sub == "raw" and key not in raw_keys:
                    continue
            count = self._read_sidecar_count(key)
            if count is not None:
                return {
                    "read_count": count,
                    "location": f"s3://{self.bucket}/{group_prefix}{sub}",
                }

        own_order = f"s3://{self.bucket}/{group_prefix}".rstrip("/").rsplit("/", 1)[0]
        for root in self.ctx.starsolo_input_search_roots:
            bucket, _, prefix = root[len("s3://") :].partition("/")
            prefix = prefix.strip("/")
            if prefix.count("/") >= 1 or not prefix:
                candidates = [f"{prefix}/" if prefix else ""]
            else:
                with self._metadata_lock:
                    cached = children.get(root)
                if cached is None:
                    # Listed outside the lock so the other locate workers are not
                    # held up by this round trip; two workers racing here list
                    # the same thing once each, and the first write wins.
                    warning = None
                    try:
                        listing = self.s3.list_objects(
                            Bucket=bucket, Prefix=f"{prefix}/", Delimiter="/"
                        )
                        found = [e["Prefix"] for e in listing.get("CommonPrefixes", [])]
                    except Exception as exc:  # noqa: BLE001
                        found = []
                        warning = (
                            f"SEARCH ROOT UNLISTABLE {root} "
                            f"({type(exc).__name__}: {exc})"
                        )
                    with self._metadata_lock:
                        if root not in children:
                            children[root] = found
                            if warning:
                                self._data.gathering_warnings.append(warning)
                        cached = children[root]
                candidates = list(cached)
            for candidate in candidates:
                if f"s3://{bucket}/{candidate}".rstrip("/") == own_order:
                    continue
                for sub in subs:
                    count = self._read_sidecar_count(
                        f"{candidate}{group}/{sub}/{sidecar}", bucket
                    )
                    if count is not None:
                        return {
                            "read_count": count,
                            "location": f"s3://{bucket}/{candidate}{group}/{sub}",
                        }
        return {"read_count": None, "location": None}

    # ------------------------------------------------------------------
    # S3 mode — order-level merged trimmers (10x)
    # ------------------------------------------------------------------

    def _gather_order_level_merged_trimmers(self) -> None:
        o = self.ctx.listing_prefix
        for page in self.paginator.paginate(Bucket=self.bucket, Prefix=o):
            for obj in page.get("Contents", []):
                key = obj["Key"]
                if not key.startswith(o) or key[len(o) :].count("/") != 0:
                    continue
                name = key.split("/")[-1]
                if (
                    "merged_trimmer-failure_codes.csv" in name
                    or "merged_trimmer-failure-codes.csv" in name
                    or "merged_trimmer-stats.csv" in name
                ):
                    ingest_merged_trimmer_from_s3(
                        self.bucket,
                        key,
                        self._data.merged_wafer_stats,
                        self.s3,
                    )

    # ------------------------------------------------------------------
    # Sublibrary Q30 stats (PCT_PF_Q30_bases)
    # ------------------------------------------------------------------

    def _is_sublibrary_stats_csv(self, key: str) -> bool:
        """Return True for aggregate sublibrary stats CSVs (PCT_PF_Q30_bases source)."""
        name = key.split("/")[-1]
        if not name.endswith(".csv"):
            return False
        if _is_merged_trimmer_file(key):
            return False
        # SeaHub per-well artifacts (".csv" / "_fail.csv", with or without the
        # ".trim" infix) are single-well trimmer output, never sublibrary
        # aggregates, and carry no PCT_PF_Q30_bases.  Compliant names happened to
        # be excluded by the hash_oligo check below, but that only holds for
        # sublibraries whose type token contains "hash_oligo".
        if self.raw_assay == "seahub_sci" and seahub_stem_and_family(name) is not None:
            return False
        if re.search("hash_oligo", name):
            return False
        excluded = (
            "_trimmer-stats.csv",
            "_trimmer-failure_codes.csv",
            "-trimmer-failure-codes.csv",
            "_unmatched.csv",
            "_S1_L001_R1_001.csv",
            "_S1_L001_R2_001.csv",
            "_stats.csv",
            "-stats.csv",
            ".failure_codes.csv",
            ".trimmer_stats.csv",
        )
        if any(name.endswith(suf) for suf in excluded):
            return False
        return parse_raw_filename(key, self.raw_assay) is not None

    def _read_pct_q30_from_s3(self, key: str) -> None:
        """Fetch one sublibrary stats CSV and record its PCT_PF_Q30_bases value."""
        filename = key.split("/")[-1]
        try:
            with self._s3_fs.open(f"{self.bucket}/{key}", "r") as fobj:
                value = parse_pct_pf_q30_from_lines(fobj)
        except Exception as exc:
            if self.raw_assay not in _RAW_ASSAYS_SKIP_PCT_Q30_ERRORS:
                with self._pct_q30_lock:
                    self._data.gathering_errors.append(
                        f"PCT_Q30 read failed for {filename}: {exc}"
                    )
            return

        with self._pct_q30_lock:
            if value is None:
                self._data.gathering_warnings.append(
                    f"PCT_PF_Q30_bases missing in {filename}"
                )
            else:
                self._data.pct_q30_values[filename] = value

    def _gather_pct_q30(self) -> None:
        """Stream sublibrary stats CSVs from S3 and populate pct_q30_values."""
        if self.sequencing_type == "Illumina":
            # PCT_PF_Q30_bases lives in the Ultima trimmer's aggregate stats CSV,
            # which an Illumina delivery does not ship. Warn rather than return
            # silently: cell 2 writes warnings into {order}_errors.txt, and a
            # run that skipped a check must not leave a clean error log.
            self._data.gathering_warnings.append(
                "Q30 SKIPPED: Illumina deliveries carry no aggregate stats CSV "
                "(PCT_PF_Q30_bases); sublibrary Q30 validation did not run"
            )
            return
        keys = [
            key
            for key in self._data.all_raw_files
            if self._is_sublibrary_stats_csv(key)
        ]
        if not keys:
            return

        total = len(keys)
        if total == 1:
            self._read_pct_q30_from_s3(keys[0])
            return

        if total >= PCT_Q30_READ_PROGRESS_INTERVAL:
            print(f"Reading {total} sublibrary stats CSV(s) for PCT_PF_Q30_bases...")

        workers = min(PCT_Q30_READ_MAX_WORKERS, total)
        with ThreadPoolExecutor(max_workers=workers) as executor:
            futures = [executor.submit(self._read_pct_q30_from_s3, key) for key in keys]
            for completed, future in enumerate(as_completed(futures), start=1):
                future.result()
                if total >= PCT_Q30_READ_PROGRESS_INTERVAL and (
                    completed % PCT_Q30_READ_PROGRESS_INTERVAL == 0
                    or completed == total
                ):
                    print(f"  read {completed}/{total} sublibrary stats CSV(s) for Q30")

    # ------------------------------------------------------------------
    # S3 helpers — file downloads
    # ------------------------------------------------------------------

    def _download_metadata_json(self, rf: str) -> str:
        """Read one metadata sidecar. Runs in a worker thread.

        Returns why it failed, or "" -- it does not raise. seahub_sci put 864 of
        these through the pool, and one truncated or non-JSON sidecar would
        otherwise abort the gather and lose every other file with it. A sidecar
        that cannot be read leaves the well without a read count, which is the
        same state a missing one leaves it in and which downstream already
        handles; the caller collapses the failures into one warning so the gap
        is not silent.
        """
        with tempfile.NamedTemporaryFile(
            mode="w+b", delete=False, suffix=".json"
        ) as tf:
            local = tf.name
        try:
            self.s3.download_file(self.bucket, rf, local)
            with open(local) as fh:
                metadata = json.load(fh)
            if not isinstance(metadata, dict):
                return f"expected a JSON object, got {type(metadata).__name__}"
            reported_filename = str(metadata.get("filename", ""))
            actual_filename = self._canonical_metadata_filename(
                source_key=rf,
                reported_filename=reported_filename,
            )
            metadata["__actual_filename"] = actual_filename
            metadata["__reported_filename"] = reported_filename
            metadata["__source_key"] = rf
            with self._metadata_lock:
                self._data.read_metadata[actual_filename] = metadata
            return ""
        except Exception as exc:  # noqa: BLE001 - unreadable is unreadable
            return f"{type(exc).__name__}: {exc}"
        finally:
            Path(local).unlink(missing_ok=True)

    def _canonical_metadata_filename(
        self, *, source_key: str, reported_filename: str
    ) -> str:
        """Choose a stable metadata key derived from actual S3 object location.

        If the payload reports an s3 URI in ``filename``, keep that shape by
        using ``s3://{bucket}/{source_key}``. Otherwise, use basename form to
        preserve behavior for local/test-style metadata payloads.
        """
        data_key = (
            source_key[: -len("-metadata.json")]
            if source_key.endswith("-metadata.json")
            else source_key
        )
        if reported_filename.startswith("s3://"):
            return f"s3://{self.bucket}/{data_key}"
        return data_key.split("/")[-1]

    def _download_trimmer_failure_codes(self, rf: str) -> None:
        storage_key, run_id = trimmer_failure_storage_key(rf)
        group_key = trimmer_group_storage_key(rf)
        if run_id is not None:
            self._data.exp_to_run_map[run_id] = run_id
            self._data.exp_to_run_map[group_key] = run_id
        with tempfile.NamedTemporaryFile(mode="w+b", delete=False, suffix=".csv") as tf:
            local = tf.name
        try:
            self.s3.download_file(self.bucket, rf, local)
            grab_trimmer_stats(self._data.trimmer_failure_stats, storage_key, local)
            grab_trimmer_stats(self._data.group_failure_stats, group_key, local)
            if run_id is not None:
                rsq_metrics = grab_trimmer_failure_codes_wafer_metrics(local)
                if rsq_metrics:
                    merge_partial_wafer_stats(
                        self._data.merged_wafer_stats, run_id, rsq_metrics
                    )
        finally:
            Path(local).unlink(missing_ok=True)

    def _download_seahub_trim_fail_batch(self, keys: list[str]) -> None:
        """Fetch the per-well SeaHub trim failure CSVs, then fold them in.

        Handles both ``*.trim_fail.csv`` (SOP) and ``*_fail.csv`` (the same
        artifact without the ``.trim`` infix); without the second form, uploads
        that dropped the infix rendered as blank wafer rows.

        SeaHub uploads start from RSQ-passing reads and carry no merged
        trimmer files, so no wafer-level RSQ/TT metrics are derived here; the
        per-well, per-modality trimmer-fail fractions flow into
        ``trimmer_failure_stats`` (keyed by wafer) and ``group_failure_stats``
        (keyed by ExperimentID/sublibrary) for the histograms and the wafer
        sample-level summary via ``build_wafer_failure_stats``.

        There is one of these per well, so fetching them inside the walk meant
        336 sequential round-trips on REF3 and 864 on GENE7 -- while the
        ``.cram-metadata.json`` sidecars sitting beside them went through a
        16-worker pool. They use the same pool now.

        Downloading and parsing happen in the pool; *applying* happens here, in
        listing order. That is what makes the concurrency free of locks: the
        three structures these feed are appended to, so a parallel apply would
        both race and reorder the distributions run to run. The workers touch
        nothing shared -- each returns its blocks and its own warnings, and this
        loop merges them in the order the listing gave, so the output is
        identical to the serial version rather than merely equivalent.
        """
        if not keys:
            return

        total = len(keys)
        if total == 1:
            results = [self._fetch_seahub_trim_fail(keys[0])]
        else:
            if total >= METADATA_DOWNLOAD_PROGRESS_INTERVAL:
                print(f"Downloading {total} per-well trim failure CSV(s)...")
            workers = min(TRIM_FAIL_DOWNLOAD_MAX_WORKERS, total)
            with ThreadPoolExecutor(max_workers=workers) as executor:
                futures = [
                    executor.submit(self._fetch_seahub_trim_fail, rf) for rf in keys
                ]
                results = []
                # In submission order, not as_completed: the apply below has to
                # be ordered anyway, and this makes which failure surfaces first
                # deterministic too.
                for done, future in enumerate(futures, start=1):
                    results.append(future.result())
                    if total >= METADATA_DOWNLOAD_PROGRESS_INTERVAL and (
                        done % METADATA_DOWNLOAD_PROGRESS_INTERVAL == 0 or done == total
                    ):
                        print(f"  read {done}/{total} trim failure CSV(s)")

        unreadable: list[tuple[str, str]] = []
        schema_mismatch: list[tuple[str, str]] = []
        for rf, blocks, warnings, schema_error, error in results:
            if error:
                unreadable.append((rf, error))
                continue
            if schema_error:
                schema_mismatch.append((rf, schema_error))
                continue
            self._apply_seahub_trim_fail(rf, blocks, warnings)
        self._append_unreadable_warning(
            unreadable,
            "TRIM FAIL UNREADABLE",
            "their wells contribute no trimmer-fail counts and reconcile as "
            "metadata_unavailable",
        )
        self._append_unreadable_warning(
            schema_mismatch,
            "TRIM FAIL SCHEMA MISMATCH",
            "their wells contribute no trimmer-fail counts and reconcile as "
            "metadata_unavailable",
        )
        keys.clear()

    def _append_unreadable_warning(
        self, failures: list[tuple[str, str]], label: str, consequence: str
    ) -> None:
        """Report objects that could not be read, once, with two examples.

        Collapsed for the same reason the SOP summary is: there is one of these
        per well, so a whole-upload problem would otherwise write a line per
        well and bury everything else.
        """
        if not failures:
            return
        examples = "; ".join(f"{key} ({why})" for key, why in failures[:2])
        if len(failures) > 2:
            examples += f"; and {len(failures) - 2} more"
        self._data.gathering_warnings.append(
            f"{label}: {len(failures)} object(s) could not be read, so "
            f"{consequence}: {examples}"
        )

    def _fetch_seahub_trim_fail(
        self, rf: str
    ) -> tuple[str, list[dict], list[str], str, str]:
        """Download and parse one trim failure CSV. Runs in a worker thread.

        Deliberately touches no gatherer state: it returns what it parsed, its
        own warnings, and why it failed if it did, for the caller to merge in
        order. ``schema_error`` is separate from the download/parse ``error``
        that follows it, because the two collapse into different warnings: one
        names an object that could not be read, the other names a header the
        trimmer renamed -- and the second is a fact about the whole upload, not
        about one file, so it must not repeat once per well.

        A failure is returned rather than raised. There is one of these per
        well, so on GENE7 an empty or half-written CSV -- what an interrupted
        upload leaves -- would otherwise abort the gather and lose the 863 that
        were fine. The well then has no trimmer counts, which the reconciliation
        already reports as ``metadata_unavailable``; the collapsed warning the
        caller emits is what keeps the thinner histogram from being silent.
        """
        warnings: list[str] = []
        with tempfile.NamedTemporaryFile(mode="w+b", delete=False, suffix=".csv") as tf:
            local = tf.name
        try:
            self.s3.download_file(self.bucket, rf, local)
            # Parsed once, applied twice. Calling the combined helper for each
            # distribution read_csv'd the same file twice, on an upload that has
            # one of these per well.
            blocks = parse_seahub_trim_fail_csv(local, warnings=warnings)
            if blocks is None:
                return rf, [], warnings, "missing required column(s)", ""
            return rf, blocks, warnings, "", ""
        except Exception as exc:  # noqa: BLE001 - unreadable is unreadable
            return rf, [], warnings, "", f"{type(exc).__name__}: {exc}"
        finally:
            Path(local).unlink(missing_ok=True)

    def _apply_seahub_trim_fail(
        self, rf: str, blocks: list[dict], warnings: list[str]
    ) -> None:
        """Fold one parsed CSV into both distributions. Single-threaded."""
        storage_key, run_id = seahub_trimmer_failure_storage_key(rf)
        group_key = seahub_trimmer_group_storage_key(rf)
        if run_id is not None:
            self._data.exp_to_run_map[run_id] = run_id
        self._data.gathering_warnings.extend(warnings)
        apply_seahub_trim_fail_blocks(
            blocks,
            self._data.trimmer_failure_stats,
            storage_key,
            fail_counts=self._data.seahub_fail_counts,
            # Qualified by folder. On the bare stem, two wells in different
            # sublibrary folders that happen to share one would have merged
            # their per-format counts, and the reconciliation reads this to
            # decide whether the trimmer saw the whole delivered file.
            # index_trimmed_upload computes TrimmedEntry.raw_dir the same way,
            # which is what the lookup uses.
            stem_key=("/".join(rf.split("/")[:-1]), seahub_file_stem(rf)),
        )
        apply_seahub_trim_fail_blocks(blocks, self._data.group_failure_stats, group_key)


def _is_merged_trimmer_file(rf: str) -> bool:
    name = rf.split("/")[-1]
    return (
        "merged_trimmer-failure_codes.csv" in name
        or "merged_trimmer-failure-codes.csv" in name
        or "_merged_trimmer-failure_codes.csv" in name
        or "_merged_trimmer-failure-codes.csv" in name
        or "merged_trimmer-stats.csv" in name
        or "_merged_trimmer-stats.csv" in name
    )


def gather_qa_data(ctx: QARunContext, s3_client: Any) -> QAGatheredData:
    """
    Gather all QA data from S3 or manifest.

    Main entry point: pass a resolved ``QARunContext`` and an S3 client,
    receive a ``QAGatheredData`` with all file listings, metadata, and
    trimmer statistics ready for downstream validation cells.
    """
    return QADataGatherer(ctx, s3_client).gather()
