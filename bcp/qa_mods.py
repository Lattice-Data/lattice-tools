"""
QA parsing helpers. Constants live in qa_constants; re-exported here for backward compatibility.
"""

from __future__ import annotations

import copy
import json
import re
import tempfile
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal
from urllib.parse import urlparse

import pandas as pd

from qa_starsolo import (
    normalize_processed_pipeline,
    normalize_read_count_source,
    normalize_search_roots,
)
from qa_constants import (
    ALLOWED_RAW_ASSAYS,
    ALLOWED_SEQUENCING_TYPES,
    ILLUMINA_FASTQ_RE,
    ILLUMINA_PLANNED_READ_MAP,
    ILLUMINA_RAW_ASSAYS,
    METRICS_SUMMARY_LIBRARY_TYPES,
    METRICS_SUMMARY_READ_METRICS,
    METRICS_SUMMARY_READS_ANALYZED,
    METRICS_SUMMARY_READS_SKIPPED,
    METRICS_SUMMARY_READS_TOTAL,
    SEAHUB_BARE_SUFFIXES,
    SEAHUB_STEM_NO_TYPE_RE,
    SEAHUB_STEM_RE,
    SEAHUB_TRIM_SUFFIXES,
    WEB_SUMMARY_ALERT_TABS,
    WEB_SUMMARY_SAMPLE_ALERT_TABS,
    cellranger_expected,
    cellranger_ignore,
    chemistries,
    is_valid_cellranger_run_dir_name,
    raw_expected,
    raw_optional,
    valid_assays,
)

__all__ = [
    "ALLOWED_RAW_ASSAYS",
    "ALLOWED_SEQUENCING_TYPES",
    "QARunContext",
    "cellranger_expected",
    "cellranger_ignore",
    "chemistries",
    "ingest_merged_trimmer_from_s3",
    "is_order_level_processed_folder",
    "is_trimmer_stats_basename",
    "is_valid_cellranger_run_dir_name",
    "normalize_raw_assay",
    "normalize_sequencing_type",
    "parse_planned_reads",
    "raw_expected",
    "raw_optional",
    "resolve_qa_run_context",
    "valid_assays",
    "parse_met_summ",
    "parse_web_summ",
    "merge_web_summary_reports",
    "grab_trimmer_stats",
    "parse_raw_filename",
    "load_files_from_manifest",
    "extract_run_id_from_trimmer_filename",
    "extract_run_id_from_merged_trimmer_path",
    "trimmer_failure_storage_key",
    "trimmer_group_storage_key",
    "resolve_wafer_run_id",
    "grab_merged_trimmer_stats",
    "grab_merged_trimmer_q30",
    "PCT_PF_Q30_METRIC",
    "parse_pct_pf_q30_from_text",
    "grab_trimmer_failure_codes_wafer_metrics",
    "parse_seahub_raw_path",
    "seahub_file_stem",
    "seahub_stem_and_family",
    "seahub_trimmer_failure_storage_key",
    "seahub_trimmer_group_storage_key",
    "parse_seahub_trim_fail_csv",
    "apply_seahub_trim_fail_blocks",
    "is_s3_folder_marker",
    "merge_partial_wafer_stats",
    "finalize_merged_wafer_stats",
    "parse_scale_workflow_info",
    "parse_scale_samples_csv",
    "extract_read_indicator",
    "make_read_partner",
]


_READ_INDICATOR_RE = re.compile(r"_(R[123]|I[12])_\d+\.(?:fastq\.gz|cram)$")


def extract_read_indicator(filename: str) -> str | None:
    """Extract the Illumina read indicator (R1, R2, I1, I2, R3) from the
    tail of a filename, ignoring any R1/R2 that may appear in the group ID.

    Returns None if the filename has no standard read indicator suffix.
    """
    m = _READ_INDICATOR_RE.search(filename)
    return m.group(1) if m else None


def make_read_partner(filename: str, from_read: str, to_read: str) -> str:
    """Replace the Illumina read indicator at the tail of a filename.

    Only the anchored read indicator (before the final ``_NNN.fastq.gz``) is
    changed; any earlier ``_R1_`` / ``_R2_`` inside the group ID is preserved.
    """
    return _READ_INDICATOR_RE.sub(
        lambda m: m.group(0).replace(from_read, to_read),
        filename,
    )


# Trailing-suffix matcher for per-sublibrary trimmer-stats files. Mirrors the
# ``[_-]`` separator symmetry used by SCALE_AGGREGATE_FILE_RE so both
# ``_trimmer-stats.csv`` and ``-trimmer-stats.csv`` are recognised.
_TRIMMER_STATS_STRICT_RE = re.compile(r"[_-]trimmer-stats\.csv$")
# Truncated alias: explicit ``_trimmer-`` -> ``_`` substitution before
# ``stats.csv`` (likewise for ``-trimmer-`` / ``-stats.csv``). Excludes the
# canonical merged wafer-level filename ``merged_trimmer-stats.csv`` (handled
# separately) and intentionally rejects bare ``stats.csv`` with no separator.
_TRIMMER_STATS_TRUNCATED_RE = re.compile(r"[_-]stats\.csv$")


def is_trimmer_stats_basename(name: str, *, allow_truncated: bool = False) -> bool:
    """Return True for a per-sublibrary trimmer-stats filename.

    Strict mode (``allow_truncated=False``) accepts only the canonical
    ``..._trimmer-stats.csv`` / ``...-trimmer-stats.csv`` shape. With
    ``allow_truncated=True`` the helper additionally accepts the truncated
    alias ``..._stats.csv`` / ``...-stats.csv`` produced when the
    ``_trimmer-`` token is missing from the filename.

    The wafer-level merged file ``merged_trimmer-stats.csv`` is intentionally
    *not* matched here; that path is handled by the merged-trimmer helpers.
    """
    base = name.split("/")[-1]
    if base == "merged_trimmer-stats.csv":
        return False
    if _TRIMMER_STATS_STRICT_RE.search(base):
        return True
    if not allow_truncated:
        return False
    # Reject canonical merged wafer file even with the relaxed alias, and
    # require a non-empty basename body before ``[_-]stats.csv``.
    if base.startswith("merged_") or base.startswith("merged-"):
        return False
    return bool(_TRIMMER_STATS_TRUNCATED_RE.search(base))


def normalize_raw_assay(value: str | None) -> str:
    """
    Strip whitespace, fix common casing for 10x assays, and validate against ALLOWED_RAW_ASSAYS.

    Raises:
        ValueError: if missing or not a supported raw assay type.
    """
    if value is None or not str(value).strip():
        raise ValueError(
            "ERROR: raw_assay is not specified. "
            "Set it to one of: '10x', '10x_cram', '10x_viral_ORF', 'sci_jumbo', 'sci_plex', 'scale', 'seahub_sci'."
        )
    s = str(value).strip()
    lower = s.lower()
    if lower == "10x":
        s = "10x"
    elif lower == "10x_viral_orf":
        s = "10x_viral_ORF"
    if s not in ALLOWED_RAW_ASSAYS:
        raise ValueError(
            f"HUGE ERROR: raw_assay='{s}' is not recognized. "
            "Update the parameter to one of: "
            "'10x', '10x_cram', '10x_viral_ORF', 'sci_jumbo', 'sci_plex', 'scale', 'seahub_sci'."
        )
    return s


def is_order_level_processed_folder(
    order_listing_prefix: str, group_prefix: str
) -> bool:
    """
    True if ``group_prefix`` is an immediate child of ``order_listing_prefix`` named
    ``processed/`` — i.e. ``{proj}/{order}/processed/`` rather than
    ``{proj}/{order}/{sample_group}/processed/``.

    Only this case is skipped with a warning; other top-level names still go through
    normal raw/processed checks.
    """
    if not order_listing_prefix or not group_prefix.startswith(order_listing_prefix):
        return False
    name = group_prefix[len(order_listing_prefix) :].rstrip("/")
    if not name or "/" in name:
        return False
    return name.lower() == "processed"


def _split_s3_uri(uri: str) -> tuple[str | None, str]:
    """Return (bucket, key) for s3:// URIs; else (None, uri as key)."""
    u = str(uri).strip()
    if not u.startswith("s3://"):
        return None, u
    rest = u[5:]
    if "/" not in rest:
        return rest, ""
    bucket, key = rest.split("/", 1)
    return bucket or None, key


def _manifest_keys_and_buckets(
    manifest_path: str,
    delimiter: str,
    s3_column: int,
    has_header: bool,
) -> tuple[list[str], frozenset[str]]:
    """Read the manifest column once and return its S3 keys and distinct buckets."""
    df = pd.read_csv(manifest_path, sep=delimiter, header=0 if has_header else None)
    keys: list[str] = []
    buckets: set[str] = set()
    for cell in df.iloc[:, s3_column]:
        if cell is None or (isinstance(cell, float) and pd.isna(cell)):
            continue
        b, key = _split_s3_uri(str(cell).strip())
        if b:
            buckets.add(b)
        if key:
            keys.append(key)
    return keys, frozenset(buckets)


def _seahub_experiment_from_keys(keys: list[str]) -> str:
    """The single ExperimentID a SeaHub manifest describes, or ``""`` if none parse.

    The ExperimentID is a folder in the key, so the manifest already carries it and
    the notebook need not repeat it. Two distinct values mean the manifest mixes
    experiments, which is raised here rather than left to the per-object check: QA
    writes one ``{order}_*`` output set and filters the vendor index to one
    ExperimentID, so there is no run that could serve both.
    """
    found = {
        info["experiment_id"]
        for info in (parse_seahub_raw_path(key) for key in keys)
        if info is not None
    }
    if len(found) > 1:
        raise ValueError(
            f"Manifest mixes SeaHub ExperimentIDs {sorted(found)}; expected one. "
            "QA runs against a single ExperimentID — split the manifest, or set "
            "`order` to the one being checked."
        )
    return next(iter(found), "")


@dataclass(frozen=True)
class QARunContext:
    """Resolved QA run identity: S3 bucket, listing prefix, output file stem, normalized assay."""

    data_source: Literal["s3", "manifest"]
    raw_assay: str
    bucket: str
    provider: str
    proj: str
    order: str
    output_label: str
    listing_prefix: str
    manifest_path: str = ""
    manifest_delimiter: str = "\t"
    manifest_s3_column: int = 0
    manifest_has_header: bool = False
    # Opt-in alias for collaborator-generated *_stats.csv files that should
    # have been named *_trimmer-stats.csv. Off by default; see
    # ``is_trimmer_stats_basename`` for the matching rule.
    allow_truncated_stats_name: bool = False
    # Sequencing platform the delivery came off. "Ultima" is every assay's
    # historical shape; "Illumina" is 10x-only and changes which raw files are
    # expected (see the ILLUMINA_* constants in qa_constants).
    sequencing_type: str = "Ultima"
    # STARsolo routing (see qa_starsolo). "" means auto: validate whichever of
    # cellranger/ or starsolo/ a group has, and stop if it has both.
    processed_pipeline: str = ""
    # Where STAR's input FASTQs are looked up: "" (trimmed/ then raw/),
    # "trimmed" or "raw".
    read_count_source: str = ""
    # s3:// order or project prefixes searched for input FASTQs that STAR pooled
    # from another order. Empty means only the group's own folders are searched.
    starsolo_input_search_roots: tuple[str, ...] = ()
    # Off by default: reads every per-cell CSV (megabytes per group). The matrix
    # integrity checks are meant to live behind the same switch once built.
    starsolo_deep_checks: bool = False


def normalize_sequencing_type(value: str | None) -> str:
    """
    Strip whitespace, fix casing, and validate against ALLOWED_SEQUENCING_TYPES.

    Mirrors ``normalize_raw_assay``: the sequencing platform is a notebook
    parameter typed by hand, so a typo must fail loudly at context resolution
    rather than silently selecting the Ultima path.

    Raises:
        ValueError: if missing or not a supported sequencing type.
    """
    if value is None or not str(value).strip():
        raise ValueError(
            "ERROR: sequencing_type is not specified. "
            "Set it to one of: 'Ultima', 'Illumina'."
        )
    s = str(value).strip()
    lower = s.lower()
    if lower == "ultima":
        s = "Ultima"
    elif lower == "illumina":
        s = "Illumina"
    if s not in ALLOWED_SEQUENCING_TYPES:
        raise ValueError(
            f"HUGE ERROR: sequencing_type='{s}' is not recognized. "
            "Update the parameter to one of: 'Ultima', 'Illumina'."
        )
    return s


def parse_planned_reads(xml_text: str) -> list[str] | None:
    """
    Read the planned read tokens out of an Illumina ``RunParameters.xml``.

    The file carries, e.g.::

        <PlannedReads>
          <Read ReadName="Read1" Cycles="151" />
          <Read ReadName="Index1" Cycles="10" />
          <Read ReadName="Index2" Cycles="10" />
          <Read ReadName="Read2" Cycles="151" />
        </PlannedReads>

    Returns the fastq-filename tokens in document order (``["R1", "I1", "I2",
    "R2"]`` above), which is what says how many fastqs each library should
    have. A ``ReadName`` outside ``ILLUMINA_PLANNED_READ_MAP`` is skipped
    rather than rejected: an unfamiliar planned read is not a reason to fail a
    delivery.

    Returns ``None`` when the XML will not parse or carries no ``PlannedReads``,
    so the caller can record a warning and fall back to
    ``ILLUMINA_DEFAULT_PLANNED_READS`` (all four read types), instead of
    crashing a whole run over one unreadable sidecar.
    """
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return None

    # Not always at a fixed depth, so search rather than index.
    planned = root.find(".//PlannedReads")
    if planned is None:
        return None

    reads: list[str] = []
    for read in planned.findall("Read"):
        token = ILLUMINA_PLANNED_READ_MAP.get(read.get("ReadName", ""))
        if token is not None and token not in reads:
            reads.append(token)
    return reads or None


def resolve_qa_run_context(
    *,
    data_source: str,
    raw_assay: str,
    s3_path: str = "",
    provider: str = "",
    proj: str = "",
    order: str = "",
    run_label: str = "",
    manifest_path: str = "",
    manifest_delimiter: str = "\t",
    manifest_s3_column: int = 0,
    manifest_has_header: bool = False,
    allow_truncated_stats_name: bool = False,
    sequencing_type: str = "Ultima",
    processed_pipeline: str | None = None,
    read_count_source: str | None = None,
    starsolo_input_search_roots: Any = None,
    starsolo_deep_checks: bool = False,
) -> QARunContext:
    """
    Validate notebook parameters and return a single context for gathering and output paths.

    * **s3** mode: require either ``s3://czi-*/proj/order`` or ``provider`` + ``proj`` + ``order``.
      Output files use ``run_label`` if set, else ``order``.
      For SeaHub lab uploads (``seahub_sci``), use ``provider`` = the lab name,
      ``proj`` = ``{lab}-seahub-bcp``, ``order`` = ExperimentID (e.g. ``REF3``),
      or ``s3_path`` = ``s3://czi-{lab}/{lab}-seahub-bcp/REF3``.
    * **manifest** mode: require ``manifest_path`` and non-empty ``run_label`` for output names.
      ``bucket`` is inferred from ``s3://czi-*`` URIs in the manifest column (single bucket).
      For ``seahub_sci``, ``order`` (the ExperimentID) is taken from the argument if given,
      else read off the manifest keys; a manifest mixing two ExperimentIDs is an error.

    Set ``allow_truncated_stats_name=True`` to accept files ending in
    ``_stats.csv`` as aliases of ``_trimmer-stats.csv`` for completeness
    checks (use only when collaborator uploads have the truncated naming).
    """
    ds = str(data_source).strip().lower()
    if ds not in ("s3", "manifest"):
        raise ValueError(
            f"Invalid data_source: {data_source!r}. Must be 'manifest' or 's3'."
        )

    assay = normalize_raw_assay(raw_assay)
    seq_type = normalize_sequencing_type(sequencing_type)
    starsolo_options = {
        "processed_pipeline": normalize_processed_pipeline(processed_pipeline),
        "read_count_source": normalize_read_count_source(read_count_source),
        "starsolo_input_search_roots": normalize_search_roots(
            starsolo_input_search_roots
        ),
        "starsolo_deep_checks": bool(starsolo_deep_checks),
    }
    if seq_type == "Illumina" and assay not in ILLUMINA_RAW_ASSAYS:
        raise ValueError(
            f"sequencing_type='Illumina' is only supported for raw_assay in "
            f"{sorted(ILLUMINA_RAW_ASSAYS)}, got {assay!r}. Every other assay's "
            "expected-file set describes an Ultima delivery."
        )

    if ds == "manifest":
        mp = str(manifest_path).strip()
        if not mp:
            raise ValueError("manifest mode requires a non-empty manifest_path.")
        rl = str(run_label).strip()
        if not rl:
            raise ValueError(
                "manifest mode requires run_label (used for output files, e.g. *_errors.txt)."
            )
        keys, buckets = _manifest_keys_and_buckets(
            mp, manifest_delimiter, manifest_s3_column, manifest_has_header
        )
        if not buckets:
            raise ValueError(
                "No s3:// URIs with a bucket found in the manifest column; cannot infer bucket."
            )
        if len(buckets) > 1:
            raise ValueError(
                f"Manifest lists multiple S3 buckets {sorted(buckets)}; expected a single bucket."
            )
        bucket = next(iter(buckets))
        if not bucket.startswith("czi-"):
            raise ValueError(f"Invalid bucket in manifest (expected czi-*): {bucket!r}")
        provider_name = bucket[len("czi-") :]
        # An explicit `order` wins; otherwise a SeaHub manifest names its own
        # ExperimentID in every key. Returning "" here, as this branch once did,
        # reached the cross-experiment check as the *expected* value and made it
        # true for every object, and disabled the vendor index's experiment filter.
        manifest_order = str(order).strip()
        if not manifest_order and assay == "seahub_sci":
            manifest_order = _seahub_experiment_from_keys(keys)
        return QARunContext(
            data_source="manifest",
            raw_assay=assay,
            bucket=bucket,
            provider=provider_name,
            proj="",
            order=manifest_order,
            output_label=rl,
            listing_prefix="",
            manifest_path=mp,
            manifest_delimiter=manifest_delimiter,
            manifest_s3_column=manifest_s3_column,
            manifest_has_header=manifest_has_header,
            allow_truncated_stats_name=bool(allow_truncated_stats_name),
            sequencing_type=seq_type,
            **starsolo_options,
        )

    # --- s3 ---
    sp = str(s3_path).strip()
    prov = str(provider).strip()
    p = str(proj).strip()
    ord_seg = str(order).strip()

    if sp:
        u = urlparse(sp)
        if u.scheme != "s3" or not u.netloc:
            raise ValueError(f"Invalid s3_path (expected s3://...): {sp}")
        bucket = u.netloc
        if not bucket.startswith("czi-"):
            raise ValueError(f"Invalid bucket in s3_path (expected czi-*): {bucket}")
        provider_name = bucket[len("czi-") :]
        parts = [x for x in u.path.split("/") if x]
        if len(parts) < 2:
            raise ValueError(f"S3 path must include proj + order segments: {sp}")
        p = parts[-2]
        ord_seg = parts[-1]
    else:
        if not prov or not p or not ord_seg:
            raise ValueError(
                "s3 mode: set s3_path, or set all of provider, proj, and order."
            )
        bucket = f"czi-{prov}"
        provider_name = prov

    out = str(run_label).strip() or ord_seg
    listing = f"{p}/{ord_seg}/"
    return QARunContext(
        data_source="s3",
        raw_assay=assay,
        bucket=bucket,
        provider=provider_name,
        proj=p,
        order=ord_seg,
        output_label=out,
        listing_prefix=listing,
        allow_truncated_stats_name=bool(allow_truncated_stats_name),
        sequencing_type=seq_type,
        **starsolo_options,
    )


def _read_counts_to_int(values):
    """
    Turn a column of read counts from metrics_summary.csv into int64.

    Depending on how Cell Ranger formatted the file, the column holds strings
    like "500,000,000", ints, or floats. Floats appear when every value in the
    column is a plain number and some are fractions (e.g. 0.92), so pandas
    types the whole column float64 and a count reads back as "500000000.0".
    Strip thousands separators from the text form, then let pd.to_numeric
    handle both integer and decimal spellings.
    """
    return pd.to_numeric(values.astype(str).str.replace(",", "")).astype("int64")


def parse_met_summ(f):
    """
    Pull total sequenced reads per library type out of a metrics_summary.csv.

    The count must be everything the sequencer delivered, since it is compared
    against ``read_count`` in the raw metadata.json sidecars. Cell Ranger
    reports that in two pieces, and which name carries the first piece depends
    on the version:

    - <= 10.0.0: ``Number of reads``
    - 10.1.0:    ``Number of reads analyzed`` (``Number of reads`` still exists,
      but only grouped by Physical library ID, and it excludes skipped reads)

    Either way ``Number of short reads skipped`` is a separate row that has to
    be added back. Selecting on metric name rather than on the pipeline version
    keeps this working for both layouts without the caller having to parse
    web_summary.html first.
    """
    df = pd.read_csv(f)
    if len(df) == 1:
        reads = _read_counts_to_int(df["Number of Reads"])
        report = {"GEX_reads": int(reads.iloc[0])}

        return report

    lib_reads = df[
        (df["Metric Name"].isin(METRICS_SUMMARY_READ_METRICS))
        & (df["Grouped By"] == "Fastq ID")
    ]
    metric_value_int = _read_counts_to_int(lib_reads["Metric Value"])

    report = {}
    for library_type, key in METRICS_SUMMARY_LIBRARY_TYPES.items():
        type_mask = lib_reads["Library Type"] == library_type
        if not type_mask.any():
            continue
        names = lib_reads["Metric Name"][type_mask]
        # Prefer the 10.1.0 name when a file carries both, so the analyzed reads
        # are not counted twice.
        total_name = (
            METRICS_SUMMARY_READS_ANALYZED
            if (names == METRICS_SUMMARY_READS_ANALYZED).any()
            else METRICS_SUMMARY_READS_TOTAL
        )
        keep = type_mask & names.isin([total_name, METRICS_SUMMARY_READS_SKIPPED])
        report[key] = int(metric_value_int[keep].sum())

    # GEX_reads is expected downstream even when no Gene Expression rows exist.
    report.setdefault("GEX_reads", 0)

    return report


def _tab_alerts(tab):
    """
    A web summary library tab's alerts list, or None if it is not a list of
    dicts. validate_processed_group spreads each alert into a row, so a
    non-dict item would raise there; None sends the tab to a CR WARNING.
    """
    alerts = tab.get("alerts") if isinstance(tab, dict) else None
    if isinstance(alerts, list) and all(isinstance(a, dict) for a in alerts):
        return alerts
    return None


def _parse_sample_alerts(data):
    """
    Collect sample-level alerts from a cellranger multi web summary's JSON.

    Returns one dict per entry of data["per_sample"]:
      sample           sample id ("" when the JSON gives none)
      alerts           alert dicts, each with its "modality" label added
      unreadable_tabs  tabs whose alerts could not be read: a known tab that
                       has data but no alerts list, or a tab QA does not know
    """
    samples = []
    for entry in data.get("per_sample") or []:
        sample_data = entry.get("data") or {}
        # 10.x keeps the id at data["id"]; 9.0.1 keeps it in header_info.
        sample_id = sample_data.get("id")
        if sample_id in (None, ""):
            sample_id = (sample_data.get("header_info") or {}).get("Sample ID")
        sample = {
            "sample": "" if sample_id is None else str(sample_id),
            "alerts": [],
            "unreadable_tabs": [],
        }
        for tab_key, value in sample_data.items():
            if not tab_key.endswith(("_tab", "_tabs")) or not value:
                continue
            modality = WEB_SUMMARY_SAMPLE_ALERT_TABS.get(tab_key)
            if modality is None:
                # A tab Cell Ranger added that QA does not list yet. Record it
                # so validate_processed_group warns, instead of its alerts
                # being dropped unseen.
                sample["unreadable_tabs"].append(tab_key)
                continue
            # cell_annotation_tabs (10.1.0) is a list of tabs; the rest hold one.
            tabs = value if isinstance(value, list) else [value]
            for tab in tabs:
                if not tab:
                    continue
                tab_alerts = _tab_alerts(tab)
                if tab_alerts is None:
                    if tab_key not in sample["unreadable_tabs"]:
                        sample["unreadable_tabs"].append(tab_key)
                    continue
                sample["alerts"].extend({**a, "modality": modality} for a in tab_alerts)
        samples.append(sample)
    return samples


def merge_web_summary_reports(reports):
    """
    Combine the parse_web_summ reports of every web_summary.html in one group.

    A multi run writes one web summary per sample, each repeating the
    same library section and holding its own sample. The first report supplies
    the run metadata and the library-level alerts, so those are counted once
    per group; the others add only their samples. A sample id that appears
    more than once (one file listing every sample) is reported once, keeping
    every distinct alert from each copy. The inputs are not modified.
    """
    if not reports:
        return {}
    merged = copy.deepcopy(reports[0])
    samples = []
    by_id = {}
    for report in reports:
        if "per_sample_error" in report:
            merged.setdefault("per_sample_error", report["per_sample_error"])
        for sample in report.get("per_sample", []):
            sample_id = sample["sample"]
            kept = by_id.get(sample_id) if sample_id else None
            if kept is None:
                # Without an id two entries can only be told apart by content.
                if not sample_id and sample in samples:
                    continue
                kept = copy.deepcopy(sample)
                samples.append(kept)
                if sample_id:
                    by_id[sample_id] = kept
                continue
            for key in ("alerts", "unreadable_tabs"):
                kept[key].extend(x for x in sample[key] if x not in kept[key])
    merged.pop("per_sample", None)
    if samples:
        merged["per_sample"] = samples
    return merged


def parse_web_summ(f):
    report = {"extra": [], "alerts": []}
    data = None
    # Read the embedded JSON straight from the text. Parsing the ~6.5 MB page
    # with BeautifulSoup left ~12 MB behind per call that was never freed; on a
    # 384-library order that exhausted a JupyterHub pod partway through the
    # Cell Ranger cell. The JSON is the same either way.
    with open(f) as html_doc:
        text = html_doc.read()
    marker = "const data = "
    start = text.find(marker)
    if start != -1:
        data, _ = json.JSONDecoder().raw_decode(text, start + len(marker))
    del text

    if data is None:
        raise ValueError(
            f"No embedded Cell Ranger JSON ('const data = ...') found in {f!r}"
        )

    if "summary" in data:
        report["sub"] = data["summary"]["sample"]["subcommand"]
        summary_rows = data["summary"]["summary_tab"]["pipeline_info_table"]["rows"]
        gex_tab = {row[0].lower(): row[1] for row in summary_rows}
        for info in [
            row for row in summary_rows if row[0] in ("Transcriptome", "Probe Set Name")
        ]:
            report[info[0]] = info[1]
    else:
        # Cell Ranger declares every library tab optional, gex_tab included. A
        # `multi` run with no Gene Expression library (VDJ-only, say) leaves
        # the key out (10.x) or writes it as null (9.0.1). Flag it and return
        # what can be read without it, so validate_processed_group can warn
        # instead of the whole order's QA stopping here.
        gex_library_tab = data["library"]["data"].get("gex_tab")
        if gex_library_tab:
            summary_rows = gex_library_tab["content"]["parameters_table"]["rows"]
        else:
            report["no_gex_tab"] = True
            summary_rows = []
        gex_tab = {row[0].lower(): row[1] for row in summary_rows}
        for info in [
            row for row in summary_rows if row[0] in ("Transcriptome", "Probe Set Name")
        ]:
            report[info[0]] = info[1]
        if "sample" in data:
            report["sub"] = data["sample"]["subcommand"]

    has_gex = not report.get("no_gex_tab")
    if has_gex:
        chem = gex_tab["chemistry"]
        report["chem"] = chemistries.get(chem, chem)

    if "library" in data:
        if (
            "crispr_tab" in data["library"]["data"]
            and data["library"]["data"]["crispr_tab"]
        ):
            report["extra"].append("CRISPR")
        if "antibody_tab" in data["library"]["data"].keys():
            if data["library"]["data"]["antibody_tab"]:
                report["extra"].append("Antibody")
    if "experimental_design" in data:
        for line in data["experimental_design"]["csv"].split("\n"):
            if line.startswith("["):
                cat = line
                if cat == "[samples]":
                    report["multiplex"] = True
            if "," in line:
                path = line.strip().split(",")
                if path[0] == "skip-cell-annotation" and path[1] == "false":
                    report["extra"].append("CellAnnotate")
                elif path[0] == "min-crispr-umi":
                    report["min-crispr-umi"] = path[1]
                elif path[0] == "create-bam":
                    report["create-bam"] = path[1]
                elif path[0] == "reference" and cat == "[gene-expression]":
                    report["ref"] = path[1]

    # Transcriptome from pipeline table is the canonical QA reference (overrides
    # experimental_design [gene-expression] reference when both exist).
    if has_gex:
        report["ref"] = gex_tab["transcriptome"]
        if chem not in ["Flex Gene Expression", "GEM-X Flex v2"]:
            report["incl_int"] = gex_tab["include introns"].lower()

    if "pipeline version" in gex_tab:
        report["software"] = gex_tab["pipeline version"]
    elif "pipeline_version" in data:
        report["software"] = "cellranger-" + data["pipeline_version"]
    if "library" in data:
        if "software" not in report:
            header_info = data["library"]["data"]["header_info"]
            report["software"] = header_info["Pipeline Version"]
        lib_data = data["library"]["data"]
        for tab_key in WEB_SUMMARY_ALERT_TABS:
            tab = lib_data.get(tab_key)
            if not tab:
                continue
            tab_alerts = _tab_alerts(tab)
            if tab_alerts is not None:
                report[tab_key.removesuffix("_tab") + "_alerts"] = tab_alerts
            else:
                # Cell Ranger writes a list here, empty when there are none.
                # Anything else means the layout changed: record the tab so
                # validate_processed_group warns, instead of stopping QA for
                # the whole order.
                report.setdefault("unreadable_alert_tabs", []).append(tab_key)
        # A tab a newer Cell Ranger adds is not in WEB_SUMMARY_ALERT_TABS.
        # Keep its alerts (None if unreadable) so validate_processed_group
        # still reports them and warns that the tab needs adding.
        for tab_key, tab in lib_data.items():
            if tab_key.endswith("_tab") and tab_key not in WEB_SUMMARY_ALERT_TABS:
                if tab:
                    report.setdefault("unknown_alert_tabs", {})[tab_key] = _tab_alerts(
                        tab
                    )

    if "summary" in data:
        report["gex_alerts"] = data["summary"]["alarms"]["alarms"]

    # Sample-level alerts were not read before TOOLS-401, so a per_sample
    # section in a shape QA does not expect must not stop QA for the order:
    # record it and let validate_processed_group warn.
    try:
        samples = _parse_sample_alerts(data)
    except Exception as exc:
        report["per_sample_error"] = repr(exc)
    else:
        if samples:
            report["per_sample"] = samples

    # Some web summaries give the bare version ("10.1.0", seen on 10.1.0
    # `count` runs) where others give "cellranger-10.1.0". QA compares against
    # the prefixed form, so normalize here.
    software = report.get("software")
    if software and software[0].isdigit():
        report["software"] = "cellranger-" + software

    return report


def grab_trimmer_stats(
    trimmer_failure_stats: dict,
    exp: str,
    csv_path: str | Path,
) -> None:
    """
    Parse a trimmer-failure_codes CSV and update trimmer_failure_stats in place.
    Caller is responsible for downloading the file from S3 (if needed) and cleanup.
    exp is typically "/".join(s3_key.split("/")[1:3]) for the experiment identifier.
    """
    if exp not in trimmer_failure_stats:
        trimmer_failure_stats[exp] = {"rsq": [], "trimmer_fail": []}
    stats_df = pd.read_csv(csv_path)
    stats_df.columns = stats_df.columns.str.replace(" ", "_")
    trimmer_fail = 0
    total_reads = 0
    for row in stats_df.itertuples():
        total_reads = row.total_read_count
        if row.reason == "rsq file":
            trimmer_failure_stats[exp]["rsq"].append(
                100 * row.failed_read_count / total_reads
            )
        else:
            trimmer_fail += row.failed_read_count
    if total_reads > 0:
        trimmer_fail_pct = trimmer_fail / total_reads
        trimmer_failure_stats[exp]["trimmer_fail"].append(100 * trimmer_fail_pct)


def trimmer_group_storage_key(s3_key: str) -> str:
    """Legacy sublibrary key: order/group from S3 path (parts [1:3])."""
    return "/".join(s3_key.split("/")[1:3])


def trimmer_failure_storage_key(s3_key: str) -> tuple[str, str | None]:
    """
    Return the dict key and RunID for aggregating trimmer-failure_codes CSVs.

    When the filename carries a RunID prefix, stats are stored under that wafer
    id so multiple wafers per sublibrary (Psomagen, Novogene) do not overwrite
    each other.  Otherwise fall back to the legacy experiment key
    ``trimmer_group_storage_key(s3_key)``.
    """
    group_key = trimmer_group_storage_key(s3_key)
    run_id = extract_run_id_from_trimmer_filename(s3_key)
    storage_key = run_id if run_id is not None else group_key
    return storage_key, run_id


def resolve_wafer_run_id(stats_key: str, exp_to_run_map: dict[str, str]) -> str | None:
    """
    Map a ``trimmer_failure_stats`` dict key to a wafer RunID.

    Supports legacy experiment keys via ``exp_to_run_map`` and run-id-native
    keys produced by ``trimmer_failure_storage_key``.
    """
    mapped = exp_to_run_map.get(stats_key)
    if mapped:
        return mapped
    if stats_key.isdigit() and 6 <= len(stats_key) <= 8:
        return stats_key
    return None


def extract_run_id_from_trimmer_filename(filename: str) -> str | None:
    """
    Extract the RunID / wafer identifier from a trimmer statistics filename.

    Filenames follow the same leading convention as raw FASTQs/CRAMs:
    `{RunID}-{GroupID}_{Assay}-..._trimmer-failure_codes.csv`
    or `{RunID}-..._trimmer-stats.csv`.

    RunID is usually 6 digits but may grow to up to 8 digits. We therefore
    accept any numeric prefix of length 6–8 characters as a valid RunID.

    Args:
        filename: Basename or full path to the trimmer CSV.

    Returns:
        The RunID string if it can be parsed, otherwise None.
    """
    name = filename.split("/")[-1]
    parts = name.split("-")
    if not parts:
        return None
    run_id = parts[0]
    if run_id.isdigit() and 6 <= len(run_id) <= 8:
        return run_id
    return None


def extract_run_id_from_merged_trimmer_path(s3_key: str) -> str | None:
    """
    Extract RunID (wafer id) from an S3 key pointing to a merged trimmer file.

    - Scale/sci: path like .../raw/438761/merged_trimmer-failure_codes.csv
      → RunID = path parent (438761). Parent segment must be 6–8 digit numeric.
    - 10x: path under order folder (no /raw/), e.g. .../order/438761_merged_...
      → RunID = 6–8 digit prefix from filename.

    Args:
        s3_key: S3 object key (path without bucket).

    Returns:
        RunID string if determinable, else None.
    """
    parts = s3_key.split("/")
    name = parts[-1] if parts else ""

    # Must look like a merged trimmer file
    if (
        "merged_trimmer-failure_codes.csv" not in name
        and "merged_trimmer-failure-codes.csv" not in name
        and "merged_trimmer-stats.csv" not in name
    ):
        return None

    # 10x: merged files under {order}/ — no "raw" in path; filename has optional run_id prefix
    if "/raw/" not in s3_key:
        # Filename: 438761_merged_trimmer-failure_codes.csv or merged_trimmer-failure_codes.csv
        if name.startswith("merged_"):
            return None  # Single-wafer, no prefix
        if "_merged_" not in name:
            return None
        prefix = name.split("_merged_")[0]
        if prefix.isdigit() and 6 <= len(prefix) <= 8:
            return prefix
        return None

    # Scale/sci: .../raw/{run_id}/merged_trimmer-*.csv — run_id = parent dir
    if len(parts) < 2:
        return None
    run_id = parts[-2]
    if run_id.isdigit() and 6 <= len(run_id) <= 8:
        return run_id
    return None


def grab_merged_trimmer_stats(csv_path: str | Path) -> dict | None:
    """
    Parse a merged trimmer-failure_codes CSV and return TT and RSQ pass/fail stats.

    TT (read_group == "TT"):
      - tt_total_reads: max total_read_count across TT rows. Trimmer segments are
        sequential, so later segments (e.g. "sequence was too long") can report a
        smaller total; the read-group input total is the maximum and is robust to
        row ordering.
      - tt_failed_reads: sum of failed_read_count across ALL TT rows (all reasons).
      - tt_pass_reads, tt_fail_pct, tt_pass_pct derived from above.

    RSQ (reason == "rsq file", all read groups):
      - rsq_total_reads: sum of total_read_count across all rows with reason "rsq file"
        (each read group has its own total).
      - rsq_failed_reads: sum of failed_read_count across all rows with reason "rsq file".
      - rsq_pass_reads, rsq_fail_pct, rsq_pass_pct derived from above.

    Returns:
        Dict with tt and rsq metrics, or None if no TT row.
    """
    df = pd.read_csv(csv_path)
    df.columns = df.columns.str.replace(" ", "_")
    if "read_group" not in df.columns or "reason" not in df.columns:
        return None
    tt = df[df["read_group"] == "TT"]
    if tt.empty:
        return None

    # TT: all rows with read_group == "TT", all reasons. Use the max total_read_count
    # (read-group input total); later trimmer segments report smaller totals.
    tt_total = int(tt["total_read_count"].max())
    if tt_total <= 0:
        return None
    tt_failed = int(tt["failed_read_count"].sum())
    tt_pass = tt_total - tt_failed

    # RSQ: all rows with reason == "rsq file" across all read groups
    rsq_rows = df[df["reason"] == "rsq file"]
    rsq_total = int(rsq_rows["total_read_count"].sum()) if not rsq_rows.empty else 0
    rsq_failed = int(rsq_rows["failed_read_count"].sum()) if not rsq_rows.empty else 0
    rsq_pass = rsq_total - rsq_failed if rsq_total > 0 else 0

    return {
        "tt_total_reads": tt_total,
        "tt_failed_reads": tt_failed,
        "tt_pass_reads": tt_pass,
        "tt_fail_pct": 100.0 * tt_failed / tt_total,
        "tt_pass_pct": 100.0 * tt_pass / tt_total,
        "rsq_total_reads": rsq_total,
        "rsq_failed_reads": rsq_failed,
        "rsq_pass_reads": rsq_pass,
        "rsq_fail_pct": 100.0 * rsq_failed / rsq_total if rsq_total > 0 else None,
        "rsq_pass_pct": 100.0 * rsq_pass / rsq_total if rsq_total > 0 else None,
    }


def grab_merged_trimmer_q30(csv_path: str | Path) -> float | None:
    """
    Parse a merged trimmer-stats CSV and return TT-level Q30 percentage.

    Uses the "low quality bases" segment for read_group "TT":
    Q30 % = 100 * num_matched_bases / (num_matched_bases + num_failures).

    Args:
        csv_path: Path to the merged trimmer-stats CSV.

    Returns:
        Q30 percentage (0–100) or None if TT row or segment missing.
    """
    df = pd.read_csv(csv_path)
    df.columns = df.columns.str.replace(" ", "_")
    for col in ("read_group", "segment_label", "num_matched_bases", "num_failures"):
        if col not in df.columns:
            return None
    tt = df[df["read_group"] == "TT"]
    if tt.empty:
        return None
    low_qual = tt[tt["segment_label"] == "low quality bases"]
    if low_qual.empty:
        return None
    row = low_qual.iloc[0]
    matched = row["num_matched_bases"]
    failures = row["num_failures"]
    total = matched + failures
    if total <= 0:
        return None
    return 100.0 * matched / total


PCT_PF_Q30_METRIC = "PCT_PF_Q30_bases"


def parse_pct_pf_q30_from_lines(lines: Any) -> float | None:
    """Return PCT_PF_Q30_bases from CSV line iterables (stops at first match)."""
    prefix = PCT_PF_Q30_METRIC + ","
    for raw_line in lines:
        line = raw_line.decode("utf-8") if isinstance(raw_line, bytes) else raw_line
        line = line.strip()
        if line.startswith(prefix):
            return float(line.split(",", 1)[1])
    return None


def parse_pct_pf_q30_from_text(text: str) -> float | None:
    """Return PCT_PF_Q30_bases value from sublibrary stats CSV text."""
    return parse_pct_pf_q30_from_lines(text.splitlines())


def grab_trimmer_failure_codes_wafer_metrics(csv_path: str | Path) -> dict | None:
    """
    Parse a per-sample ``trimmer-failure_codes.csv`` for wafer-level RSQ totals.

    Both per-sample and merged files share the same schema and carry a
    ``read group`` column; they differ in its *values* — merged files contain a
    real ``TT`` read group, per-sample files key it on the sample barcode.  A
    file that actually contains a ``TT`` row is a merged file and is delegated to
    ``grab_merged_trimmer_stats``.  Otherwise we sum absolute RSQ failed/total
    counts across rows whose ``reason`` is ``rsq file`` (one row per sample),
    yielding per-sample RSQ totals that callers aggregate by RunID.
    """
    df = pd.read_csv(csv_path)
    df.columns = df.columns.str.replace(" ", "_")
    if "reason" not in df.columns or "failed_read_count" not in df.columns:
        return None
    if "read_group" in df.columns and (df["read_group"] == "TT").any():
        return grab_merged_trimmer_stats(csv_path)

    rsq_rows = df[df["reason"] == "rsq file"]
    if rsq_rows.empty or "total_read_count" not in df.columns:
        return None

    rsq_total = int(rsq_rows["total_read_count"].sum())
    rsq_failed = int(rsq_rows["failed_read_count"].sum())
    if rsq_total <= 0:
        return None
    rsq_pass = rsq_total - rsq_failed

    return {
        "rsq_total_reads": rsq_total,
        "rsq_failed_reads": rsq_failed,
        "rsq_pass_reads": rsq_pass,
        "rsq_fail_pct": 100.0 * rsq_failed / rsq_total,
        "rsq_pass_pct": 100.0 * rsq_pass / rsq_total,
    }


def merge_partial_wafer_stats(
    merged_wafer_stats: dict[str, Any],
    run_id: str,
    partial: dict[str, Any],
) -> None:
    """
    Additively merge per-sample wafer metrics into ``merged_wafer_stats``.

    Per-sample inputs contribute RSQ counts only (never TT — that comes solely
    from merged files).  RSQ counts are skipped when a merged
    trimmer-failure_codes file already populated the run (Novogene), so the
    authoritative merged totals are not double-counted.
    """
    existing = merged_wafer_stats.setdefault(run_id, {})
    from_merged_failure = bool(existing.get("_from_merged_failure_codes"))

    if not from_merged_failure:
        for field in ("rsq_total_reads", "rsq_failed_reads"):
            if field in partial and partial[field] is not None:
                existing[field] = int(existing.get(field, 0)) + int(partial[field])


def finalize_merged_wafer_stats(merged_wafer_stats: dict[str, Any]) -> None:
    """Recompute derived pass/fail percentages for TT and RSQ counts."""
    for stats in merged_wafer_stats.values():
        tt_total = stats.get("tt_total_reads")
        tt_failed = stats.get("tt_failed_reads")
        if tt_total is not None and tt_total > 0 and tt_failed is not None:
            tt_pass = tt_total - tt_failed
            stats["tt_pass_reads"] = tt_pass
            stats["tt_fail_pct"] = 100.0 * tt_failed / tt_total
            stats["tt_pass_pct"] = 100.0 * tt_pass / tt_total

        rsq_total = stats.get("rsq_total_reads")
        rsq_failed = stats.get("rsq_failed_reads")
        if rsq_total is not None and rsq_total > 0 and rsq_failed is not None:
            rsq_pass = rsq_total - rsq_failed
            stats["rsq_pass_reads"] = rsq_pass
            stats["rsq_fail_pct"] = 100.0 * rsq_failed / rsq_total
            stats["rsq_pass_pct"] = 100.0 * rsq_pass / rsq_total

        stats.pop("_from_merged_failure_codes", None)


def ingest_merged_trimmer_from_s3(
    bucket: str,
    key: str,
    merged_wafer_stats: dict[str, Any],
    s3_client: Any,
) -> None:
    """
    Download a merged trimmer CSV under ``key``, parse TT/RSQ or Q30, and update ``merged_wafer_stats``.
    No-op if the key is not a merged trimmer file or RunID cannot be determined.
    """
    run_id = extract_run_id_from_merged_trimmer_path(key)
    if not run_id:
        return
    name = key.split("/")[-1]
    if (
        "merged_trimmer-failure_codes.csv" not in name
        and "merged_trimmer-failure-codes.csv" not in name
        and "merged_trimmer-stats.csv" not in name
    ):
        return

    with tempfile.NamedTemporaryFile(mode="w+b", delete=False, suffix=".csv") as tf:
        local = tf.name
    try:
        s3_client.download_file(bucket, key, local)
        if (
            "merged_trimmer-failure_codes.csv" in name
            or "merged_trimmer-failure-codes.csv" in name
        ):
            merged = grab_merged_trimmer_stats(local)
            if merged:
                merged_wafer_stats[run_id] = merged_wafer_stats.get(run_id, {})
                merged_wafer_stats[run_id].update(merged)
                merged_wafer_stats[run_id]["_from_merged_failure_codes"] = True
        else:
            q30 = grab_merged_trimmer_q30(local)
            if q30 is not None:
                merged_wafer_stats.setdefault(run_id, {})
                merged_wafer_stats[run_id]["tt_q30_pct"] = q30
    finally:
        Path(local).unlink(missing_ok=True)


def is_s3_folder_marker(key: str) -> bool:
    """True for S3 placeholder keys that end in ``/`` and carry no object."""
    return not key or key.endswith("/")


def seahub_stem_and_family(filename: str) -> tuple[str, str, str] | None:
    """
    Split a SeaHub raw artifact into ``(stem, suffix, family)``.

    ``family`` is ``"trim"`` for SOP-compliant ``*.trim.*`` artifacts and
    ``"bare"`` for the same six artifacts delivered without the ``.trim``
    infix (seen in real uploads).  Recognising the bare family is what lets
    completeness run against what was actually delivered, so a genuinely
    absent CRAM is reported rather than the whole well silently dropping out.

    A bare suffix is only accepted when what precedes it parses as a stem.
    ``.csv``, ``.stdout`` and ``.stderr`` are generic enough to match names
    that are not SeaHub artifacts at all: an upload naming its artifacts
    ``<well>.trimmer_stats.csv`` and ``<well>.failure_codes.csv`` otherwise
    yields the two *distinct* stems ``<well>.trimmer_stats`` and
    ``<well>.failure_codes``, doubling the well count -- measured at 960 wells
    for a real 480-well upload.  The ``.trim.*`` suffixes need no such guard,
    being distinctive enough that a match is never accidental, and gating them
    too would hide a genuinely malformed stem behind an unknown-suffix report.

    Returns ``None`` for names in neither family (run reports, browser junk).
    """
    name = filename.split("/")[-1]
    for suffix in SEAHUB_TRIM_SUFFIXES:
        if name.endswith(suffix):
            return name[: -len(suffix)], suffix, "trim"
    for suffix in SEAHUB_BARE_SUFFIXES:
        if name.endswith(suffix):
            stem = name[: -len(suffix)]
            if SEAHUB_STEM_RE.match(stem) or SEAHUB_STEM_NO_TYPE_RE.match(stem):
                return stem, suffix, "bare"
    return None


def seahub_file_stem(filename: str) -> str | None:
    """Return the shared filename stem for a SeaHub raw artifact."""
    parsed = seahub_stem_and_family(filename)
    return None if parsed is None else parsed[0]


def parse_seahub_raw_path(s3_key: str) -> dict[str, str] | None:
    """
    Parse SeaHub S3 key layout:
    ``{proj}/{ExperimentID}/raw/{sublibrary}/{wafer}/{filename}``.
    """
    parts = s3_key.split("/")
    if len(parts) != 6 or parts[2] != "raw":
        return None
    return {
        "experiment_id": parts[1],
        "sublibrary": parts[3],
        "wafer": parts[4],
    }


def seahub_trimmer_group_storage_key(s3_key: str) -> str:
    """Sublibrary aggregation key: ``{ExperimentID}/{sublibrary}``."""
    info = parse_seahub_raw_path(s3_key)
    if info is None:
        return trimmer_group_storage_key(s3_key)
    return f"{info['experiment_id']}/{info['sublibrary']}"


def seahub_trimmer_failure_storage_key(s3_key: str) -> tuple[str, str | None]:
    """Wafer-native storage key for SeaHub per-well trim failure CSVs."""
    info = parse_seahub_raw_path(s3_key)
    if info is None:
        return trimmer_failure_storage_key(s3_key)
    run_id = info["wafer"]
    return run_id, run_id


def parse_seahub_trim_fail_csv(
    csv_path: str | Path, warnings: list[str] | None = None
) -> list[dict] | None:
    """Read one per-well trim failure CSV into per-format blocks.

    Paired with :func:`apply_seahub_trim_fail_blocks`: parsing is separate from
    applying so the gatherer can read a file once and fold it into both the
    wafer-level and the sublibrary-level distributions, and so the read can run
    in a thread while the fold stays ordered and single-threaded.

    Applies to both ``*.trim_fail.csv`` (SOP) and ``*_fail.csv`` (the same
    artifact delivered without the ``.trim`` infix).
    """
    stats_df = pd.read_csv(csv_path)
    stats_df.columns = stats_df.columns.str.replace(" ", "_")
    required = {"format", "reason", "failed_read_count", "total_read_count"}
    missing = required - set(stats_df.columns)
    if missing:
        # None, not [], so the caller can tell "this file's schema is wrong"
        # from "this file parsed fine and genuinely has nothing to report" (every
        # format's total is 0 or absent). Not appended to `warnings`: that list is
        # extended into gathering_warnings once per well by _apply_seahub_trim_fail,
        # and a header the trimmer renamed is renamed for the whole upload, so an
        # identical line here would repeat once per well -- the same flood the
        # collapsed TRIM FAIL UNREADABLE warning below exists to avoid. The caller
        # collects this the same way and collapses it once.
        return None
    stats_df["failed_read_count"] = pd.to_numeric(
        stats_df["failed_read_count"], errors="coerce"
    )
    stats_df["total_read_count"] = pd.to_numeric(
        stats_df["total_read_count"], errors="coerce"
    )

    blocks: list[dict] = []
    for fmt, block in stats_df.groupby("format", sort=False):
        totals = block["total_read_count"].dropna()
        if totals.empty:
            continue
        if warnings is not None and totals.nunique() > 1:
            warnings.append(
                f"INCONSISTENT TOTAL: {csv_path} format {fmt!r} has multiple "
                f"total_read_count values {sorted(totals.unique().tolist())}; "
                f"using {int(totals.iloc[0])}"
            )
        total = int(totals.iloc[0])
        if total <= 0:
            continue
        non_rsq = block[block["reason"] != "rsq file"]
        blocks.append(
            {
                "format": str(fmt),
                "total": total,
                "trimmer_fail": int(non_rsq["failed_read_count"].sum()),
                "rsq_failed": [
                    row.failed_read_count
                    for row in block[block["reason"] == "rsq file"].itertuples()
                ],
            }
        )
    return blocks


def apply_seahub_trim_fail_blocks(
    blocks: list[dict],
    trimmer_failure_stats: dict,
    exp: str,
    fail_counts: dict | None = None,
    stem_key: Any = None,
) -> None:
    """Fold parsed blocks into one distribution, keyed by ``exp``."""
    if exp not in trimmer_failure_stats:
        trimmer_failure_stats[exp] = {"rsq": [], "trimmer_fail": []}
    for block in blocks:
        total = block["total"]
        for failed in block["rsq_failed"]:
            trimmer_failure_stats[exp]["rsq"].append(100 * failed / total)
        trimmer_failure_stats[exp]["trimmer_fail"].append(
            100 * block["trimmer_fail"] / total
        )
        if fail_counts is not None and stem_key is not None:
            fail_counts.setdefault(stem_key, {})[block["format"]] = {
                "failed": block["trimmer_fail"],
                "total": total,
            }


def parse_raw_filename(f, raw_assay, *, sequencing_type: str = "Ultima"):
    """
    For scale data, use regex for determining assay, and "group" is replaced by "experiment", and there is no "barcode". This is because
    for scale data, all cram files within a single experiment will be used as input for a single run of SeqSuite.
    Otherwise, parse 10x/sci filenames from the right so group IDs can include hyphens.

    Under ``sequencing_type="Illumina"`` the name is a bcl-convert fastq,
    ``{FlowcellID}_{GroupID}_{Assay}_S{n}_L00#_{READ}_001.fastq.gz``, which has
    no UG index or barcode. The five-tuple is kept so every caller
    (``_process_raw_file``'s group/assay checks, ``fastq_log``,
    ``validate_read_metadata``) works unchanged, with ``run`` carrying the
    flowcell ID and the last two slots carrying the S-number and lane --
    the pair that makes an Illumina fastq unique within a library.

    Those last two slots are therefore NOT a UG index and barcode here, and the
    string ``f"{run}-{group}_{assay}-{ug}-{barcode}"`` that the Ultima callers
    rebuild is not a filename prefix for an Illumina delivery. Nothing rebuilds
    it on the Illumina path: ``check_expected_raw_files`` branches to its own
    checker before that code is reached.
    """
    filename = f.split("/")[-1]

    if sequencing_type == "Illumina":
        m = ILLUMINA_FASTQ_RE.match(filename)
        if m is None:
            return None
        return (
            m.group("flowcell"),
            m.group("group"),
            m.group("assay"),
            f"S{m.group('sample')}",
            f"L{m.group('lane')}",
        )

    if raw_assay == "seahub_sci":
        path_info = parse_seahub_raw_path(f)
        if path_info is None:
            return None
        stem = seahub_file_stem(filename)
        if stem is None:
            return None
        m = SEAHUB_STEM_RE.match(stem)
        assay = m.group("assay") if m else None
        if m is None:
            # Uploads that omit the sublibrary type are still identifiable by
            # wafer / UG / barcode; returning them with assay=None keeps them in
            # read and wafer reporting instead of dropping them silently.  The
            # missing type is reported separately as an SOP violation.
            m = SEAHUB_STEM_NO_TYPE_RE.match(stem)
            if m is None:
                return None
        return (
            m.group("wafer"),
            path_info["sublibrary"],
            assay,
            m.group("ug"),
            m.group("barcode"),
        )

    if raw_assay == "scale":
        path = filename.split("-")
        if len(path) < 3:
            return None
        run = path[0]
        group = f.split("/")[2]
        if re.search("GEX_hash_oligo", filename):
            assay = "GEX_hash_oligo"
        elif re.search("hash_oligo", filename):
            assay = "hash_oligo"
        elif re.search("GEX", filename):
            assay = "GEX"
        ug = filename.split("_")[-2]
        barcode = None

    else:
        assay_pat = "|".join(
            sorted(map(re.escape, valid_assays), key=len, reverse=True)
        )
        known_pat = re.compile(
            rf"^(?P<run>[^-]+)-(?P<group>.+?)_(?P<assay>{assay_pat})-(?P<ug>[^-]+)-(?P<barcode>[^_.-]+)(?:[._-].*)?$"
        )
        m = known_pat.match(filename)
        if m:
            run = m.group("run")
            group = m.group("group")
            assay = m.group("assay")
            ug = m.group("ug")
            barcode = m.group("barcode")
        else:
            path = filename.split("-")
            if len(path) < 3:
                return None
            run = path[0]
            group_assay = path[1]
            if group_assay.endswith("GEX_hash_oligo"):
                assay = "GEX_hash_oligo"
            else:
                match = False
                for v_a in valid_assays:
                    if group_assay.endswith(v_a):
                        assay = v_a
                        match = True
                if not match:
                    assay = group_assay.split("_")[-1]
            group = group_assay.replace(f"_{assay}", "")
            ug = path[2]
            if len(path) < 4:
                return None
            barcode = path[3].split("_")[0].split(".")[0]

    return run, group, assay, ug, barcode


def parse_scale_workflow_info(json_path: str | Path) -> dict:
    """
    Parse a Scale ``workflow_info.json`` and return a flat dict of QA-relevant fields.

    Extracted keys:
    - From ``Parameters``: ``genome``, ``scalePlexAssignmentMethod``, ``bamOut``, ``scalePlex``
    - From ``Workflow Manifest``: ``workflow_name``, ``workflow_version``
    - From ``Nextflow Information``: ``execution_status``

    Raises:
        ValueError: if the ``Parameters`` section is missing from the JSON.
    """
    with open(json_path) as fh:
        data = json.load(fh)

    params = data.get("Parameters")
    if params is None:
        raise ValueError(
            f"workflow_info.json at {json_path!r} is missing the 'Parameters' section"
        )

    manifest = data.get("Workflow Manifest", {})
    nf_info = data.get("Nextflow Information", {})

    return {
        "genome": params.get("genome"),
        "scalePlexAssignmentMethod": params.get("scalePlexAssignmentMethod"),
        "bamOut": params.get("bamOut"),
        "scalePlex": params.get("scalePlex"),
        "workflow_name": manifest.get("name"),
        "workflow_version": manifest.get("version"),
        "execution_status": nf_info.get("Execution status"),
    }


def parse_scale_samples_csv(csv_path: str | Path) -> dict:
    """
    Parse a Scale ``samples.csv`` and return structured sample/sublibrary info.

    Returns a dict with:
    - ``columns``: list of column names
    - ``samples``: list of sample names from the ``sample`` column
    - ``sublibraries``: dict mapping each sample name to a list of sublibrary IDs
      parsed from the ``libIndex2`` column (semicolon-delimited)
    """
    df = pd.read_csv(csv_path)
    columns = list(df.columns)
    samples = list(df["sample"])
    sublibraries: dict[str, list[str]] = {}
    for _, row in df.iterrows():
        sample = row["sample"]
        lib_index2 = str(row.get("libIndex2", ""))
        sublibraries[sample] = [s.strip() for s in lib_index2.split(";") if s.strip()]
    return {
        "columns": columns,
        "samples": samples,
        "sublibraries": sublibraries,
    }


def load_files_from_manifest(
    manifest_path: str, delimiter: str, s3_column: int, has_header: bool = False
):
    """
    Load S3 file paths from a CSV/TSV manifest file.

    Args:
        manifest_path: Path to the manifest file
        delimiter: Field delimiter (',' for CSV, '\t' for TSV)
        s3_column: Column index (0-based) containing S3 URIs
        has_header: Whether the file has a header row to skip

    Returns:
        Tuple of:
        - all_raw_files: List of raw file S3 keys (paths containing '/raw/')
        - all_proc_files: Dict of {group: [processed file keys]} (paths containing '/processed/')
        - manifest_bucket: Bucket from ``s3://`` URIs, or None if none found
    """
    df = pd.read_csv(manifest_path, sep=delimiter, header=0 if has_header else None)
    s3_uris = df.iloc[:, s3_column].tolist()

    all_raw_files = []
    all_proc_files = {}
    buckets_seen: set[str] = set()

    for uri in s3_uris:
        if uri is None or (isinstance(uri, float) and pd.isna(uri)):
            continue
        uri = str(uri).strip()
        # Strip 's3://bucket-name/' prefix to get just the key
        if uri.startswith("s3://"):
            b, key = _split_s3_uri(uri)
            if b:
                buckets_seen.add(b)
            if not key:
                continue
        else:
            key = uri  # Assume it's already a key

        if is_s3_folder_marker(key):
            continue

        # Separate into raw vs processed, by whichever folder comes first in
        # the key. STARsolo writes processed/starsolo/.../Solo.out/<feature>/raw/,
        # which a plain '"/raw/" in key' test filed as a raw delivery file.
        raw_at = key.find("/raw/")
        proc_at = key.find("/processed/")
        if raw_at != -1 and (proc_at == -1 or raw_at < proc_at):
            all_raw_files.append(key)
        elif proc_at != -1:
            # Extract group name from path: .../GROUP/processed/...
            path_before_processed = key.split("/processed/")[0]
            group = path_before_processed.split("/")[-1]
            if group not in all_proc_files:
                all_proc_files[group] = []
            all_proc_files[group].append(key)

    if len(buckets_seen) > 1:
        raise ValueError(
            f"Manifest mixes S3 buckets {sorted(buckets_seen)}; expected a single bucket."
        )
    manifest_bucket = next(iter(buckets_seen)) if buckets_seen else None

    return all_raw_files, all_proc_files, manifest_bucket
