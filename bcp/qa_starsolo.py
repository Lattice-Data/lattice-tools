"""
STARsolo QA: constants, parsers and pure validation for the Biohub STARsolo
pipeline's deliveries (TOOLS-325).

Layout this module knows about::

    {proj}/{order}/
        STARSolo/Run_{date}[_tag]/run_summary.csv, run_qc_flags.csv, ...
        starsolo_sample_map.csv
        {group}/
            raw/        vendor delivery (CRAM, or FASTQs)
            trimmed/    optional: FASTQs trimmed from the raw CRAM
            fastqc/     optional: older runs put FastQC here
            processed/starsolo/Run_{date}[_tag]/
                cellcalled/ h5/ report/ sj/ star/ [fastqc/]

Nothing here touches S3: ``qa_gather`` lists and downloads, and hands this
module file listings (relative path -> size) and the text of the small stats
files.  That split is what lets every check run from fixtures.

Not built yet, on purpose (see README, "STARsolo deliveries"):

- matrix integrity: MTX header vs barcode/feature line counts, .h5 shape vs the
  MTX, ``cellcalled/barcodes.tsv.gz`` line count vs cells called;
- cohort outliers on the per-sample minimum-UMI threshold;
- recomputing the pipeline's own QC flags;
- checksum verification of processed outputs;
- asserting a reference manifest (the pipeline does not emit one).

``starsolo_deep_checks`` is where the matrix checks are meant to go; today it
only adds the per-cell CSV row count.
"""

from __future__ import annotations

import csv
import io
import json
import re
from typing import Any

from qa_constants import is_valid_cellranger_run_dir_name

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------

STARSOLO_FEATURE = "GeneFull_Ex50pAS"
_SOLO = f"star/Solo.out/{STARSOLO_FEATURE}"

# Present only when multi-mapper counting is on; see _expected_files.
STARSOLO_EM_MATRIX = f"{_SOLO}/raw/UniqueAndMult-EM.mtx.gz"

# Relative to the run folder. ``{sample}`` is the group folder name.
STARSOLO_REQUIRED_FILES: tuple[str, ...] = (
    "cellcalled/barcodes.tsv.gz",
    "cellcalled/cellcall_stats.json",
    "cellcalled/features.tsv.gz",
    "cellcalled/matrix.mtx.gz",
    "h5/filtered_feature_bc_matrix.h5",
    "h5/raw_feature_bc_matrix.h5",
    "report/{sample}_per_cell_metadata.csv",
    "report/{sample}_qc_flags.json",
    "report/{sample}_report.html",
    "report/{sample}_summary.csv",
    "sj/barcodes.tsv.gz",
    "sj/features.tsv.gz",
    "sj/junctions.tsv.gz",
    "sj/matrix.mtx.gz",
    "sj/sj_filter_stats.json",
    "sj/sj_filtered_bc_matrix.h5",
    "star/Aligned.sortedByCoord.out.bam",
    "star/Log.final.out",
    "star/Log.out",
    "star/Log.progress.out",
    "star/SJ.out.tab",
    "star/Solo.out/Barcodes.stats",
    f"{_SOLO}/CellReads.stats",
    f"{_SOLO}/Features.stats",
    f"{_SOLO}/Summary.csv",
    f"{_SOLO}/UMIperCellSorted.txt",
    f"{_SOLO}/filtered/barcodes.tsv.gz",
    f"{_SOLO}/filtered/features.tsv.gz",
    f"{_SOLO}/filtered/matrix.mtx.gz",
    f"{_SOLO}/raw/barcodes.tsv.gz",
    f"{_SOLO}/raw/features.tsv.gz",
    f"{_SOLO}/raw/matrix.mtx.gz",
    "star/Solo.out/SJ/Features.stats",
    "star/Solo.out/SJ/Summary.csv",
    "star/Solo.out/SJ/raw/barcodes.tsv.gz",
    "star/Solo.out/SJ/raw/matrix.mtx.gz",
    "star/resolved_run.txt",
)

# A copy of star/SJ.out.tab that some runs upload and some do not.
STARSOLO_OPTIONAL_FILES: frozenset[str] = frozenset(
    {"star/Solo.out/SJ/raw/features.tsv"}
)

# No BAM index is required: the pipeline does not produce one, and nothing in QA
# or the count matrices reads the BAM by region.

# Minimum plausible size, in bytes, for the outputs a truncated upload hits.
# Deliberately far below anything real, so they only catch a stub.
STARSOLO_SIZE_FLOORS: dict[str, int] = {
    "star/Aligned.sortedByCoord.out.bam": 1_000_000,
    "h5/filtered_feature_bc_matrix.h5": 10_000,
    "h5/raw_feature_bc_matrix.h5": 10_000,
    "cellcalled/matrix.mtx.gz": 1_000,
    f"{_SOLO}/raw/matrix.mtx.gz": 1_000,
    f"{_SOLO}/filtered/matrix.mtx.gz": 1_000,
    f"{_SOLO}/CellReads.stats": 1_000,
    "star/Log.final.out": 500,
}

STARSOLO_FASTQC_SUFFIXES = ("_fastqc.html", "_fastqc.zip")

STARSOLO_SUPPORTED_STAR_VERSIONS = ("2.7.11a",)

# Option -> required value, compared against what STAR actually ran.
STARSOLO_REQUIRED_OPTIONS: dict[str, str] = {
    "soloFeatures": f"{STARSOLO_FEATURE} SJ",
    "soloMultiMappers": "EM",
    "outSAMtype": "BAM SortedByCoordinate",
    "soloType": "CB_UMI_Simple",
}

STARSOLO_CELL_CALL_METHOD_PREFIX = "EmptyDrops"

# Barcode geometry per assay. whitelist_size is the barcode count STAR logged
# for 3M-3pgex-may-2023 across every order surveyed; it has not been checked
# against 10x's published list, so today it proves the runs agree with each
# other rather than that the list is the right one.
STARSOLO_ASSAY_GEOMETRY: dict[str, dict[str, Any]] = {
    "tenx_3p_v4": {"soloCBlen": "16", "soloUMIlen": "12", "whitelist_size": 3_686_400},
}

# Order-level folders the pipeline writes; they are not sample groups.
STARSOLO_ORDER_LEVEL_FOLDERS = frozenset({"starsolo", "pipeline_info"})
STARSOLO_ORDER_FOLDER = "STARSolo"
STARSOLO_SAMPLE_MAP = "starsolo_sample_map.csv"
STARSOLO_ORDER_REQUIRED_FILES = ("run_summary.csv", "run_qc_flags.csv")

# Group-level folders that are part of a STARsolo delivery and so do not count
# toward the "EXTRA subdirs" warning.
STARSOLO_GROUP_FOLDERS = frozenset({"trimmed", "fastqc"})

ALLOWED_PROCESSED_PIPELINES = ("cellranger", "starsolo")
ALLOWED_READ_COUNT_SOURCES = ("trimmed", "raw")

# trimmed/: one set per library stem.
TRIMMED_R1_SUFFIX = "_S1_L001_R1_001.fastq.gz"
TRIMMED_R2_SUFFIX = "_S1_L001_R2_001.fastq.gz"
TRIMMED_REQUIRED_ENDINGS: tuple[str, ...] = (
    "_S1_L001_R1_001.csv",
    "_S1_L001_R1_001.fastq.gz",
    "_S1_L001_R1_001.fastq.gz-metadata.json",
    "_S1_L001_R1_001.json",
    "_S1_L001_R2_001.csv",
    "_S1_L001_R2_001.fastq.gz",
    "_S1_L001_R2_001.fastq.gz-metadata.json",
    "_S1_L001_R2_001.json",
    "_resolved_run.txt",
    "_trimmer-failure_codes.csv",
    "_trimmer-stats.csv",
    "_unmatched.cram",
    "_unmatched.cram-metadata.json",
    "_unmatched.csv",
    "_unmatched.json",
)

# Below this share of raw reads surviving trimming, the trimming profile is
# probably the wrong one for the library.
MIN_TRIMMED_PCT = 70.0

# {sample}_summary.csv metric -> Solo.out/<feature>/Summary.csv key.
# Sequencing Saturation is deliberately absent: the report recomputes it, so the
# two never agree (323 of 323 groups surveyed) and both are printed instead.
SUMMARY_PASSTHROUGH: tuple[tuple[str, str], ...] = (
    ("Number of Reads", "Number of Reads"),
    ("Valid Barcodes", "Reads With Valid Barcodes"),
    ("Q30 Bases in Barcode (CB+UMI)", "Q30 Bases in CB+UMI"),
    ("Q30 Bases in RNA Read", "Q30 Bases in RNA read"),
    ("Reads Mapped to Genome: Unique", "Reads Mapped to Genome: Unique"),
    (
        "Reads Mapped to Genome: Unique+Multiple",
        "Reads Mapped to Genome: Unique+Multiple",
    ),
    (
        f"Reads Mapped to {STARSOLO_FEATURE}: Unique",
        f"Reads Mapped to {STARSOLO_FEATURE}: Unique {STARSOLO_FEATURE}",
    ),
    (
        f"Reads Mapped to {STARSOLO_FEATURE}: Unique+Multiple",
        f"Reads Mapped to {STARSOLO_FEATURE}: Unique+Multiple {STARSOLO_FEATURE}",
    ),
    ("STAR Knee Baseline Cells", "Estimated Number of Cells"),
)

# {sample}_summary.csv metric -> Log.final.out label.
LOG_FINAL_PASSTHROUGH: tuple[tuple[str, str], ...] = (
    ("Uniquely Mapped Reads", "Uniquely mapped reads number"),
    ("Reads Mapped to Multiple Loci", "Number of reads mapped to multiple loci"),
    ("Reads Mapped to Too Many Loci", "Number of reads mapped to too many loci"),
    ("% Reads Uniquely Mapped", "Uniquely mapped reads %"),
    ("% Reads Mapped to Multiple Loci", "% of reads mapped to multiple loci"),
    ("% Reads Mapped to Too Many Loci", "% of reads mapped to too many loci"),
    ("% Reads Unmapped: Too Short", "% of reads unmapped: too short"),
    (
        "% Reads Unmapped: Too Many Mismatches",
        "% of reads unmapped: too many mismatches",
    ),
    ("% Reads Unmapped: Other", "% of reads unmapped: other"),
    ("Average Mapped Length", "Average mapped length"),
    ("Mismatch Rate per Base", "Mismatch rate per base, %"),
)

# A fraction STAR prints to six decimals, recomputed from integer counts.
FRACTION_TOLERANCE = 2e-5

# The small text outputs QA reads, relative to the run folder.
STARSOLO_TEXT_FILES: tuple[str, ...] = (
    "star/resolved_run.txt",
    "star/Log.out",
    "star/Log.final.out",
    "star/Solo.out/Barcodes.stats",
    f"{_SOLO}/Summary.csv",
    f"{_SOLO}/Features.stats",
    "cellcalled/cellcall_stats.json",
    "sj/sj_filter_stats.json",
    "report/{sample}_summary.csv",
    "report/{sample}_qc_flags.json",
)
STARSOLO_PER_CELL_FILE = "report/{sample}_per_cell_metadata.csv"


# ---------------------------------------------------------------------------
# Parameter normalisation
# ---------------------------------------------------------------------------


def normalize_processed_pipeline(value: str | None) -> str:
    """'' (auto), 'cellranger' or 'starsolo'; anything else raises."""
    s = "" if value is None else str(value).strip().lower()
    if s and s not in ALLOWED_PROCESSED_PIPELINES:
        raise ValueError(
            f"processed_pipeline must be None, 'cellranger' or 'starsolo' "
            f"(got {value!r})."
        )
    return s


def normalize_read_count_source(value: str | None) -> str:
    """'' (auto), 'trimmed' or 'raw'; anything else raises."""
    s = "" if value is None else str(value).strip().lower()
    if s and s not in ALLOWED_READ_COUNT_SOURCES:
        raise ValueError(
            f"read_count_source must be None, 'trimmed' or 'raw' (got {value!r})."
        )
    return s


def normalize_search_roots(roots: Any) -> tuple[str, ...]:
    """Search roots as ``s3://bucket/prefix`` strings without a trailing slash."""
    if not roots:
        return ()
    if isinstance(roots, str):
        roots = [roots]
    out: list[str] = []
    for root in roots:
        s = str(root).strip().rstrip("/")
        if not s:
            continue
        if not s.startswith("s3://") or len(s) <= len("s3://"):
            raise ValueError(
                f"starsolo_input_search_roots entries must be s3:// URIs (got {root!r})."
            )
        out.append(s)
    return tuple(out)


def is_starsolo_order_level_folder(name: str) -> bool:
    return name.strip("/").lower() in STARSOLO_ORDER_LEVEL_FOLDERS


def choose_processed_pipeline(available: list[str], requested: str) -> str | None:
    """Which pipeline's outputs to validate for one group.

    ``None`` means the choice is ambiguous: the group has both and nothing was
    requested.  A requested pipeline is returned even when the group lacks it,
    so the caller reports the missing folder rather than silently validating the
    other pipeline.
    """
    if requested:
        return requested
    present = [p for p in ALLOWED_PROCESSED_PIPELINES if p in available]
    if len(present) > 1:
        return None
    return present[0] if present else "cellranger"


# ---------------------------------------------------------------------------
# Parsers (text in, plain data out)
# ---------------------------------------------------------------------------


def _norm_value(value: str) -> str:
    return " ".join(str(value).split())


def parse_star_options(text: str) -> dict[str, str]:
    """``--flag v1 v2 --other v`` -> {"flag": "v1 v2", "other": "v"}."""
    options: dict[str, str] = {}
    current: str | None = None
    for token in str(text).split():
        if token.startswith("--") and len(token) > 2:
            current = token[2:]
            options[current] = ""
        elif current is not None:
            options[current] = (options[current] + " " + token).strip()
    return options


def parse_resolved_run(text: str) -> dict[str, Any]:
    """``star/resolved_run.txt``: key=value lines the pipeline wrote before STAR ran."""
    fields: dict[str, str] = {}
    for line in text.splitlines():
        if "=" not in line:
            continue
        key, value = line.split("=", 1)
        fields[key.strip()] = value.strip()
    options = parse_star_options(
        fields.get("merged_star_opts", "") + " " + fields.get("star_extra", "")
    )
    return {
        **fields,
        "options": options,
        "r1_files": [f for f in fields.get("r1_files", "").split(",") if f.strip()],
        "r2_files": [f for f in fields.get("r2_files", "").split(",") if f.strip()],
    }


_USER_PARAMS_START = "###### All USER parameters from Command Line:"
_USER_PARAMS_END = "##### Finished reading parameters"
_GENOME_PARAMS_START = "Reading genome generation parameters:"
_REDEFINED = "~RE-DEFINED"
_WHITELIST_RE = re.compile(r"Number of CBs in the whitelist\s*=\s*(\d+)")
_VERSION_RE = re.compile(r"^STAR version=(\S+)")


def parse_star_log_out(text: str) -> dict[str, Any]:
    """``star/Log.out``: the version and the parameters STAR actually ran with.

    ``user_params`` is the "All USER parameters from Command Line" block, which
    is what STAR parsed off its command line -- the executed counterpart of the
    options ``resolved_run.txt`` declares.
    """
    version: str | None = None
    user_params: dict[str, str] = {}
    genome_params: dict[str, str] = {}
    whitelist_size: int | None = None
    section = ""
    for line in text.splitlines():
        if version is None:
            m = _VERSION_RE.match(line)
            if m:
                version = m.group(1)
                continue
        if line.startswith(_USER_PARAMS_START):
            section = "user"
            continue
        if line.startswith(_USER_PARAMS_END):
            section = ""
            continue
        if line.startswith(_GENOME_PARAMS_START):
            section = "genome"
            continue
        if whitelist_size is None:
            m = _WHITELIST_RE.search(line)
            if m:
                whitelist_size = int(m.group(1))
                continue
        if section and _REDEFINED in line:
            body = line.split(_REDEFINED, 1)[0].split(None, 1)
            if not body:
                continue
            name = body[0]
            value = _norm_value(body[1]) if len(body) > 1 else ""
            (user_params if section == "user" else genome_params)[name] = value
        elif section == "genome" and line.startswith("Finished loading"):
            section = ""
    return {
        "version": version,
        "user_params": user_params,
        "whitelist_size": whitelist_size,
        "genome_fasta": genome_params.get("genomeFastaFiles"),
        "gtf": genome_params.get("sjdbGTFfile"),
        "genome_version": genome_params.get("versionGenome"),
    }


def parse_key_value_csv(text: str) -> dict[str, str]:
    """Two-column CSV (``Summary.csv``, ``{sample}_summary.csv``) -> dict."""
    out: dict[str, str] = {}
    for row in csv.reader(io.StringIO(text)):
        if len(row) >= 2:
            out[row[0].strip()] = row[1].strip()
    return out


def parse_solo_stats(text: str) -> dict[str, int]:
    """``Barcodes.stats`` / ``Features.stats``: right-aligned ``name count`` lines."""
    out: dict[str, int] = {}
    for line in text.splitlines():
        parts = line.split()
        if len(parts) == 2:
            try:
                out[parts[0]] = int(parts[1])
            except ValueError:
                continue
    return out


def parse_log_final(text: str) -> dict[str, str]:
    """``star/Log.final.out``: ``label |<tab>value`` lines."""
    out: dict[str, str] = {}
    for line in text.splitlines():
        if "|" not in line:
            continue
        label, value = line.split("|", 1)
        out[label.strip()] = value.strip()
    return out


def parse_trimmer_stats(text: str) -> dict[str, Any] | None:
    """Read counts off a ``_trimmer-stats.csv``.

    Every row of a trimmed-FASTQ stats file repeats the same input, failed and
    trimmed counts (one row per segment), so the first row is enough.
    """
    rows = list(csv.DictReader(io.StringIO(text)))
    if not rows:
        return None
    row = rows[0]
    try:
        return {
            "format": row.get("format", ""),
            "input": int(row["num input reads"]),
            "failed": int(row["num failed reads"]),
            "trimmed": int(row["num trimmed reads"]),
        }
    except (KeyError, ValueError):
        return None


def parse_stats_q30(text: str) -> float | None:
    """``PCT_PF_Q30_bases`` from a per-FASTQ stats ``.csv``.

    The trimmed-FASTQ stats files are tab-separated despite the extension, where
    the raw sublibrary ones are comma-separated; accept either.
    """
    for line in text.splitlines():
        parts = re.split(r"[,\t]", line.strip(), maxsplit=1)
        if len(parts) == 2 and parts[0].strip() == "PCT_PF_Q30_bases":
            try:
                return float(parts[1])
            except ValueError:
                return None
    return None


def parse_run_summary(text: str) -> list[dict[str, str]]:
    """Order-level ``run_summary.csv``: one row per sample."""
    return [dict(row) for row in csv.DictReader(io.StringIO(text))]


def parse_sample_map(text: str) -> list[str]:
    """``starsolo_sample_map.csv``: headerless ``group,sample`` rows -> groups."""
    return [row[0].strip() for row in csv.reader(io.StringIO(text)) if row and row[0]]


def count_csv_rows(text: str) -> int:
    """Data rows in a CSV with one header line."""
    return max(sum(1 for line in text.splitlines() if line.strip()) - 1, 0)


def _num(value: Any) -> float | None:
    """A number out of '72.96%', '1,234', '0.5'; ``None`` if it is not one."""
    if value is None:
        return None
    s = str(value).strip().rstrip("%").replace(",", "")
    try:
        return float(s)
    except ValueError:
        return None


def _same_number(a: Any, b: Any) -> bool | None:
    """True/False when both parse as numbers, ``None`` when either does not."""
    x, y = _num(a), _num(b)
    if x is None or y is None:
        return None
    return abs(x - y) <= 1e-9 * max(1.0, abs(x), abs(y))


# ---------------------------------------------------------------------------
# Per-group validation
# ---------------------------------------------------------------------------


def expected_starsolo_files(sample: str, *, em_matrix: bool = True) -> list[str]:
    files = [f.format(sample=sample) for f in STARSOLO_REQUIRED_FILES]
    if em_matrix:
        files.append(STARSOLO_EM_MATRIX)
    return files


def expected_fastqc_names(fastq_names: list[str]) -> list[str]:
    """FastQC writes ``<fastq minus .fastq.gz>_fastqc.{html,zip}`` per FASTQ."""
    out: list[str] = []
    for name in fastq_names:
        stem = name[: -len(".fastq.gz")] if name.endswith(".fastq.gz") else name
        out.extend(stem + suffix for suffix in STARSOLO_FASTQC_SUFFIXES)
    return out


def _parse_texts(
    group: str, texts: dict[str, str], errors: list[str]
) -> dict[str, Any]:
    """Parse every small file that was read; a missing one is simply absent."""

    def rel(template: str) -> str:
        return template.format(sample=group)

    def load(template: str, parser) -> Any:
        text = texts.get(rel(template))
        if text is None:
            return None
        try:
            return parser(text)
        except Exception as exc:  # noqa: BLE001 - reported, never raised
            errors.append(
                f"STARSOLO ERROR: {group} cannot parse {rel(template)} "
                f"({type(exc).__name__}: {exc})"
            )
            return None

    return {
        "resolved": load("star/resolved_run.txt", parse_resolved_run),
        "log": load("star/Log.out", parse_star_log_out),
        "final": load("star/Log.final.out", parse_log_final),
        "barcodes": load("star/Solo.out/Barcodes.stats", parse_solo_stats),
        "solo": load(f"{_SOLO}/Summary.csv", parse_key_value_csv),
        "features": load(f"{_SOLO}/Features.stats", parse_solo_stats),
        "cellcall": load("cellcalled/cellcall_stats.json", json.loads),
        "sj": load("sj/sj_filter_stats.json", json.loads),
        "summary": load("report/{sample}_summary.csv", parse_key_value_csv),
        "flags": load("report/{sample}_qc_flags.json", json.loads),
    }


def _check_files(
    group: str,
    run: dict[str, Any],
    parsed: dict[str, Any],
    errors: list[str],
) -> tuple[list[dict[str, Any]], list[str]]:
    files: dict[str, int | None] = run.get("files", {})
    present = set(files)

    # The EM matrix exists only when STAR was asked to count multi-mappers. When
    # the options could not be read, require it: the pipeline always sets EM.
    executed = (parsed.get("log") or {}).get("user_params") or {}
    declared = (parsed.get("resolved") or {}).get("options") or {}
    multi = executed.get("soloMultiMappers") or declared.get("soloMultiMappers")
    em_matrix = multi != "Unique"

    required = expected_starsolo_files(group, em_matrix=em_matrix)
    missing = [f for f in required if f not in present]

    resolved = parsed.get("resolved") or {}
    fastq_names = list(resolved.get("r1_files", [])) + list(
        resolved.get("r2_files", [])
    )
    run_fastqc = {f for f in present if f.startswith("fastqc/")}
    # None means the group-level fastqc/ folder was not listed (manifest mode).
    fastqc_unknown = run.get("group_fastqc") is None
    group_fastqc = set(run.get("group_fastqc") or [])
    fastqc_expected = expected_fastqc_names(fastq_names)
    if fastqc_unknown and not run_fastqc:
        # FastQC is not in the run folder and the other place it may be was
        # never listed, so its absence cannot be judged.
        pass
    elif fastqc_expected:
        # Either location is fine, but one of them must hold the whole set.
        in_run = {f"fastqc/{n}" for n in fastqc_expected}
        if not in_run <= run_fastqc and not set(fastqc_expected) <= group_fastqc:
            where = "fastqc/" if run_fastqc or not group_fastqc else "../../../fastqc/"
            have = (
                {f[len("fastqc/") :] for f in run_fastqc}
                if where == "fastqc/"
                else group_fastqc
            )
            missing.extend(where + n for n in fastqc_expected if n not in have)
    elif not run_fastqc and not group_fastqc:
        missing.append("fastqc/*_fastqc.html")

    known = set(required) | STARSOLO_OPTIONAL_FILES
    extra = sorted(
        f
        for f in present
        if f not in known
        and not (f.startswith("fastqc/") and f.endswith(STARSOLO_FASTQC_SUFFIXES))
    )

    proc_missing: list[dict[str, Any]] = []
    if missing:
        proc_missing.append({"group": group, **{m: "Y" for m in missing}})

    empty = sorted(f for f, size in files.items() if size == 0)
    if empty:
        errors.append(
            f"STARSOLO ERROR: {group} has {len(empty)} zero-byte file(s): "
            + ", ".join(empty[:5])
            + (" ..." if len(empty) > 5 else "")
        )
    for path, floor in STARSOLO_SIZE_FLOORS.items():
        size = files.get(path)
        if size is not None and 0 < size < floor:
            errors.append(
                f"STARSOLO ERROR: {group} {path} is {size} bytes, below the "
                f"{floor}-byte floor; the upload may be truncated"
            )
    return proc_missing, extra


def _check_options(
    group: str,
    parsed: dict[str, Any],
    errors: list[str],
    warnings: list[str],
) -> None:
    resolved = parsed.get("resolved")
    log = parsed.get("log")

    if log is not None:
        version = log.get("version")
        if version not in STARSOLO_SUPPORTED_STAR_VERSIONS:
            errors.append(
                f"STARSOLO ERROR: {group} STAR version is {version} but should be "
                + ", ".join(STARSOLO_SUPPORTED_STAR_VERSIONS)
            )

    executed = (log or {}).get("user_params") or {}
    declared = (resolved or {}).get("options") or {}
    effective = executed or declared
    if effective:
        for name, want in STARSOLO_REQUIRED_OPTIONS.items():
            got = effective.get(name)
            if got != want:
                errors.append(
                    f"STARSOLO ERROR: {group} --{name} is {got!r} but should be "
                    f"{want!r}"
                )

    # What the pipeline said it would run against what STAR logged it ran.
    if executed and declared:
        for name, want in declared.items():
            got = executed.get(name)
            if got != want:
                errors.append(
                    f"STARSOLO ERROR: {group} --{name} declared {want!r} in "
                    f"resolved_run.txt but STAR ran {got!r}"
                )

    if resolved is not None:
        sample = resolved.get("sample")
        if sample != group:
            errors.append(
                f"STARSOLO ERROR: {group} resolved_run.txt names sample "
                f"{sample!r}, not the group folder"
            )
        assay = resolved.get("assay", "")
        geometry = STARSOLO_ASSAY_GEOMETRY.get(assay)
        if geometry is None:
            warnings.append(
                f"STARSOLO WARNING: {group} assay {assay!r} has no barcode "
                "geometry on file; chemistry not checked"
            )
        elif effective:
            for name in ("soloCBlen", "soloUMIlen"):
                if effective.get(name) != geometry[name]:
                    errors.append(
                        f"STARSOLO ERROR: {group} --{name} is "
                        f"{effective.get(name)!r} but {assay} needs "
                        f"{geometry[name]!r}"
                    )
            size = (log or {}).get("whitelist_size")
            if size is not None and size != geometry["whitelist_size"]:
                errors.append(
                    f"STARSOLO ERROR: {group} whitelist holds {size} barcodes but "
                    f"{assay} expects {geometry['whitelist_size']}"
                )

    cellcall = parsed.get("cellcall")
    if cellcall is not None:
        method = str(cellcall.get("cell_call_method", ""))
        if not method.startswith(STARSOLO_CELL_CALL_METHOD_PREFIX):
            errors.append(
                f"STARSOLO ERROR: {group} cell calling is {method!r} but should "
                f"be {STARSOLO_CELL_CALL_METHOD_PREFIX}"
            )


def _check_read_counts(
    group: str,
    run: dict[str, Any],
    parsed: dict[str, Any],
    errors: list[str],
    warnings: list[str],
) -> dict[str, Any]:
    """STAR's input read count against the sidecars of the FASTQs it read."""
    info: dict[str, Any] = {}
    solo = parsed.get("solo") or {}
    final = parsed.get("final") or {}
    resolved = parsed.get("resolved") or {}

    reads = _num(solo.get("Number of Reads"))
    info["reads"] = int(reads) if reads is not None else None

    final_reads = _num(final.get("Number of input reads"))
    if reads is not None and final_reads is not None and reads != final_reads:
        errors.append(
            f"READ COUNT ERROR: {group} Summary.csv has {int(reads)} reads, "
            f"Log.final.out {int(final_reads)}"
        )

    names = list(resolved.get("r1_files", []))
    inputs: dict[str, dict[str, Any]] = run.get("inputs", {})
    info["n_inputs"] = len(names)
    if reads is None or not names:
        return info

    located: list[tuple[str, int, str]] = []
    for name in names:
        hit = inputs.get(name) or {}
        count = hit.get("read_count")
        if count is None:
            errors.append(
                f"STARSOLO INPUT NOT LOCATED: {group} {name} has no readable "
                "metadata sidecar in this group; set starsolo_input_search_roots "
                "if STAR pooled reads from another order"
            )
            continue
        located.append((name, int(count), str(hit.get("location", ""))))

    info["input_sources"] = sorted({loc for _, _, loc in located})
    if len(located) != len(names):
        return info

    total = sum(count for _, count, _ in located)
    info["input_reads"] = total
    if total != int(reads):
        errors.append(
            f"READ COUNT ERROR: {group} STARsolo {int(reads)} from proc,"
            f"{total} from {'+'.join(info['input_sources'])},"
            f"{int(reads) - total} diff"
        )

    library = resolved.get("library_id")
    folders = {loc.rstrip("/").rsplit("/", 1)[-1] for _, _, loc in located}
    if library in ALLOWED_READ_COUNT_SOURCES and folders and folders != {library}:
        warnings.append(
            f"STARSOLO WARNING: {group} resolved_run.txt says library_id="
            f"{library} but the inputs were found under {sorted(folders)}"
        )
    return info


def _check_read_accounting(
    group: str, parsed: dict[str, Any], errors: list[str]
) -> None:
    """STAR's stage counts must add up exactly (spreadsheet checks C1-C8)."""
    barcodes = parsed.get("barcodes")
    features = parsed.get("features")
    solo = parsed.get("solo") or {}
    final = parsed.get("final") or {}
    reads = _num(solo.get("Number of Reads"))

    def fail(what: str) -> None:
        errors.append(f"STARSOLO ACCOUNTING ERROR: {group} {what}")

    matched: int | None = None
    if barcodes is not None:
        matched = sum(v for k, v in barcodes.items() if k.startswith("yes"))
        if reads is not None and sum(barcodes.values()) != int(reads):
            fail(
                f"Barcodes.stats sums to {sum(barcodes.values())}, not the "
                f"{int(reads)} input reads"
            )

    if features is not None:
        wl = features.get("yesWLmatch")
        if matched is not None and wl is not None:
            total = features.get("noUnmapped", 0) + features.get("noNoFeature", 0) + wl
            if total != matched:
                fail(
                    f"noUnmapped + noNoFeature + yesWLmatch is {total}, not the "
                    f"{matched} whitelist-matched reads"
                )
        unique = features.get("yessubWLmatch_UniqueFeature")
        if wl is not None and unique is not None and "MultiFeature" in features:
            if wl - unique != features["MultiFeature"]:
                fail(
                    f"yesWLmatch - UniqueFeature is {wl - unique}, not "
                    f"MultiFeature {features['MultiFeature']}"
                )
        if reads:
            recomputed = (
                ("Reads With Valid Barcodes", matched),
                (
                    f"Reads Mapped to {STARSOLO_FEATURE}: Unique+Multiple "
                    f"{STARSOLO_FEATURE}",
                    wl,
                ),
                (
                    f"Reads Mapped to {STARSOLO_FEATURE}: Unique {STARSOLO_FEATURE}",
                    unique,
                ),
            )
            for key, count in recomputed:
                reported = _num(solo.get(key))
                if reported is None or count is None:
                    continue
                if abs(count / reads - reported) > FRACTION_TOLERANCE:
                    fail(
                        f"'{key}' reports {reported} but the counts give "
                        f"{count / reads:.6f}"
                    )

    # Nesting: unique <= unique+multiple, feature-mapped <= genome-mapped.
    f_unique = _num(
        solo.get(f"Reads Mapped to {STARSOLO_FEATURE}: Unique {STARSOLO_FEATURE}")
    )
    f_multi = _num(
        solo.get(
            f"Reads Mapped to {STARSOLO_FEATURE}: Unique+Multiple {STARSOLO_FEATURE}"
        )
    )
    g_unique = _num(solo.get("Reads Mapped to Genome: Unique"))
    g_multi = _num(solo.get("Reads Mapped to Genome: Unique+Multiple"))
    for low, high, what in (
        (f_unique, f_multi, "feature unique > feature unique+multiple"),
        (f_multi, g_multi, "feature-mapped > genome-mapped"),
        (g_unique, g_multi, "genome unique > genome unique+multiple"),
    ):
        if low is not None and high is not None and low > high + 1e-12:
            fail(f"mapping fractions are not nested: {what} ({low} > {high})")

    # Log.final.out: every input read lands in exactly one disposition.
    dispositions = [
        _num(final.get(label))
        for label in (
            "Uniquely mapped reads number",
            "Number of reads mapped to multiple loci",
            "Number of reads mapped to too many loci",
            "Number of reads unmapped: too many mismatches",
            "Number of reads unmapped: too short",
            "Number of reads unmapped: other",
            "Number of chimeric reads",
        )
    ]
    final_reads = _num(final.get("Number of input reads"))
    if final_reads is not None and all(d is not None for d in dispositions):
        total = int(sum(dispositions))  # type: ignore[arg-type]
        if total != int(final_reads):
            fail(
                f"Log.final.out dispositions sum to {total}, not the "
                f"{int(final_reads)} input reads"
            )
        # Solo's unmapped count excludes barcode-rejected reads, so it can fall
        # short of the genome-level figure by at most that many.
        if features is not None and matched is not None and reads is not None:
            genome_unmapped = (
                int(final_reads)
                - int(dispositions[0])
                - int(  # type: ignore[arg-type]
                    dispositions[1]  # type: ignore[arg-type]
                )
            )
            shortfall = genome_unmapped - features.get("noUnmapped", 0)
            rejected = int(reads) - matched
            if not 0 <= shortfall <= rejected:
                fail(
                    f"genome-unmapped {genome_unmapped} vs Solo noUnmapped "
                    f"{features.get('noUnmapped', 0)}: shortfall {shortfall} is "
                    f"outside 0..{rejected} barcode-rejected reads"
                )


def _check_cell_counts(
    group: str, run: dict[str, Any], parsed: dict[str, Any], errors: list[str]
) -> int | None:
    counts: dict[str, int] = {}
    cellcall = parsed.get("cellcall") or {}
    sj = parsed.get("sj") or {}
    summary = parsed.get("summary") or {}
    if "n_called_cells" in cellcall:
        counts["cellcall_stats.json"] = int(cellcall["n_called_cells"])
    if "n_called_cells" in sj:
        counts["sj_filter_stats.json"] = int(sj["n_called_cells"])
    cells = _num(summary.get("Cells Called"))
    if cells is not None:
        counts[f"{group}_summary.csv"] = int(cells)
    if run.get("per_cell_rows") is not None:
        counts[f"{group}_per_cell_metadata.csv rows"] = int(run["per_cell_rows"])
    if len(set(counts.values())) > 1:
        errors.append(
            f"STARSOLO ERROR: {group} called-cell counts disagree: "
            + ", ".join(f"{k}={v}" for k, v in counts.items())
        )
    return next(iter(counts.values()), None)


def _check_passthrough(group: str, parsed: dict[str, Any], errors: list[str]) -> int:
    """The per-sample summary must repeat its sources exactly."""
    summary = parsed.get("summary")
    if summary is None:
        return 0
    checked = 0
    for source_name, source, mapping in (
        ("Summary.csv", parsed.get("solo"), SUMMARY_PASSTHROUGH),
        ("Log.final.out", parsed.get("final"), LOG_FINAL_PASSTHROUGH),
    ):
        if source is None:
            continue
        for metric, key in mapping:
            if metric not in summary or key not in source:
                continue
            same = _same_number(summary[metric], source[key])
            if same is None:
                same = summary[metric].strip() == source[key].strip()
            checked += 1
            if not same:
                errors.append(
                    f"STARSOLO ERROR: {group} summary '{metric}' is "
                    f"{summary[metric]} but {source_name} has {source[key]}"
                )
    return checked


def _flag_alerts(group: str, flags: dict[str, Any] | None) -> list[dict[str, Any]]:
    """The pipeline's own non-passing checks and notices, surfaced as reported."""
    if not flags:
        return []
    alerts: list[dict[str, Any]] = []
    for check in flags.get("checks", []):
        status = str(check.get("status", ""))
        if status == "pass":
            continue
        alerts.append(
            {
                "group": group,
                "modality": "STARsolo",
                "level": status.upper(),
                "title": check.get("label", check.get("metric", "")),
                "formatted_value": check.get("value", ""),
                "message": f"threshold {check.get('threshold', '')}: "
                f"{check.get('message', '')}",
            }
        )
    for notice in flags.get("notices", []):
        if not notice.get("triggered"):
            continue
        alerts.append(
            {
                "group": group,
                "modality": "STARsolo",
                "level": "NOTICE",
                "title": notice.get("name", ""),
                "formatted_value": "",
                "message": notice.get("message", ""),
            }
        )
    return alerts


def validate_starsolo_group(group: str, run: dict[str, Any]) -> dict[str, Any]:
    """
    Validate one group's STARsolo run.

    ``run`` is what ``qa_gather`` collected:

    - ``run_dir``: the run folder name;
    - ``files``: path relative to the run folder -> size (``None`` if unknown);
    - ``texts``: relative path -> text of each small stats file that was read;
    - ``unreadable``: relative path -> why a listed file could not be read;
    - ``group_fastqc``: basenames in the group-level ``fastqc/`` folder, or
      ``None`` when that folder was not listed (manifest mode);
    - ``inputs``: FASTQ name STAR recorded -> ``{"read_count", "location"}``;
    - ``per_cell_rows``: row count of the per-cell CSV, or ``None`` when the
      deep checks are off.

    Returns ``errors``, ``warnings``, ``alerts``, ``proc_missing``,
    ``process_extra`` (the same shape ``validate_processed_group`` returns for
    Cell Ranger) plus ``info``, one summary-table row.
    """
    errors: list[str] = []
    warnings: list[str] = []

    run_dir = str(run.get("run_dir", ""))
    if run_dir and not is_valid_cellranger_run_dir_name(run_dir):
        errors.append(f"INCORRECT DATE FORMAT: {run_dir} ({group} starsolo run)")

    for path, why in sorted((run.get("unreadable") or {}).items()):
        errors.append(f"STARSOLO ERROR: {group} cannot read {path} ({why})")

    parsed = _parse_texts(group, run.get("texts", {}), errors)
    proc_missing, extra = _check_files(group, run, parsed, errors)
    _check_options(group, parsed, errors, warnings)
    read_info = _check_read_counts(group, run, parsed, errors, warnings)
    _check_read_accounting(group, parsed, errors)
    cells = _check_cell_counts(group, run, parsed, errors)
    passthrough = _check_passthrough(group, parsed, errors)

    resolved = parsed.get("resolved") or {}
    log = parsed.get("log") or {}
    solo = parsed.get("solo") or {}
    summary = parsed.get("summary") or {}
    flags = parsed.get("flags") or {}
    info = {
        "group": group,
        "run_dir": run_dir,
        "star_version": log.get("version"),
        "assay": resolved.get("assay"),
        "species": resolved.get("species"),
        "genome_dir": resolved.get("genome_dir"),
        "genome_fasta": log.get("genome_fasta"),
        "gtf": log.get("gtf"),
        "library_id": resolved.get("library_id"),
        "n_inputs": read_info.get("n_inputs"),
        "reads": read_info.get("reads"),
        "input_reads": read_info.get("input_reads"),
        "input_sources": ";".join(read_info.get("input_sources", [])),
        "cells_called": cells,
        "saturation_star": solo.get("Sequencing Saturation"),
        "saturation_report": summary.get("Sequencing Saturation"),
        "qc_overall": flags.get("overall"),
        "passthrough_fields_checked": passthrough,
    }
    return {
        "errors": errors,
        "warnings": warnings,
        "alerts": _flag_alerts(group, parsed.get("flags")),
        "proc_missing": proc_missing,
        "process_extra": extra,
        "info": info,
        "summary": parsed.get("summary"),
    }


# ---------------------------------------------------------------------------
# trimmed/ validation
# ---------------------------------------------------------------------------


def trimmed_stems(files: dict[str, Any]) -> list[str]:
    """Library stems in a trimmed/ folder: one per R1 FASTQ."""
    return sorted(
        name[: -len(TRIMMED_R1_SUFFIX)]
        for name in files
        if name.endswith(TRIMMED_R1_SUFFIX)
    )


def validate_trimmed_group(
    group: str,
    trimmed: dict[str, Any],
    *,
    min_trimmed_pct: float = MIN_TRIMMED_PCT,
) -> dict[str, Any]:
    """
    Validate one group's ``trimmed/`` folder against its raw CRAM.

    ``trimmed`` carries ``files`` (basename -> size), ``read_counts`` (basename
    of a FASTQ/CRAM -> sidecar ``read_count``), ``raw_read_counts`` (raw CRAM
    basename -> ``read_count``), ``trimmer_stats`` (stem -> parsed stats) and
    ``star_inputs`` (FASTQ names STAR recorded, when the group has a STARsolo
    run).

    Returns ``errors``, ``warnings``, ``missing`` (one dict per stem with gaps),
    ``extra`` and ``rows`` (one table row per stem).
    """
    errors: list[str] = []
    warnings: list[str] = []
    missing: list[dict[str, Any]] = []
    rows: list[dict[str, Any]] = []

    files: dict[str, Any] = trimmed.get("files", {})
    counts: dict[str, int] = trimmed.get("read_counts", {})
    raw_counts: dict[str, int] = trimmed.get("raw_read_counts", {})
    stats: dict[str, dict[str, Any]] = trimmed.get("trimmer_stats", {})

    stems = trimmed_stems(files)
    if not stems:
        errors.append(
            f"TRIMMED ERROR: {group} trimmed/ holds no *{TRIMMED_R1_SUFFIX}; "
            "nothing to check"
        )

    expected: set[str] = set()
    for stem in stems:
        wanted = [stem + ending for ending in TRIMMED_REQUIRED_ENDINGS]
        expected.update(wanted)
        gaps = [w for w in wanted if w not in files]
        if gaps:
            missing.append(
                {
                    "group": f"{group}/trimmed",
                    **{g[len(stem) :]: "Y" for g in gaps},
                }
            )

        r1 = counts.get(stem + TRIMMED_R1_SUFFIX)
        r2 = counts.get(stem + TRIMMED_R2_SUFFIX)
        unmatched = counts.get(stem + "_unmatched.cram")
        raw = raw_counts.get(stem + ".cram")
        stat = stats.get(stem) or {}

        if r1 is None or r2 is None:
            errors.append(
                f"TRIMMED ERROR: {group} {stem} has no readable read_count for "
                + " and ".join(n for n, v in (("R1", r1), ("R2", r2)) if v is None)
            )
        elif r1 != r2:
            errors.append(
                f"READ COUNT ERROR: {group} {stem} trimmed R1 has {r1} reads, R2 {r2}"
            )

        if raw is None:
            warnings.append(
                f"TRIMMED WARNING: {group} {stem} has no raw CRAM read_count "
                f"({stem}.cram-metadata.json); trimmed reads cannot be "
                "reconciled with raw"
            )
        else:
            if r1 is not None and unmatched is not None and r1 + unmatched != raw:
                errors.append(
                    f"READ COUNT ERROR: {group} {stem} trimmed {r1} + unmatched "
                    f"{unmatched} = {r1 + unmatched}, raw CRAM has {raw}"
                )
            if stat and stat.get("input") != raw:
                errors.append(
                    f"READ COUNT ERROR: {group} {stem} trimmer read "
                    f"{stat.get('input')} reads, raw CRAM has {raw}"
                )
        if stat and r1 is not None and stat.get("trimmed") != r1:
            errors.append(
                f"READ COUNT ERROR: {group} {stem} trimmer-stats says "
                f"{stat.get('trimmed')} trimmed reads, R1 sidecar {r1}"
            )

        denominator = raw if raw is not None else stat.get("input")
        pct = 100.0 * r1 / denominator if r1 is not None and denominator else None
        if pct is not None and pct < min_trimmed_pct:
            warnings.append(
                f"LOW TRIMMING RATE: {group} {stem} kept {pct:.1f}% of raw reads "
                f"(< {min_trimmed_pct:g}%); check the trimming profile "
                f"({stat.get('format', 'format unknown')})"
            )
        rows.append(
            {
                "group": group,
                "library": stem,
                "format": stat.get("format"),
                "raw_reads": raw,
                "trimmed_reads": r1,
                "unmatched_reads": unmatched,
                "trimmed_pct": round(pct, 2) if pct is not None else None,
            }
        )

    star_inputs = set(trimmed.get("star_inputs") or [])
    absent = sorted(n for n in star_inputs if n not in files)
    if star_inputs and absent and len(absent) < len(star_inputs):
        # All absent means STAR read raw FASTQs (or another order's); that is
        # the read-count check's business, not a trimmed/ defect.
        warnings.append(
            f"TRIMMED WARNING: {group} STAR read {len(absent)} FASTQ(s) that are "
            f"not in trimmed/: {', '.join(absent)}"
        )

    extra = sorted(f for f in files if f not in expected)
    return {
        "errors": errors,
        "warnings": warnings,
        "missing": missing,
        "extra": extra,
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# Order-level validation
# ---------------------------------------------------------------------------


def _reference_findings(
    infos: list[dict[str, Any]], warnings: list[str], notes: list[str]
) -> None:
    """STAR version spread and the references used, across an order's groups."""
    versions = sorted({str(i["star_version"]) for i in infos if i.get("star_version")})
    if len(versions) > 1:
        warnings.append(
            f"STARSOLO ORDER WARNING: groups ran {len(versions)} STAR versions: "
            + ", ".join(versions)
        )
    references: dict[tuple[str, str, str], int] = {}
    for i in infos:
        key = (
            str(i.get("species") or ""),
            str(i.get("genome_fasta") or ""),
            str(i.get("gtf") or ""),
        )
        references[key] = references.get(key, 0) + 1
    for (species, fasta, gtf), n in sorted(references.items()):
        notes.append(f"REFERENCE: {n} group(s) used {species}: {fasta} + {gtf}")
    if infos:
        warnings.append(
            "REFERENCE PROVENANCE: STARsolo records only the index build paths; "
            "no assembly accession or annotation release is available to check"
        )


def validate_starsolo_order(
    order_info: dict[str, Any],
    group_results: dict[str, dict[str, Any]],
    all_groups: list[str],
) -> dict[str, Any]:
    """
    Order-level STARsolo checks.

    ``order_info`` with ``available`` set to ``False`` means the order-level
    folders were not listed (manifest mode); only the reference summary is
    produced then.  Otherwise it carries ``run_dirs`` (folders under ``STARSolo/``),
    ``files`` (run folder -> relative path -> size), ``run_summary`` (run folder
    -> parsed rows, or absent) and ``sample_map`` (groups, or ``None``).
    ``group_results`` is ``validate_starsolo_group``'s output per group;
    ``all_groups`` is every sample group in the order.

    Returns ``errors``, ``warnings`` and ``notes`` (informational lines).
    """
    errors: list[str] = []
    warnings: list[str] = []
    notes: list[str] = []
    starsolo_groups = sorted(group_results)
    if not starsolo_groups and not order_info.get("run_dirs"):
        return {"errors": errors, "warnings": warnings, "notes": notes}

    infos = [r["info"] for r in group_results.values() if r.get("info")]
    if order_info.get("available") is False:
        # Manifest mode: STARSolo/, starsolo_sample_map.csv and the full group
        # list are not in the manifest, so nothing about them can be asserted.
        notes.append(
            "ORDER-LEVEL STARSOLO CHECKS SKIPPED: a manifest does not list "
            f"{STARSOLO_ORDER_FOLDER}/ or {STARSOLO_SAMPLE_MAP}; run in s3 mode "
            "to check run_summary.csv and the sample map"
        )
        _reference_findings(infos, warnings, notes)
        return {"errors": errors, "warnings": warnings, "notes": notes}

    order_runs: list[str] = list(order_info.get("run_dirs", []))
    group_runs = {
        g: r["info"]["run_dir"] for g, r in group_results.items() if r.get("info")
    }
    for run_dir in sorted(set(group_runs.values())):
        using = [g for g, r in group_runs.items() if r == run_dir]
        if run_dir not in order_runs:
            errors.append(
                f"STARSOLO ORDER ERROR: {len(using)} group(s) use {run_dir} but "
                f"{STARSOLO_ORDER_FOLDER}/{run_dir}/ is missing"
            )
            continue
        files = (order_info.get("files") or {}).get(run_dir, {})
        for name in STARSOLO_ORDER_REQUIRED_FILES:
            if name not in files:
                errors.append(
                    f"STARSOLO ORDER ERROR: {STARSOLO_ORDER_FOLDER}/{run_dir}/"
                    f"{name} is missing"
                )
        rows = (order_info.get("run_summary") or {}).get(run_dir)
        if rows is None:
            continue
        by_sample = {row.get("Sample", ""): row for row in rows}
        absent = sorted(g for g in using if g not in by_sample)
        if absent:
            errors.append(
                f"STARSOLO ORDER ERROR: run_summary.csv ({run_dir}) has no row for "
                f"{len(absent)} group(s): {', '.join(absent[:10])}"
                + (" ..." if len(absent) > 10 else "")
            )
        orphans = sorted(s for s in by_sample if s not in using)
        if orphans:
            errors.append(
                f"STARSOLO ORDER ERROR: run_summary.csv ({run_dir}) lists "
                f"{len(orphans)} sample(s) with no STARsolo output under that "
                f"run: {', '.join(orphans[:10])}"
                + (" ..." if len(orphans) > 10 else "")
            )
        for group in using:
            row = by_sample.get(group)
            summary = group_results[group].get("summary")
            if row is None or summary is None:
                continue
            differing = []
            for metric, value in summary.items():
                if metric not in row:
                    continue
                same = _same_number(value, row[metric])
                if same is None:
                    same = str(value).strip() == str(row[metric]).strip()
                if not same:
                    differing.append(metric)
            if differing:
                errors.append(
                    f"STARSOLO ORDER ERROR: run_summary.csv row for {group} "
                    f"differs from {group}_summary.csv in: "
                    + ", ".join(differing[:6])
                    + (" ..." if len(differing) > 6 else "")
                )

    sample_map = order_info.get("sample_map")
    if sample_map is None:
        if starsolo_groups:
            warnings.append(
                f"STARSOLO ORDER WARNING: {STARSOLO_SAMPLE_MAP} not found; cannot "
                "tell groups that were never submitted from groups whose output "
                "is missing"
            )
    else:
        mapped = set(sample_map)
        lost = sorted(g for g in mapped if g not in group_results)
        if lost:
            errors.append(
                f"STARSOLO ORDER ERROR: {len(lost)} group(s) are in "
                f"{STARSOLO_SAMPLE_MAP} but have no STARsolo output: "
                + ", ".join(lost[:10])
                + (" ..." if len(lost) > 10 else "")
            )
        unmapped = sorted(g for g in starsolo_groups if g not in mapped)
        if unmapped:
            warnings.append(
                f"STARSOLO ORDER WARNING: {len(unmapped)} group(s) have STARsolo "
                f"output but are not in {STARSOLO_SAMPLE_MAP}: "
                + ", ".join(unmapped[:10])
            )
        not_submitted = sorted(
            g for g in all_groups if g not in mapped and g not in group_results
        )
        if not_submitted:
            notes.append(
                f"NOT SUBMITTED TO STARSOLO: {len(not_submitted)} group(s) are "
                f"absent from {STARSOLO_SAMPLE_MAP} and have no STARsolo output: "
                + ", ".join(not_submitted)
            )

    _reference_findings(infos, warnings, notes)
    return {"errors": errors, "warnings": warnings, "notes": notes}
