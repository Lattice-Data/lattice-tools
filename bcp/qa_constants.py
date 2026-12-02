"""
Constants for QA pipeline: chemistries, assays, expected cellranger and raw file patterns.
"""

import re
from datetime import datetime

chemistries = {
    "Single Cell 5' R2-only v3": "5p",
    "Single Cell 5' R2-only": "5p",
    "Single Cell 3' v4 (polyA)": "3p",
    "Single Cell 3' v3": "3p",
    "Flex Gene Expression": "flex",
    "GEM-X Flex v2": "flex",
}

valid_assays = [
    "CRI",
    "GEX",
    "ATAC",
    "viral_ORF",
    "GEX_hash_oligo",
    "hash_oligo",
    "ADT",
    "HTO",
    "ADT_HTO",
]

# Raw pipeline types supported by qa.ipynb / qa_checks (normalize casing via qa_mods.normalize_raw_assay)
ALLOWED_RAW_ASSAYS = frozenset(
    (
        "10x",
        "10x_cram",
        "10x_viral_ORF",
        "sci_jumbo",
        "sci_plex",
        "scale",
        "seahub_sci",
    )
)

# https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-3p-outputs-cellplex
# https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-flex-outputs-frp
# https://www.10xgenomics.com/support/software/cell-ranger/latest/analysis/outputs/cr-outputs-gex-overview
cellranger_ignore = [
    "analysis",
    "cloupe",
    "cell_types",
]

cellranger_expected = {
    "cellranger-9.0.1": {
        "nonflex": {
            "outs": [
                "config.csv",
                "multi/count/raw_feature_bc_matrix.h5",
                "multi/count/raw_feature_bc_matrix.tar.gz",
                "multi/count/raw_molecule_info.h5",
                "multi/count/unassigned_alignments.bam",
                "multi/count/unassigned_alignments.bam.bai",
            ],
            "per_sample": [
                "count/sample_alignments.bam",
                "count/sample_alignments.bam.bai",
                "count/sample_filtered_barcodes.csv",
                "count/sample_filtered_feature_bc_matrix.h5",
                "count/sample_filtered_feature_bc_matrix.tar.gz",
                "count/sample_molecule_info.h5",
                "metrics_summary.csv",
                "web_summary.html",
            ],
        },
        "flex": {
            "outs": [
                "config.csv",
                "multi/count/raw_feature_bc_matrix.h5",
                "multi/count/raw_feature_bc_matrix.tar.gz",
                "multi/count/raw_molecule_info.h5",
                "multi/count/raw_probe_bc_matrix.h5",
            ],
            "per_sample": [
                "count/probe_set.csv",
                "count/sample_filtered_barcodes.csv",
                "count/sample_filtered_feature_bc_matrix.h5",
                "count/sample_filtered_feature_bc_matrix.tar.gz",
                "count/sample_molecule_info.h5",
                "count/sample_raw_feature_bc_matrix.h5",
                "count/sample_raw_feature_bc_matrix.tar.gz",
                "count/sample_raw_probe_bc_matrix.h5",
                "metrics_summary.csv",
                "web_summary.html",
            ],
        },
    },
    "cellranger-10.0.0": {
        "nonflex": {
            "outs": [
                "config.csv",
                "filtered_feature_bc_matrix/barcodes.tsv.gz",
                "filtered_feature_bc_matrix/features.tsv.gz",
                "filtered_feature_bc_matrix/matrix.mtx.gz",
                "filtered_feature_bc_matrix.h5",
                "qc_library_metrics.csv",
                "qc_report.html",
                "qc_sample_metrics.csv",
                "raw_feature_bc_matrix/barcodes.tsv.gz",
                "raw_feature_bc_matrix/features.tsv.gz",
                "raw_feature_bc_matrix/matrix.mtx.gz",
                "raw_feature_bc_matrix.h5",
                "raw_molecule_info.h5",
            ],
            "per_sample": [
                "sample_filtered_feature_bc_matrix/barcodes.tsv.gz",
                "sample_filtered_feature_bc_matrix/features.tsv.gz",
                "sample_filtered_feature_bc_matrix/matrix.mtx.gz",
                "sample_raw_feature_bc_matrix/barcodes.tsv.gz",
                "sample_raw_feature_bc_matrix/features.tsv.gz",
                "sample_raw_feature_bc_matrix/matrix.mtx.gz",
                "metrics_summary.csv",
                "sample_filtered_barcodes.csv",
                "sample_filtered_feature_bc_matrix.h5",
                "sample_molecule_info.h5",
                "sample_raw_feature_bc_matrix.h5",
                "web_summary.html",
            ],
        },
        "flex": {
            "outs": [
                "config.csv",
                "filtered_feature_bc_matrix/barcodes.tsv.gz",
                "filtered_feature_bc_matrix/features.tsv.gz",
                "filtered_feature_bc_matrix/matrix.mtx.gz",
                "filtered_feature_bc_matrix.h5",
                "probe_set.csv",
                "qc_library_metrics.csv",
                "qc_report.html",
                "qc_sample_metrics.csv",
                "raw_feature_bc_matrix/barcodes.tsv.gz",
                "raw_feature_bc_matrix/features.tsv.gz",
                "raw_feature_bc_matrix/matrix.mtx.gz",
                "raw_feature_bc_matrix.h5",
                "raw_molecule_info.h5",
                "raw_probe_bc_matrix.h5",
            ],
            "per_sample": [
                "metrics_summary.csv",
                "sample_filtered_barcodes.csv",
                "sample_filtered_feature_bc_matrix.h5",
                "sample_filtered_feature_bc_matrix/barcodes.tsv.gz",
                "sample_filtered_feature_bc_matrix/features.tsv.gz",
                "sample_filtered_feature_bc_matrix/matrix.mtx.gz",
                "sample_molecule_info.h5",
                "sample_raw_feature_bc_matrix.h5",
                "sample_raw_feature_bc_matrix/barcodes.tsv.gz",
                "sample_raw_feature_bc_matrix/features.tsv.gz",
                "sample_raw_feature_bc_matrix/matrix.mtx.gz",
                "sample_raw_probe_bc_matrix.h5",
                "web_summary.html",
            ],
        },
    },
    "count": {
        "outs": [
            "filtered_feature_bc_matrix/barcodes.tsv.gz",
            "filtered_feature_bc_matrix/features.tsv.gz",
            "filtered_feature_bc_matrix/matrix.mtx.gz",
            "filtered_feature_bc_matrix.h5",
            "metrics_summary.csv",
            "molecule_info.h5",
            "possorted_genome_bam.bam",
            "possorted_genome_bam.bam.bai",
            "raw_feature_bc_matrix/barcodes.tsv.gz",
            "raw_feature_bc_matrix/features.tsv.gz",
            "raw_feature_bc_matrix/matrix.mtx.gz",
            "raw_feature_bc_matrix.h5",
            "web_summary.html",
        ]
    },
}

# 10.1.0 ships the same outs/per_sample layout as 10.0.0, so alias the entry
# instead of copying it -- a copy would let the two drift apart silently.
cellranger_expected["cellranger-10.1.0"] = cellranger_expected["cellranger-10.0.0"]

# Versions that write the flattened outs layout (matrices at the top of outs/,
# feature_reference.csv beside them, no multi/count/ subtree). Everything else
# is treated as the older nested layout.
CELLRANGER_FLAT_LAYOUT = frozenset(
    (
        "cellranger-10.0.0",
        "cellranger-10.1.0",
    )
)

# Versions QA accepts, oldest first (the order the error message lists them in).
# 9.0.1 and 10.x may each be count or multi (10.x is usually multi).
CELLRANGER_SUPPORTED_VERSIONS = ("cellranger-9.0.1",) + tuple(
    sorted(CELLRANGER_FLAT_LAYOUT)
)

# One 10.0.0 build was run in the cloud with a git-describe suffix; it differed
# only in bundled online documentation, so normalize it to the plain version.
CELLRANGER_VERSION_ALIASES = {
    "cellranger-10.0.0-5-g8638ac84de": "cellranger-10.0.0",
}

# metrics_summary.csv read metrics, grouped by Fastq ID. Total sequenced reads
# are split across two rows: the reads Cell Ranger kept plus the short reads it
# skipped. 10.1.0 renamed the first row from "Number of reads" to "Number of
# reads analyzed"; see parse_met_summ.
METRICS_SUMMARY_READS_TOTAL = "Number of reads"
METRICS_SUMMARY_READS_ANALYZED = "Number of reads analyzed"
METRICS_SUMMARY_READS_SKIPPED = "Number of short reads skipped"
METRICS_SUMMARY_READ_METRICS = frozenset(
    (
        METRICS_SUMMARY_READS_TOTAL,
        METRICS_SUMMARY_READS_ANALYZED,
        METRICS_SUMMARY_READS_SKIPPED,
    )
)

# Library Type in metrics_summary.csv -> report key consumed by
# validate_processed_group, which pairs "<assay>_reads" against the raw counts
# keyed by the assay in the FASTQ filename.
METRICS_SUMMARY_LIBRARY_TYPES = {
    "Gene Expression": "GEX_reads",
    "CRISPR Guide Capture": "CRI_reads",
}

# Library tabs in a cellranger multi web_summary.html (keys of
# data["library"]["data"]) whose alerts QA reports, mapped to the modality
# label in the process alerts table. parse_web_summ stores each tab's alerts
# as "<tab key without _tab>_alerts" (gex_alerts, vdj_t_alerts, ...). A tab
# the run did not produce is None in the JSON (9.0.1) or absent (10.x) and is
# skipped. This lists every library tab seen in 9.0.1 and 10.x web summaries.
# A *_tab key not listed here still has its alerts reported, under the raw
# key, with a CR WARNING asking for it to be added.
WEB_SUMMARY_ALERT_TABS = {
    "gex_tab": "GEX",
    "crispr_tab": "CRI",
    "vdj_t_tab": "VDJ-T",
    "vdj_t_gd_tab": "VDJ-T-GD",
    "vdj_b_tab": "VDJ-B",
    "antibody_tab": "ADT",
    "antigen_tab": "Antigen",
    "custom_feature_tab": "Custom",
    "cmo_tab": "CMO",
    "hashtag_tab": "HTO",
}

# Sample tabs in a cellranger multi web_summary.html (keys of
# data["per_sample"][i]["data"]) whose alerts QA reports, mapped to the
# modality label in the process alerts table. These are the tabs Cell Ranger
# writes at sample level (cr_websummary multi/websummary.rs, 9.0.1 to 10.1.0).
# Cell annotation exists only at sample level: 9.0.1 and 10.0.0 write one
# cell_annotation_tab, 10.1.0 writes cell_annotation_tabs, a list of tabs.
# cmo_tab and hashtag_tab exist only at library level. A tab the run did not
# produce is absent or None in the JSON and is skipped; a sample tab not
# listed here is warned about.
WEB_SUMMARY_SAMPLE_ALERT_TABS = {
    "gex_tab": "GEX",
    "crispr_tab": "CRI",
    "vdj_t_tab": "VDJ-T",
    "vdj_t_gd_tab": "VDJ-T-GD",
    "vdj_b_tab": "VDJ-B",
    "antibody_tab": "ADT",
    "antigen_tab": "Antigen",
    "custom_feature_tab": "Custom",
    "cell_annotation_tab": "CellAnnotate",
    "cell_annotation_tabs": "CellAnnotate",
}

raw_expected = {
    "sci_jumbo": [
        ".cram",
        ".cram-metadata.json",
        ".csv",
        ".json",
        "_trimmer-failure_codes.csv",
        "_trimmer-stats.csv",
        "_FlowQ.metric",
        "_SNVQ.metric",
    ],
    "sci_plex": [
        ".cram",
        ".cram-metadata.json",
        ".csv",
        ".json",
        "_trimmer-failure_codes.csv",
        "_trimmer-stats.csv",
    ],
    "10x": [
        ".csv",
        ".json",
        "_trimmer-failure_codes.csv",
        "_trimmer-stats.csv",
        "_unmatched.cram",
        "_unmatched.cram-metadata.json",
        "_unmatched.csv",
        "_unmatched.json",
        "_S1_L001_R1_001.csv",
        "_S1_L001_R1_001.fastq.gz",
        "_S1_L001_R1_001.fastq.gz-metadata.json",
        "_S1_L001_R1_001.json",
        "_S1_L001_R2_001.csv",
        "_S1_L001_R2_001.fastq.gz",
        "_S1_L001_R2_001.fastq.gz-metadata.json",
        "_S1_L001_R2_001.json",
    ],
    "10x_viral_ORF": [
        ".csv",
        ".json",
        "_trimmer-failure_codes.csv",
        "_trimmer-stats.csv",
        ".cram",
        ".cram-metadata.json",
        "_FlowQ.metric",
        "_SNVQ.metric",
    ],
    "10x_cram": [
        ".cram",
        ".cram-metadata.json",
        ".csv",
        ".json",
        "_FlowQ.metric",
        "_SNVQ.metric",
        "_trimmer-failure_codes.csv",
        "_trimmer-stats.csv",
    ],
    "scale": [],
    "seahub_sci": [
        ".trim.cram",
        ".trim.csv",
        ".trim.stderr",
        ".trim.stdout",
        ".trim_fail.csv",
    ],
}

raw_optional = {
    "10x": [
        # The Ultima conversion/trimming step writes ``_sample.fastq.gz`` for
        # some tails and not others, and nothing downstream reads it, so its
        # absence is not a delivery defect. mapping_validation applies the same
        # rule (TENX_FASTQ_REQUIRED_PER_TAIL_ARTIFACTS in sop_artifacts).
        "_S1_L001_R1_001_sample.fastq.gz",
        "_S1_L001_R1_001_sample.fastq.gz-metadata.json",
        "_S1_L001_R2_001_sample.fastq.gz",
        "_S1_L001_R2_001_sample.fastq.gz-metadata.json",
        ".scRNA.applicationQC.h5",
        ".scRNA.applicationQC.html",
        "_Log.final.out",
        "_Log.out",
        "_Log.progress.out",
        "_ReadsPerGene.out.tab",
        "_SJ.out.tab",
    ],
    "10x_cram": [
        "_extract_stats.h5",
    ],
    "scale": [],
    "seahub_sci": [
        ".trim.cram-metadata.json",
    ],
}

# ---------------------------------------------------------------------------
# Illumina deliveries (sequencing_type="Illumina")
#
# Layout, flat in one directory:
#   {proj}/{Order#}/{GroupID}/raw/
#       {FlowcellID}_CopyComplete.txt           <- eight flowcell-level files
#       ...
#       {FlowcellID}_{GroupID}_{Assay}_S{n}_L00#_{READ}_001.fastq.gz
#       ...and a *-metadata.json sidecar beside each fastq.
#
# This does not fit the "beginning + endings" model the Ultima tables above
# drive: the flowcell files are keyed by Flowcell ID, one set per directory
# rather than one per library, and the S-number and lane both vary, so the
# fastq names cannot be enumerated as literal endings.  check_expected_raw_files
# therefore branches on sequencing_type rather than looking anything up here.
#
# Illumina is supported for 10x only; resolve_qa_run_context rejects any other
# assay, so there is deliberately no per-assay table in this section.
# ---------------------------------------------------------------------------

ALLOWED_SEQUENCING_TYPES = frozenset(("Ultima", "Illumina"))

# Assays an Illumina delivery is supported for.
ILLUMINA_RAW_ASSAYS = frozenset(("10x",))

# The eight files expected once per flowcell.  The separator is part of each
# suffix so a single concatenation against the flowcell ID builds every
# expected name.
ILLUMINA_FLOWCELL_FILE_SUFFIXES = (
    "_CopyComplete.txt",
    "_Manifest.tsv",
    "_RTAComplete.txt",
    "_RTAExited.txt",
    "_RunCompletionStatus.xml",
    "_RunInfo.xml",
    "_RunParameters.xml",
    "_Logs.zip",
)

# The flowcell file carrying <PlannedReads>, which says which reads to expect.
ILLUMINA_RUN_PARAMETERS_SUFFIX = "_RunParameters.xml"

# A flowcell ID carries no separator (e.g. 22YKTVLT4). Required so a stray
# "FOO-BAR_Logs.zip" is not read as a flowcell named "FOO-BAR".
ILLUMINA_FLOWCELL_ID_RE = re.compile(r"^[A-Za-z0-9]+$")

# {FlowcellID}_{GroupID}_{Assay}_S{n}_L00#_{READ}_001.fastq.gz
# e.g. B23YTVYLT4_BCP_1_U3_GEX_S3_L002_R1_001.fastq.gz
#
# Every separator is an underscore, and a GroupID may contain more of them
# (``BCP_1_U3``), so the flowcell is found by its shape rather than by a unique
# delimiter: it is alphanumeric -- the same rule as ILLUMINA_FLOWCELL_ID_RE -- so
# it ends at the first underscore.  ``group`` is non-greedy and ends where the
# assay token is followed by ``_S{n}_L{lane}``, which is what keeps an assay-
# shaped word inside a GroupID from being taken as the assay.  A flowcell ID
# containing a non-alphanumeric character would not parse; this regex is the
# single place to widen if that ever shows up in a real delivery.
# The modalities an Illumina fastq name may carry, in the order the flowcell
# table lists them. Separate from ``valid_assays``, which describes Ultima
# deliveries and has no ADT/HTO/BCR/TCR: an Illumina fastq for one of those
# would otherwise match nothing and drop out of every check.
ILLUMINA_MODALITIES = (
    "GEX",
    "CRI",
    "ATAC",
    "viral_ORF",
    "ADT",
    "HTO",
    "ADT_HTO",
    "BCR",
    "TCR",
)
# Longest-first, so ADT_HTO is preferred over ADT / HTO.
_ILLUMINA_MODALITY_ALTERNATION = "|".join(
    sorted(map(re.escape, ILLUMINA_MODALITIES), key=len, reverse=True)
)

ILLUMINA_FASTQ_RE = re.compile(
    rf"^(?P<flowcell>[A-Za-z0-9]+)_(?P<group>.+?)_(?P<assay>{_ILLUMINA_MODALITY_ALTERNATION})"
    r"_S(?P<sample>\d+)_L(?P<lane>\d{3})_(?P<read>R[123]|I[12])_(?P<chunk>\d+)"
    r"\.fastq\.gz$"
)

# Shaped like an Illumina fastq but with any modality token. A name that matches
# this and not ILLUMINA_FASTQ_RE has a modality QA does not recognise (VDJ, a
# lowercase gex, ...); without this it would parse as nothing and appear only
# in raw_extra.txt. No modality is extracted: GroupIDs may contain underscores,
# so where the group ends and the modality begins is ambiguous.
ILLUMINA_FASTQ_LOOSE_RE = re.compile(
    r"^[A-Za-z0-9]+_.+_S\d+_L\d{3}_(?:R[123]|I[12])_\d+\.fastq\.gz$"
)

# <Read ReadName="..."> values in RunParameters.xml -> the token that appears in
# the fastq filename.  Names outside this map are ignored rather than rejected:
# an unfamiliar planned read is not a reason to fail a delivery.
ILLUMINA_PLANNED_READ_MAP = {
    "Read1": "R1",
    "Read2": "R2",
    "Index1": "I1",
    "Index2": "I2",
}

# Expected read types when a flowcell's RunParameters.xml is missing or
# unreadable: all four, so a missing index read is reported rather than
# assumed absent.
ILLUMINA_DEFAULT_PLANNED_READS = ("R1", "R2", "I1", "I2")

# ---------------------------------------------------------------------------
# SeaHub lab raw upload patterns ({lab}-seahub-bcp buckets)
#
# SOP layout:
#   s3://czi-{lab}/{lastname}-{projectname}/{ExperimentID}/raw/{sublibrary}/{wafer}/
# SOP filename:
#   {wafer}-{sublibrary}[_{well}]_{sublibrary type}-{UG}-{barcode}.trim.*
#
# Known-good examples:
#   .../labbeta-seahub-bcp/CHEM3-R100/raw/R100E/441389/
#       441389-R100E_GEX_hash_oligo-Z0001-CAGCTCGAATGCGAT.trim.cram
#   .../labalpha-seahub-bcp/REF3/raw/REF3_P05_2/436830/
#       436830-REF3_P05_2_A10_GEX_hash_oligo-Z0169-CTCGCAATAGATGAT.trim.cram
#
# The ExperimentID is not a filename field: it appears in the first example
# only because it is part of that project's sublibrary name, and is absent from
# the second example.  ExperimentID may contain hyphens (``CHEM3-R100``), so
# path segments must never be hyphen-split.
# ---------------------------------------------------------------------------

# Sublibrary types valid for SeaHub, narrower than ``valid_assays`` (which also
# carries ATAC and viral_ORF).  Ordered longest-first so alternation in
# SEAHUB_STEM_RE prefers ``GEX_hash_oligo`` over ``GEX`` / ``hash_oligo``.
SEAHUB_SUBLIBRARY_TYPES: tuple[str, ...] = (
    "GEX_hash_oligo",
    "hash_oligo",
    "GEX",
    "CRI",
)

# Both suffix tuples are ordered longest-first so ``.cram-metadata.json`` is
# never truncated by ``.cram``.
SEAHUB_TRIM_SUFFIXES: tuple[str, ...] = (
    ".trim.cram-metadata.json",
    ".trim_fail.csv",
    ".trim.cram",
    ".trim.csv",
    ".trim.stderr",
    ".trim.stdout",
)

# Non-compliant family seen in real uploads: the same six trim artifacts with
# the ``.trim`` infix dropped.  Recognised so completeness still runs against
# what was actually delivered (which is how a genuinely absent CRAM surfaces),
# then reported as a ``missing_trim_infix`` SOP violation.
SEAHUB_BARE_SUFFIXES: tuple[str, ...] = (
    ".cram-metadata.json",
    "_fail.csv",
    ".cram",
    ".csv",
    ".stderr",
    ".stdout",
)

# Maps a bare-family suffix to the SOP suffix it should have carried.
SEAHUB_BARE_TO_TRIM_SUFFIX: dict[str, str] = {
    ".cram-metadata.json": ".trim.cram-metadata.json",
    "_fail.csv": ".trim_fail.csv",
    ".cram": ".trim.cram",
    ".csv": ".trim.csv",
    ".stderr": ".trim.stderr",
    ".stdout": ".trim.stdout",
}

SEAHUB_TRIM_TO_BARE_SUFFIX: dict[str, str] = {
    trim: bare for bare, trim in SEAHUB_BARE_TO_TRIM_SUFFIX.items()
}

# Bare-family counterpart of raw_optional["seahub_sci"], derived so the optional
# set has a single source of truth. There is no SEAHUB_BARE_EXPECTED beside it:
# completeness asks which artifact *kinds* arrived, under either spelling, so the
# bare-family required set had nothing left to answer.
SEAHUB_BARE_OPTIONAL: tuple[str, ...] = tuple(
    SEAHUB_TRIM_TO_BARE_SUFFIX[ending] for ending in raw_optional["seahub_sci"]
)

# Suffixes that carry per-well trimmer failure counts, in either family.
# One entry, not two: ".trim_fail.csv" ends with "_fail.csv", so under the
# endswith test that reads this it was never doing any work.
SEAHUB_FAIL_SUFFIXES: tuple[str, ...] = ("_fail.csv",)

# fastq_log bucket for wells whose filename omits the sublibrary type, so they
# stay visible in per-sublibrary counts instead of dropping out.  The missing
# type itself is reported as an invalid_sublibrary_type SOP violation.
SEAHUB_UNTYPED_LABEL = "UNTYPED"

_SEAHUB_TYPE_ALT = "|".join(SEAHUB_SUBLIBRARY_TYPES)

# Group is non-greedy so ``R100E_GEX_hash_oligo`` parses as group ``R100E``
# plus type ``GEX_hash_oligo``; a greedy group would instead yield group
# ``R100E_GEX`` plus type ``hash_oligo``.
SEAHUB_STEM_RE = re.compile(
    rf"^(?P<wafer>\d{{6,8}})-(?P<group>.+?)"
    rf"_(?P<assay>{_SEAHUB_TYPE_ALT})"
    r"-(?P<ug>Z\d{4})-(?P<barcode>[ACGT]+)$"
)

# Relaxed variant for stems that omit the sublibrary type entirely, so wafer /
# UG / barcode stay recoverable for reporting and cross-bucket matching.
SEAHUB_STEM_NO_TYPE_RE = re.compile(
    r"^(?P<wafer>\d{6,8})-(?P<group>.+?)"
    r"-(?P<ug>Z\d{4})-(?P<barcode>[ACGT]+)$"
)

# A bare token standing alone as a wafer, anchored both ends.  The two stem
# patterns embed ``\d{6,8}`` inside a larger expression, so this is the first
# place a token has to prove it is a wafer on its own -- which matters because a
# wafer is about to become a *search* term against the vendor bucket, and an
# unvalidated one (``REF3_P04_1`` off a sublibrary folder, or ``437120_old``)
# would be searched for as readily as a real one.  The bound is 6-8 to match
# those two patterns exactly: wider makes a wafer discoverable but unparseable,
# narrower the reverse.  Every wafer measured across the real listings is 6
# digits; 7 and 8 are permitted but unobserved.
SEAHUB_WAFER_RE = re.compile(r"^\d{6,8}$")

# The one path segment every vendor layout agrees on, and the folder name the
# wafer descent stops at.  Named rather than inlined because two things have to
# agree about it: the descent looks for a child folder called this, and
# normalize_search_roots refuses a root that already contains one.
SEAHUB_RAW_SEGMENT = "raw"

# How many delimiter levels below a search root the descent will look for a
# `raw` folder.  A bucket root needs three to reach it
# ({project}/{order}/{ExperimentID}/raw), so 4 tolerates one unexpected level of
# nesting and still stops a mistyped root walking a whole bucket's folder tree.
SEAHUB_SEARCH_MAX_DEPTH = 4

# Hard ceiling on delimiter listings per descent.  Exceeding it stops the walk
# and is reported, rather than raising: a partial answer with a loud row beats a
# cell that dies, and the alternative to a ceiling is an unbounded walk of
# whatever the operator happened to point at.
SEAHUB_SEARCH_MAX_LISTINGS = 4000

SEAHUB_WELL_RE = re.compile(r"^[A-H]\d{1,2}$")

SEAHUB_PLATE_SIZES = frozenset({48, 96})

# A wafer token repeated at the head of the stem (``437120-437120-...``), seen on
# six of REF3's seven sublibraries.  Two capture groups rather than a
# backreference so callers can distinguish the two cases: the SOP rule fires only
# when they are equal, and the rename mapping refuses to normalize when they
# differ (two different wafers is not a repair QA can guess at).
SEAHUB_DOUBLED_WAFER_RE = re.compile(r"^(?P<first>\d{6,8})-(?P<second>\d{6,8})-")

# A bulk-download counter appended to a duplicate name (``ug-icon.png.1``).
# Stripped only to form an additional classification candidate, never to rewrite.
SEAHUB_DOWNLOAD_DUP_SUFFIX_RE = re.compile(r"\.\d+$")

# Browser/tool leftovers found sitting in raw folders.  ``.txt`` is deliberately
# absent: an unrecognized ``.txt`` must stay ``unexpected_suffix`` rather than be
# waved through as junk.  Named ``.txt`` files are listed individually below.
SEAHUB_NON_SEQ_EXTENSIONS = frozenset(
    {".html", ".htm", ".png", ".jpg", ".jpeg", ".gif", ".svg", ".ico", ".css", ".js"}
)
SEAHUB_NON_SEQ_BASENAMES = frozenset({"urls.txt", ".ds_store", "thumbs.db"})
SEAHUB_NON_SEQ_NAME_RES = (re.compile(r"^objects_list[-_.].*\.txt$"),)

# How widely one violation applies, which drives dedup when reporting.  An
# upload-scope defect is one fact about the bucket or project, not one fact per
# object beneath it.  There is no ``folder`` scope: the only rule that ever used
# it was ``sublibrary_folder_truncated``, and an elided ExperimentID prefix on a
# sublibrary folder is now an accepted spelling rather than a defect.
SEAHUB_VIOLATION_SCOPES = ("object", "stem", "suffix", "upload")

# The closed set of SOP rule names.  Kept explicit so a typo in a new rule shows
# up as a test failure rather than as a silently missing category.
SEAHUB_SOP_RULES = frozenset(
    {
        "bad_bucket",
        "lab_project_mismatch",
        "bad_path_depth",
        "unexpected_suffix",
        "no_recognized_artifacts",
        "non_sequencing_artifact",
        "missing_trim_infix",
        "duplicated_wafer_token",
        "repeated_token",
        "unparseable_stem",
        "invalid_sublibrary_type",
        "wafer_mismatch",
        "sublibrary_mismatch",
        "bad_well",
    }
)

# A vendor order label (``NVUS0000000000-11``).  Used only to label a source
# prefix that yielded no objects; per-object derivation is positional.
SEAHUB_VENDOR_ORDER_RE = re.compile(r"^[A-Z]{2,}\d{6,}-\d{2,}$")
SEAHUB_UNKNOWN_ORDER_LABEL = "UNKNOWN_ORDER"

# Per-well roll-up vocabulary.  DISPLAY order only — precedence when a well
# qualifies for several is documented on the roll-up itself.
SEAHUB_WELL_VERDICTS = ("COMPLIANT", "RENAMEABLE", "DATA_GAP", "UNKNOWN")

# Defects a rename can repair.  Everything else in SEAHUB_SOP_RULES describes a
# fact about the data that renaming cannot fix.  Documentation, not the decision:
# the per-well roll-up asks ``RenameProposal.renameable`` directly, so the two
# headline CSVs cannot disagree about what is moveable.  Kept in step with the
# code by ``test_renameable_set_matches_what_proposals_carry``.
SEAHUB_RENAMEABLE_SOP_TYPES = frozenset(
    {
        "missing_trim_infix",
        "duplicated_wafer_token",
        "invalid_sublibrary_type",
        # Repairable only because it is appended *after* the vendor group is
        # confirmed; with no vendor the mismatch path returns unresolved instead.
        "sublibrary_mismatch",
    }
)

SEAHUB_RENAME_STATUSES = ("rename", "blocked", "unresolved", "not_data")
SEAHUB_RENAME_NAME_SOURCES = ("vendor", "inferred")
SEAHUB_RENAME_FIELD_SEP = "|"

# ---------------------------------------------------------------------------
# Scale raw file patterns
#
# Scale filenames do not follow the "{beginning}{suffix}" convention used by
# 10x / sci assays, so we validate them via regex in check_extra_raw_files
# instead of the raw_expected suffix mechanism.
# ---------------------------------------------------------------------------

# Per-RT file: well position (row 1-12, column A-H) before the extension.
# Production uses underscore (e.g. _5B.cram); some paths use hyphen (-12H.csv).
SCALE_RT_FILE_RE = re.compile(r"[_-]\d{1,2}[A-H]\.(cram|csv|json)$")

# Aggregate file produced per sublibrary: trimmer stats, trimmer failure codes,
# and unmatched reads. Prefix may be _ or -; failure codes file may use
# trimmer-failure-codes or trimmer-failure_codes (underscore before "codes").
SCALE_AGGREGATE_FILE_RE = re.compile(
    r"[_-](trimmer-failure-codes\.csv|trimmer-failure_codes\.csv|trimmer-stats\.csv"
    r"|unmatched\.(cram|csv|json))$"
)

# Relaxed variant: additionally accepts the truncated alias ``..._stats.csv``
# / ``...-stats.csv`` (collaborator-generated files missing the ``trimmer-``
# token). Used only when QARunContext.allow_truncated_stats_name=True.
SCALE_AGGREGATE_FILE_RELAXED_RE = re.compile(
    r"[_-](trimmer-failure-codes\.csv|trimmer-failure_codes\.csv|trimmer-stats\.csv"
    r"|stats\.csv|unmatched\.(cram|csv|json))$"
)

# Wafer-level housekeeping files (no sublibrary / assay prefix).
SCALE_WAFER_MISC_RE = re.compile(
    r"^(\d{6,8}_(SequencingInfo\.json|LibraryInfo\.xml)"
    r"|merged_trimmer-(failure_codes|stats)\.csv)$"
)

SCALE_WORKFLOW_REQUIRED_PARAMS = {
    "bamOut": "true",
    "scalePlex": "true",
    "scalePlexAssignmentMethod": "fc",
}

SCALE_SAMPLES_FORBIDDEN_COLUMNS = frozenset({"scalePlexBarcodes"})

# Run folder under processed/cellranger/: ISO date or legacy underscores, optional tag suffix.
_RUN_DIR_PATTERNS: tuple[tuple[str, re.Pattern[str]], ...] = (
    ("%Y-%m-%d", re.compile(r"^(\d{4}-\d{2}-\d{2})(?:_.*)?$")),
    ("%Y_%m_%d", re.compile(r"^(\d{4}_\d{2}_\d{2})(?:_.*)?$")),
)


def is_valid_cellranger_run_dir_name(name: str) -> bool:
    """
    True if ``name`` looks like a Cell Ranger run directory under ``processed/cellranger/``.

    Accepts:

    - ``Run_2025-01-10``
    - ``Run_2026-02-28_biohub`` (date + optional ``_tag`` suffix)
    - ``Run_2025_12_31`` (underscore-separated date, as used by some providers)
    """
    if not name.startswith("Run_") or "/" in name:
        return False
    rest = name[4:]
    for fmt, pat in _RUN_DIR_PATTERNS:
        m = pat.match(rest)
        if not m:
            continue
        try:
            datetime.strptime(m.group(1), fmt)
        except ValueError:
            return False
        return True
    return False
