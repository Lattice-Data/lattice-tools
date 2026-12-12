from __future__ import annotations

DEFAULT_H5_TARGET_FILENAME = "sample_filtered_feature_bc_matrix.h5"

# The pipeline that wrote an h5 is the folder right below processed/:
# {GroupID}/processed/starsolo/Run_{date}/h5/... is STARsolo, and anything
# else under processed/ (processed/cellranger/..., or an older layout) is Cell
# Ranger. A GroupID can hold both.
PIPELINE_CELLRANGER = "cellranger"
PIPELINE_STARSOLO = "starsolo"
PIPELINES = (PIPELINE_CELLRANGER, PIPELINE_STARSOLO)
PIPELINE_LABELS = {
    PIPELINE_CELLRANGER: "Cell Ranger",
    PIPELINE_STARSOLO: "STARsolo",
}
# Default h5 basename per pipeline; --target-filename replaces both.
DEFAULT_H5_TARGET_FILENAMES = {
    PIPELINE_CELLRANGER: DEFAULT_H5_TARGET_FILENAME,
    PIPELINE_STARSOLO: "filtered_feature_bc_matrix.h5",
}
# Written by the STARsolo pipeline beside h5/, before STAR ran: its r1_files
# and r2_files lines name the FASTQs STAR read (trimmed/ or raw/, and the
# FASTQs it pooled from sibling orders).
STARSOLO_RESOLVED_RUN = "star/resolved_run.txt"

# Info TSV column naming the pipeline each h5 came from.
PIPELINE_COLUMN = "pipeline"

FASTQ_COLUMNS = [
    "filename",
    "s3_uri",
    "read",
    "lane",
    "size_bytes",
    "crc64nvme_base64",
    "read_count",
    "crc_error",
    "metadata_error",
]

CRAM_COLUMNS = [
    "filename",
    "s3_uri",
    "size_bytes",
    "crc64nvme_base64",
    "read_count",
    "crc_error",
    "metadata_error",
]

# Appended to the diagnostic TSVs so the blank SequenceFileSet.library column can
# be filled by lookup: sample_dir keys the CRO group, set_alias keys the sheet row.
SHEET_HELPER_COLUMNS = [
    "sample_dir",
    "set_alias",
]

# Column order of the Lattice SequenceFile submission sheet, verbatim. Rows are
# projected onto this list by name, so a drifting sheet is a one-line change here.
SEQUENCE_FILE_COLUMNS = [
    "#response",
    "#response_time",
    "uuid",
    "aliases",
    "lab",
    "file_format",
    "s3_uri",
    "crc64nvme_base64",
    "no_file_available",
    "derived_from",
    "status",
    "submitter_comment",
    "description",
    "read_count",
    "file_size",
]

# Column order of the Lattice SequenceFileSet submission sheet, verbatim.
SEQUENCE_FILE_SET_COLUMNS = [
    "#response",
    "#response_time",
    "uuid",
    "aliases",
    "lab",
    "library",
    "run_cardinality",
    "status",
    "submitter_comment",
    "description",
    "CRO_order",
    "is_pilot_order",
    "read1",
    "read2",
    "read3",
    "index1",
    "index2",
    "untrimmed_cram",
    "trimmed_cram",
    "sequencing_platform",
]

# Read designator -> SequenceFileSet slot column.
READ_SLOT_COLUMNS = {
    "R1": "read1",
    "R2": "read2",
    "R3": "read3",
    "I1": "index1",
    "I2": "index2",
}

# Slot fill order within a set; also the sort order of sheet rows within a set.
READ_SLOT_ORDER = ["R1", "R2", "R3", "I1", "I2"]

CRAM_SLOT_COLUMNS = {
    "untrimmed": "untrimmed_cram",
    "trimmed": "trimmed_cram",
}

FILE_FORMAT_FASTQ = "fastq"
FILE_FORMAT_CRAM = "cram"

RUN_CARDINALITY_PAIRED = "paired-end"
RUN_CARDINALITY_SINGLE = "single-end"

STATUS_CURRENT = "current"
NO_FILE_AVAILABLE_FALSE = "FALSE"

# Lowercase hex, as DB2's RawMatrixFile and ProcessedMatrixFile take it. Both
# matrix modes fill it by default; --no-md5 drops the column.
MD5_COLUMN = "md5sum"

H5_BASE_COLUMNS = [
    "library",
    "sample",
    "s3_uri",
    "size_bytes",
    "crc64nvme_base64",
    "md5sum",
    "derived_from",
]

SCALE_H5AD_COLUMNS = [
    "filename",
    "s3_uri",
    "crc64nvme_base64",
    "md5sum",
    "sample",
    "samples",
    "file_size",
    "observation_count",
    "feature_counts",
    "derived_from",
]

H5_INTROSPECT_COLUMNS = [
    "observation_count",
    "feature_counts",
    "feature_count_total",
    "unmapped_feature_types",
]

# Cell Ranger matrix/features/feature_type -> Lattice feature_counts enum.
CR_TO_LATTICE_FEATURE_TYPE = {
    "Gene Expression": "gene",
    "CRISPR Guide Capture": "guide capture",
    "Antibody Capture": "antibody capture",
    "Peaks": "peak",
}

H5_GENOME_COLUMN = "gene_counts_by_genome"

H5_METRICS_COLUMNS = [
    "metrics_cells",
    "metrics_cells_match",
]

# Read size for streaming an object through md5. Large enough that a multi-GB
# matrix is a few hundred requests' worth of reads, small enough that eight
# workers hold well under 100 MB between them.
MD5_CHUNK_BYTES = 8 * 1024 * 1024

TRANSIENT_ERROR_CODES = frozenset(
    {
        "Throttling",
        "ThrottlingException",
        "RequestThrottled",
        "SlowDown",
        "RequestTimeout",
        "RequestTimeoutException",
        "RequestTimeTooSkewed",
        "InternalError",
        "InternalServerError",
        "ServiceUnavailable",
        "ServiceUnavailableException",
        "500",
        "502",
        "503",
        "504",
    }
)

TRANSIENT_HTTP_STATUSES = frozenset({429, 500, 502, 503, 504})

# Info TSV column naming the order a file was sequenced in. Written only when a
# run spans --resequencing-orders, so single-order outputs keep today's columns.
SOURCE_ORDER_COLUMN = "source_order"

# trimmed_fastq mode: the diagnostic TSV's columns.
TRIMMED_FASTQ_COLUMNS = [
    "filename",
    "s3_uri",
    "read",
    "size_bytes",
    "crc64nvme_base64",
    "read_count",
    "crc_error",
    "metadata_error",
    "group_id",
    "derived_from",
]
