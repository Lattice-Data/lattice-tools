"""
Builders for STARsolo QA tests.

Everything here is synthetic and self-consistent: the read counts add up, the
fractions follow from the counts, and the per-sample summary repeats its
sources.  A test therefore starts from a run that passes every check and breaks
exactly one thing.  The shapes mirror real Biohub STARsolo deliveries; the
names, species and numbers are invented (this repository is public).
"""

from __future__ import annotations

import json
from typing import Any

from qa_starsolo import (
    STARSOLO_EM_MATRIX,
    STARSOLO_FEATURE,
    TRIMMED_REQUIRED_ENDINGS,
    expected_fastqc_names,
    expected_starsolo_files,
)

RUN_DIR = "Run_2000_01_10_biohub"
GROUP = "G1"
WAFER = "400001"
STAR_OPTIONS = (
    "--soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts --soloUMIfiltering "
    "MultiGeneUMI_CR --soloUMIdedup 1MM_CR --clipAdapterType CellRanger4 "
    "--readFilesCommand zcat --outSAMtype BAM SortedByCoordinate "
    "--outSAMattributes NH HI nM AS CR UR CB UB GX GN --outFilterScoreMin 30 "
    "--outFilterMultimapNmax 20 --soloMultiMappers EM --soloCellReadStats "
    "Standard --soloType CB_UMI_Simple --soloCBstart 1 --soloCBlen 16 "
    "--soloUMIstart 17 --soloUMIlen 12 --soloStrand Forward --soloFeatures "
    f"{STARSOLO_FEATURE} SJ --soloCellFilter CellRanger2.2 3000 0.99 10"
)


def stem(group: str = GROUP, wafer: str = WAFER) -> str:
    return f"{wafer}-{group}_GEX-Z0001-ACGTACGTACGTGAT"


def fastq(group: str = GROUP, read: str = "R1", wafer: str = WAFER) -> str:
    return f"{stem(group, wafer)}_S1_L001_{read}_001.fastq.gz"


def resolved_run_text(
    group: str = GROUP,
    *,
    library_id: str = "trimmed",
    assay: str = "tenx_3p_v4",
    options: str = STAR_OPTIONS,
    r1: list[str] | None = None,
    r2: list[str] | None = None,
    sample: str | None = None,
) -> str:
    r1 = r1 if r1 is not None else [fastq(group, "R1")]
    r2 = r2 if r2 is not None else [fastq(group, "R2")]
    return "\n".join(
        [
            f"sample={sample if sample is not None else group}",
            f"library_id={library_id}",
            f"assay={assay}",
            "species=test_species",
            "genome_dir=genome_index",
            "read_order=R2,R1",
            "whitelist=test-whitelist.txt.gz",
            f"merged_star_opts={options}",
            "star_extra=",
            "r1_files=" + ",".join(r1),
            "r2_files=" + ",".join(r2),
            "",
        ]
    )


def log_out_text(
    *,
    version: str = "2.7.11a",
    options: str = STAR_OPTIONS,
    whitelist_size: int = 3_686_400,
) -> str:
    """A Log.out with the three sections QA reads, in STAR's own layout."""
    lines = [
        f"STAR version={version}",
        "STAR compilation time,server,dir=2000-01-01T00:00:00+0000 :/build",
        "##### Command Line:",
        f"STAR --genomeDir genome_index {options}",
        "##### Initial USER parameters from Command Line:",
        "outFileNamePrefix                 star/",
        "###### All USER parameters from Command Line:",
        "genomeDir                     genome_index     ~RE-DEFINED",
    ]
    tokens = options.split()
    name: str | None = None
    values: list[str] = []
    parsed: list[tuple[str, list[str]]] = []
    for token in tokens:
        if token.startswith("--"):
            if name is not None:
                parsed.append((name, values))
            name, values = token[2:], []
        else:
            values.append(token)
    if name is not None:
        parsed.append((name, values))
    for opt, vals in parsed:
        lines.append(f"{opt:<30}{'   '.join(vals)}     ~RE-DEFINED")
    lines += [
        "##### Finished reading parameters from all sources",
        "",
        "##### Final user re-defined parameters-----------------:",
        "genomeDir                         genome_index",
        "",
        f"Number of CBs in the whitelist = {whitelist_size}",
        "Finished loading and checking parameters",
        "Reading genome generation parameters:",
        "### STAR   --runMode genomeGenerate   --genomeDir /ref/test_species",
        "versionGenome                 2.7.4a     ~RE-DEFINED",
        "genomeFastaFiles              /ref/test_species/genome.fa        ~RE-DEFINED",
        "sjdbOverhang                  100     ~RE-DEFINED",
        "sjdbGTFfile                   /ref/test_species/annotation.gtf     ~RE-DEFINED",
        "Finished loading the genome: Sat Jan  1 00:00:00 2000",
        "",
    ]
    return "\n".join(lines)


def barcodes_stats_text(rejected: int = 10, matched: int = 990) -> str:
    rows = [
        ("noNoAdapter", 0),
        ("noNoUMI", 0),
        ("noNoCB", 0),
        ("noNinCB", 0),
        ("noNinUMI", 0),
        ("noUMIhomopolymer", rejected),
        ("noNoWLmatch", 0),
        ("noTooManyMM", 0),
        ("noTooManyWLmatches", 0),
        ("yesWLmatchExact", matched),
        ("yesOneWLmatchWithMM", 0),
        ("yesMultWLmatchWithMM", 0),
    ]
    return "".join(f"{name:>50}{count:>15}\n" for name, count in rows)


def features_stats_text(
    *,
    unmapped: int = 190,
    no_feature: int = 300,
    wl: int = 500,
    multi: int = 20,
    unique: int = 480,
) -> str:
    rows = [
        ("noUnmapped", unmapped),
        ("noNoFeature", no_feature),
        ("MultiFeature", multi),
        ("subMultiFeatureMultiGenomic", 15),
        ("noTooManyWLmatches", 0),
        ("noMMtoWLwithoutExact", 0),
        ("yesWLmatch", wl),
        ("yessubWLmatchExact", wl),
        ("yessubWLmatch_UniqueFeature", unique),
        ("yesCellBarcodes", 9),
        ("yesUMIs", 300),
    ]
    return "".join(f"{name:>50}{count:>15}\n" for name, count in rows)


SOLO_SUMMARY: dict[str, str] = {
    "Number of Reads": "1000",
    "Reads With Valid Barcodes": "0.99",
    "Sequencing Saturation": "0.3",
    "Q30 Bases in CB+UMI": "0.87",
    "Q30 Bases in RNA read": "0.67",
    "Reads Mapped to Genome: Unique+Multiple": "0.8",
    "Reads Mapped to Genome: Unique": "0.7",
    f"Reads Mapped to {STARSOLO_FEATURE}: Unique+Multiple {STARSOLO_FEATURE}": "0.5",
    f"Reads Mapped to {STARSOLO_FEATURE}: Unique {STARSOLO_FEATURE}": "0.48",
    "Estimated Number of Cells": "5",
}

LOG_FINAL: dict[str, str] = {
    "Number of input reads": "1000",
    "Uniquely mapped reads number": "700",
    "Uniquely mapped reads %": "70.00%",
    "Average mapped length": "150.50",
    "Mismatch rate per base, %": "1.50%",
    "Number of reads mapped to multiple loci": "100",
    "% of reads mapped to multiple loci": "10.00%",
    "Number of reads mapped to too many loci": "5",
    "% of reads mapped to too many loci": "0.50%",
    "Number of reads unmapped: too many mismatches": "0",
    "% of reads unmapped: too many mismatches": "0.00%",
    "Number of reads unmapped: too short": "190",
    "% of reads unmapped: too short": "19.00%",
    "Number of reads unmapped: other": "5",
    "% of reads unmapped: other": "0.50%",
    "Number of chimeric reads": "0",
}

# The per-sample summary: the pass-through fields repeat the two sources above;
# saturation is the report's own recomputation and so differs from Summary.csv.
SAMPLE_SUMMARY: dict[str, str] = {
    "Sample": GROUP,
    "Cell Calling Method": "EmptyDrops(cell-filter,multinomial) on EM matrix",
    "STAR Knee Baseline Cells": "5",
    "Cells Called": "7",
    "Number of Reads": "1000",
    "Valid Barcodes": "0.99",
    "Sequencing Saturation": "0.31",
    "Q30 Bases in Barcode (CB+UMI)": "0.87",
    "Q30 Bases in RNA Read": "0.67",
    "Reads Mapped to Genome: Unique": "0.7",
    "Reads Mapped to Genome: Unique+Multiple": "0.8",
    "Uniquely Mapped Reads": "700",
    "Reads Mapped to Multiple Loci": "100",
    "Reads Mapped to Too Many Loci": "5",
    "% Reads Uniquely Mapped": "70.00%",
    "% Reads Mapped to Multiple Loci": "10.00%",
    "% Reads Mapped to Too Many Loci": "0.50%",
    "% Reads Unmapped: Too Short": "19.00%",
    "% Reads Unmapped: Too Many Mismatches": "0.00%",
    "% Reads Unmapped: Other": "0.50%",
    "Average Mapped Length": "150.50",
    "Mismatch Rate per Base": "1.50%",
    f"Reads Mapped to {STARSOLO_FEATURE}: Unique": "0.48",
    f"Reads Mapped to {STARSOLO_FEATURE}: Unique+Multiple": "0.5",
}


def kv_csv(values: dict[str, str], header: bool = False) -> str:
    rows = ["Metric,Value"] if header else []
    for key, value in values.items():
        quoted = f'"{value}"' if "," in value else value
        rows.append(f"{key},{quoted}")
    return "\n".join(rows) + "\n"


def log_final_text(values: dict[str, str] | None = None) -> str:
    values = values if values is not None else LOG_FINAL
    return "".join(f"{label:>48} |\t{value}\n" for label, value in values.items())


def qc_flags(overall: str = "warn") -> dict[str, Any]:
    return {
        "sample": GROUP,
        "overall": overall,
        "checks": [
            {
                "metric": "valid_barcodes",
                "label": "Valid Barcodes",
                "value": "0.99",
                "threshold": ">= 0.75",
                "status": "pass",
                "message": ">= 0.75",
            },
            {
                "metric": "reads_exonic",
                "label": "Reads Mapped Confidently to Exonic Regions",
                "value": "0.23",
                "threshold": ">= 0.25",
                "status": "warn",
                "message": "Exonic rate is marginal.",
            },
        ],
        "notices": [
            {
                "name": "min_umi_low_confidence",
                "triggered": True,
                "message": "Dynamic min_umi found a shallow valley.",
            },
            {"name": "min_umi_fallback", "triggered": False, "message": "unused"},
        ],
    }


def run_texts(group: str = GROUP, **overrides: str) -> dict[str, str]:
    """The small stats files of a passing run, keyed by run-relative path."""
    solo = f"star/Solo.out/{STARSOLO_FEATURE}"
    summary = {**SAMPLE_SUMMARY, "Sample": group}
    texts = {
        "star/resolved_run.txt": resolved_run_text(group),
        "star/Log.out": log_out_text(),
        "star/Log.final.out": log_final_text(),
        "star/Solo.out/Barcodes.stats": barcodes_stats_text(),
        f"{solo}/Summary.csv": kv_csv(SOLO_SUMMARY),
        f"{solo}/Features.stats": features_stats_text(),
        "cellcalled/cellcall_stats.json": json.dumps(
            {
                "cell_call_method": "EmptyDrops(cell-filter,multinomial)",
                "n_called_cells": 7,
            }
        ),
        "sj/sj_filter_stats.json": json.dumps({"n_called_cells": 7}),
        f"report/{group}_summary.csv": kv_csv(summary, header=True),
        f"report/{group}_qc_flags.json": json.dumps(qc_flags()),
    }
    texts.update(overrides)
    return texts


def run_files(group: str = GROUP, *, fastqc_in_run: bool = True) -> dict[str, int]:
    """A complete run folder listing: relative path -> a plausible size."""
    files = dict.fromkeys(expected_starsolo_files(group), 2_000_000)
    if fastqc_in_run:
        for name in expected_fastqc_names([fastq(group, "R1"), fastq(group, "R2")]):
            files[f"fastqc/{name}"] = 400_000
    return files


def make_run(group: str = GROUP, **changes: Any) -> dict[str, Any]:
    """What qa_gather hands validate_starsolo_group for a passing run."""
    run: dict[str, Any] = {
        "group_prefix": f"proj/ORD01/{group}/",
        "run_dir": RUN_DIR,
        "run_dirs": [RUN_DIR],
        "files": run_files(group),
        "texts": run_texts(group),
        "unreadable": {},
        "group_fastqc": [],
        "inputs": {
            fastq(group, "R1"): {
                "read_count": 1000,
                "location": f"s3://czi-novogene/proj/ORD01/{group}/trimmed",
            }
        },
        "per_cell_rows": None,
    }
    run.update(changes)
    return run


def trimmed_files(group: str = GROUP) -> dict[str, int]:
    return {stem(group) + ending: 1_000 for ending in TRIMMED_REQUIRED_ENDINGS}


def make_trimmed(group: str = GROUP, **changes: Any) -> dict[str, Any]:
    """A trimmed/ folder where 800 of 1000 raw reads survived trimming."""
    s = stem(group)
    info: dict[str, Any] = {
        "group_prefix": f"proj/ORD01/{group}/",
        "files": trimmed_files(group),
        "read_counts": {
            fastq(group, "R1"): 800,
            fastq(group, "R2"): 800,
            f"{s}_unmatched.cram": 200,
        },
        "raw_read_counts": {f"{s}.cram": 1000},
        "trimmer_stats": {
            s: {"format": "test format", "input": 1000, "failed": 200, "trimmed": 800}
        },
        "q30": {},
        "star_inputs": [fastq(group, "R1"), fastq(group, "R2")],
    }
    info.update(changes)
    return info


def trimmer_stats_text(
    *, input_reads: int = 1000, failed: int = 200, trimmed: int = 800
) -> str:
    header = (
        "read group,format,segment index,segment label,is required,is trimmed,"
        "num input reads,num prefiltered reads,num failed reads,"
        "num discarded reads,num filtered reads,num trimmed reads,num failures,"
        "num matches,num matched bases"
    )
    rows = [
        f"Z0001,test format,{i},{label},true,true,{input_reads},0,{failed},0,0,"
        f"{trimmed},0,{trimmed},0"
        for i, label in enumerate(("start", "CBC", "UMI"))
    ]
    return "\n".join([header, *rows]) + "\n"


__all__ = [
    "GROUP",
    "RUN_DIR",
    "STARSOLO_EM_MATRIX",
    "fastq",
    "make_run",
    "make_trimmed",
    "stem",
]
