"""
Tests for qa_starsolo: parsers and the pure STARsolo / trimmed / order checks.

Each validation test starts from ``make_run`` / ``make_trimmed`` -- a delivery
that passes everything -- and breaks one thing, so a failure names the check it
belongs to.
"""

from __future__ import annotations

import json

import pytest

from qa_mods import resolve_qa_run_context
from qa_starsolo import (
    MIN_TRIMMED_PCT,
    STARSOLO_EM_MATRIX,
    STARSOLO_FEATURE,
    choose_processed_pipeline,
    count_csv_rows,
    expected_fastqc_names,
    is_starsolo_order_level_folder,
    normalize_processed_pipeline,
    normalize_read_count_source,
    normalize_search_roots,
    parse_key_value_csv,
    parse_log_final,
    parse_resolved_run,
    parse_sample_map,
    parse_solo_stats,
    parse_star_log_out,
    parse_star_options,
    parse_stats_q30,
    parse_trimmer_stats,
    validate_starsolo_group,
    validate_starsolo_order,
    validate_trimmed_group,
)
from tests.qa_starsolo_helpers import (
    GROUP,
    LOG_FINAL,
    RUN_DIR,
    SAMPLE_SUMMARY,
    SOLO_SUMMARY,
    STAR_OPTIONS,
    barcodes_stats_text,
    fastq,
    features_stats_text,
    kv_csv,
    log_final_text,
    log_out_text,
    make_run,
    make_trimmed,
    qc_flags,
    resolved_run_text,
    stem,
    trimmer_stats_text,
)

SOLO = f"star/Solo.out/{STARSOLO_FEATURE}"


def _with_text(path: str, text: str, **changes) -> dict:
    run = make_run(**changes)
    run["texts"][path] = text
    return run


def _errors(run: dict) -> list[str]:
    return validate_starsolo_group(GROUP, run)["errors"]


# ---------------------------------------------------------------------------
# Parameters and routing
# ---------------------------------------------------------------------------


class TestParameters:
    @pytest.mark.parametrize(
        "value,expected",
        [
            (None, ""),
            ("", ""),
            ("STARsolo", "starsolo"),
            (" cellranger ", "cellranger"),
        ],
    )
    def test_processed_pipeline_is_normalised(self, value, expected):
        assert normalize_processed_pipeline(value) == expected

    def test_unknown_pipeline_is_rejected(self):
        with pytest.raises(ValueError, match="processed_pipeline"):
            normalize_processed_pipeline("kallisto")

    @pytest.mark.parametrize(
        "value,expected", [(None, ""), ("Trimmed", "trimmed"), ("raw", "raw")]
    )
    def test_read_count_source_is_normalised(self, value, expected):
        assert normalize_read_count_source(value) == expected

    def test_unknown_read_count_source_is_rejected(self):
        with pytest.raises(ValueError, match="read_count_source"):
            normalize_read_count_source("fastq")

    def test_search_roots_accept_a_string_or_a_list(self):
        assert normalize_search_roots("s3://b/proj/") == ("s3://b/proj",)
        assert normalize_search_roots(["s3://b/p/o", ""]) == ("s3://b/p/o",)
        assert normalize_search_roots(None) == ()

    def test_search_roots_must_be_s3_uris(self):
        with pytest.raises(ValueError, match="s3://"):
            normalize_search_roots(["proj/order"])

    def test_the_run_context_carries_the_starsolo_options(self):
        ctx = resolve_qa_run_context(
            data_source="s3",
            raw_assay="10x",
            s3_path="s3://czi-novogene/proj/ORD01",
            processed_pipeline="starsolo",
            read_count_source="raw",
            starsolo_input_search_roots=["s3://czi-novogene/proj"],
            starsolo_deep_checks=True,
        )
        assert ctx.processed_pipeline == "starsolo"
        assert ctx.read_count_source == "raw"
        assert ctx.starsolo_input_search_roots == ("s3://czi-novogene/proj",)
        assert ctx.starsolo_deep_checks is True

    def test_the_run_context_defaults_to_auto(self):
        ctx = resolve_qa_run_context(
            data_source="s3", raw_assay="10x", s3_path="s3://czi-novogene/p/o"
        )
        assert ctx.processed_pipeline == ""
        assert ctx.read_count_source == ""
        assert ctx.starsolo_input_search_roots == ()
        assert ctx.starsolo_deep_checks is False


class TestChoosePipeline:
    def test_auto_takes_the_only_pipeline_present(self):
        assert choose_processed_pipeline(["starsolo"], "") == "starsolo"
        assert choose_processed_pipeline(["cellranger"], "") == "cellranger"

    def test_auto_is_ambiguous_when_both_are_present(self):
        assert choose_processed_pipeline(["cellranger", "starsolo"], "") is None

    def test_a_request_wins_even_when_that_pipeline_is_absent(self):
        """So the missing folder is reported, not silently swapped."""
        assert choose_processed_pipeline(["cellranger"], "starsolo") == "starsolo"
        assert choose_processed_pipeline(["cellranger", "starsolo"], "cellranger") == (
            "cellranger"
        )

    def test_nothing_recognised_falls_back_to_cellranger(self):
        """Keeps the existing 'cellranger/ MISSING' warning for odd folders."""
        assert choose_processed_pipeline(["other"], "") == "cellranger"

    @pytest.mark.parametrize("name", ["STARSolo", "starsolo/", "pipeline_info"])
    def test_order_level_folders_are_recognised(self, name):
        assert is_starsolo_order_level_folder(name)

    def test_a_sample_group_is_not_an_order_level_folder(self):
        assert not is_starsolo_order_level_folder("G1")


# ---------------------------------------------------------------------------
# Parsers
# ---------------------------------------------------------------------------


class TestParsers:
    def test_star_options_group_values_under_their_flag(self):
        opts = parse_star_options("--outSAMtype BAM SortedByCoordinate --soloCBlen 16")
        assert opts == {"outSAMtype": "BAM SortedByCoordinate", "soloCBlen": "16"}

    def test_resolved_run_fields_options_and_inputs(self):
        resolved = parse_resolved_run(
            resolved_run_text(r1=["a_R1.fastq.gz", "b_R1.fastq.gz"])
        )
        assert resolved["sample"] == GROUP
        assert resolved["library_id"] == "trimmed"
        assert resolved["r1_files"] == ["a_R1.fastq.gz", "b_R1.fastq.gz"]
        assert resolved["options"]["soloFeatures"] == f"{STARSOLO_FEATURE} SJ"

    def test_log_out_version_params_whitelist_and_reference(self):
        log = parse_star_log_out(log_out_text())
        assert log["version"] == "2.7.11a"
        assert log["user_params"]["outSAMtype"] == "BAM SortedByCoordinate"
        assert log["user_params"]["soloCellFilter"] == "CellRanger2.2 3000 0.99 10"
        assert log["whitelist_size"] == 3_686_400
        assert log["genome_fasta"] == "/ref/test_species/genome.fa"
        assert log["gtf"] == "/ref/test_species/annotation.gtf"

    def test_log_out_user_params_exclude_the_genome_section(self):
        """versionGenome is a genome-generation parameter, not something STAR
        was asked on this run's command line."""
        assert "versionGenome" not in parse_star_log_out(log_out_text())["user_params"]

    def test_log_out_executed_options_match_what_was_declared(self):
        declared = parse_resolved_run(resolved_run_text())["options"]
        executed = parse_star_log_out(log_out_text())["user_params"]
        assert {k: executed.get(k) for k in declared} == declared

    def test_solo_stats(self):
        stats = parse_solo_stats(barcodes_stats_text())
        assert stats["yesWLmatchExact"] == 990
        assert sum(stats.values()) == 1000

    def test_log_final(self):
        final = parse_log_final(log_final_text())
        assert final["Number of input reads"] == "1000"
        assert final["Uniquely mapped reads %"] == "70.00%"

    def test_key_value_csv_keeps_quoted_commas(self):
        parsed = parse_key_value_csv(kv_csv(SAMPLE_SUMMARY, header=True))
        assert parsed["Cell Calling Method"].startswith("EmptyDrops(cell-filter,")

    def test_trimmer_stats_reads_the_first_row(self):
        assert parse_trimmer_stats(trimmer_stats_text()) == {
            "format": "test format",
            "input": 1000,
            "failed": 200,
            "trimmed": 800,
        }

    def test_trimmer_stats_without_rows_is_none(self):
        assert parse_trimmer_stats("read group,format\n") is None

    @pytest.mark.parametrize("sep", [",", "\t"])
    def test_q30_accepts_comma_or_tab(self, sep):
        text = f"PF_Barcode_reads{sep}10\nPCT_PF_Q30_bases{sep}87.00\n"
        assert parse_stats_q30(text) == 87.0

    def test_q30_absent_is_none(self):
        assert parse_stats_q30("PF_Barcode_reads,10\n") is None

    def test_sample_map_and_row_count(self):
        assert parse_sample_map("G1,G1\nG2,G2\n") == ["G1", "G2"]
        assert count_csv_rows("barcode,umi\nA,1\nC,2\n") == 2

    def test_fastqc_names(self):
        assert expected_fastqc_names(["x_R1_001.fastq.gz"]) == [
            "x_R1_001_fastqc.html",
            "x_R1_001_fastqc.zip",
        ]


# ---------------------------------------------------------------------------
# validate_starsolo_group
# ---------------------------------------------------------------------------


class TestCleanRun:
    def test_a_complete_run_has_no_findings(self):
        result = validate_starsolo_group(GROUP, make_run())
        assert result["errors"] == []
        assert result["warnings"] == []
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_the_summary_row_describes_the_run(self):
        info = validate_starsolo_group(GROUP, make_run())["info"]
        assert info["group"] == GROUP
        assert info["run_dir"] == RUN_DIR
        assert info["star_version"] == "2.7.11a"
        assert info["reads"] == 1000
        assert info["input_reads"] == 1000
        assert info["cells_called"] == 7
        assert info["library_id"] == "trimmed"
        assert info["genome_fasta"] == "/ref/test_species/genome.fa"

    def test_both_saturation_values_are_reported_not_compared(self):
        """The report recomputes saturation, so the two always differ."""
        result = validate_starsolo_group(GROUP, make_run())
        assert result["info"]["saturation_star"] == "0.3"
        assert result["info"]["saturation_report"] == "0.31"
        assert result["errors"] == []

    def test_every_passthrough_field_was_compared(self):
        info = validate_starsolo_group(GROUP, make_run())["info"]
        assert info["passthrough_fields_checked"] == 20


class TestFiles:
    def test_a_missing_required_file_is_reported(self):
        run = make_run()
        del run["files"]["star/SJ.out.tab"]
        missing = validate_starsolo_group(GROUP, run)["proc_missing"]
        assert missing == [{"group": GROUP, "star/SJ.out.tab": "Y"}]

    def test_the_optional_sj_features_file_is_neither_missing_nor_extra(self):
        with_it = make_run()
        with_it["files"]["star/Solo.out/SJ/raw/features.tsv"] = 5_000
        for run in (make_run(), with_it):
            result = validate_starsolo_group(GROUP, run)
            assert result["proc_missing"] == []
            assert result["process_extra"] == []

    def test_an_unexpected_file_is_extra(self):
        run = make_run()
        run["files"]["star/core.12345"] = 9
        assert validate_starsolo_group(GROUP, run)["process_extra"] == [
            "star/core.12345"
        ]

    def test_no_bam_index_is_required_and_one_is_not_expected(self):
        """A decision, not an oversight: the pipeline does not index the BAM."""
        assert validate_starsolo_group(GROUP, make_run())["proc_missing"] == []
        run = make_run()
        run["files"]["star/Aligned.sortedByCoord.out.bam.bai"] = 100
        assert validate_starsolo_group(GROUP, run)["process_extra"] == [
            "star/Aligned.sortedByCoord.out.bam.bai"
        ]

    def test_the_em_matrix_is_required_when_multimappers_are_counted(self):
        run = make_run()
        del run["files"][STARSOLO_EM_MATRIX]
        assert validate_starsolo_group(GROUP, run)["proc_missing"] == [
            {"group": GROUP, STARSOLO_EM_MATRIX: "Y"}
        ]

    def test_the_em_matrix_is_not_required_for_unique_only_counting(self):
        options = STAR_OPTIONS.replace(
            "--soloMultiMappers EM", "--soloMultiMappers Unique"
        )
        run = make_run()
        run["texts"]["star/resolved_run.txt"] = resolved_run_text(options=options)
        run["texts"]["star/Log.out"] = log_out_text(options=options)
        del run["files"][STARSOLO_EM_MATRIX]
        result = validate_starsolo_group(GROUP, run)
        assert result["proc_missing"] == []
        # ...though running Unique is itself against the required options.
        assert any("--soloMultiMappers" in e for e in result["errors"])

    def test_fastqc_beside_raw_satisfies_the_requirement(self):
        """Older runs put FastQC at group level rather than in the run folder."""
        from tests.qa_starsolo_helpers import run_files

        run = make_run(
            files=run_files(fastqc_in_run=False),
            group_fastqc=expected_fastqc_names([fastq(read="R1"), fastq(read="R2")]),
        )
        result = validate_starsolo_group(GROUP, run)
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_fastqc_in_neither_place_is_missing(self):
        from tests.qa_starsolo_helpers import run_files

        run = make_run(files=run_files(fastqc_in_run=False))
        missing = validate_starsolo_group(GROUP, run)["proc_missing"]
        assert len(missing) == 1
        assert sum(k.endswith("_fastqc.html") for k in missing[0]) == 2
        assert sum(k.endswith("_fastqc.zip") for k in missing[0]) == 2

    def test_an_incomplete_fastqc_set_names_the_missing_report(self):
        run = make_run()
        gone = f"fastqc/{fastq(read='R2')[: -len('.fastq.gz')]}_fastqc.zip"
        del run["files"][gone]
        assert validate_starsolo_group(GROUP, run)["proc_missing"] == [
            {"group": GROUP, gone: "Y"}
        ]

    def test_two_input_pairs_need_two_fastqc_sets(self):
        other = fastq(wafer="400002")
        run = make_run()
        run["texts"]["star/resolved_run.txt"] = resolved_run_text(
            r1=[fastq(), other], r2=[fastq(read="R2"), fastq(read="R2", wafer="400002")]
        )
        run["inputs"][other] = {"read_count": 0, "location": "s3://b/p/o2/G1/raw"}
        missing = validate_starsolo_group(GROUP, run)["proc_missing"]
        assert len(missing) == 1 and len(missing[0]) == 1 + 4

    def test_a_zero_byte_file_is_an_error(self):
        run = make_run()
        run["files"]["sj/matrix.mtx.gz"] = 0
        assert any("zero-byte" in e and "sj/matrix.mtx.gz" in e for e in _errors(run))

    def test_a_stub_bam_is_below_its_size_floor(self):
        run = make_run()
        run["files"]["star/Aligned.sortedByCoord.out.bam"] = 4_096
        assert any("below the" in e and "truncated" in e for e in _errors(run))

    def test_unknown_sizes_are_not_judged(self):
        """Manifest mode supplies keys only."""
        run = make_run()
        run["files"] = dict.fromkeys(run["files"], None)
        assert _errors(run) == []

    def test_a_badly_named_run_folder_is_an_error(self):
        assert any(
            "INCORRECT DATE FORMAT" in e for e in _errors(make_run(run_dir="run1"))
        )

    def test_an_unreadable_stats_file_is_an_error(self):
        run = make_run(unreadable={"star/Log.out": "ClientError: denied"})
        assert any("cannot read star/Log.out" in e for e in _errors(run))

    def test_an_unparsable_json_is_reported_not_raised(self):
        run = _with_text("cellcalled/cellcall_stats.json", "{not json")
        assert any(
            "cannot parse cellcalled/cellcall_stats.json" in e for e in _errors(run)
        )


class TestOptions:
    def test_an_unsupported_star_version_is_an_error(self):
        run = _with_text("star/Log.out", log_out_text(version="2.7.10b"))
        assert any("STAR version is 2.7.10b" in e for e in _errors(run))

    @pytest.mark.parametrize(
        "old,new,flag",
        [
            (
                f"--soloFeatures {STARSOLO_FEATURE} SJ",
                "--soloFeatures Gene",
                "soloFeatures",
            ),
            ("--outSAMtype BAM SortedByCoordinate", "--outSAMtype None", "outSAMtype"),
            ("--soloType CB_UMI_Simple", "--soloType CB_UMI_Complex", "soloType"),
        ],
    )
    def test_a_required_option_with_another_value_is_an_error(self, old, new, flag):
        options = STAR_OPTIONS.replace(old, new)
        run = make_run()
        run["texts"]["star/resolved_run.txt"] = resolved_run_text(options=options)
        run["texts"]["star/Log.out"] = log_out_text(options=options)
        assert any(f"--{flag} is" in e for e in _errors(run))

    def test_an_option_rewritten_between_declaration_and_execution(self):
        """resolved_run.txt says one thing, STAR logged another."""
        executed = STAR_OPTIONS.replace(
            "--outFilterScoreMin 30", "--outFilterScoreMin 10"
        )
        run = _with_text("star/Log.out", log_out_text(options=executed))
        errors = _errors(run)
        assert any(
            "--outFilterScoreMin declared '30'" in e and "STAR ran '10'" in e
            for e in errors
        )

    def test_the_sample_must_be_the_group_folder(self):
        run = _with_text("star/resolved_run.txt", resolved_run_text(sample="G2"))
        assert any("names sample 'G2'" in e for e in _errors(run))

    def test_wrong_barcode_length_for_the_assay(self):
        options = STAR_OPTIONS.replace("--soloUMIlen 12", "--soloUMIlen 10")
        run = make_run()
        run["texts"]["star/resolved_run.txt"] = resolved_run_text(options=options)
        run["texts"]["star/Log.out"] = log_out_text(options=options)
        assert any(
            "--soloUMIlen is '10' but tenx_3p_v4 needs '12'" in e for e in _errors(run)
        )

    def test_wrong_whitelist_size_for_the_assay(self):
        run = _with_text("star/Log.out", log_out_text(whitelist_size=737_280))
        assert any("whitelist holds 737280 barcodes" in e for e in _errors(run))

    def test_an_assay_without_geometry_is_a_warning_not_an_error(self):
        run = _with_text("star/resolved_run.txt", resolved_run_text(assay="tenx_5p_v3"))
        result = validate_starsolo_group(GROUP, run)
        assert result["errors"] == []
        assert any("no barcode geometry" in w for w in result["warnings"])

    def test_cell_calling_must_be_emptydrops(self):
        run = _with_text(
            "cellcalled/cellcall_stats.json",
            json.dumps({"cell_call_method": "knee", "n_called_cells": 7}),
        )
        assert any("cell calling is 'knee'" in e for e in _errors(run))


class TestReadCounts:
    def test_star_reads_must_equal_the_input_sidecar(self):
        run = make_run()
        run["inputs"][fastq()]["read_count"] = 990
        errors = _errors(run)
        assert any(
            e.startswith(f"READ COUNT ERROR: {GROUP} STARsolo 1000 from proc,990 from")
            and e.endswith(",10 diff")
            for e in errors
        )

    def test_reads_pooled_from_two_orders_are_summed(self):
        other = fastq(wafer="400002")
        run = make_run()
        run["texts"]["star/resolved_run.txt"] = resolved_run_text(
            library_id="raw", r1=[fastq(), other], r2=[]
        )
        run["inputs"] = {
            fastq(): {"read_count": 600, "location": "s3://b/p/ORD01/G1/raw"},
            other: {"read_count": 400, "location": "s3://b/p/ORD02/G1/raw"},
        }
        result = validate_starsolo_group(GROUP, run)
        assert not any("READ COUNT" in e for e in result["errors"])
        assert result["info"]["n_inputs"] == 2
        assert result["info"]["input_sources"] == (
            "s3://b/p/ORD01/G1/raw;s3://b/p/ORD02/G1/raw"
        )

    def test_an_input_that_cannot_be_found_is_not_a_mismatch(self):
        """A FASTQ living in another order is a lookup gap, reported as such."""
        other = fastq(wafer="400002")
        run = make_run()
        run["texts"]["star/resolved_run.txt"] = resolved_run_text(r1=[fastq(), other])
        run["inputs"][other] = {"read_count": None, "location": None}
        errors = _errors(run)
        assert any(
            e.startswith("STARSOLO INPUT NOT LOCATED") and other in e for e in errors
        )
        assert not any(e.startswith("READ COUNT ERROR") for e in errors)

    def test_summary_and_log_final_must_agree_on_input_reads(self):
        final = {**LOG_FINAL, "Number of input reads": "999"}
        run = _with_text("star/Log.final.out", log_final_text(final))
        assert any("Log.final.out 999" in e for e in _errors(run))

    def test_library_id_disagreeing_with_where_inputs_were_found(self):
        run = make_run()
        run["inputs"][fastq()]["location"] = "s3://b/p/o/G1/raw"
        warnings = validate_starsolo_group(GROUP, run)["warnings"]
        assert any("library_id=trimmed" in w and "['raw']" in w for w in warnings)


class TestReadAccounting:
    def test_barcode_stats_must_sum_to_the_input_reads(self):
        run = _with_text(
            "star/Solo.out/Barcodes.stats", barcodes_stats_text(rejected=11)
        )
        assert any("Barcodes.stats sums to 1001" in e for e in _errors(run))

    def test_feature_stages_must_sum_to_the_matched_reads(self):
        run = _with_text(f"{SOLO}/Features.stats", features_stats_text(no_feature=301))
        assert any(
            "noUnmapped + noNoFeature + yesWLmatch is 991" in e for e in _errors(run)
        )

    def test_multifeature_identity(self):
        run = _with_text(f"{SOLO}/Features.stats", features_stats_text(multi=21))
        assert any("not MultiFeature 21" in e for e in _errors(run))

    def test_a_reported_fraction_must_follow_from_the_counts(self):
        solo = {**SOLO_SUMMARY, "Reads With Valid Barcodes": "0.95"}
        summary = {**SAMPLE_SUMMARY, "Valid Barcodes": "0.95"}
        run = make_run()
        run["texts"][f"{SOLO}/Summary.csv"] = kv_csv(solo)
        run["texts"][f"report/{GROUP}_summary.csv"] = kv_csv(summary, header=True)
        errors = _errors(run)
        assert any("'Reads With Valid Barcodes' reports 0.95" in e for e in errors)

    def test_fractions_must_nest(self):
        key = "Reads Mapped to Genome: Unique"
        run = make_run()
        run["texts"][f"{SOLO}/Summary.csv"] = kv_csv({**SOLO_SUMMARY, key: "0.9"})
        run["texts"][f"report/{GROUP}_summary.csv"] = kv_csv(
            {**SAMPLE_SUMMARY, key: "0.9"}, header=True
        )
        assert any("genome unique > genome unique+multiple" in e for e in _errors(run))

    def test_log_final_dispositions_must_sum_to_the_input_reads(self):
        final = {**LOG_FINAL, "Number of reads unmapped: other": "6"}
        run = _with_text("star/Log.final.out", log_final_text(final))
        assert any("dispositions sum to 1001" in e for e in _errors(run))

    def test_solo_unmapped_cannot_exceed_genome_unmapped(self):
        text = features_stats_text(unmapped=205, no_feature=285)
        run = _with_text(f"{SOLO}/Features.stats", text)
        assert any("shortfall -5 is outside 0..10" in e for e in _errors(run))


class TestCellCounts:
    def test_disagreeing_called_cell_counts(self):
        run = _with_text("sj/sj_filter_stats.json", json.dumps({"n_called_cells": 6}))
        errors = _errors(run)
        assert any(
            "called-cell counts disagree" in e
            and "cellcall_stats.json=7" in e
            and "sj_filter_stats.json=6" in e
            for e in errors
        )

    def test_the_per_cell_row_count_joins_in_when_it_was_read(self):
        assert _errors(make_run(per_cell_rows=7)) == []
        assert any(
            f"{GROUP}_per_cell_metadata.csv rows=8" in e
            for e in _errors(make_run(per_cell_rows=8))
        )


class TestPassthrough:
    def test_a_summary_field_differing_from_summary_csv(self):
        summary = {**SAMPLE_SUMMARY, "Q30 Bases in RNA Read": "0.70"}
        run = _with_text(f"report/{GROUP}_summary.csv", kv_csv(summary, header=True))
        assert any(
            "summary 'Q30 Bases in RNA Read' is 0.70 but Summary.csv has 0.67" in e
            for e in _errors(run)
        )

    def test_a_summary_field_differing_from_log_final(self):
        summary = {**SAMPLE_SUMMARY, "% Reads Unmapped: Too Short": "18.00%"}
        run = _with_text(f"report/{GROUP}_summary.csv", kv_csv(summary, header=True))
        assert any("but Log.final.out has 19.00%" in e for e in _errors(run))

    def test_number_formatting_alone_is_not_a_difference(self):
        summary = {
            **SAMPLE_SUMMARY,
            "Number of Reads": "1,000",
            "Valid Barcodes": "0.990",
        }
        run = _with_text(f"report/{GROUP}_summary.csv", kv_csv(summary, header=True))
        assert _errors(run) == []


class TestAlerts:
    def test_non_passing_checks_and_triggered_notices_are_surfaced(self):
        alerts = validate_starsolo_group(GROUP, make_run())["alerts"]
        assert [(a["level"], a["title"]) for a in alerts] == [
            ("WARN", "Reads Mapped Confidently to Exonic Regions"),
            ("NOTICE", "min_umi_low_confidence"),
        ]
        assert all(a["group"] == GROUP and a["modality"] == "STARsolo" for a in alerts)

    def test_a_failing_pipeline_flag_is_not_a_qa_error(self):
        flags = qc_flags(overall="fail")
        flags["checks"][1]["status"] = "fail"
        run = _with_text(f"report/{GROUP}_qc_flags.json", json.dumps(flags))
        result = validate_starsolo_group(GROUP, run)
        assert result["errors"] == []
        assert result["alerts"][0]["level"] == "FAIL"
        assert result["info"]["qc_overall"] == "fail"


# ---------------------------------------------------------------------------
# validate_trimmed_group
# ---------------------------------------------------------------------------


class TestTrimmed:
    def test_a_complete_trimmed_folder_has_no_findings(self):
        result = validate_trimmed_group(GROUP, make_trimmed())
        assert result["errors"] == []
        assert result["warnings"] == []
        assert result["missing"] == []
        assert result["extra"] == []
        assert result["rows"] == [
            {
                "group": GROUP,
                "library": stem(),
                "format": "test format",
                "raw_reads": 1000,
                "trimmed_reads": 800,
                "unmatched_reads": 200,
                "trimmed_pct": 80.0,
            }
        ]

    def test_the_default_threshold_is_seventy_percent(self):
        assert MIN_TRIMMED_PCT == 70.0

    def test_a_missing_file_is_listed_by_its_ending(self):
        info = make_trimmed()
        del info["files"][stem() + "_unmatched.cram"]
        assert validate_trimmed_group(GROUP, info)["missing"] == [
            {"group": f"{GROUP}/trimmed", "_unmatched.cram": "Y"}
        ]

    def test_an_unexpected_file_is_extra(self):
        info = make_trimmed()
        info["files"]["notes.txt"] = 3
        assert validate_trimmed_group(GROUP, info)["extra"] == ["notes.txt"]

    def test_r1_and_r2_must_have_the_same_read_count(self):
        info = make_trimmed()
        info["read_counts"][fastq(read="R2")] = 799
        errors = validate_trimmed_group(GROUP, info)["errors"]
        assert any("trimmed R1 has 800 reads, R2 799" in e for e in errors)

    def test_trimmed_plus_unmatched_must_equal_the_raw_cram(self):
        info = make_trimmed()
        info["read_counts"][f"{stem()}_unmatched.cram"] = 150
        errors = validate_trimmed_group(GROUP, info)["errors"]
        assert any("800 + unmatched 150 = 950, raw CRAM has 1000" in e for e in errors)

    def test_the_trimmer_must_have_read_the_whole_raw_cram(self):
        info = make_trimmed()
        info["trimmer_stats"][stem()]["input"] = 900
        errors = validate_trimmed_group(GROUP, info)["errors"]
        assert any("trimmer read 900 reads, raw CRAM has 1000" in e for e in errors)

    def test_trimmer_stats_must_agree_with_the_r1_sidecar(self):
        info = make_trimmed()
        info["trimmer_stats"][stem()]["trimmed"] = 801
        errors = validate_trimmed_group(GROUP, info)["errors"]
        assert any(
            "trimmer-stats says 801 trimmed reads, R1 sidecar 800" in e for e in errors
        )

    def test_a_low_trimming_rate_is_a_warning(self):
        info = make_trimmed()
        info["read_counts"].update(
            {fastq(): 600, fastq(read="R2"): 600, f"{stem()}_unmatched.cram": 400}
        )
        info["trimmer_stats"][stem()].update({"trimmed": 600, "failed": 400})
        result = validate_trimmed_group(GROUP, info)
        assert result["errors"] == []
        assert any(
            w.startswith("LOW TRIMMING RATE") and "60.0%" in w and "< 70%" in w
            for w in result["warnings"]
        )

    def test_the_threshold_is_a_parameter(self):
        result = validate_trimmed_group(GROUP, make_trimmed(), min_trimmed_pct=85)
        assert any("80.0%" in w and "< 85%" in w for w in result["warnings"])
        assert (
            validate_trimmed_group(GROUP, make_trimmed(), min_trimmed_pct=80)[
                "warnings"
            ]
            == []
        )

    def test_no_raw_count_is_a_warning_and_the_rate_falls_back_to_the_trimmer(self):
        result = validate_trimmed_group(GROUP, make_trimmed(raw_read_counts={}))
        assert result["errors"] == []
        assert any("no raw CRAM read_count" in w for w in result["warnings"])
        assert result["rows"][0]["trimmed_pct"] == 80.0

    def test_an_unreadable_sidecar_is_an_error(self):
        info = make_trimmed()
        del info["read_counts"][fastq(read="R2")]
        errors = validate_trimmed_group(GROUP, info)["errors"]
        assert any("no readable read_count for R2" in e for e in errors)

    def test_an_empty_trimmed_folder_is_an_error(self):
        result = validate_trimmed_group(GROUP, make_trimmed(files={}))
        assert any("holds no" in e for e in result["errors"])

    def test_star_reading_only_some_of_its_inputs_from_trimmed(self):
        info = make_trimmed(star_inputs=[fastq(), "other_R1_001.fastq.gz"])
        warnings = validate_trimmed_group(GROUP, info)["warnings"]
        assert any("not in trimmed/: other_R1_001.fastq.gz" in w for w in warnings)

    def test_star_reading_nothing_from_trimmed_is_not_a_trimmed_defect(self):
        info = make_trimmed(star_inputs=["a.fastq.gz", "b.fastq.gz"])
        assert validate_trimmed_group(GROUP, info)["warnings"] == []


# ---------------------------------------------------------------------------
# validate_starsolo_order
# ---------------------------------------------------------------------------


def _order(groups=("G1", "G2"), **changes) -> tuple[dict, dict]:
    results = {g: validate_starsolo_group(g, make_run(g)) for g in groups}
    rows = [dict(r["summary"]) for r in results.values()]
    info = {
        "run_dirs": [RUN_DIR],
        "files": {RUN_DIR: {"run_summary.csv": 100, "run_qc_flags.csv": 100}},
        "run_summary": {RUN_DIR: rows},
        "sample_map": list(groups),
    }
    info.update(changes)
    return info, results


class TestOrder:
    def test_a_consistent_order_has_no_errors(self):
        info, results = _order()
        out = validate_starsolo_order(info, results, ["G1", "G2"])
        assert out["errors"] == []
        # The one standing warning: no reference accession to check.
        assert [w.split(":")[0] for w in out["warnings"]] == ["REFERENCE PROVENANCE"]
        assert any(
            n.startswith("REFERENCE: 2 group(s) used test_species")
            for n in out["notes"]
        )

    def test_nothing_to_say_about_an_order_without_starsolo(self):
        out = validate_starsolo_order({}, {}, ["G1"])
        assert out == {"errors": [], "warnings": [], "notes": []}

    def test_the_order_level_run_folder_must_exist(self):
        info, results = _order(run_dirs=[], files={}, run_summary={})
        errors = validate_starsolo_order(info, results, ["G1", "G2"])["errors"]
        assert any(f"STARSolo/{RUN_DIR}/ is missing" in e for e in errors)

    def test_run_summary_and_qc_flags_are_required(self):
        info, results = _order(files={RUN_DIR: {"run_summary.csv": 100}})
        errors = validate_starsolo_order(info, results, ["G1", "G2"])["errors"]
        assert any("run_qc_flags.csv is missing" in e for e in errors)

    def test_a_group_absent_from_run_summary(self):
        info, results = _order()
        info["run_summary"][RUN_DIR] = info["run_summary"][RUN_DIR][:1]
        errors = validate_starsolo_order(info, results, ["G1", "G2"])["errors"]
        assert any("has no row for 1 group(s): G2" in e for e in errors)

    def test_a_run_summary_row_with_no_output(self):
        info, results = _order()
        info["run_summary"][RUN_DIR].append({"Sample": "G9"})
        errors = validate_starsolo_order(info, results, ["G1", "G2"])["errors"]
        assert any("with no STARsolo output under that run: G9" in e for e in errors)

    def test_a_run_summary_row_differing_from_the_sample_summary(self):
        info, results = _order()
        info["run_summary"][RUN_DIR][0]["Cells Called"] = "8"
        errors = validate_starsolo_order(info, results, ["G1", "G2"])["errors"]
        assert any("row for G1 differs" in e and "Cells Called" in e for e in errors)

    def test_a_mapped_group_without_output_is_an_error(self):
        info, results = _order(sample_map=["G1", "G2", "G3"])
        errors = validate_starsolo_order(info, results, ["G1", "G2", "G3"])["errors"]
        assert any(
            "in starsolo_sample_map.csv but have no STARsolo output: G3" in e
            for e in errors
        )

    def test_an_unmapped_group_without_output_was_never_submitted(self):
        """Not run is a different statement from run-but-missing."""
        info, results = _order()
        out = validate_starsolo_order(info, results, ["G1", "G2", "G3"])
        assert out["errors"] == []
        assert any(
            n.startswith("NOT SUBMITTED TO STARSOLO: 1 group(s)") and n.endswith("G3")
            for n in out["notes"]
        )

    def test_no_sample_map_is_a_warning(self):
        info, results = _order(sample_map=None)
        warnings = validate_starsolo_order(info, results, ["G1", "G2"])["warnings"]
        assert any("starsolo_sample_map.csv not found" in w for w in warnings)

    def test_mixed_star_versions_are_a_warning(self):
        info, results = _order()
        results["G2"]["info"]["star_version"] = "2.7.10b"
        warnings = validate_starsolo_order(info, results, ["G1", "G2"])["warnings"]
        assert any("2 STAR versions" in w for w in warnings)

    def test_several_species_in_one_order_are_listed_not_flagged(self):
        info, results = _order()
        results["G2"]["info"]["species"] = "other_species"
        out = validate_starsolo_order(info, results, ["G1", "G2"])
        assert out["errors"] == []
        assert sum(n.startswith("REFERENCE:") for n in out["notes"]) == 2
