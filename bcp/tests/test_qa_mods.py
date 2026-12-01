"""
Tests for qa_mods parsing functions: parse_raw_filename, parse_met_summ, parse_web_summ.
Fixture files in tests/fixtures/qa/ are real outputs from CZI sequencing runs
and 10x Genomics CellRanger pipelines.
"""

import os

import pandas as pd
import pytest

from qa_mods import (
    extract_read_indicator,
    extract_run_id_from_merged_trimmer_path,
    extract_run_id_from_trimmer_filename,
    grab_merged_trimmer_q30,
    grab_merged_trimmer_stats,
    grab_trimmer_stats,
    is_order_level_processed_folder,
    is_trimmer_stats_basename,
    is_valid_cellranger_run_dir_name,
    parse_pct_pf_q30_from_lines,
    parse_pct_pf_q30_from_text,
    make_read_partner,
    merge_web_summary_reports,
    normalize_raw_assay,
    parse_met_summ,
    parse_raw_filename,
    parse_scale_samples_csv,
    parse_scale_workflow_info,
    parse_web_summ,
    resolve_qa_run_context,
    is_s3_folder_marker,
)
from qa_constants import WEB_SUMMARY_ALERT_TABS


FIXTURES_DIR = os.path.join(os.path.dirname(__file__), "fixtures")
QA_FIXTURES_DIR = os.path.join(FIXTURES_DIR, "qa")


class TestChemistriesAndConstants:
    """Tests for qa_constants and related QA configuration."""

    def test_gem_x_flex_v2_in_chemistries(self):
        from qa_constants import chemistries

        assert chemistries["GEM-X Flex v2"] == "flex"

    def test_cellranger_ignore_contains_expected_strings(self):
        from qa_constants import cellranger_ignore

        assert "analysis" in cellranger_ignore
        assert "cloupe" in cellranger_ignore
        assert "cell_types" in cellranger_ignore

    def test_v2_probe_in_valid_probes(self):
        from qa_checks import VALID_PROBES

        assert "Chromium Human Transcriptome Probe Set v2.0.0" in VALID_PROBES
        assert "Chromium Mouse Transcriptome Probe Set v2.0.0" in VALID_PROBES


class TestIsOrderLevelProcessedFolder:
    def test_processed_under_order(self):
        o = "project-cityhub-alpha/NVUS0000000000-17/"
        g = "project-cityhub-alpha/NVUS0000000000-17/processed/"
        assert is_order_level_processed_folder(o, g) is True

    def test_raw_under_order_not_special_cased(self):
        assert is_order_level_processed_folder("a/b/", "a/b/raw/") is False

    def test_sample_group_not_skipped(self):
        assert (
            is_order_level_processed_folder("ny/NVUS1/", "ny/NVUS1/MS116A_MS116AF/")
            is False
        )

    def test_case_insensitive_processed(self):
        assert is_order_level_processed_folder("o/", "o/PROCESSED/") is True


class TestIsValidCellrangerRunDirName:
    def test_iso_date_only(self):
        assert is_valid_cellranger_run_dir_name("Run_2000-01-10") is True

    def test_iso_date_2026_with_suffix(self):
        assert is_valid_cellranger_run_dir_name("Run_2001-02-28_biohub") is True

    def test_underscore_separated_date(self):
        assert is_valid_cellranger_run_dir_name("Run_2025_12_31") is True

    def test_rejects_wrong_month(self):
        assert is_valid_cellranger_run_dir_name("Run_2000-13-01") is False

    def test_rejects_no_run_prefix(self):
        assert is_valid_cellranger_run_dir_name("2025-01-10") is False

    def test_rejects_path_with_slash(self):
        assert is_valid_cellranger_run_dir_name("Run_2000-01-10/extra") is False


class TestNormalizeRawAssay:
    def test_10x_case_insensitive(self):
        assert normalize_raw_assay("10X") == "10x"

    def test_10x_viral_orf_case(self):
        assert normalize_raw_assay("10x_viral_orf") == "10x_viral_ORF"

    def test_10x_cram_allowed(self):
        assert normalize_raw_assay("10x_cram") == "10x_cram"

    def test_seahub_sci_allowed(self):
        assert normalize_raw_assay("seahub_sci") == "seahub_sci"

    def test_empty_raises(self):
        with pytest.raises(ValueError, match="raw_assay"):
            normalize_raw_assay("")
        with pytest.raises(ValueError, match="raw_assay"):
            normalize_raw_assay("   ")

    def test_unknown_raises(self):
        with pytest.raises(ValueError, match="not recognized"):
            normalize_raw_assay("unknown_assay")


class TestResolveQaRunContext:
    def test_s3_from_full_uri(self):
        ctx = resolve_qa_run_context(
            data_source="s3",
            raw_assay="10x",
            s3_path="s3://czi-novogene/myproj/NVUS0000000000-01/",
        )
        assert ctx.bucket == "czi-novogene"
        assert ctx.provider == "novogene"
        assert ctx.proj == "myproj"
        assert ctx.order == "NVUS0000000000-01"
        assert ctx.output_label == "NVUS0000000000-01"
        assert ctx.listing_prefix == "myproj/NVUS0000000000-01/"

    def test_s3_from_components(self):
        ctx = resolve_qa_run_context(
            data_source="s3",
            raw_assay="scale",
            provider="novogene",
            proj="p",
            order="o1",
        )
        assert ctx.bucket == "czi-novogene"
        assert ctx.output_label == "o1"

    def test_s3_run_label_override_output(self):
        ctx = resolve_qa_run_context(
            data_source="s3",
            raw_assay="10x",
            s3_path="s3://czi-novogene/myproj/NVUS0000000000-01/",
            run_label="my_run",
        )
        assert ctx.output_label == "my_run"

    def test_manifest_requires_run_label(self):
        path = os.path.join(FIXTURES_DIR, "test_manifest.tsv")
        with pytest.raises(ValueError, match="run_label"):
            resolve_qa_run_context(
                data_source="manifest",
                raw_assay="10x",
                manifest_path=path,
                manifest_delimiter="\t",
                manifest_s3_column=0,
                manifest_has_header=False,
                run_label="",
            )

    def test_manifest_resolves_bucket(self):
        path = os.path.join(FIXTURES_DIR, "test_manifest.tsv")
        ctx = resolve_qa_run_context(
            data_source="manifest",
            raw_assay="sci_plex",
            manifest_path=path,
            manifest_delimiter="\t",
            manifest_s3_column=0,
            manifest_has_header=False,
            run_label="NVUS2024101701-test",
        )
        assert ctx.bucket == "czi-novogene"
        assert ctx.output_label == "NVUS2024101701-test"
        assert ctx.data_source == "manifest"

    def test_allow_truncated_stats_name_default_false(self):
        ctx = resolve_qa_run_context(
            data_source="s3",
            raw_assay="scale",
            s3_path="s3://czi-novogene/p/o/",
        )
        assert ctx.allow_truncated_stats_name is False

    def test_allow_truncated_stats_name_propagated_s3(self):
        ctx = resolve_qa_run_context(
            data_source="s3",
            raw_assay="scale",
            s3_path="s3://czi-novogene/p/o/",
            allow_truncated_stats_name=True,
        )
        assert ctx.allow_truncated_stats_name is True

    def test_allow_truncated_stats_name_propagated_manifest(self):
        path = os.path.join(FIXTURES_DIR, "test_manifest.tsv")
        ctx = resolve_qa_run_context(
            data_source="manifest",
            raw_assay="sci_plex",
            manifest_path=path,
            manifest_delimiter="\t",
            manifest_s3_column=0,
            manifest_has_header=False,
            run_label="x",
            allow_truncated_stats_name=True,
        )
        assert ctx.allow_truncated_stats_name is True


class TestIsTrimmerStatsBasename:
    """Tests for the canonical/relaxed trimmer-stats filename matcher."""

    def test_canonical_underscore_matches(self):
        assert is_trimmer_stats_basename("440115-R115H_GEX_QSR-8_trimmer-stats.csv")

    def test_canonical_hyphen_matches(self):
        assert is_trimmer_stats_basename("440115-R115H_GEX_QSR-8-trimmer-stats.csv")

    def test_truncated_underscore_rejected_by_default(self):
        assert not is_trimmer_stats_basename(
            "442549-R114EFGH_hash_oligo_QSR-4-SCALEPLEX_stats.csv"
        )

    def test_truncated_underscore_accepted_with_flag(self):
        assert is_trimmer_stats_basename(
            "442549-R114EFGH_hash_oligo_QSR-4-SCALEPLEX_stats.csv",
            allow_truncated=True,
        )

    def test_truncated_hyphen_accepted_with_flag(self):
        assert is_trimmer_stats_basename(
            "440115-R115H_GEX_QSR-8-stats.csv",
            allow_truncated=True,
        )

    def test_merged_trimmer_stats_rejected_strict(self):
        assert not is_trimmer_stats_basename("merged_trimmer-stats.csv")

    def test_merged_trimmer_stats_rejected_relaxed(self):
        assert not is_trimmer_stats_basename(
            "merged_trimmer-stats.csv", allow_truncated=True
        )

    def test_merged_stats_rejected_relaxed(self):
        # The relaxed alias must not match the wafer-level merged_stats.csv
        # form (merged-trimmer files are handled by their own helpers).
        assert not is_trimmer_stats_basename("merged_stats.csv", allow_truncated=True)

    def test_unrelated_csv_rejected(self):
        assert not is_trimmer_stats_basename(
            "440115-R115H_GEX_QSR-8.csv", allow_truncated=True
        )

    def test_full_path_basename_extracted(self):
        assert is_trimmer_stats_basename(
            "proj/order/G1/raw/440115/440115-R115H_GEX_QSR-8_trimmer-stats.csv"
        )


class TestParseRawFilename:
    """Tests for parse_raw_filename function. Uses real S3-key style paths (bucket stripped)."""

    def test_10x_gex_full_path(self):
        """Parse 10x GEX path from fixture-style path."""
        path = "proj/order/Br1_A5/raw/439047-Br1_A5_GEX-Z0273-CTGCATGTTGCTGAGAT.csv"
        result = parse_raw_filename(path, "10x")
        assert result == ("439047", "Br1_A5", "GEX", "Z0273", "CTGCATGTTGCTGAGAT")

    def test_10x_cram_assay_path(self):
        """10x_cram uses the standard 10x/sci parser for CRAM-like basenames."""
        path = (
            "proj/order/LeS1867W11/raw/"
            "442488-LeS1867W11_ATAC-Z0027-CACTGTCAGCCAGAT.cram"
        )
        result = parse_raw_filename(path, "10x_cram")
        assert result == (
            "442488",
            "LeS1867W11",
            "ATAC",
            "Z0027",
            "CACTGTCAGCCAGAT",
        )

    def test_10x_gex_r1_fastq(self):
        """GEX R1 FASTQ file from a 10x run."""
        path = (
            "project-devdelta/AN00000003/Br1_A5/raw/"
            "439047-Br1_A5_GEX-Z0273-CTGCATGTTGCTGAGAT_S1_L001_R1_001.fastq.gz"
        )
        assert parse_raw_filename(path, "10x") == (
            "439047",
            "Br1_A5",
            "GEX",
            "Z0273",
            "CTGCATGTTGCTGAGAT",
        )

    def test_10x_cri_full_path(self):
        """Parse 10x CRI path."""
        path = "proj/order/Treg_L01/raw/438523-Treg_L01_CRI-Z0012-CTGCCATAGCACGAT.csv"
        result = parse_raw_filename(path, "10x")
        assert result == ("438523", "Treg_L01", "CRI", "Z0012", "CTGCCATAGCACGAT")

    def test_10x_cri_r2_fastq(self):
        """CRI R2 FASTQ file from a 10x run."""
        path = (
            "project-immune-gamma/AN00000002/Treg_L01/raw/"
            "438523-Treg_L01_CRI-Z0012-CTGCCATAGCACGAT_S1_L001_R2_001.fastq.gz"
        )
        assert parse_raw_filename(path, "10x") == (
            "438523",
            "Treg_L01",
            "CRI",
            "Z0012",
            "CTGCCATAGCACGAT",
        )

    def test_10x_gex_r2_json(self):
        """GEX R2 JSON metadata file (group name contains underscore)."""
        path = (
            "project-devdelta/AN00000003/Br1_A5/raw/"
            "439047-Br1_A5_GEX-Z0273-CTGCATGTTGCTGAGAT_S1_L001_R2_001.json"
        )
        assert parse_raw_filename(path, "10x") == (
            "439047",
            "Br1_A5",
            "GEX",
            "Z0273",
            "CTGCATGTTGCTGAGAT",
        )

    def test_10x_gex_unmatched_cram(self):
        """GEX unmatched CRAM — suffix after barcode is _unmatched.cram."""
        path = (
            "project-immune-gamma/AN00000002/Treg_L01/raw/"
            "438523-Treg_L01_GEX-Z0011-CACGCACTGCCAGAT_unmatched.cram"
        )
        assert parse_raw_filename(path, "10x") == (
            "438523",
            "Treg_L01",
            "GEX",
            "Z0011",
            "CACGCACTGCCAGAT",
        )

    def test_10x_atac_path(self):
        """Parse 10x ATAC path from multiome fixture."""
        path = "proj/order/CH13/raw/439048-CH13_ATAC-Z0050-CACATGGCAGCACAGAT_S1_L001_R1_001.csv"
        result = parse_raw_filename(path, "10x")
        assert result == ("439048", "CH13", "ATAC", "Z0050", "CACATGGCAGCACAGAT")

    def test_10x_atac_i2_fastq(self):
        """ATAC I2 FASTQ — assay ATAC, group has no underscore."""
        path = (
            "project-killifish/NVUS0000000000-20/CH13/raw/"
            "439048-CH13_ATAC-Z0050-CACATGGCAGCACAGAT_S1_L001_I2_001.fastq.gz"
        )
        assert parse_raw_filename(path, "10x") == (
            "439048",
            "CH13",
            "ATAC",
            "Z0050",
            "CACATGGCAGCACAGAT",
        )

    def test_10x_gex_novogene_style_path(self):
        """Parse 10x GEX path (Novogene style from multiome_raw)."""
        path = "czi-novogene/project-killifish/NVUS0000000000-20/CH13/raw/438586-CH13_GEX-Z0005-CATGTATCCTCTGAT.csv"
        result = parse_raw_filename(path, "10x")
        assert result == ("438586", "CH13", "GEX", "Z0005", "CATGTATCCTCTGAT")

    def test_10x_hyphenated_group_gex_csv(self):
        """10x parser accepts hyphens inside group IDs."""
        path = (
            "project-tetrapod/NVUS0000000000-43/fbf_1-1/raw/"
            "440261-fbf_1-1_GEX-Z0052-CTATGCCACAGCATGAT.csv"
        )
        assert parse_raw_filename(path, "10x") == (
            "440261",
            "fbf_1-1",
            "GEX",
            "Z0052",
            "CTATGCCACAGCATGAT",
        )

    def test_10x_hyphenated_group_gex_variants(self):
        """Hyphenated-group parsing stays stable across common 10x suffix variants."""
        base = "440261-fbf_1-1_GEX-Z0052-CTATGCCACAGCATGAT"
        suffixes = [
            ".json",
            "_S1_L001_R1_001.csv",
            "_S1_L001_R1_001.fastq.gz",
            "_S1_L001_R2_001.fastq.gz",
            ".scRNA.applicationQC.h5",
            ".scRNA.applicationQC.html",
            "_Log.final.out",
            "_Log.out",
            "_Log.progress.out",
            "_ReadsPerGene.out.tab",
            "_unmatched.cram",
        ]
        for suffix in suffixes:
            path = f"proj/order/fbf_1-1/raw/{base}{suffix}"
            assert parse_raw_filename(path, "10x") == (
                "440261",
                "fbf_1-1",
                "GEX",
                "Z0052",
                "CTATGCCACAGCATGAT",
            )

    def test_10x_hyphenated_group_other_assays(self):
        """Hyphenated-group parsing works for CRI and ATAC assays."""
        cri = "proj/order/fbf_1-1/raw/440261-fbf_1-1_CRI-Z0052-CTATGCCACAGCATGAT.csv"
        atac = (
            "proj/order/fbf_1-1/raw/"
            "440261-fbf_1-1_ATAC-Z0052-CTATGCCACAGCATGAT_S1_L001_R1_001.fastq.gz"
        )
        assert parse_raw_filename(cri, "10x") == (
            "440261",
            "fbf_1-1",
            "CRI",
            "Z0052",
            "CTATGCCACAGCATGAT",
        )
        assert parse_raw_filename(atac, "10x") == (
            "440261",
            "fbf_1-1",
            "ATAC",
            "Z0052",
            "CTATGCCACAGCATGAT",
        )

    def test_sci_plex_gex_hash_oligo_cram(self):
        """sci_plex: GEX_hash_oligo CRAM in a run subdirectory."""
        path = (
            "lab-seahub-beta/NVUS0000000000-09/R097/raw/436012/"
            "436012-R097C_GEX_hash_oligo-Z0002-CATGTGCAGCCATCGAT.cram"
        )
        assert parse_raw_filename(path, "sci_plex") == (
            "436012",
            "R097C",
            "GEX_hash_oligo",
            "Z0002",
            "CATGTGCAGCCATCGAT",
        )

    def test_sci_plex_trimmer_stats_dash_in_suffix(self):
        """trimmer-stats.csv has a dash in suffix; barcode extraction still correct."""
        path = (
            "lab-seahub-beta/NVUS0000000000-09/R097/raw/436012/"
            "436012-R097C_GEX_hash_oligo-Z0046-CTCTCGCATGCAATGAT_trimmer-stats.csv"
        )
        assert parse_raw_filename(path, "sci_plex") == (
            "436012",
            "R097C",
            "GEX_hash_oligo",
            "Z0046",
            "CTCTCGCATGCAATGAT",
        )

    def test_scale_gex_path(self):
        """Parse scale GEX path; group from path, barcode is None."""
        path = "proj/order/EXP1/raw/run-EXP1_GEX-UG01.cram"
        result = parse_raw_filename(path, "scale")
        assert result == ("run", "EXP1", "GEX", "run-EXP1", None)

    def test_scale_gex_cram_real_path(self):
        """Scale GEX CRAM — group from path, assay from regex, ug from filename."""
        path = (
            "lab-seahub-alpha/NVUS0000000000-04/RNA3_098/raw/426971/"
            "426971-RNA3-098C_GEX_QSR-7_10C.cram"
        )
        run, group, assay, ug, barcode = parse_raw_filename(path, "scale")
        assert run == "426971"
        assert group == "RNA3_098"
        assert assay == "GEX"
        assert ug == "QSR-7"
        assert barcode is None

    def test_scale_hash_oligo_cram_real_path(self):
        """Scale hash_oligo CRAM — assay detected by hash_oligo regex."""
        path = (
            "lab-seahub-alpha/NVUS0000000000-04/RNA3_098/raw/426971/"
            "426971-RNA3-098C_hash_oligo_QSR-7-SCALEPLEX_1E.cram"
        )
        run, group, assay, ug, barcode = parse_raw_filename(path, "scale")
        assert run == "426971"
        assert group == "RNA3_098"
        assert assay == "hash_oligo"
        assert ug == "QSR-7-SCALEPLEX"
        assert barcode is None

    def test_scale_group_comes_from_path_not_filename(self):
        """Group for scale comes from path[2], independent of filename."""
        path = (
            "lab-seahub-alpha/NVUS0000000000-04/RNA3_098/raw/426971/"
            "426971-RNA3-098C_GEX_QSR-7_10C.cram"
        )
        _, group, _, _, _ = parse_raw_filename(path, "scale")
        assert group == "RNA3_098"

    def test_scale_hash_oligo_path(self):
        """Parse scale hash_oligo path."""
        path = "proj/order/EXP1/raw/run-EXP1_hash_oligo-UG02.cram"
        result = parse_raw_filename(path, "scale")
        assert result[1] == "EXP1"
        assert result[2] == "hash_oligo"
        assert result[4] is None

    def test_scale_gex_hash_oligo_path(self):
        """Parse scale GEX_hash_oligo path."""
        path = "proj/order/EXP1/raw/run-EXP1_GEX_hash_oligo-UG03.cram"
        result = parse_raw_filename(path, "scale")
        assert result[1] == "EXP1"
        assert result[2] == "GEX_hash_oligo"
        assert result[4] is None

    def test_short_path_returns_none(self):
        """Paths with fewer than 3 hyphen-split parts return None."""
        assert parse_raw_filename("a-b", "10x") is None
        assert parse_raw_filename("onlyonepart", "10x") is None
        assert parse_raw_filename("one-two", "10x") is None

    def test_returns_none_for_filename_with_too_few_dashes(self):
        """Filename with fewer than 3 dash-separated parts returns None."""
        path = "proj/order/GROUP/raw/filename-only.fastq.gz"
        assert parse_raw_filename(path, "10x") is None

    def test_returns_none_for_flat_filename_no_dashes(self):
        """Bare filename with no dashes returns None."""
        path = "proj/order/GROUP/raw/plainfile.csv"
        assert parse_raw_filename(path, "10x") is None

    def test_unknown_assay_falls_back_to_last_underscore_token(self):
        """When assay doesn't match valid_assays, fallback to last _ token of group_assay."""
        path = "proj/order/GROUP1/raw/438523-GROUP1_UNKNOWN-Z0012-CTGCC.csv"
        run, group, assay, ug, barcode = parse_raw_filename(path, "10x")
        assert run == "438523"
        assert group == "GROUP1"
        assert assay == "UNKNOWN"
        assert ug == "Z0012"
        assert barcode == "CTGCC"

    def test_uses_filename_only(self):
        """Only the last path component is used for parsing."""
        path = "any/prefix/439047-Br1_A5_GEX-Z0273-CTGCATGTTGCTGAGAT.csv"
        result = parse_raw_filename(path, "10x")
        assert result == ("439047", "Br1_A5", "GEX", "Z0273", "CTGCATGTTGCTGAGAT")


class TestExtractRunIdFromTrimmerFilename:
    """Tests for extract_run_id_from_trimmer_filename."""

    def test_valid_6_digit_run_id_examples(self):
        # Real-style examples from SOP / docs
        assert (
            extract_run_id_from_trimmer_filename(
                "434902-pilot_preandpostinj_tech_rep2_CRI-Z0028-CAGACTTGCTGCGAT_trimmer-failure_codes.csv"
            )
            == "434902"
        )
        assert (
            extract_run_id_from_trimmer_filename(
                "436073-R100A_GEX_hash_oligo-Z0001-CAGCTCGAATGCGAT_trimmer-failure_codes.csv"
            )
            == "436073"
        )
        assert (
            extract_run_id_from_trimmer_filename(
                "438761-t_fb_GEX-Z0003-CATCACACATGAATGAT_trimmer-failure_codes.csv"
            )
            == "438761"
        )

    def test_valid_8_digit_run_id_example(self):
        # 8-digit wafer id
        assert (
            extract_run_id_from_trimmer_filename(
                "43434720-Mac_L01_CRI-Z0002-CATGTGCAGCCATCGAT_trimmer-failure_codes.csv"
            )
            == "43434720"
        )

    def test_non_numeric_prefix_returns_none(self):
        name = "RUNX1-Br1_A5_GEX-Z0273-CTGCATGTTGCTGAGAT_trimmer-failure_codes.csv"
        assert extract_run_id_from_trimmer_filename(name) is None

    def test_too_short_or_too_long_prefix_returns_none(self):
        # 4 digits: too short
        assert (
            extract_run_id_from_trimmer_filename(
                "1234-Br1_A5_GEX-Z0273-CTGC_trimmer-failure_codes.csv"
            )
            is None
        )
        # 9 digits: too long
        assert (
            extract_run_id_from_trimmer_filename(
                "123456789-Br1_A5_GEX-Z0273-CTGC_trimmer-failure_codes.csv"
            )
            is None
        )


class TestExtractRunIdFromMergedTrimmerPath:
    """Tests for extract_run_id_from_merged_trimmer_path."""

    def test_scale_sci_path_parent_run_id(self):
        """Scale/sci: run_id from path parent (raw/438761/merged_*)."""
        path = "proj/order/RNA3_098/raw/438761/merged_trimmer-failure_codes.csv"
        assert extract_run_id_from_merged_trimmer_path(path) == "438761"
        path2 = "proj/order/RNA3_098/raw/438761/merged_trimmer-stats.csv"
        assert extract_run_id_from_merged_trimmer_path(path2) == "438761"

    def test_scale_sci_filename_in_run_dir(self):
        """Scale/sci: run_id from path parent when filename has run_id prefix."""
        path = "proj/order/R097/raw/436012/436012_merged_trimmer-failure_codes.csv"
        assert extract_run_id_from_merged_trimmer_path(path) == "436012"

    def test_10x_order_level_filename_prefix(self):
        """10x: merged files under order/; run_id from filename prefix."""
        path = "proj/order/438761_merged_trimmer-failure_codes.csv"
        assert extract_run_id_from_merged_trimmer_path(path) == "438761"
        path_dash = "proj/order/438761_merged_trimmer-failure-codes.csv"
        assert extract_run_id_from_merged_trimmer_path(path_dash) == "438761"
        path2 = "czi-novogene/project-persona/NVUS0000000000-29/438761_merged_trimmer-stats.csv"
        assert extract_run_id_from_merged_trimmer_path(path2) == "438761"

    def test_invalid_or_non_merged_returns_none(self):
        """Non-merged paths or missing run_id return None."""
        assert (
            extract_run_id_from_merged_trimmer_path("proj/order/raw/file.csv") is None
        )
        assert (
            extract_run_id_from_merged_trimmer_path(
                "proj/order/group/raw/438761/sample_trimmer-failure_codes.csv"
            )
            is None
        )
        # 10x order-level but no prefix (single wafer)
        assert (
            extract_run_id_from_merged_trimmer_path(
                "proj/order/merged_trimmer-failure_codes.csv"
            )
            is None
        )


class TestGrabMergedTrimmerStats:
    """Tests for grab_merged_trimmer_stats."""

    def test_tt_and_rsq_from_fixture(self, tmp_path):
        """Fixture has only TT rows: TT = sum all TT failures; RSQ = all rsq file rows."""
        src = os.path.join(QA_FIXTURES_DIR, "merged_trimmer_failure_tt_small.csv")
        dst = tmp_path / "merged_trimmer_failure.csv"
        with open(src, "r") as f_in, open(dst, "w") as f_out:
            f_out.write(f_in.read())
        result = grab_merged_trimmer_stats(str(dst))
        assert result is not None
        tt_total = 158267504
        tt_failed = 24911820 + 355 + 6
        assert result["tt_total_reads"] == tt_total
        assert result["tt_failed_reads"] == tt_failed
        assert result["tt_pass_reads"] == tt_total - tt_failed
        assert result["tt_fail_pct"] == pytest.approx(
            100.0 * tt_failed / tt_total, rel=1e-5
        )
        assert result["tt_pass_pct"] == pytest.approx(
            100.0 * (tt_total - tt_failed) / tt_total, rel=1e-5
        )
        # RSQ: only one "rsq file" row (TT) in this fixture
        assert result["rsq_total_reads"] == tt_total
        assert result["rsq_failed_reads"] == 24911820
        assert result["rsq_pass_reads"] == tt_total - 24911820
        assert result["rsq_fail_pct"] == pytest.approx(
            100.0 * 24911820 / tt_total, rel=1e-5
        )

    def test_rsq_sums_across_all_read_groups(self, tmp_path):
        """RSQ totals and failures are summed across all read groups with reason 'rsq file'."""
        path = tmp_path / "merged.csv"
        path.write_text(
            "read group,code,format,segment,reason,failed read count,total read count\n"
            "TT,8,trim,preamble,rsq file,100,1000\n"
            "TT,101,trim,insert,sequence was too short,10,1000\n"
            "UGAv3-1000,8,no trimming,insert,rsq file,50,500\n"
        )
        result = grab_merged_trimmer_stats(str(path))
        assert result is not None
        # TT: total from first TT row, failed = all TT rows
        assert result["tt_total_reads"] == 1000
        assert result["tt_failed_reads"] == 110  # 100 + 10
        assert result["tt_pass_reads"] == 890
        assert result["tt_fail_pct"] == pytest.approx(11.0, rel=1e-5)
        # RSQ: all rows with reason "rsq file" across all read groups
        assert result["rsq_total_reads"] == 1500  # 1000 + 500
        assert result["rsq_failed_reads"] == 150  # 100 + 50
        assert result["rsq_pass_reads"] == 1350
        assert result["rsq_fail_pct"] == pytest.approx(100.0 * 150 / 1500, rel=1e-5)

    def test_no_tt_row_returns_none(self, tmp_path):
        """CSV without TT read_group returns None."""
        path = tmp_path / "no_tt.csv"
        path.write_text(
            "read group,reason,failed read count,total read count\n"
            "UGAv3-1000,rsq file,100,1000\n"
        )
        assert grab_merged_trimmer_stats(str(path)) is None


class TestGrabMergedTrimmerQ30:
    """Tests for grab_merged_trimmer_q30."""

    def test_tt_low_quality_bases_from_fixture(self, tmp_path):
        """TT row with low quality bases segment returns Q30 percentage."""
        src = os.path.join(QA_FIXTURES_DIR, "merged_trimmer_stats_tt_small.csv")
        dst = tmp_path / "merged_trimmer_stats.csv"
        with open(src, "r") as f_in, open(dst, "w") as f_out:
            f_out.write(f_in.read())
        result = grab_merged_trimmer_q30(str(dst))
        assert result is not None
        # 3807451195 / (3807451195 + 7211)
        expected = 100.0 * 3807451195 / (3807451195 + 7211)
        assert abs(result - expected) < 0.0001

    def test_no_tt_row_returns_none(self, tmp_path):
        """CSV without TT read_group returns None."""
        path = tmp_path / "no_tt.csv"
        path.write_text(
            "read group,segment label,num matched bases,num failures\n"
            "Z0003,low quality bases,1000,50\n"
        )
        assert grab_merged_trimmer_q30(str(path)) is None

    def test_no_low_quality_segment_returns_none(self, tmp_path):
        """TT row without low quality bases segment returns None."""
        path = tmp_path / "no_segment.csv"
        path.write_text(
            "read group,segment label,num matched bases,num failures\n"
            "TT,insert,1000,50\n"
        )
        assert grab_merged_trimmer_q30(str(path)) is None


class TestParsePctPfQ30:
    """Tests for parse_pct_pf_q30_from_text."""

    def test_parse_pct_pf_q30_from_fixture(self):
        path = os.path.join(QA_FIXTURES_DIR, "sublibrary_stats_q30.csv")
        text = open(path, encoding="utf-8").read()
        assert parse_pct_pf_q30_from_text(text) == 73.49

    def test_parse_pct_pf_q30_missing_metric(self):
        assert (
            parse_pct_pf_q30_from_text("PF_Barcode_reads,100\nMean_quality,30\n")
            is None
        )

    def test_parse_pct_pf_q30_from_lines_early_exit(self):
        lines = iter(
            [
                "PF_Barcode_reads,100\n",
                "PCT_PF_Q30_bases,88.5\n",
                "Mean_quality,30\n",
            ]
        )
        assert parse_pct_pf_q30_from_lines(lines) == 88.5


class TestGrabTrimmerStats:
    """Tests for grab_trimmer_stats."""

    def test_aggregates_rsq_and_trimmer_fail_percentages(self, tmp_path):
        # Use a small synthetic CSV fixture
        src = os.path.join(QA_FIXTURES_DIR, "trimmer_failure_codes_small.csv")
        dst = tmp_path / "trimmer_failure_codes_small.csv"
        with open(src, "r") as f_in, open(dst, "w") as f_out:
            f_out.write(f_in.read())

        trimmer_failure_stats: dict = {}
        grab_trimmer_stats(trimmer_failure_stats, "exp1", str(dst))

        assert "exp1" in trimmer_failure_stats
        stats = trimmer_failure_stats["exp1"]
        # rsq row: 100 failed of 1000 total => 10%
        assert stats["rsq"] == [10.0]
        # other reasons: 50 + 50 = 100 failed of 1000 total => 10%
        assert stats["trimmer_fail"] == [10.0]


class TestParseMetSumm:
    """
    Fixture files:
      metrics_summary_count.csv — single-row format from cellranger count (GEX-only)
      metrics_summary.csv       — multi-row format from cellranger multi (GEX + CRISPR)
    """

    def test_single_row_legacy_format(self):
        """Legacy metrics_summary with single row (count pipeline)."""
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary_count.csv")
        report = parse_met_summ(path)
        assert report == {"GEX_reads": 269_666_389}

    def test_count_format_no_cri_reads(self):
        """Single-row count CSV: no CRI_reads key present."""
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary_count.csv")
        report = parse_met_summ(path)
        assert "CRI_reads" not in report

    def test_count_format_comma_formatted_reads_parsed_correctly(self):
        """'Number of Reads' with commas (e.g. '269,666,389') is parsed as int."""
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary_count.csv")
        report = parse_met_summ(path)
        assert isinstance(report["GEX_reads"], int)

    def test_multi_row_with_gex_and_cri(self):
        """Multi-row metrics_summary with Gene Expression and CRISPR Guide Capture."""
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary.csv")
        report = parse_met_summ(path)
        assert "GEX_reads" in report
        assert "CRI_reads" in report
        assert isinstance(report["GEX_reads"], int)
        assert isinstance(report["CRI_reads"], int)
        assert report["GEX_reads"] > 0
        assert report["CRI_reads"] > 0

    def test_multi_format_gex_reads_value(self):
        """GEX_reads is the sum across all Gene Expression Fastq ID rows."""
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary.csv")
        report = parse_met_summ(path)
        assert report["GEX_reads"] == 13_397_292_766

    def test_multi_format_cri_reads_value(self):
        """CRI_reads is the sum across all CRISPR Guide Capture Fastq ID rows."""
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary.csv")
        report = parse_met_summ(path)
        assert report["CRI_reads"] == 3_157_567_476


class TestParseMetSumm101:
    """
    Cell Ranger 10.1.0 renamed the Fastq ID read row from "Number of reads" to
    "Number of reads analyzed", which excludes short reads skipped. The QA count
    has to be analyzed + skipped so it matches read_count in metadata.json.

    Fixture: metrics_summary_10_1_0.csv — real 10.1.0 Flex GEX output, one
    Fastq ID (8,923,681,719 analyzed + 621,822,504 skipped = 9,545,504,223).
    """

    ANALYZED = 8_923_681_719
    SKIPPED = 621_822_504
    TOTAL = ANALYZED + SKIPPED

    @staticmethod
    def _write(tmp_path, rows):
        path = tmp_path / "metrics_summary.csv"
        header = "Category,Library Type,Grouped By,Group Name,Metric Name,Metric Value"
        path.write_text("\n".join([header, *rows]) + "\n")
        return str(path)

    def test_gex_reads_is_analyzed_plus_skipped(self):
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary_10_1_0.csv")
        report = parse_met_summ(path)
        assert report["GEX_reads"] == self.TOTAL

    def test_no_cri_reads_for_gex_only_run(self):
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary_10_1_0.csv")
        report = parse_met_summ(path)
        assert "CRI_reads" not in report

    def test_library_level_number_of_reads_row_is_not_counted(self):
        """
        10.1.0 still emits "Number of reads", but grouped by Physical library ID
        and excluding skipped reads. Counting it would inflate the total, so the
        Fastq ID restriction is what keeps it out.
        """
        path = os.path.join(QA_FIXTURES_DIR, "metrics_summary_10_1_0.csv")
        df = pd.read_csv(path)
        trap = df[
            (df["Metric Name"] == "Number of reads")
            & (df["Grouped By"] == "Physical library ID")
        ]
        assert not trap.empty, "fixture no longer exercises the library-level row"
        assert int(trap["Metric Value"].iloc[0]) == self.ANALYZED
        assert parse_met_summ(path)["GEX_reads"] == self.TOTAL

    def test_crispr_uses_the_same_renamed_metrics(self, tmp_path):
        path = self._write(
            tmp_path,
            [
                "Library,Gene Expression,Fastq ID,G-1,Number of reads analyzed,100",
                "Library,Gene Expression,Fastq ID,G-1,Number of short reads skipped,7",
                "Library,CRISPR Guide Capture,Fastq ID,C-1,Number of reads analyzed,50",
                "Library,CRISPR Guide Capture,Fastq ID,C-1,Number of short reads skipped,3",
            ],
        )
        assert parse_met_summ(path) == {"GEX_reads": 107, "CRI_reads": 53}

    def test_analyzed_wins_when_both_names_are_present(self, tmp_path):
        """A file carrying both names must not count the analyzed reads twice."""
        path = self._write(
            tmp_path,
            [
                "Library,Gene Expression,Fastq ID,G-1,Number of reads,100",
                "Library,Gene Expression,Fastq ID,G-1,Number of reads analyzed,100",
                "Library,Gene Expression,Fastq ID,G-1,Number of short reads skipped,7",
            ],
        )
        assert parse_met_summ(path) == {"GEX_reads": 107}

    def test_all_numeric_metric_value_column_still_parses(self, tmp_path):
        """
        No string rows means pandas types Metric Value as float64, where .str
        accessors yield NaN. The parser must not depend on the column being text.
        """
        path = self._write(
            tmp_path,
            [
                "Library,Gene Expression,Fastq ID,G-1,Number of reads analyzed,100",
                "Library,Gene Expression,Fastq ID,G-1,Number of short reads skipped,7",
            ],
        )
        assert parse_met_summ(path)["GEX_reads"] == 107

    def test_plain_number_column_with_fractions_parses_as_float(self, tmp_path):
        """
        TOOLS-395: plain counts mixed with plain fractions (no "92.00%" strings)
        make pandas read Metric Value as float64, so counts arrive as
        "500000000.0". Those must still parse as whole read counts.
        """
        path = self._write(
            tmp_path,
            [
                "Library,Gene Expression,Fastq ID,LIB1,Number of reads analyzed,500000000",
                "Library,Gene Expression,Fastq ID,LIB1,Number of short reads skipped,7",
                "Library,Gene Expression,Fastq ID,LIB1,Q30 RNA read,0.92",
                "Library,CRISPR Guide Capture,Fastq ID,C-1,Number of reads analyzed,50",
                "Library,CRISPR Guide Capture,Fastq ID,C-1,Q30 RNA read,0.9224",
            ],
        )
        report = parse_met_summ(path)
        assert report == {"GEX_reads": 500_000_007, "CRI_reads": 50}
        assert all(isinstance(v, int) for v in report.values())

    def test_comma_and_percent_formatting_still_parses(self, tmp_path):
        """The older string formatting gives the same count as plain numbers."""
        path = self._write(
            tmp_path,
            [
                'Library,Gene Expression,Fastq ID,LIB1,Number of reads analyzed,"500,000,000"',
                "Library,Gene Expression,Fastq ID,LIB1,Q30 RNA read,92.00%",
            ],
        )
        assert parse_met_summ(path) == {"GEX_reads": 500_000_000}

    def test_single_row_count_format_with_float_reads(self, tmp_path):
        """The cellranger count single-row layout tolerates a float read count."""
        path = tmp_path / "metrics_summary.csv"
        path.write_text("Number of Reads,Q30 Bases in Barcode\n269666389.0,0.95\n")
        assert parse_met_summ(str(path)) == {"GEX_reads": 269_666_389}

    def test_reads_are_summed_across_fastq_ids(self, tmp_path):
        path = self._write(
            tmp_path,
            [
                "Library,Gene Expression,Fastq ID,G-1,Number of reads analyzed,100",
                "Library,Gene Expression,Fastq ID,G-1,Number of short reads skipped,7",
                "Library,Gene Expression,Fastq ID,G-2,Number of reads analyzed,200",
                "Library,Gene Expression,Fastq ID,G-2,Number of short reads skipped,9",
            ],
        )
        assert parse_met_summ(path)["GEX_reads"] == 316


class TestParseWebSumm:
    """
    Fixture files:
      web_summary.html    — cellranger 9.0.1 count, 3' chemistry, no CRISPR
      web_summary-2.html  — cellranger 9.0.1 multi, 5' chemistry, CRISPR + CellAnnotate
      web_summary-10.html — cellranger 10.0.0 multi, Flex, CRISPR + multiplexing
      web_summary-10.1-multi-vdj-hto.html — cellranger 10.1.0 multi, 5', VDJ-T +
                            VDJ-B + Antibody + Hashtag; trimmed and sanitized,
                            library tab alerts verbatim
      web_summary-1.html  — Multiome (ARC) format — NOT supported (raises KeyError)
    """

    # --- cellranger 9.0.1 count (web_summary.html) ---

    def test_cr9_count_software_version(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        assert parse_web_summ(path)["software"] == "cellranger-9.0.1"

    def test_cr9_count_subcommand(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        assert parse_web_summ(path)["sub"] == "count"

    def test_cr9_count_chemistry_mapped_to_shortcode(self):
        """'Single Cell 3' v4 (polyA)' maps to '3p'."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        assert parse_web_summ(path)["chem"] == "3p"

    def test_cr9_count_transcriptome(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        assert parse_web_summ(path)["Transcriptome"] == "Coturnix_japonica-2.1"

    def test_cr9_count_ref_equals_transcriptome(self):
        """ref is set from gex_tab transcriptome value."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        report = parse_web_summ(path)
        assert report["ref"] == report["Transcriptome"]

    def test_cr9_count_include_introns(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        assert parse_web_summ(path)["incl_int"] == "true"

    def test_cr9_count_no_extra_modalities(self):
        """Count run without CRISPR/Antibody: extra list is empty."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        assert parse_web_summ(path)["extra"] == []

    def test_cr9_count_gex_alerts_is_list(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        assert isinstance(parse_web_summ(path)["gex_alerts"], list)

    # --- cellranger 9.0.1 multi + CRISPR + CellAnnotate (web_summary-2.html) ---

    def test_cr9_multi_crispr_software_version(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert parse_web_summ(path)["software"] == "cellranger-9.0.1"

    def test_cr9_multi_crispr_subcommand(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert parse_web_summ(path)["sub"] == "multi"

    def test_cr9_multi_crispr_chemistry(self):
        """'Single Cell 5' R2-only v3' maps to '5p'."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert parse_web_summ(path)["chem"] == "5p"

    def test_cr9_multi_crispr_extra_contains_crispr(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert "CRISPR" in parse_web_summ(path)["extra"]

    def test_cr9_multi_cellannotate_in_extra(self):
        """skip-cell-annotation=false in experimental_design adds CellAnnotate to extra."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert "CellAnnotate" in parse_web_summ(path)["extra"]

    def test_cr9_multi_crispr_min_crispr_umi(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert parse_web_summ(path)["min-crispr-umi"] == "3"

    def test_cr9_multi_crispr_create_bam(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert parse_web_summ(path)["create-bam"] == "true"

    def test_cr9_multi_crispr_include_introns(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert parse_web_summ(path)["incl_int"] == "true"

    def test_cr9_multi_crispr_alerts_are_lists(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        report = parse_web_summ(path)
        assert isinstance(report["gex_alerts"], list)
        assert isinstance(report["crispr_alerts"], list)

    def test_cr9_multi_no_multiplex_flag(self):
        """No [samples] in experimental_design — multiplex key absent."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert "multiplex" not in parse_web_summ(path)

    # --- cellranger 10.0.0 flex + CRISPR + multiplexing (web_summary-10.html) ---

    def test_cr10_software_version(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        assert parse_web_summ(path)["software"] == "cellranger-10.0.0"

    def test_cr10_flex_chemistry(self):
        """'Flex Gene Expression' maps to 'flex'."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        assert parse_web_summ(path)["chem"] == "flex"

    def test_cr10_flex_no_incl_int(self):
        """Flex chemistry skips include-introns: incl_int key absent."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        assert "incl_int" not in parse_web_summ(path)

    def test_gem_x_flex_v2_skips_incl_int(self):
        """GEM-X Flex v2 chemistry skips include-introns: incl_int key absent."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-flex-v2.html")
        report = parse_web_summ(path)
        assert report["chem"] == "flex"
        assert "incl_int" not in report
        assert (
            report["Probe Set Name"] == "Chromium Human Transcriptome Probe Set v2.0.0"
        )

    def test_cr10_flex_probe_set_name(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        assert (
            parse_web_summ(path)["Probe Set Name"]
            == "Chromium Human Transcriptome Probe Set v1.1.0"
        )

    def test_cr10_flex_crispr_in_extra(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        assert "CRISPR" in parse_web_summ(path)["extra"]

    def test_cr10_flex_multiplex_flag(self):
        """[samples] in experimental_design sets multiplex=True."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        assert parse_web_summ(path).get("multiplex") is True

    def test_cr10_flex_crispr_alerts_present(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        report = parse_web_summ(path)
        assert isinstance(report["crispr_alerts"], list)
        assert len(report["crispr_alerts"]) > 0

    def test_cr10_flex_create_bam_false(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        assert parse_web_summ(path)["create-bam"] == "false"

    def test_web_summary_10_returns_expected_keys(self):
        """parse_web_summ on web_summary-10.html returns expected structure."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.html")
        report = parse_web_summ(path)
        assert "ref" in report
        assert isinstance(report["extra"], list)
        assert "gex_alerts" in report

    # --- cellranger 10.1.0 count, bare version string (synthetic) ---

    @staticmethod
    def _write_count_summary(tmp_path, version):
        import json

        data = {
            "summary": {
                "sample": {"subcommand": "count"},
                "summary_tab": {
                    "pipeline_info_table": {
                        "rows": [
                            ["Chemistry", "Single Cell 3' v4 (polyA)"],
                            ["Include Introns", "True"],
                            ["Transcriptome", "GRCh38-BCP-v48"],
                            ["Pipeline Version", version],
                        ]
                    }
                },
                "alarms": {"alarms": []},
            }
        }
        path = tmp_path / "web_summary.html"
        path.write_text(
            "<html><head><script>var x = 1;</script>"
            f"<script>const data = {json.dumps(data)}</script>"
            "</head><body></body></html>"
        )
        return str(path)

    def test_cr10_1_count_bare_version_is_prefixed(self, tmp_path):
        """10.1.0 count summaries say '10.1.0'; QA expects 'cellranger-10.1.0'."""
        path = self._write_count_summary(tmp_path, "10.1.0")
        report = parse_web_summ(path)
        assert report["software"] == "cellranger-10.1.0"
        assert report["sub"] == "count"
        assert report["Transcriptome"] == "GRCh38-BCP-v48"

    def test_prefixed_version_left_alone(self, tmp_path):
        path = self._write_count_summary(tmp_path, "cellranger-10.1.0")
        assert parse_web_summ(path)["software"] == "cellranger-10.1.0"

    # --- multi library tabs with alerts (synthetic) ---

    @staticmethod
    def _write_multi_summary(tmp_path, tabs):
        import json

        data = {
            "sample": {"subcommand": "multi"},
            "library": {
                "data": {
                    "header_info": {"Pipeline Version": "cellranger-10.0.0"},
                    "gex_tab": {
                        "content": {
                            "parameters_table": {
                                "rows": [
                                    ["Chemistry", "Single Cell 5' R2-only v3"],
                                    ["Include Introns", "true"],
                                    ["Transcriptome", "GRCh38-BCP-v48"],
                                ]
                            }
                        },
                        "alerts": [{"id": "gex1"}],
                    },
                    **tabs,
                }
            },
        }
        path = tmp_path / "web_summary.html"
        path.write_text(
            f"<html><script>const data = {json.dumps(data)}</script></html>"
        )
        return str(path)

    def test_multi_tab_alerts_are_parsed(self, tmp_path):
        """Every non-GEX library tab's alerts get their own report key."""
        tabs = {
            "vdj_t_tab": "vdj_t_alerts",
            "vdj_t_gd_tab": "vdj_t_gd_alerts",
            "vdj_b_tab": "vdj_b_alerts",
            "antibody_tab": "antibody_alerts",
            "antigen_tab": "antigen_alerts",
            "custom_feature_tab": "custom_feature_alerts",
            "cmo_tab": "cmo_alerts",
            "hashtag_tab": "hashtag_alerts",
        }
        path = self._write_multi_summary(
            tmp_path,
            {tab: {"content": {}, "alerts": [{"id": tab}]} for tab in tabs},
        )
        report = parse_web_summ(path)
        assert report["gex_alerts"] == [{"id": "gex1"}]
        for tab, key in tabs.items():
            assert report[key] == [{"id": tab}]

    def test_every_library_tab_in_fixture_is_listed(self):
        """
        The list covers every library tab in the 9.0.1 fixture. This fixture never
        changes, so it cannot catch a tab a newer Cell Ranger adds: that case is
        handled at run time by unknown_alert_tabs (see the unlisted-tab test).
        """
        import json

        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        text = open(path).read()
        marker = "const data = "
        data, _ = json.JSONDecoder().raw_decode(text, text.find(marker) + len(marker))
        tab_keys = {k for k in data["library"]["data"] if k.endswith("_tab")}
        assert tab_keys == set(WEB_SUMMARY_ALERT_TABS)

    def test_multi_absent_tabs_have_no_alert_keys(self, tmp_path):
        """Tabs the run did not produce are null in the JSON and add no key."""
        path = self._write_multi_summary(
            tmp_path,
            {
                "vdj_t_tab": None,
                "vdj_b_tab": None,
                "antibody_tab": None,
                "hashtag_tab": None,
            },
        )
        report = parse_web_summ(path)
        for key in (
            "vdj_t_alerts",
            "vdj_b_alerts",
            "antibody_alerts",
            "hashtag_alerts",
        ):
            assert key not in report
        assert "unreadable_alert_tabs" not in report

    def test_multi_tab_without_alerts_list_is_recorded(self, tmp_path):
        """A populated tab with no alerts list, or a null one, is recorded, not fatal."""
        path = self._write_multi_summary(
            tmp_path,
            {
                "vdj_t_tab": {"content": {}},
                "antibody_tab": {"content": {}, "alerts": None},
                "hashtag_tab": {"content": {}, "alerts": [{"id": "h1"}]},
            },
        )
        report = parse_web_summ(path)
        assert report["unreadable_alert_tabs"] == ["vdj_t_tab", "antibody_tab"]
        assert "vdj_t_alerts" not in report
        assert "antibody_alerts" not in report
        assert report["hashtag_alerts"] == [{"id": "h1"}]

    def test_tab_with_bad_shape_is_recorded(self, tmp_path):
        """A tab that is not a dict, or whose alerts hold a non-dict, is recorded."""
        path = self._write_multi_summary(
            tmp_path,
            {
                "vdj_t_tab": [1, 2],
                "antibody_tab": {"content": {}, "alerts": [{"id": "a1"}, "oops"]},
                "odd_tab": {"content": {}, "alerts": ["oops"]},
            },
        )
        report = parse_web_summ(path)
        assert report["unreadable_alert_tabs"] == ["vdj_t_tab", "antibody_tab"]
        assert "antibody_alerts" not in report
        assert report["unknown_alert_tabs"] == {"odd_tab": None}

    def test_unlisted_tab_alerts_are_kept(self, tmp_path):
        """A *_tab key not in WEB_SUMMARY_ALERT_TABS keeps its alerts, or None."""
        error_alert = {"level": "ERROR", "title": "New tab problem"}
        path = self._write_multi_summary(
            tmp_path,
            {
                "new_feature_tab": {"content": {}, "alerts": [error_alert]},
                "odd_tab": {"content": {}},
                "absent_tab": None,
                "header_info": {"Pipeline Version": "cellranger-10.0.0"},
            },
        )
        report = parse_web_summ(path)
        assert report["unknown_alert_tabs"] == {
            "new_feature_tab": [error_alert],
            "odd_tab": None,
        }

    def test_listed_tabs_are_not_unknown(self):
        """Real web summaries give no unknown tabs."""
        for name in (
            "web_summary-2.html",
            "web_summary-10.html",
            "web_summary-10.1-multi-vdj-hto.html",
        ):
            report = parse_web_summ(os.path.join(QA_FIXTURES_DIR, name))
            assert "unknown_alert_tabs" not in report
            assert "unreadable_alert_tabs" not in report

    # --- cellranger 10.1.0 multi, VDJ + Antibody + Hashtag (real, trimmed) ---

    def test_cr10_1_multi_vdj_hto_tab_alerts(self):
        """Real populated VDJ-T, VDJ-B, Antibody and Hashtag tabs parse to lists."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.1-multi-vdj-hto.html")
        report = parse_web_summ(path)
        assert report["gex_alerts"] == []
        assert report["vdj_t_alerts"] == []
        assert report["vdj_b_alerts"] == []
        assert [a["title"] for a in report["antibody_alerts"]] == [
            "High Fraction of Antibody Reads in Aggregate Barcodes"
        ]
        assert [a["title"] for a in report["hashtag_alerts"]] == [
            "Multiplexing tag used is from a third-party other than 10x Genomics"
        ]

    def test_cr10_1_multi_vdj_hto_run_settings(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.1-multi-vdj-hto.html")
        report = parse_web_summ(path)
        assert report["software"] == "cellranger-10.1.0"
        assert report["chem"] == "5p"
        assert report["multiplex"] is True
        assert report["extra"] == ["Antibody", "CellAnnotate"]
        assert "sub" not in report

    def test_cr10_1_multi_vdj_hto_alerts_reach_the_alerts_table(self):
        """End to end: the real alerts come out labelled ADT and HTO, no warnings."""
        from qa_checks import validate_processed_group

        path = os.path.join(QA_FIXTURES_DIR, "web_summary-10.1-multi-vdj-hto.html")
        result = validate_processed_group(
            "G1",
            ["proj/G1/processed/cellranger/run/outs/config.csv"],
            parse_web_summ(path),
            {},
        )
        assert [(a["modality"], a["level"]) for a in result["alerts"]] == [
            ("ADT", "WARN"),
            ("HTO", "WARN"),
        ]
        assert not [e for e in result["errors"] if "WARNING" in e]

    def test_no_embedded_json_raises(self, tmp_path):
        path = tmp_path / "web_summary.html"
        path.write_text("<html><script>var x = 1;</script></html>")
        with pytest.raises(ValueError, match="No embedded Cell Ranger JSON"):
            parse_web_summ(str(path))

    # --- multi run with no Gene Expression library (synthetic) ---

    @staticmethod
    def _write_no_gex_multi_summary(tmp_path, style):
        """
        Shapes follow the real multi fixtures, minus the Gene Expression tab.
        "absent": 10.x leaves gex_tab out; the version is top-level
        pipeline_version and there is no header_info or sample.
        "null": 9.0.1 writes every unused tab as null; the version is in
        header_info and the subcommand in sample.
        """
        import json

        crispr_tab = {"content": {}, "alerts": [{"id": "cri1"}]}
        design = {"csv": "[feature]\nmin-crispr-umi,3\n[samples]\nsample_id,ocm\n"}
        if style == "absent":
            data = {
                "pipeline_version": "10.1.0",
                "library": {
                    "data": {"id": "run", "description": "", "crispr_tab": crispr_tab}
                },
                "experimental_design": design,
            }
        else:
            data = {
                "sample": {"subcommand": "multi"},
                "library": {
                    "data": {
                        "header_info": {"Pipeline Version": "cellranger-9.0.1"},
                        "gex_tab": None,
                        "antibody_tab": None,
                        "vdj_t_tab": {"content": {}, "alerts": [{"id": "vdj1"}]},
                        "crispr_tab": crispr_tab,
                    }
                },
                "experimental_design": design,
            }
        path = tmp_path / "web_summary.html"
        path.write_text(
            f"<html><script>const data = {json.dumps(data)}</script></html>"
        )
        return str(path)

    @pytest.mark.parametrize("style", ["absent", "null"])
    def test_multi_without_gex_tab_is_flagged_not_fatal(self, tmp_path, style):
        """No GEX tab: no exception, flag set, GEX-only fields left out."""
        report = parse_web_summ(self._write_no_gex_multi_summary(tmp_path, style))
        assert report["no_gex_tab"] is True
        for key in ("chem", "ref", "incl_int", "gex_alerts", "Transcriptome"):
            assert key not in report

    @pytest.mark.parametrize(
        "style,software,sub",
        [("absent", "cellranger-10.1.0", None), ("null", "cellranger-9.0.1", "multi")],
    )
    def test_multi_without_gex_tab_keeps_the_rest(self, tmp_path, style, software, sub):
        """Version, subcommand, design settings and other tabs' alerts survive."""
        report = parse_web_summ(self._write_no_gex_multi_summary(tmp_path, style))
        assert report["software"] == software
        assert report.get("sub") == sub
        assert report["min-crispr-umi"] == "3"
        assert report["multiplex"] is True
        assert report["extra"] == ["CRISPR"]
        assert report["crispr_alerts"] == [{"id": "cri1"}]

    def test_multi_without_gex_tab_reports_vdj_alerts(self, tmp_path):
        """A VDJ tab's alerts are still collected when there is no GEX tab."""
        report = parse_web_summ(self._write_no_gex_multi_summary(tmp_path, "null"))
        assert report["vdj_t_alerts"] == [{"id": "vdj1"}]
        assert "unreadable_alert_tabs" not in report

    def test_multi_with_gex_tab_is_not_flagged(self):
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        assert "no_gex_tab" not in parse_web_summ(path)

    # --- unsupported format ---

    def test_multiome_arc_format_raises_error(self):
        """
        Multiome (ARC) web_summary uses a different JSON schema.
        Either no ``const data =`` payload (ValueError) or wrong shape (KeyError).
        """
        path = os.path.join(QA_FIXTURES_DIR, "web_summary-1.html")
        with pytest.raises((ValueError, KeyError)):
            parse_web_summ(path)


def _write_multi_web_summary(path, per_sample, library_gex_alerts=()):
    """Write a synthetic cellranger multi web summary with the given samples."""
    import json

    data = {
        "sample": {"subcommand": "multi"},
        "library": {
            "data": {
                "header_info": {"Pipeline Version": "cellranger-10.0.0"},
                "gex_tab": {
                    "content": {
                        "parameters_table": {
                            "rows": [
                                ["Chemistry", "Single Cell 5' R2-only v3"],
                                ["Include Introns", "true"],
                                ["Transcriptome", "GRCh38-BCP-v48"],
                            ]
                        }
                    },
                    "alerts": list(library_gex_alerts),
                },
            }
        },
        "per_sample": per_sample,
    }
    path.write_text(f"<html><script>const data = {json.dumps(data)}</script></html>")
    return str(path)


class TestParseWebSummSampleAlerts:
    """Sample-level alerts (data["per_sample"][i]["data"]["<tab>"]["alerts"])."""

    def test_alerts_on_one_sample(self, tmp_path):
        """Alerts that sit only at sample level are parsed, with the sample id."""
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [
                {
                    "data": {
                        "id": "S1",
                        "gex_tab": {"alerts": [{"id": "low_cells", "level": "WARN"}]},
                        "antibody_tab": {"alerts": [{"id": "ab1", "level": "ERROR"}]},
                    }
                }
            ],
        )
        report = parse_web_summ(path)
        assert report["gex_alerts"] == []
        assert report["per_sample"] == [
            {
                "sample": "S1",
                "alerts": [
                    {"modality": "GEX", "id": "low_cells", "level": "WARN"},
                    {"modality": "ADT", "id": "ab1", "level": "ERROR"},
                ],
                "unreadable_tabs": [],
            }
        ]

    def test_alerts_on_several_samples(self, tmp_path):
        """Each sample in one web summary keeps its own alerts."""
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [
                {"data": {"id": "S1", "gex_tab": {"alerts": [{"id": "a"}]}}},
                {"data": {"id": "S2", "gex_tab": {"alerts": []}}},
                {"data": {"id": "S3", "crispr_tab": {"alerts": [{"id": "c"}]}}},
            ],
        )
        samples = parse_web_summ(path)["per_sample"]
        assert [s["sample"] for s in samples] == ["S1", "S2", "S3"]
        assert samples[0]["alerts"] == [{"modality": "GEX", "id": "a"}]
        assert samples[1]["alerts"] == []
        assert samples[2]["alerts"] == [{"modality": "CRI", "id": "c"}]

    def test_every_sample_tab_gets_its_modality(self, tmp_path):
        from qa_constants import WEB_SUMMARY_SAMPLE_ALERT_TABS

        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [
                {
                    "data": {
                        "id": "S1",
                        **{
                            tab: {"alerts": [{"id": tab}]}
                            for tab in WEB_SUMMARY_SAMPLE_ALERT_TABS
                        },
                    }
                }
            ],
        )
        alerts = parse_web_summ(path)["per_sample"][0]["alerts"]
        assert {(a["id"], a["modality"]) for a in alerts} == set(
            WEB_SUMMARY_SAMPLE_ALERT_TABS.items()
        )

    def test_sample_id_from_9_0_1_header_info(self, tmp_path):
        """9.0.1 keeps the sample id in header_info, not data["id"]."""
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [
                {
                    "data": {
                        "header_info": {"Sample ID": "S9"},
                        "cell_annotation_tab": {"alerts": [{"id": "ca"}]},
                    }
                }
            ],
        )
        assert parse_web_summ(path)["per_sample"] == [
            {
                "sample": "S9",
                "alerts": [{"modality": "CellAnnotate", "id": "ca"}],
                "unreadable_tabs": [],
            }
        ]

    def test_absent_tabs_and_missing_alerts_list(self, tmp_path):
        """A null tab is skipped; a tab with data but no alerts list is recorded."""
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [
                {
                    "data": {
                        "id": "S1",
                        "vdj_t_tab": None,
                        "gex_tab": {"content": {}},
                        "antibody_tab": {"content": {}, "alerts": None},
                        "crispr_tab": {"alerts": [{"id": "c"}]},
                    }
                }
            ],
        )
        sample = parse_web_summ(path)["per_sample"][0]
        assert sample["unreadable_tabs"] == ["gex_tab", "antibody_tab"]
        assert sample["alerts"] == [{"modality": "CRI", "id": "c"}]

    def test_10_1_0_cell_annotation_tabs_list(self, tmp_path):
        """10.1.0 writes cell_annotation_tabs, a list of tabs, some null."""
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [
                {
                    "data": {
                        "id": "S1",
                        "cell_annotation_tabs": [
                            {"alerts": [{"title": "Cell annotation failed"}]},
                            None,
                            {"alerts": [{"title": "second"}]},
                        ],
                    }
                }
            ],
        )
        sample = parse_web_summ(path)["per_sample"][0]
        assert sample["alerts"] == [
            {"modality": "CellAnnotate", "title": "Cell annotation failed"},
            {"modality": "CellAnnotate", "title": "second"},
        ]
        assert sample["unreadable_tabs"] == []

    def test_unknown_sample_tab_is_recorded(self, tmp_path):
        """A sample tab QA does not list is recorded, not dropped unseen."""
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [
                {
                    "data": {
                        "id": "S1",
                        "new_thing_tab": {"alerts": [{"title": "x"}]},
                        "other_tab": None,
                    }
                }
            ],
        )
        sample = parse_web_summ(path)["per_sample"][0]
        assert sample["unreadable_tabs"] == ["new_thing_tab"]
        assert sample["alerts"] == []

    @pytest.mark.parametrize(
        "tab",
        [
            ["not", "a", "tab"],
            "text",
            True,
            {"alerts": [None]},
            {"alerts": ["text"]},
            {"alerts": {"title": "x"}},
        ],
    )
    def test_tab_in_unexpected_shape_is_recorded(self, tmp_path, tab):
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [{"data": {"id": "S1", "gex_tab": tab}}],
        )
        sample = parse_web_summ(path)["per_sample"][0]
        assert sample["unreadable_tabs"] == ["gex_tab"]
        assert sample["alerts"] == []

    @pytest.mark.parametrize(
        "per_sample",
        [
            {"data": {}},
            ["text"],
            [{"data": ["x"]}],
            [{"data": {"header_info": "text", "gex_tab": {"alerts": []}}}],
        ],
    )
    def test_unexpected_per_sample_shape_does_not_raise(self, tmp_path, per_sample):
        """A per_sample section QA cannot walk is recorded; the rest still parses."""
        path = _write_multi_web_summary(tmp_path / "web_summary.html", per_sample)
        report = parse_web_summ(path)
        assert report["per_sample_error"]
        assert "per_sample" not in report
        assert report["software"] == "cellranger-10.0.0"

    def test_sample_id_is_always_a_string(self, tmp_path):
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [{"data": {"id": 0}}, {"data": {"id": ["a"]}}, {"data": {}}],
        )
        samples = parse_web_summ(path)["per_sample"]
        assert [s["sample"] for s in samples] == ["0", "['a']", ""]

    def test_alert_field_cannot_replace_modality(self, tmp_path):
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [{"data": {"id": "S1", "gex_tab": {"alerts": [{"modality": "X"}]}}}],
        )
        assert parse_web_summ(path)["per_sample"][0]["alerts"] == [{"modality": "GEX"}]

    def test_no_per_sample_adds_no_key(self):
        """The count-style web summary has no per_sample section."""
        path = os.path.join(QA_FIXTURES_DIR, "web_summary.html")
        assert "per_sample" not in parse_web_summ(path)

    def test_9_0_1_fixture_cell_annotation_tab_is_read(self):
        """The 9.0.1 fixture's sample has gex, crispr and cell_annotation tabs."""
        import json

        from qa_constants import WEB_SUMMARY_SAMPLE_ALERT_TABS

        path = os.path.join(QA_FIXTURES_DIR, "web_summary-2.html")
        samples = parse_web_summ(path)["per_sample"]
        text = open(path).read()
        marker = "const data = "
        data, _ = json.JSONDecoder().raw_decode(text, text.find(marker) + len(marker))
        sample_id = data["per_sample"][0]["data"]["header_info"]["Sample ID"]
        assert sample_id
        assert samples == [{"sample": sample_id, "alerts": [], "unreadable_tabs": []}]
        # Every sample tab Cell Ranger wrote is one QA knows about, so
        # cell_annotation_tab (sample level only) is not dropped unseen.
        tab_keys = {k for k in data["per_sample"][0]["data"] if k.endswith("_tab")}
        assert "cell_annotation_tab" in tab_keys
        assert tab_keys <= set(WEB_SUMMARY_SAMPLE_ALERT_TABS)

    def test_10_x_fixture_sample_id(self):
        """10.x keeps the sample id at data["id"]."""
        import json

        path = os.path.join(QA_FIXTURES_DIR, "web_summary-flex-v2.html")
        text = open(path).read()
        marker = "const data = "
        data, _ = json.JSONDecoder().raw_decode(text, text.find(marker) + len(marker))
        sample_id = data["per_sample"][0]["data"]["id"]
        assert sample_id
        assert parse_web_summ(path)["per_sample"] == [
            {"sample": sample_id, "alerts": [], "unreadable_tabs": []}
        ]


class TestMergeWebSummaryReports:
    """One group, several web_summary.html files (9.0.1: one per sample)."""

    def test_empty(self):
        assert merge_web_summary_reports([]) == {}

    def test_single_report_unchanged(self, tmp_path):
        path = _write_multi_web_summary(
            tmp_path / "web_summary.html",
            [{"data": {"id": "S1", "gex_tab": {"alerts": [{"id": "a"}]}}}],
        )
        report = parse_web_summ(path)
        assert merge_web_summary_reports([report]) == report

    def test_library_alerts_once_sample_alerts_from_each_file(self, tmp_path):
        """Library alerts are not repeated once per sample's web summary."""
        reports = []
        for sample_id in ("S1", "S2", "S3"):
            path = _write_multi_web_summary(
                tmp_path / f"{sample_id}.html",
                [
                    {
                        "data": {
                            "header_info": {"Sample ID": sample_id},
                            "gex_tab": {"alerts": [{"id": f"{sample_id}_alert"}]},
                        }
                    }
                ],
                library_gex_alerts=[{"id": "lib_alert"}],
            )
            reports.append(parse_web_summ(path))
        merged = merge_web_summary_reports(reports)
        assert merged["gex_alerts"] == [{"id": "lib_alert"}]
        assert merged["software"] == "cellranger-10.0.0"
        assert [s["sample"] for s in merged["per_sample"]] == ["S1", "S2", "S3"]
        assert [s["alerts"][0]["id"] for s in merged["per_sample"]] == [
            "S1_alert",
            "S2_alert",
            "S3_alert",
        ]

    def test_sample_repeated_across_files_is_kept_once(self, tmp_path):
        """If every file lists every sample, each sample is reported once."""
        per_sample = [
            {"data": {"id": "S1", "gex_tab": {"alerts": [{"id": "a"}]}}},
            {"data": {"id": "S2", "gex_tab": {"alerts": [{"id": "b"}]}}},
        ]
        reports = [
            parse_web_summ(_write_multi_web_summary(tmp_path / f"{i}.html", per_sample))
            for i in range(2)
        ]
        merged = merge_web_summary_reports(reports)
        assert merged["per_sample"] == reports[0]["per_sample"]

    def test_repeated_sample_keeps_every_distinct_alert(self):
        """A later copy of a sample adds what the first copy lacked, once."""
        first = {
            "software": "cellranger-10.0.0",
            "per_sample": [
                {"sample": "S", "alerts": [{"title": "a"}], "unreadable_tabs": []}
            ],
        }
        second = {
            "per_sample": [
                {
                    "sample": "S",
                    "alerts": [{"title": "a"}, {"title": "b"}],
                    "unreadable_tabs": ["crispr_tab"],
                },
                {"sample": "S", "alerts": [{"title": "c"}], "unreadable_tabs": []},
            ],
        }
        merged = merge_web_summary_reports([first, second])
        assert merged["per_sample"] == [
            {
                "sample": "S",
                "alerts": [{"title": "a"}, {"title": "b"}, {"title": "c"}],
                "unreadable_tabs": ["crispr_tab"],
            }
        ]

    def test_samples_without_id(self):
        """No id: identical entries collapse, different ones are both kept."""
        one = {"sample": "", "alerts": [{"title": "a"}], "unreadable_tabs": []}
        two = {"sample": "", "alerts": [{"title": "b"}], "unreadable_tabs": []}
        merged = merge_web_summary_reports(
            [{"per_sample": [one, two]}, {"per_sample": [one]}]
        )
        assert merged["per_sample"] == [one, two]

    def test_per_sample_error_from_any_file_is_kept(self):
        merged = merge_web_summary_reports(
            [{"software": "x"}, {"per_sample_error": "TypeError('bad')"}]
        )
        assert merged["per_sample_error"] == "TypeError('bad')"

    def test_merged_report_shares_nothing_with_inputs(self):
        reports = [
            {
                "extra": ["CRISPR"],
                "gex_alerts": [{"title": "lib"}],
                "per_sample": [{"sample": "S", "alerts": [], "unreadable_tabs": []}],
            },
            {
                "per_sample": [
                    {"sample": "S", "alerts": [{"title": "a"}], "unreadable_tabs": []}
                ]
            },
        ]
        merged = merge_web_summary_reports(reports)
        merged["extra"].append("ZZ")
        merged["gex_alerts"][0]["title"] = "changed"
        assert reports[0]["extra"] == ["CRISPR"]
        assert reports[0]["gex_alerts"] == [{"title": "lib"}]
        assert reports[0]["per_sample"][0]["alerts"] == []

    def test_inputs_not_modified(self, tmp_path):
        reports = [
            parse_web_summ(
                _write_multi_web_summary(
                    tmp_path / f"{s}.html",
                    [{"data": {"id": s, "gex_tab": {"alerts": []}}}],
                )
            )
            for s in ("S1", "S2")
        ]
        merge_web_summary_reports(reports)
        assert [s["sample"] for s in reports[0]["per_sample"]] == ["S1"]


class TestParseScaleWorkflowInfo:
    """Tests for parse_scale_workflow_info."""

    def test_parses_parameters_and_manifest(self):
        """Happy path: all expected keys are present and correctly extracted."""
        path = os.path.join(QA_FIXTURES_DIR, "scale_workflow_info_good.json")
        result = parse_scale_workflow_info(path)
        assert result["bamOut"] == "true"
        assert result["scalePlex"] == "true"
        assert result["scalePlexAssignmentMethod"] == "fc"
        assert result["workflow_name"] == "ScaleRna"
        assert result["workflow_version"] == "2.1.0"
        assert result["execution_status"] == "OK"

    def test_missing_parameters_raises(self):
        """ValueError raised when Parameters section is absent."""
        path = os.path.join(QA_FIXTURES_DIR, "scale_workflow_info_bad_no_params.json")
        # Create a fixture missing Parameters
        import json

        data = {"Workflow Manifest": {"name": "ScaleRna", "version": "2.1.0"}}
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w") as f:
            json.dump(data, f)
        try:
            with pytest.raises(ValueError, match="Parameters"):
                parse_scale_workflow_info(path)
        finally:
            os.remove(path)

    def test_genome_value_extracted(self):
        """Genome S3 path is extracted correctly from Parameters."""
        path = os.path.join(QA_FIXTURES_DIR, "scale_workflow_info_good.json")
        result = parse_scale_workflow_info(path)
        assert result["genome"] is not None
        assert "GRCh38" in result["genome"]


class TestParseScaleSamplesCsv:
    """Tests for parse_scale_samples_csv."""

    def test_extracts_columns_and_samples(self):
        """Happy path: columns and samples are correctly extracted."""
        path = os.path.join(QA_FIXTURES_DIR, "scale_samples_good.csv")
        result = parse_scale_samples_csv(path)
        assert "sample" in result["columns"]
        assert "libIndex2" in result["columns"]
        assert len(result["samples"]) > 0
        assert "SAMP-01-0001" in result["samples"]

    def test_sublibraries_parsed_from_libindex2(self):
        """Semicolon-delimited libIndex2 is correctly split into sublibrary IDs."""
        path = os.path.join(QA_FIXTURES_DIR, "scale_samples_good.csv")
        result = parse_scale_samples_csv(path)
        sublibs = result["sublibraries"]["SAMP-01-0001"]
        assert sublibs == [
            "QSR-1",
            "QSR-2",
            "QSR-3",
            "QSR-4",
            "QSR-5",
            "QSR-6",
            "QSR-7",
            "QSR-8",
        ]

    def test_sample_count_matches(self):
        """Number of samples matches the number of rows in the CSV."""
        path = os.path.join(QA_FIXTURES_DIR, "scale_samples_good.csv")
        result = parse_scale_samples_csv(path)
        assert len(result["samples"]) == 4


class TestExtractReadIndicator:
    """Tests for extract_read_indicator — Illumina read indicator from filename tail."""

    def test_standard_r1(self):
        f = "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz"
        assert extract_read_indicator(f) == "R1"

    def test_standard_r2(self):
        f = "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz"
        assert extract_read_indicator(f) == "R2"

    def test_index_read_i1(self):
        f = "439047-G1_GEX-Z0273-BC01_S1_L001_I1_001.fastq.gz"
        assert extract_read_indicator(f) == "I1"

    def test_index_read_i2(self):
        f = "439047-G1_GEX-Z0273-BC01_S1_L001_I2_001.fastq.gz"
        assert extract_read_indicator(f) == "I2"

    def test_r3_read(self):
        f = "439047-G1_GEX-Z0273-BC01_S1_L001_R3_001.fastq.gz"
        assert extract_read_indicator(f) == "R3"

    def test_r2_in_group_id_returns_tail_r1(self):
        """R2 in group ID is ignored; the tail R1 indicator is returned."""
        f = "439925-q_pcf_R2_GEX-Z0028-CAGACTTGCTGCGAT_S1_L001_R1_001.fastq.gz"
        assert extract_read_indicator(f) == "R1"

    def test_r1_in_group_id_returns_tail_r2(self):
        """R1 in group ID is ignored; the tail R2 indicator is returned."""
        f = "439925-q_hf_R1_GEX-Z0004-CTGTGTAGGCATGAT_S1_L001_R2_001.fastq.gz"
        assert extract_read_indicator(f) == "R2"

    def test_no_indicator_returns_none(self):
        assert extract_read_indicator("439047-G1_GEX-Z0273-BC01.csv") is None

    def test_cram_file_returns_none(self):
        assert extract_read_indicator("426971-RNA3-098C_GEX_QSR-7_10C.cram") is None


class TestMakeReadPartner:
    """Tests for make_read_partner — swap Illumina read indicator at tail only."""

    def test_simple_r1_to_r2(self):
        f = "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz"
        expected = "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz"
        assert make_read_partner(f, "R1", "R2") == expected

    def test_simple_r2_to_r1(self):
        f = "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz"
        expected = "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz"
        assert make_read_partner(f, "R2", "R1") == expected

    def test_preserves_r2_in_group_id(self):
        """Only the tail indicator is swapped; R2 in the group ID is untouched."""
        f = "439925-q_pcf_R2_GEX-Z0028-CAGACTTGCTGCGAT_S1_L001_R1_001.fastq.gz"
        result = make_read_partner(f, "R1", "R2")
        assert (
            result
            == "439925-q_pcf_R2_GEX-Z0028-CAGACTTGCTGCGAT_S1_L001_R2_001.fastq.gz"
        )
        assert result.count("_R2_") == 2  # group ID R2 + tail R2

    def test_preserves_r1_in_group_id(self):
        """Only the tail indicator is swapped; R1 in the group ID is untouched."""
        f = "439925-q_hf_R1_GEX-Z0004-CTGTGTAGGCATGAT_S1_L001_R2_001.fastq.gz"
        result = make_read_partner(f, "R2", "R1")
        assert (
            result == "439925-q_hf_R1_GEX-Z0004-CTGTGTAGGCATGAT_S1_L001_R1_001.fastq.gz"
        )
        assert result.count("_R1_") == 2  # group ID R1 + tail R1

    def test_no_indicator_returns_unchanged(self):
        f = "439047-G1_GEX-Z0273-BC01.csv"
        assert make_read_partner(f, "R1", "R2") == f


class TestIsS3FolderMarker:
    def test_trailing_slash_is_a_marker(self):
        assert is_s3_folder_marker("proj/REF3/raw/P05_1/")

    def test_a_normal_key_is_not(self):
        assert not is_s3_folder_marker("proj/REF3/raw/P05_1/well.cram")
