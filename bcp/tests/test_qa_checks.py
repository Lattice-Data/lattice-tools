"""
Tests for qa_checks validation functions.
"""

import pytest

from qa_checks import (
    MIN_METADATA_READ_COUNT,
    MIN_PCT_Q30_THRESHOLD,
    build_wafer_failure_stats,
    check_expected_raw_files,
    check_extra_raw_files,
    validate_pct_q30,
    validate_processed_group,
    validate_read_metadata,
    validate_scale_cb_tag,
    validate_scale_processed_files,
    validate_scale_samples_csv,
    validate_scale_workflow_info,
)


def _summary_row(out: str, check: str) -> tuple[int, int, int]:
    """(checked, pass, fail) for one row of validate_read_metadata's summary."""
    for line in out.splitlines():
        if line.strip().startswith(check):
            nums = line.strip()[len(check) :].split()
            return tuple(int(n.replace(",", "")) for n in nums)  # type: ignore[return-value]
    raise AssertionError(f"no summary row for {check!r} in:\n{out}")


class TestValidatePctQ30:
    """Tests for validate_pct_q30."""

    def test_all_above_threshold(self):
        assert validate_pct_q30({"a.csv": 73.49, "b.csv": 80.0}) == []

    def test_one_below_threshold(self):
        errors = validate_pct_q30({"low.csv": 39.76, "ok.csv": 73.49})
        assert len(errors) == 1
        assert "low.csv" in errors[0]
        assert "39.76" in errors[0]
        assert "< 60.0" in errors[0]

    def test_exactly_at_threshold(self):
        # "below" is strict: a sublibrary at exactly 60.0 passes.
        assert validate_pct_q30({"edge.csv": 60.0}) == []
        assert len(validate_pct_q30({"edge.csv": 59.99})) == 1

    def test_empty_dict(self):
        assert validate_pct_q30({}) == []

    def test_custom_threshold(self):
        errors = validate_pct_q30({"x.csv": 65.0}, threshold=80)
        assert len(errors) == 1
        assert "x.csv" in errors[0]
        assert "< 80" in errors[0]

    def test_default_threshold_constant(self):
        assert MIN_PCT_Q30_THRESHOLD == 60.0


class TestValidateReadMetadata:
    """Tests for validate_read_metadata."""

    def test_builds_group_read_counts(self):
        """Builds group_read_counts from R1 metadata (no R2)."""
        read_metadata = {
            "run-G1_GEX-UG01-R1.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
            },
        }
        counts, errors, pairing = validate_read_metadata(read_metadata, "10x")
        assert errors == []
        assert pairing["r1_without_r2_metadata"] == []
        assert pairing["r2_without_r1_metadata"] == []
        assert "G1" in counts
        assert counts["G1"]["GEX"] == MIN_METADATA_READ_COUNT

    def test_r1_r2_mismatch_error(self):
        """Error when R1 and R2 read counts differ."""
        # Use 10x-style filename (run-group_assay-ug-barcode pattern, 4 hyphen parts)
        read_metadata = {
            "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT + 100,
                "errors": [],
            },
            "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT + 200,
                "errors": [],
            },
        }
        counts, errors, _pairing = validate_read_metadata(read_metadata, "10x")
        assert any("READ COUNT ERROR" in e for e in errors)

    def test_r1_r2_success_print_summary(self, capsys):
        """When R1/R2 match, optionally print a success summary to stdout."""
        read_metadata = {
            "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
            },
            "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
            },
        }
        validate_read_metadata(
            read_metadata,
            "10x",
            print_success=True,
            success_print_limit=5,
        )
        out = capsys.readouterr().out
        assert "validate_read_metadata(10x): 2 metadata files" in out
        assert _summary_row(out, "read_count >= 1,000,000") == (2, 2, 0)
        assert _summary_row(out, "R1 count == R2 count") == (1, 1, 0)
        assert _summary_row(out, "R2 has R1 metadata") == (1, 1, 0)
        # The per-file read-count listing is gone; the summary replaces it.
        assert "read_count=1M" not in out
        assert "MATCH:" in out

    def test_read_count_equal_to_minimum_passes_without_low_read_error(self):
        read_metadata = {
            "run-G1_GEX-UG01-R1.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
            },
        }
        _counts, errors, _pairing = validate_read_metadata(read_metadata, "10x")
        assert not any("below minimum" in e for e in errors)

    def test_read_count_below_minimum_raises_error(self):
        read_metadata = {
            "run-G1_GEX-UG01-R1.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT - 1,
                "errors": [],
            },
        }
        _counts, errors, _pairing = validate_read_metadata(read_metadata, "10x")
        assert any(
            "READ COUNT ERROR:" in e
            and "below minimum" in e
            and str(MIN_METADATA_READ_COUNT) in e
            for e in errors
        )

    def test_r2_below_minimum_also_raises_error(self):
        read_metadata = {
            "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
            },
            "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT - 1,
                "errors": [],
            },
        }
        _counts, errors, _pairing = validate_read_metadata(read_metadata, "10x")
        assert any(
            "READ COUNT ERROR:" in e and "R2_001.fastq.gz" in e and "below minimum" in e
            for e in errors
        )

    def test_r1_without_r2_lists_path_and_errors(self):
        r1 = "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz"
        read_metadata = {r1: {"read_count": MIN_METADATA_READ_COUNT, "errors": []}}
        counts, errors, pairing = validate_read_metadata(read_metadata, "10x")
        assert pairing["r1_without_r2_metadata"] == [r1]
        assert pairing["r2_without_r1_metadata"] == []
        assert any(r1 in e and "no R2 metadata" in e for e in errors)

    def test_r2_without_r1_lists_path_and_errors(self):
        r2 = "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz"
        read_metadata = {r2: {"read_count": MIN_METADATA_READ_COUNT, "errors": []}}
        counts, errors, pairing = validate_read_metadata(read_metadata, "10x")
        assert pairing["r2_without_r1_metadata"] == [r2]
        assert pairing["r1_without_r2_metadata"] == []
        assert any(r2 in e and "no R1 metadata" in e for e in errors)

    def test_metadata_errors_appended(self):
        """Metadata with errors list adds to errors."""
        read_metadata = {
            "run-G1_GEX-UG01_R1.fastq.gz": {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": ["bad"],
            },
        }
        counts, errors, _p = validate_read_metadata(read_metadata, "10x")
        assert any("METADATA.JSON ERROR" in e for e in errors)
        assert "G1" not in counts or counts.get("G1", {}).get("GEX") != 100

    def test_r2_in_group_id_pairs_correctly(self):
        """R2 in the group name (q_pcf_R2) must not confuse R1/R2 pairing."""
        r1 = "439925-q_pcf_R2_GEX-Z0028-CAGACTTGCTGCGAT_S1_L001_R1_001.fastq.gz"
        r2 = "439925-q_pcf_R2_GEX-Z0028-CAGACTTGCTGCGAT_S1_L001_R2_001.fastq.gz"
        read_metadata = {
            r1: {"read_count": MIN_METADATA_READ_COUNT + 500, "errors": []},
            r2: {"read_count": MIN_METADATA_READ_COUNT + 500, "errors": []},
        }
        counts, errors, pairing = validate_read_metadata(read_metadata, "10x")
        assert pairing["r1_without_r2_metadata"] == []
        assert pairing["r2_without_r1_metadata"] == []
        assert not any("PAIRING" in e for e in errors)
        assert "q_pcf_R2" in counts
        assert counts["q_pcf_R2"]["GEX"] == MIN_METADATA_READ_COUNT + 500

    def test_r1_in_group_id_pairs_correctly(self):
        """R1 in the group name (q_hf_R1) must not confuse R1/R2 pairing."""
        r1 = "439925-q_hf_R1_GEX-Z0004-CTGTGTAGGCATGAT_S1_L001_R1_001.fastq.gz"
        r2 = "439925-q_hf_R1_GEX-Z0004-CTGTGTAGGCATGAT_S1_L001_R2_001.fastq.gz"
        read_metadata = {
            r1: {"read_count": MIN_METADATA_READ_COUNT + 300, "errors": []},
            r2: {"read_count": MIN_METADATA_READ_COUNT + 300, "errors": []},
        }
        counts, errors, pairing = validate_read_metadata(read_metadata, "10x")
        assert pairing["r1_without_r2_metadata"] == []
        assert pairing["r2_without_r1_metadata"] == []
        assert not any("PAIRING" in e for e in errors)
        assert "q_hf_R1" in counts
        assert counts["q_hf_R1"]["GEX"] == MIN_METADATA_READ_COUNT + 300

    def test_r2_in_group_id_mismatch_detected(self):
        """Read count mismatch is still detected with R2 in the group name."""
        r1 = "439925-q_pcf_R2_GEX-Z0028-CAGACTTGCTGCGAT_S1_L001_R1_001.fastq.gz"
        r2 = "439925-q_pcf_R2_GEX-Z0028-CAGACTTGCTGCGAT_S1_L001_R2_001.fastq.gz"
        read_metadata = {
            r1: {"read_count": MIN_METADATA_READ_COUNT + 500, "errors": []},
            r2: {"read_count": MIN_METADATA_READ_COUNT + 999, "errors": []},
        }
        _counts, errors, _pairing = validate_read_metadata(read_metadata, "10x")
        assert any("READ COUNT ERROR" in e for e in errors)

    def test_metadata_filename_mismatch_warns_but_pairing_uses_actual_filename(self):
        """Filename mismatch in metadata content is warning-only.

        Pairing/count comparison continues using the canonical metadata key.
        """
        actual_r1 = "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz"
        actual_r2 = "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz"
        read_metadata = {
            actual_r1: {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
                "__actual_filename": actual_r1,
                "__reported_filename": "s3://bucket/WRONG_R1.fastq.gz",
            },
            actual_r2: {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
                "__actual_filename": actual_r2,
                "__reported_filename": actual_r2,
            },
        }
        counts, errors, pairing = validate_read_metadata(read_metadata, "10x")
        assert pairing["r1_without_r2_metadata"] == []
        assert pairing["r2_without_r1_metadata"] == []
        assert any("METADATA FILENAME WARNING:" in e for e in errors)
        assert not any("READ METADATA PAIRING" in e for e in errors)
        assert counts["G1"]["GEX"] == MIN_METADATA_READ_COUNT

    def test_mismatch_warning_printed_in_summary(self, capsys):
        """Summary line includes mismatch warning count for observability."""
        actual_r1 = "439047-G1_GEX-Z0273-BC01_S1_L001_R1_001.fastq.gz"
        actual_r2 = "439047-G1_GEX-Z0273-BC01_S1_L001_R2_001.fastq.gz"
        read_metadata = {
            actual_r1: {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
                "__actual_filename": actual_r1,
                "__reported_filename": "s3://bucket/WRONG_R1.fastq.gz",
            },
            actual_r2: {
                "read_count": MIN_METADATA_READ_COUNT,
                "errors": [],
                "__actual_filename": actual_r2,
                "__reported_filename": actual_r2,
            },
        }
        validate_read_metadata(read_metadata, "10x", print_success=True)
        out = capsys.readouterr().out
        assert _summary_row(out, "filename matches its S3 object") == (2, 1, 1)

    def test_10x_cram_skips_r1_r2_pairing_and_summary(self, capsys):
        cram = "442488-LeS1867W11_ATAC-Z0027-CACTGTCAGCCAGAT.cram"
        read_metadata = {
            cram: {"read_count": MIN_METADATA_READ_COUNT, "errors": []},
        }
        counts, errors, pairing = validate_read_metadata(
            read_metadata, "10x_cram", print_success=True
        )
        out = capsys.readouterr().out
        assert "validate_read_metadata(10x_cram): 1 metadata files" in out
        assert "CRAM-only layout" in out
        assert "R1 count == R2 count" not in out
        assert _summary_row(out, "read_count >= 1,000,000") == (1, 1, 0)
        assert errors == []
        assert pairing["r1_without_r2_metadata"] == []
        assert pairing["r2_without_r1_metadata"] == []
        assert counts["LeS1867W11"]["ATAC"] == MIN_METADATA_READ_COUNT

    def test_sci_plex_cram_reports_checked_read_counts(self, capsys):
        cram = "442488-SCI_G1_GEX-Z0027-CAGACTTGCTGCGAT.cram"
        read_metadata = {
            cram: {"read_count": MIN_METADATA_READ_COUNT, "errors": []},
        }
        counts, errors, pairing = validate_read_metadata(
            read_metadata, "sci_plex", print_success=True
        )
        out = capsys.readouterr().out
        assert "validate_read_metadata(sci_plex): 1 metadata files" in out
        assert _summary_row(out, "R1 count == R2 count") == (0, 0, 0)
        assert _summary_row(out, "read_count >= 1,000,000") == (1, 1, 0)
        assert errors == []
        assert pairing["r1_without_r2_metadata"] == []
        assert pairing["r2_without_r1_metadata"] == []
        assert counts["SCI_G1"]["GEX"] == MIN_METADATA_READ_COUNT


class Test10xCramRawFiles:
    """Tests for expected/extra raw files under 10x_cram policy."""

    def test_10x_cram_expected_and_optional_files(self):
        base = "proj/order/LeS1867W11/raw/442488-LeS1867W11_ATAC-Z0027-CACTGTCAGCCAGAT"
        all_raw = [
            f"{base}.cram",
            f"{base}.cram-metadata.json",
            f"{base}.csv",
            f"{base}.json",
            f"{base}_FlowQ.metric",
            f"{base}_SNVQ.metric",
            f"{base}_trimmer-failure_codes.csv",
            f"{base}_trimmer-stats.csv",
            f"{base}_extract_stats.h5",
        ]
        all_good, raw_lost, raw_found = check_expected_raw_files(all_raw, "10x_cram")
        assert all_good == 1
        assert raw_lost == []
        assert len(raw_found) == 8
        extra = check_extra_raw_files(all_raw, raw_found, "10x_cram")
        assert extra == []


class TestBeginningsStayFolderBlindOutsideSeahub:
    """Per-directory keying is a seahub_sci rule, and deliberately not general.

    It was tried for every assay on the assumption that a beginning embeds its
    group and each group owns its raw directory. That is false for `scale`,
    whose group comes from the key rather than the folder, and for the layouts
    where ``_gather_group_raw`` unions several run subfolders under one group --
    sibling folders sharing a beginning would each become a well, and a misfiled
    object would be reported as a well missing every other artifact instead of
    as an extra file. These assays have no SOP notion of a well directory to
    check a path against, which is what makes the rule safe for seahub_sci.
    """

    ENDINGS = (
        ".cram",
        ".cram-metadata.json",
        ".csv",
        ".json",
        "_FlowQ.metric",
        "_SNVQ.metric",
        "_trimmer-failure_codes.csv",
        "_trimmer-stats.csv",
    )
    STEM = "439047-G1_GEX-Z0273-BC01"

    def _keys(self, *dirs: str) -> list[str]:
        return [f"{d}/{self.STEM}{e}" for d in dirs for e in self.ENDINGS]

    def test_one_beginning_under_two_folders_is_still_one_well(self):
        keys = self._keys("proj/orderA/G1/raw", "proj/orderB/G1/raw")

        all_good, raw_lost, _found = check_expected_raw_files(keys, "10x_cram")

        assert (all_good, raw_lost) == (1, [])

    def test_the_second_folder_is_still_reported_as_extra(self):
        """Unchanged, and the honest answer: the first folder's well is
        complete, and nothing here can say whether the second is a duplicate
        upload or a misfile."""
        keys = self._keys("proj/orderA/G1/raw", "proj/orderB/G1/raw")

        _good, _lost, raw_found = check_expected_raw_files(keys, "10x_cram")
        extra = check_extra_raw_files(keys, raw_found, "10x_cram")

        assert all(e.startswith("proj/orderB/") for e in extra)
        assert len(extra) == len(self.ENDINGS) - 1  # the sidecar is optional


class TestCheckExpectedRawFiles:
    """Tests for check_expected_raw_files."""

    def test_10x_all_present(self):
        """When all expected 10x endings are present, all_good=1."""
        from qa_mods import raw_expected

        base = "proj/order/G1/raw/439047-G1_GEX-Z0273-BC01"
        endings = raw_expected["10x"]
        all_raw = [f"{base}{e}" for e in endings]
        all_good, raw_lost, raw_found = check_expected_raw_files(all_raw, "10x")
        assert all_good == 1
        assert raw_lost == []
        assert len(raw_found) == len(all_raw)

    def test_10x_without_sample_fastq_is_complete(self):
        """TOOLS-383: a 10x bundle with no ``_sample.fastq.gz`` is not missing anything."""
        from qa_mods import raw_expected

        base = "proj/order/G1/raw/439047-G1_GEX-Z0273-BC01"
        assert not any("_sample.fastq.gz" in e for e in raw_expected["10x"])
        all_raw = [f"{base}{e}" for e in raw_expected["10x"]]
        all_good, raw_lost, _raw_found = check_expected_raw_files(all_raw, "10x")
        assert all_good == 1
        assert raw_lost == []
        assert check_extra_raw_files(all_raw, _raw_found, "10x") == []

    def test_10x_sample_fastq_present_is_not_extra(self):
        """A delivered ``_sample.fastq.gz`` and its sidecar are optional, not extra."""
        from qa_mods import raw_expected

        base = "proj/order/G1/raw/439047-G1_GEX-Z0273-BC01"
        all_raw = [f"{base}{e}" for e in raw_expected["10x"]]
        sample_files = [
            f"{base}_S1_L001_{r}_001_sample.fastq.gz{s}"
            for r in ("R1", "R2")
            for s in ("", "-metadata.json")
        ]
        all_raw += sample_files
        all_good, raw_lost, raw_found = check_expected_raw_files(all_raw, "10x")
        assert all_good == 1
        assert raw_lost == []
        assert check_extra_raw_files(all_raw, raw_found, "10x") == []

    def test_10x_read_fastq_still_required(self):
        """Relaxing the sample FASTQ leaves the read FASTQ required."""
        from qa_mods import raw_expected

        base = "proj/order/G1/raw/439047-G1_GEX-Z0273-BC01"
        missing = "_S1_L001_R2_001.fastq.gz"
        all_raw = [f"{base}{e}" for e in raw_expected["10x"] if e != missing]
        all_raw.append(f"{base}_S1_L001_R2_001_sample.fastq.gz")
        all_good, raw_lost, _raw_found = check_expected_raw_files(all_raw, "10x")
        assert all_good == 0
        assert raw_lost == [
            {"path": "439047-G1_GEX-Z0273-BC01", missing: f"{base}{missing}"}
        ]

    def test_10x_one_missing(self):
        """When one expected file is missing, raw_lost has one entry."""
        base = "proj/order/G1/raw/439047-G1_GEX-Z0273-BC01"
        all_raw = [
            f"{base}.csv",
            f"{base}_trimmer-failure_codes.csv",
            # omit .json and others
        ]
        all_good, raw_lost, raw_found = check_expected_raw_files(all_raw, "10x")
        assert all_good == 0 or len(raw_lost) >= 1
        assert len(raw_found) <= len(all_raw)


class TestCheckExtraRawFiles:
    """Tests for check_extra_raw_files."""

    def test_no_extra_when_all_in_raw_found(self):
        """When all_raw_files equals raw_found, extra is empty."""
        files = ["proj/order/G1/raw/439047-G1_GEX-Z0273-BC01.csv"]
        extra = check_extra_raw_files(files, files, "10x")
        assert extra == []

    def test_optional_10x_not_extra(self):
        """Optional 10x endings (e.g. .scRNA.applicationQC.h5) are not reported as extra."""
        base = "proj/order/G1/raw/439047-G1_GEX-Z0273-BC01"
        expected_file = f"{base}.csv"
        optional_file = f"{base}.scRNA.applicationQC.h5"
        all_raw = [expected_file, optional_file]
        raw_found = [expected_file]
        extra = check_extra_raw_files(all_raw, raw_found, "10x")
        assert optional_file not in extra

    def test_unknown_file_is_extra(self):
        """File not in raw_found and not optional is extra."""
        base = "proj/order/G1/raw/439047-G1_GEX-Z0273-BC01"
        all_raw = [f"{base}.csv", f"{base}_unknown_suffix.xyz"]
        raw_found = [f"{base}.csv"]
        extra = check_extra_raw_files(all_raw, raw_found, "10x")
        assert f"{base}_unknown_suffix.xyz" in extra

    # --- Scale-specific extra-file tests ---

    _SCALE_BASE = "proj/NVUS123/GENE9-R115/raw/440115"

    def test_scale_per_rt_gex_cram_not_extra(self):
        """Per-RT GEX CRAM files are recognized as known Scale files."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-5B.cram"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_per_rt_gex_csv_not_extra(self):
        """Per-RT GEX CSV files are recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-5B.csv"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_per_rt_gex_json_not_extra(self):
        """Per-RT GEX JSON files are recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-5B.json"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_per_rt_hash_oligo_cram_not_extra(self):
        """Per-RT hash_oligo CRAM files are recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-1A.cram"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_per_rt_double_digit_well_not_extra(self):
        """Per-RT files with double-digit row (e.g. 12H) are recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-12H.cram"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_per_rt_underscore_well_not_extra(self):
        """Production-style per-RT names use underscore before well (e.g. _5B)."""
        raw = [
            f"{self._SCALE_BASE}/426971-RNA3-098C_GEX_QSR-7_5B.cram",
            f"{self._SCALE_BASE}/426971-RNA3-098C_hash_oligo_QSR-7-SCALEPLEX_5B.json",
        ]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_aggregate_trimmer_failure_codes_not_extra(self):
        """Aggregate trimmer-failure-codes.csv is recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-trimmer-failure-codes.csv"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_aggregate_trimmer_stats_not_extra(self):
        """Aggregate trimmer-stats.csv is recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-trimmer-stats.csv"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_aggregate_trimmer_failure_codes_underscore_form_not_extra(self):
        """Production uses _trimmer-failure_codes.csv (underscore before codes)."""
        raw = [
            f"{self._SCALE_BASE}/426971-RNA3-098C_GEX_QSR-7_trimmer-failure_codes.csv",
            f"{self._SCALE_BASE}/426971-RNA3-098C_GEX_QSR-7_trimmer-stats.csv",
            f"{self._SCALE_BASE}/426971-RNA3-098C_GEX_QSR-7_unmatched.cram",
        ]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_aggregate_unmatched_cram_not_extra(self):
        """Aggregate unmatched.cram is recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-unmatched.cram"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_aggregate_unmatched_csv_not_extra(self):
        """Aggregate unmatched.csv is recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-unmatched.csv"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_aggregate_unmatched_json_not_extra(self):
        """Aggregate unmatched.json is recognized."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-unmatched.json"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_hash_oligo_aggregate_trimmer_not_extra(self):
        """hash_oligo aggregate trimmer files are recognized."""
        raw = [
            f"{self._SCALE_BASE}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-trimmer-failure-codes.csv",
            f"{self._SCALE_BASE}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-trimmer-stats.csv",
        ]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_hash_oligo_aggregate_unmatched_not_extra(self):
        """hash_oligo aggregate unmatched files are recognized."""
        raw = [
            f"{self._SCALE_BASE}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-unmatched.cram",
            f"{self._SCALE_BASE}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-unmatched.csv",
            f"{self._SCALE_BASE}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-unmatched.json",
        ]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_wafer_sequencing_info_not_extra(self):
        """Wafer-level SequencingInfo.json is recognized."""
        raw = [f"{self._SCALE_BASE}/440115_SequencingInfo.json"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_wafer_library_info_not_extra(self):
        """Wafer-level LibraryInfo.xml is recognized."""
        raw = [f"{self._SCALE_BASE}/440115_LibraryInfo.xml"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_merged_trimmer_failure_codes_not_extra(self):
        """Merged trimmer-failure_codes.csv is recognized."""
        raw = [f"{self._SCALE_BASE}/merged_trimmer-failure_codes.csv"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_merged_trimmer_stats_not_extra(self):
        """Merged trimmer-stats.csv is recognized."""
        raw = [f"{self._SCALE_BASE}/merged_trimmer-stats.csv"]
        assert check_extra_raw_files(raw, [], "scale") == []

    def test_scale_cram_metadata_sidecar_not_extra(self):
        """CRAM metadata sidecar is handled by existing sidecar logic."""
        cram = f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-5B.cram"
        sidecar = f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-5B.cram-metadata.json"
        assert check_extra_raw_files([cram, sidecar], [], "scale") == []

    def test_scale_unknown_extension_is_extra(self):
        """Unrecognized file extension IS flagged as extra."""
        raw = [f"{self._SCALE_BASE}/440115-R115H_GEX_QSR-8-5B.bam"]
        extra = check_extra_raw_files(raw, [], "scale")
        assert len(extra) == 1

    def test_scale_unknown_filename_is_extra(self):
        """Completely unrecognized filename IS flagged as extra."""
        raw = [f"{self._SCALE_BASE}/random_unknown_file.txt"]
        extra = check_extra_raw_files(raw, [], "scale")
        assert len(extra) == 1

    def test_scale_comprehensive_wafer(self):
        """A realistic set of Scale raw files: nothing should be extra."""
        base = self._SCALE_BASE
        files = [
            f"{base}/440115-R115H_GEX_QSR-8-1A.cram",
            f"{base}/440115-R115H_GEX_QSR-8-1A.csv",
            f"{base}/440115-R115H_GEX_QSR-8-1A.json",
            f"{base}/440115-R115H_GEX_QSR-8-1A.cram-metadata.json",
            f"{base}/440115-R115H_GEX_QSR-8-12H.cram",
            f"{base}/440115-R115H_GEX_QSR-8-12H.csv",
            f"{base}/440115-R115H_GEX_QSR-8-12H.json",
            f"{base}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-1A.cram",
            f"{base}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-1A.csv",
            f"{base}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-1A.json",
            f"{base}/440115-R115H_GEX_QSR-8-trimmer-failure-codes.csv",
            f"{base}/440115-R115H_GEX_QSR-8-trimmer-stats.csv",
            f"{base}/440115-R115H_GEX_QSR-8-unmatched.cram",
            f"{base}/440115-R115H_GEX_QSR-8-unmatched.csv",
            f"{base}/440115-R115H_GEX_QSR-8-unmatched.json",
            f"{base}/440115-R115H_GEX_QSR-8-unmatched.cram-metadata.json",
            f"{base}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-trimmer-failure-codes.csv",
            f"{base}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-trimmer-stats.csv",
            f"{base}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-unmatched.cram",
            f"{base}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-unmatched.csv",
            f"{base}/440115-R115H_hash_oligo_QSR-8-SCALEPLEX-unmatched.json",
            f"{base}/440115_SequencingInfo.json",
            f"{base}/440115_LibraryInfo.xml",
            f"{base}/merged_trimmer-failure_codes.csv",
            f"{base}/merged_trimmer-stats.csv",
        ]
        assert check_extra_raw_files(files, [], "scale") == []

    def test_scale_comprehensive_wafer_with_unknown_file(self):
        """A realistic set plus one unknown file: only the unknown is extra."""
        base = self._SCALE_BASE
        unknown = f"{base}/unexpected_report.pdf"
        files = [
            f"{base}/440115-R115H_GEX_QSR-8-1A.cram",
            f"{base}/440115-R115H_GEX_QSR-8-trimmer-failure-codes.csv",
            f"{base}/440115_SequencingInfo.json",
            f"{base}/merged_trimmer-failure_codes.csv",
            unknown,
        ]
        extra = check_extra_raw_files(files, [], "scale")
        assert extra == [unknown]


class TestAllowTruncatedStatsName:
    """Tests for the allow_truncated_stats_name alias flag.

    Covers the collaborator workaround where a per-sublibrary trimmer stats
    file was uploaded as ``..._stats.csv`` instead of ``..._trimmer-stats.csv``.
    """

    _SCALE_BASE = "proj/NVUS123/CHEM5-R114/raw/442549"
    _NON_SCALE_BASE = "proj/order/G1/raw/439047-G1_GEX-Z0273-BC01"

    # --- Scale (regex-driven) ---

    def test_scale_truncated_stats_extra_when_flag_off(self):
        """Default Scale behaviour: ``..._stats.csv`` is flagged as extra."""
        renamed = (
            f"{self._SCALE_BASE}/442549-R114EFGH_hash_oligo_QSR-4-SCALEPLEX_stats.csv"
        )
        assert check_extra_raw_files([renamed], [], "scale") == [renamed]

    def test_scale_truncated_stats_accepted_when_flag_on(self):
        """With the flag on, the renamed file is recognised as known."""
        renamed = (
            f"{self._SCALE_BASE}/442549-R114EFGH_hash_oligo_QSR-4-SCALEPLEX_stats.csv"
        )
        extra = check_extra_raw_files(
            [renamed], [], "scale", allow_truncated_stats_name=True
        )
        assert extra == []

    def test_scale_canonical_still_accepted_when_flag_on(self):
        """Strict canonical names continue to be recognised under the flag."""
        canonical = f"{self._SCALE_BASE}/442549-R114H_GEX_QSR-4_trimmer-stats.csv"
        extra = check_extra_raw_files(
            [canonical], [], "scale", allow_truncated_stats_name=True
        )
        assert extra == []

    def test_scale_merged_stats_alias_not_accepted(self):
        """Wafer-level ``merged_stats.csv`` must not be silently accepted."""
        bogus_merged = f"{self._SCALE_BASE}/merged_stats.csv"
        extra = check_extra_raw_files(
            [bogus_merged], [], "scale", allow_truncated_stats_name=True
        )
        assert extra == [bogus_merged]

    # --- Non-Scale (beginning-paired alias) ---

    def test_non_scale_truncated_stats_extra_by_default(self):
        """Without the flag, non-Scale ``..._stats.csv`` is reported as extra."""
        renamed = f"{self._NON_SCALE_BASE}_stats.csv"
        sibling = f"{self._NON_SCALE_BASE}.csv"  # registers the beginning
        extra = check_extra_raw_files([sibling, renamed], [sibling], "10x")
        assert renamed in extra

    def test_non_scale_truncated_stats_accepted_with_flag(self):
        """With the flag and a registered beginning, the alias is accepted."""
        renamed = f"{self._NON_SCALE_BASE}_stats.csv"
        sibling = f"{self._NON_SCALE_BASE}.csv"
        extra = check_extra_raw_files(
            [sibling, renamed],
            [sibling],
            "10x",
            allow_truncated_stats_name=True,
        )
        assert renamed not in extra

    def test_non_scale_orphan_truncated_stats_still_extra(self):
        """An unrelated ``_stats.csv`` (no matching beginning) stays extra."""
        orphan = "proj/order/G1/raw/orphan_stats.csv"
        extra = check_extra_raw_files(
            [orphan], [], "10x", allow_truncated_stats_name=True
        )
        assert extra == [orphan]

    # --- check_expected_raw_files ---

    def test_expected_files_alias_satisfies_when_flag_on(self):
        """Missing ``_trimmer-stats.csv`` is satisfied by sibling ``_stats.csv``."""
        from qa_mods import raw_expected

        endings = list(raw_expected["10x"])
        assert "_trimmer-stats.csv" in endings
        all_raw = []
        for e in endings:
            if e == "_trimmer-stats.csv":
                continue  # canonical missing
            all_raw.append(f"{self._NON_SCALE_BASE}{e}")
        all_raw.append(f"{self._NON_SCALE_BASE}_stats.csv")  # alias present
        all_good, raw_lost, raw_found = check_expected_raw_files(
            all_raw, "10x", allow_truncated_stats_name=True
        )
        assert all_good == 1
        assert raw_lost == []
        assert f"{self._NON_SCALE_BASE}_stats.csv" in raw_found

    def test_expected_files_alias_off_reports_missing(self):
        """Without the flag, the canonical name is still required."""
        from qa_mods import raw_expected

        endings = list(raw_expected["10x"])
        all_raw = []
        for e in endings:
            if e == "_trimmer-stats.csv":
                continue
            all_raw.append(f"{self._NON_SCALE_BASE}{e}")
        all_raw.append(f"{self._NON_SCALE_BASE}_stats.csv")
        all_good, raw_lost, _raw_found = check_expected_raw_files(all_raw, "10x")
        assert all_good == 0
        assert any("_trimmer-stats.csv" in row for row in raw_lost[0].keys())


_OUTS_BASE = "proj/g/processed/cellranger/run/outs/"


def _outs_paths(rel_paths: list[str]) -> list[str]:
    return [f"{_OUTS_BASE}{p}" for p in rel_paths]


def _swap_matrix_trio_for_tar(
    rel_paths: list[str],
    prefix: str,
) -> list[str]:
    """Replace matrix trio files with a single tar.gz for the given prefix."""
    trio = [
        f"{prefix}/barcodes.tsv.gz",
        f"{prefix}/features.tsv.gz",
        f"{prefix}/matrix.mtx.gz",
    ]
    swapped = [p for p in rel_paths if p not in trio]
    swapped.append(f"{prefix}.tar.gz")
    return swapped


class TestValidateProcessedGroup:
    """Tests for validate_processed_group."""

    def test_unknown_software_error(self):
        """Unknown software version produces an error."""
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-99.0.0",
            "gex_alerts": [],
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert any(
            "CR ERROR" in e and "9.0.1, 10.0.0, 10.1.0" in e for e in result["errors"]
        )

    def test_no_gex_tab_is_an_error_and_skips_gex_checks(self):
        """A multi run with no GEX tab gets one error line, not chem/file errors."""
        report = {
            "extra": ["CRISPR"],
            "software": "cellranger-10.1.0",
            "sub": "multi",
            "no_gex_tab": True,
            "create-bam": "false",
            "min-crispr-umi": "5",
            "crispr_alerts": [{"id": "cri1"}],
            "CRI_reads": 10,
        }
        proc_files = [
            "proj/g/processed/cellranger/run/outs/config.csv",
            "proj/g/processed/cellranger/run/outs/vdj_reference/reference.json",
        ]
        result = validate_processed_group("G1", proc_files, report, {"G1": {"CRI": 7}})
        assert [e for e in result["errors"] if "Gene Expression" in e] == [
            "CR ERROR: G1 has no Gene Expression library in web_summary.html; "
            "include-introns, create-bam and expected-files checks skipped"
        ]
        # Checks that need the GEX tab are skipped ...
        assert not any("create-bam is" in e for e in result["errors"])
        assert result["proc_missing"] == []
        assert result["process_extra"] == []
        # ... the rest still run.
        assert any("min-crispr-umi" in e for e in result["errors"])
        assert any("READ COUNT ERROR: G1 CRI " in e for e in result["errors"])
        assert result["alerts"] == [
            {
                "group": "G1",
                "modality": "CRI",
                "scope": "library",
                "sample": "",
                "id": "cri1",
            }
        ]

    def test_no_gex_tab_still_checks_version(self):
        report = {"extra": [], "software": "cellranger-8.0.0", "no_gex_tab": True}
        result = validate_processed_group("G1", [], report, {})
        assert any("version is cellranger-8.0.0" in e for e in result["errors"])

    def test_min_crispr_umi_error(self):
        """min-crispr-umi != 3 produces error."""
        report = {
            "chem": "flex",
            "extra": ["CRISPR"],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "min-crispr-umi": "5",
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert any("min-crispr-umi" in e for e in result["errors"])

    def test_incl_int_error(self):
        """include-introns not true produces error."""
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-9.0.1",
            "sub": "count",
            "gex_alerts": [],
            "incl_int": "false",
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert any("include-introns" in e for e in result["errors"])

    def test_read_count_reconciliation(self):
        """When report GEX_reads != group_read_counts, error is added."""
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "GEX_reads": 1000,
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        group_read_counts = {"G1": {"GEX": 500}}
        result = validate_processed_group("G1", proc_files, report, group_read_counts)
        assert any("READ COUNT ERROR" in e for e in result["errors"])

    def test_alerts_populated(self):
        """gex_alerts and crispr_alerts are returned as alerts with group/modality."""
        report = {
            "chem": "flex",
            "extra": ["CRISPR"],
            "software": "cellranger-10.0.0",
            "gex_alerts": [{"id": "gex1", "message": "low"}],
            "crispr_alerts": [{"id": "cri1"}],
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert len(result["alerts"]) == 2
        gex_alert = next(a for a in result["alerts"] if a.get("modality") == "GEX")
        cri_alert = next(a for a in result["alerts"] if a.get("modality") == "CRI")
        assert gex_alert["group"] == "G1"
        assert cri_alert["group"] == "G1"
        assert {(a["scope"], a["sample"]) for a in result["alerts"]} == {
            ("library", "")
        }

    def test_sample_alerts_populated(self):
        """Sample-level alerts are rows with scope "sample" and the sample id."""
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [{"id": "lib1", "level": "WARN"}],
            "per_sample": [
                {
                    "sample": "S1",
                    "alerts": [{"modality": "GEX", "id": "s1a", "level": "ERROR"}],
                    "unreadable_tabs": [],
                },
                {"sample": "S2", "alerts": [], "unreadable_tabs": []},
                {
                    "sample": "S3",
                    "alerts": [{"modality": "CellAnnotate", "id": "s3a"}],
                    "unreadable_tabs": [],
                },
            ],
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["alerts"] == [
            {
                "group": "G1",
                "modality": "GEX",
                "scope": "library",
                "sample": "",
                "id": "lib1",
                "level": "WARN",
            },
            {
                "group": "G1",
                "modality": "GEX",
                "scope": "sample",
                "sample": "S1",
                "id": "s1a",
                "level": "ERROR",
            },
            {
                "group": "G1",
                "modality": "CellAnnotate",
                "scope": "sample",
                "sample": "S3",
                "id": "s3a",
            },
        ]
        # Existing columns keep their place; the new ones follow modality.
        assert list(result["alerts"][0])[:4] == ["group", "modality", "scope", "sample"]

    def test_alert_fields_cannot_replace_qa_columns(self):
        """An alert field named like one of QA's columns does not overwrite it."""
        clash = {
            "group": "G9",
            "modality": "X",
            "scope": "library",
            "sample": "OTHER",
            "title": "t",
        }
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [dict(clash)],
            "per_sample": [
                {"sample": "S1", "alerts": [dict(clash)], "unreadable_tabs": []}
            ],
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["alerts"] == [
            {
                "group": "G1",
                "modality": "GEX",
                "scope": "library",
                "sample": "",
                "title": "t",
            },
            {
                "group": "G1",
                "modality": "X",
                "scope": "sample",
                "sample": "S1",
                "title": "t",
            },
        ]

    def test_unknown_sample_tab_and_per_sample_error_are_warnings(self):
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "per_sample_error": "AttributeError('x')",
            "per_sample": [
                {"sample": "", "alerts": [], "unreadable_tabs": ["new_thing_tab"]}
            ],
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert (
            "CR WARNING: G1 sample alerts not checked: per_sample in "
            "web_summary.html could not be read (AttributeError('x'))"
        ) in result["errors"]
        assert (
            "CR WARNING: G1 sample (no id) new_thing_tab alerts not checked: "
            "new_thing_tab in web_summary.html is not a tab QA knows"
        ) in result["errors"]

    def test_unreadable_sample_alert_tab_is_a_warning(self):
        """A sample tab with no alerts list is warned about, not fatal."""
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "per_sample": [
                {"sample": "S1", "alerts": [], "unreadable_tabs": ["antibody_tab"]}
            ],
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert (
            "CR WARNING: G1 sample S1 ADT alerts not checked: antibody_tab in "
            "web_summary.html has no alerts list"
        ) in result["errors"]
        assert result["alerts"] == []

    def test_vdj_antibody_hashtag_alerts_populated(self):
        """VDJ-T, VDJ-B, Antibody and Hashtag tab alerts get their own modality."""
        report = {
            "chem": "5p",
            "extra": ["Antibody"],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "vdj_t_alerts": [{"id": "t1"}],
            "vdj_b_alerts": [{"id": "b1"}],
            "antibody_alerts": [{"id": "a1"}],
            "hashtag_alerts": [{"id": "h1"}],
            "vdj_t_gd_alerts": [{"id": "gd1"}],
            "antigen_alerts": [{"id": "ag1"}],
            "custom_feature_alerts": [{"id": "cu1"}],
            "cmo_alerts": [{"id": "cmo1"}],
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert {(a["modality"], a["id"]) for a in result["alerts"]} == {
            ("VDJ-T", "t1"),
            ("VDJ-B", "b1"),
            ("ADT", "a1"),
            ("HTO", "h1"),
            ("VDJ-T-GD", "gd1"),
            ("Antigen", "ag1"),
            ("Custom", "cu1"),
            ("CMO", "cmo1"),
        }
        assert all(a["group"] == "G1" for a in result["alerts"])

    def test_unreadable_alert_tab_is_a_warning(self):
        """A tab parse_web_summ could not read alerts from is warned about, not fatal."""
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "unreadable_alert_tabs": ["antibody_tab"],
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert (
            "CR WARNING: G1 ADT alerts not checked: antibody_tab in "
            "web_summary.html has no alerts list"
        ) in result["errors"]
        assert result["alerts"] == []

    def test_unknown_tab_alerts_reported_with_warning(self):
        """An unlisted tab's alerts are reported under its key, with a warning."""
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "unknown_alert_tabs": {
                "new_feature_tab": [{"level": "ERROR", "title": "New tab problem"}],
                "odd_tab": None,
            },
        }
        proc_files = ["proj/g/processed/cellranger/run/outs/config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["alerts"] == [
            {
                "group": "G1",
                "modality": "new_feature_tab",
                "scope": "library",
                "sample": "",
                "level": "ERROR",
                "title": "New tab problem",
            }
        ]
        assert (
            "CR WARNING: G1 unknown web summary tab new_feature_tab: "
            "add it to WEB_SUMMARY_ALERT_TABS"
        ) in result["errors"]
        assert (
            "CR WARNING: G1 unknown web summary tab odd_tab: alerts not checked"
        ) in result["errors"]

    def test_missing_expected_file(self):
        """When an expected outs file is missing, proc_missing is populated."""
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        # Only config.csv present; cellranger 10.0.0 nonflex expects many more
        proc_files = [
            "proj/g/processed/cellranger/run/outs/config.csv",
        ]
        result = validate_processed_group("G1", proc_files, report, {})
        assert len(result["proc_missing"]) >= 1
        assert any("group" in m and m["group"] == "G1" for m in result["proc_missing"])

    def test_count_index_csi_only_is_accepted(self):
        """When BAI is missing but CSI is present, the run is accepted."""
        from qa_constants import cellranger_expected

        bai = "possorted_genome_bam.bam.bai"
        csi = "possorted_genome_bam.bam.csi"
        expected_outs = list(cellranger_expected["count"]["outs"])
        assert bai in expected_outs
        assert csi not in expected_outs

        base = "proj/g/processed/cellranger/run/outs/"
        proc_files = [f"{base}{f}" for f in expected_outs if f != bai]
        proc_files.append(f"{base}{csi}")

        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-9.0.1",
            "sub": "count",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["errors"] == []
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_count_index_neither_bai_nor_csi_is_reported_as_missing(self):
        """When neither BAI nor CSI exists, both are flagged in proc_missing."""
        from qa_constants import cellranger_expected

        bai = "possorted_genome_bam.bam.bai"
        csi = "possorted_genome_bam.bam.csi"
        expected_outs = list(cellranger_expected["count"]["outs"])

        base = "proj/g/processed/cellranger/run/outs/"
        proc_files = [f"{base}{f}" for f in expected_outs if f != bai]
        # Do not add CSI either

        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-9.0.1",
            "sub": "count",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})

        assert any(
            "missing both" in e and bai in e and csi in e for e in result["errors"]
        )
        assert len(result["proc_missing"]) == 1
        row = result["proc_missing"][0]
        assert row["group"] == "G1"
        assert row[bai] == "Y"
        assert row[csi] == "Y"

    def test_count_index_both_bai_and_csi_is_an_error(self):
        """When both BAI and CSI exist, it is an error (not accepted)."""
        from qa_constants import cellranger_expected

        bai = "possorted_genome_bam.bam.bai"
        csi = "possorted_genome_bam.bam.csi"
        expected_outs = list(cellranger_expected["count"]["outs"])
        assert bai in expected_outs

        base = "proj/g/processed/cellranger/run/outs/"
        proc_files = [f"{base}{f}" for f in expected_outs]
        proc_files.append(f"{base}{csi}")

        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-9.0.1",
            "sub": "count",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})

        assert any("has both" in e and bai in e and csi in e for e in result["errors"])
        assert len(result["proc_missing"]) == 1
        row = result["proc_missing"][0]
        assert row["group"] == "G1"
        assert row[bai] == "Y"
        assert row[csi] == "Y"
        assert result["process_extra"] == []

    def test_cloud_version_suffix_normalized_to_10_0_0(self):
        """Cloud build suffix is treated as cellranger-10.0.0."""
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0-5-g8638ac84de",
            "gex_alerts": [],
        }
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert not any("CR ERROR" in e and "version is" in e for e in result["errors"])

    def test_cr10_1_0_accepted_as_multi(self):
        """10.1.0 is a supported version and is validated as a multi run."""
        from qa_constants import cellranger_expected

        expected_outs = list(
            cellranger_expected["cellranger-10.1.0"]["nonflex"]["outs"]
        )
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.1.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert not any("CR ERROR" in e and "version is" in e for e in result["errors"])
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_cr10_1_0_count_validated_as_count(self):
        """A 10.1.0 `count` run (3' GEX) is checked against the count layout."""
        from qa_constants import cellranger_expected

        expected_outs = list(cellranger_expected["count"]["outs"])
        expected_outs = _swap_matrix_trio_for_tar(
            expected_outs, "filtered_feature_bc_matrix"
        )
        expected_outs = _swap_matrix_trio_for_tar(
            expected_outs, "raw_feature_bc_matrix"
        )
        expected_outs += ["analysis.tar.gz", "cloupe.cloupe"]
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "3p",
            "extra": [],
            "software": "cellranger-10.1.0",
            "sub": "count",
            "incl_int": "true",
            "create-bam": "true",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["errors"] == []
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_cr10_1_0_count_missing_bam_reported(self):
        """The count layout is enforced for 10.x count runs, not skipped."""
        from qa_constants import cellranger_expected

        expected_outs = [
            p
            for p in cellranger_expected["count"]["outs"]
            if p != "possorted_genome_bam.bam"
        ]
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "3p",
            "extra": [],
            "software": "cellranger-10.1.0",
            "sub": "count",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"]

    def test_cr10_1_0_nonflex_crispr_adds_flat_feature_reference(self):
        """10.1.0 uses the flat layout, like 10.0.0 and unlike 9.0.1."""
        from qa_constants import cellranger_expected

        expected_outs = list(
            cellranger_expected["cellranger-10.1.0"]["nonflex"]["outs"]
        )
        expected_outs.append("feature_reference.csv")
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "5p",
            "extra": ["CRISPR"],
            "software": "cellranger-10.1.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []

    def test_cr10_1_0_multiplex_does_not_expect_multiplexing_analysis(self):
        """The 9.0.1-only multi/multiplexing_analysis.tar.gz is not expected."""
        from qa_constants import cellranger_expected

        expected_outs = list(
            cellranger_expected["cellranger-10.1.0"]["nonflex"]["outs"]
        )
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "5p",
            "extra": [],
            "software": "cellranger-10.1.0",
            "multiplex": True,
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []

    def test_cr10_1_0_read_count_reconciliation(self):
        """The analyzed+skipped proc total is compared against the raw counts."""
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.1.0",
            "gex_alerts": [],
            "GEX_reads": 9_545_504_223,
        }
        proc_files = [_OUTS_BASE + "config.csv"]
        matching = validate_processed_group(
            "G1", proc_files, report, {"G1": {"GEX": 9_545_504_223}}
        )
        assert not any("READ COUNT ERROR" in e for e in matching["errors"])

        # Only the analyzed reads on the proc side: the skipped reads show up as
        # the diff, which is the failure this check exists to catch.
        report["GEX_reads"] = 8_923_681_719
        mismatching = validate_processed_group(
            "G1", proc_files, report, {"G1": {"GEX": 9_545_504_223}}
        )
        assert any(
            "READ COUNT ERROR" in e and "-621822504 diff" in e
            for e in mismatching["errors"]
        )

    def test_cr10_nonflex_crispr_adds_flat_feature_reference(self):
        """CR 10.0.0 nonflex CRISPR expects flat feature_reference.csv."""
        from qa_constants import cellranger_expected

        expected_outs = list(
            cellranger_expected["cellranger-10.0.0"]["nonflex"]["outs"]
        )
        expected_outs.append("feature_reference.csv")
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "5p",
            "extra": ["CRISPR"],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []

    @staticmethod
    def _antibody_group(software, sub, extra_per_sample=()):
        """Complete nonflex Antibody delivery for one synthetic sample."""
        from qa_constants import CELLRANGER_FLAT_LAYOUT, cellranger_expected

        exp = cellranger_expected[software]["nonflex"]
        flat = software in CELLRANGER_FLAT_LAYOUT
        outs = list(exp["outs"])
        outs.append(
            "feature_reference.csv" if flat else "multi/count/feature_reference.csv"
        )
        per_sample = list(exp["per_sample"])
        if not flat:
            per_sample.append("count/feature_reference.csv")
        per_sample.extend(extra_per_sample)
        outs.extend(f"per_sample_outs/SAMPLE_A/{p}" for p in per_sample)
        report = {
            "chem": "5p",
            "extra": ["Antibody"],
            "software": software,
            "sub": sub,
            "gex_alerts": [],
        }
        return _outs_paths(outs), report

    @pytest.mark.parametrize(
        "software", ["cellranger-9.0.1", "cellranger-10.0.0", "cellranger-10.1.0"]
    )
    def test_antibody_tarball_not_required(self, software):
        """No CR version requires count/antibody_analysis.tar.gz."""
        proc_files, report = self._antibody_group(software, "multi")
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    @pytest.mark.parametrize(
        "software", ["cellranger-9.0.1", "cellranger-10.0.0", "cellranger-10.1.0"]
    )
    def test_antibody_tarball_accepted_when_present(self, software):
        proc_files, report = self._antibody_group(
            software, "multi", ["count/antibody_analysis.tar.gz"]
        )
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    @pytest.mark.parametrize(
        "software", ["cellranger-9.0.1", "cellranger-10.0.0", "cellranger-10.1.0"]
    )
    @pytest.mark.parametrize(
        "path", ["aggregate_barcodes.csv", "count/aggregate_barcodes.csv"]
    )
    def test_aggregate_barcodes_optional_at_both_paths(self, software, path):
        """aggregate_barcodes.csv is accepted, never required, at either path."""
        proc_files, report = self._antibody_group(software, "multi", [path])
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_aggregate_barcodes_without_antibody_is_extra(self):
        """The exemption only applies to Antibody Capture runs."""
        proc_files, report = self._antibody_group(
            "cellranger-10.1.0", "multi", ["aggregate_barcodes.csv"]
        )
        report["extra"] = []
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["process_extra"] == [
            "feature_reference.csv",
            "per_sample_outs/SAMPLE_A/aggregate_barcodes.csv",
        ]

    def test_antibody_tarball_not_listed_when_sample_incomplete(self):
        """A sample missing another file does not list the tarball as missing."""
        proc_files, report = self._antibody_group("cellranger-9.0.1", "multi")
        proc_files = [f for f in proc_files if not f.endswith("/web_summary.html")]
        result = validate_processed_group("G1", proc_files, report, {})
        rows = [r for r in result["proc_missing"] if r["group"] == "G1/SAMPLE_A"]
        assert rows == [{"group": "G1/SAMPLE_A", "web_summary.html": "Y"}]

    def test_aggregate_barcodes_elsewhere_is_still_extra(self):
        """Only the two per-sample paths are optional."""
        proc_files, report = self._antibody_group("cellranger-10.1.0", "multi")
        proc_files.append(
            _OUTS_BASE + "per_sample_outs/SAMPLE_A/x/aggregate_barcodes.csv"
        )
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["process_extra"] == [
            "per_sample_outs/SAMPLE_A/x/aggregate_barcodes.csv"
        ]

    def test_cr9_nonflex_crispr_adds_multi_count_feature_reference(self):
        """CR 9.0.1 nonflex CRISPR still expects multi/count/feature_reference.csv."""
        from qa_constants import cellranger_expected

        expected_outs = list(cellranger_expected["cellranger-9.0.1"]["nonflex"]["outs"])
        expected_outs.append("multi/count/feature_reference.csv")
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "5p",
            "extra": ["CRISPR"],
            "software": "cellranger-9.0.1",
            "sub": "multi",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []

    def test_cell_annotate_does_not_add_cell_types_to_expected(self):
        """CellAnnotate no longer adds count/cell_types.tar.gz to expected files."""
        from qa_constants import cellranger_expected

        expected_outs = list(cellranger_expected["cellranger-9.0.1"]["nonflex"]["outs"])
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "5p",
            "extra": ["CellAnnotate"],
            "software": "cellranger-9.0.1",
            "sub": "multi",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        missing_keys = {
            key for row in result["proc_missing"] for key in row if key != "group"
        }
        assert "count/cell_types.tar.gz" not in missing_keys

    def test_tar_swap_filtered_feature_bc_matrix_no_missing(self):
        """Tar present in actual replaces filtered matrix trio in expected."""
        from qa_constants import cellranger_expected

        expected_outs = _swap_matrix_trio_for_tar(
            list(cellranger_expected["cellranger-10.0.0"]["flex"]["outs"]),
            "filtered_feature_bc_matrix",
        )
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_tar_swap_raw_feature_bc_matrix_no_missing(self):
        """Tar present in actual replaces raw matrix trio in expected."""
        from qa_constants import cellranger_expected

        expected_outs = _swap_matrix_trio_for_tar(
            list(cellranger_expected["cellranger-10.0.0"]["flex"]["outs"]),
            "raw_feature_bc_matrix",
        )
        proc_files = _outs_paths(expected_outs)
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_tar_already_in_expected_no_extra_swap(self):
        """CR 9.0.1 flex tar files already expected do not trigger spurious missing."""
        from qa_constants import cellranger_expected

        sample = "SAMPLE1"
        expected_outs = list(cellranger_expected["cellranger-9.0.1"]["flex"]["outs"])
        per_samp = list(cellranger_expected["cellranger-9.0.1"]["flex"]["per_sample"])
        proc_files = _outs_paths(expected_outs)
        proc_files.extend(f"{_OUTS_BASE}per_sample_outs/{sample}/{e}" for e in per_samp)
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-9.0.1",
            "sub": "multi",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_tar_swap_updates_per_sample_expected(self):
        """Per-sample tar replaces sample matrix trio when outs tar triggers swap."""
        from qa_constants import cellranger_expected

        sample = "SAMPLE1"
        expected_outs = _swap_matrix_trio_for_tar(
            list(cellranger_expected["cellranger-10.0.0"]["flex"]["outs"]),
            "filtered_feature_bc_matrix",
        )
        per_samp = list(cellranger_expected["cellranger-10.0.0"]["flex"]["per_sample"])
        per_samp = _swap_matrix_trio_for_tar(
            per_samp, "sample_filtered_feature_bc_matrix"
        )
        proc_files = _outs_paths(expected_outs)
        proc_files.extend(f"{_OUTS_BASE}per_sample_outs/{sample}/{e}" for e in per_samp)
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_cellranger_ignore_analysis_file_not_extra(self):
        """Analysis outputs are ignored when checking for extra files."""
        from qa_constants import cellranger_expected

        expected_outs = list(cellranger_expected["cellranger-10.0.0"]["flex"]["outs"])
        proc_files = _outs_paths(expected_outs)
        proc_files.append(
            _OUTS_BASE + "analysis/clustering/gene_expression_graphclust/clusters.csv"
        )
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["process_extra"] == []

    def test_cellranger_ignore_cloupe_file_not_extra(self):
        """Cloupe files are ignored when checking for extra files."""
        from qa_constants import cellranger_expected

        expected_outs = list(cellranger_expected["cellranger-10.0.0"]["flex"]["outs"])
        proc_files = _outs_paths(expected_outs)
        proc_files.append(_OUTS_BASE + "raw_cloupe.cloupe")
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["process_extra"] == []

    def test_cellranger_ignore_cell_types_file_not_extra(self):
        """Cell types outputs are ignored when checking for extra files."""
        from qa_constants import cellranger_expected

        expected_outs = list(cellranger_expected["cellranger-10.0.0"]["flex"]["outs"])
        proc_files = _outs_paths(expected_outs)
        proc_files.append(_OUTS_BASE + "count/cell_types.tar.gz")
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert result["process_extra"] == []

    def test_cellranger_ignore_unknown_file_still_extra(self):
        """Unrecognized files are still reported as extra."""
        from qa_constants import cellranger_expected

        expected_outs = list(cellranger_expected["cellranger-10.0.0"]["flex"]["outs"])
        proc_files = _outs_paths(expected_outs)
        proc_files.append(_OUTS_BASE + "some_unknown_report.pdf")
        report = {
            "chem": "flex",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
        }
        result = validate_processed_group("G1", proc_files, report, {})
        assert "some_unknown_report.pdf" in result["process_extra"]

    def test_probe_set_flex_gene_expression_v1_1_valid(self):
        """Flex Gene Expression accepts v1.1 probe sets."""
        report = {
            "chem": "Flex Gene Expression",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "Probe Set Name": "Chromium Human Transcriptome Probe Set v1.1.0",
        }
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert not any("Invalid probe set" in e for e in result["errors"])

    def test_probe_set_flex_gene_expression_v2_wrong_version(self):
        """Flex Gene Expression rejects v2.0.0 probe sets."""
        report = {
            "chem": "Flex Gene Expression",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "Probe Set Name": "Chromium Human Transcriptome Probe Set v2.0.0",
        }
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert any(
            "Invalid probe set for this assay version" in e for e in result["errors"]
        )

    def test_probe_set_gem_x_flex_v2_correct_probe(self):
        """GEM-X Flex v2 accepts v2.0.0 probe sets."""
        report = {
            "chem": "GEM-X Flex v2",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "Probe Set Name": "Chromium Human Transcriptome Probe Set v2.0.0",
        }
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert not any("Invalid probe set" in e for e in result["errors"])

    def test_probe_set_gem_x_flex_v2_wrong_version(self):
        """GEM-X Flex v2 rejects v1.1 probe sets."""
        report = {
            "chem": "GEM-X Flex v2",
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "Probe Set Name": "Chromium Human Transcriptome Probe Set v1.1.0",
        }
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert any(
            "Invalid probe set for this assay version" in e for e in result["errors"]
        )

    @staticmethod
    def _probe_report(chem, probe_set):
        return {
            "chem": chem,
            "extra": [],
            "software": "cellranger-10.0.0",
            "gex_alerts": [],
            "Probe Set Name": probe_set,
        }

    def test_probe_set_gem_x_flex_v2_mouse_v2_valid(self):
        """GEM-X Flex v2 accepts the mouse v2.0.0 probe set."""
        report = self._probe_report(
            "GEM-X Flex v2", "Chromium Mouse Transcriptome Probe Set v2.0.0"
        )
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert not any("Invalid probe set" in e for e in result["errors"])

    def test_probe_set_flex_gene_expression_mouse_v2_wrong_version(self):
        """Flex Gene Expression rejects the mouse v2.0.0 probe set."""
        report = self._probe_report(
            "Flex Gene Expression", "Chromium Mouse Transcriptome Probe Set v2.0.0"
        )
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert any(
            "Invalid probe set for this assay version" in e for e in result["errors"]
        )

    def test_probe_set_gem_x_flex_v2_mouse_v1_1_wrong_version(self):
        """GEM-X Flex v2 rejects the mouse v1.1.1 probe set."""
        report = self._probe_report(
            "GEM-X Flex v2", "Chromium Mouse Transcriptome Probe Set v1.1.1"
        )
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert any(
            "Invalid probe set for this assay version G1" in e for e in result["errors"]
        )

    def test_probe_set_unknown_rejected(self):
        """Probe sets missing from VALID_PROBES are rejected outright."""
        report = self._probe_report(
            "GEM-X Flex v2", "Chromium Rat Transcriptome Probe Set v2.0.0"
        )
        proc_files = [_OUTS_BASE + "config.csv"]
        result = validate_processed_group("G1", proc_files, report, {})
        assert any("Invalid probe set for G1" in e for e in result["errors"])


class TestBuildWaferFailureStats:
    """Tests for build_wafer_failure_stats."""

    def test_aggregates_multiple_experiments_into_single_wafer(self):
        trimmer_failure_stats = {
            "order1/groupA": {"rsq": [1.0, 2.0], "trimmer_fail": [5.0]},
            "order1/groupB": {"rsq": [3.0], "trimmer_fail": [10.0]},
        }
        exp_to_run_map = {
            "order1/groupA": "439047",
            "order1/groupB": "439047",
        }
        wafer_stats = build_wafer_failure_stats(trimmer_failure_stats, exp_to_run_map)
        assert set(wafer_stats.keys()) == {"439047"}
        assert wafer_stats["439047"]["rsq"] == [1.0, 2.0, 3.0]
        assert wafer_stats["439047"]["trimmer_fail"] == [5.0, 10.0]

    def test_skips_experiments_without_run_mapping(self):
        trimmer_failure_stats = {
            "order1/groupA": {"rsq": [1.0], "trimmer_fail": [5.0]},
            "order1/groupB": {"rsq": [2.0], "trimmer_fail": [6.0]},
        }
        exp_to_run_map = {"order1/groupA": "439047"}  # groupB unmapped
        wafer_stats = build_wafer_failure_stats(trimmer_failure_stats, exp_to_run_map)
        assert set(wafer_stats.keys()) == {"439047"}
        assert wafer_stats["439047"]["rsq"] == [1.0]
        assert wafer_stats["439047"]["trimmer_fail"] == [5.0]


class TestValidateScaleWorkflowInfo:
    """Tests for validate_scale_workflow_info."""

    def test_all_params_correct_no_errors(self):
        """No errors when all required params match expected values."""
        params = {
            "bamOut": "true",
            "scalePlex": "true",
            "scalePlexAssignmentMethod": "fc",
            "genome": "s3://bucket/ref/GRCh38.json",
        }
        errors, info = validate_scale_workflow_info(params)
        assert errors == []
        assert any("SCALE GENOME" in m for m in info)

    def test_bamout_false_is_error(self):
        """Error when bamOut != 'true'."""
        params = {
            "bamOut": "false",
            "scalePlex": "true",
            "scalePlexAssignmentMethod": "fc",
            "genome": "s3://bucket/ref/GRCh38.json",
        }
        errors, _ = validate_scale_workflow_info(params)
        assert len(errors) == 1
        assert "bamOut" in errors[0]
        assert "'false'" in errors[0]

    def test_scaleplex_false_is_error(self):
        """Error when scalePlex != 'true'."""
        params = {
            "bamOut": "true",
            "scalePlex": "false",
            "scalePlexAssignmentMethod": "fc",
            "genome": "s3://bucket/ref/GRCh38.json",
        }
        errors, _ = validate_scale_workflow_info(params)
        assert len(errors) == 1
        assert "scalePlex" in errors[0]

    def test_assignment_method_wrong_is_error(self):
        """Error when scalePlexAssignmentMethod != 'fc'."""
        params = {
            "bamOut": "true",
            "scalePlex": "true",
            "scalePlexAssignmentMethod": "other",
            "genome": "s3://bucket/ref/GRCh38.json",
        }
        errors, _ = validate_scale_workflow_info(params)
        assert len(errors) == 1
        assert "scalePlexAssignmentMethod" in errors[0]

    def test_genome_in_info_messages(self):
        """Genome value appears in info messages."""
        params = {
            "bamOut": "true",
            "scalePlex": "true",
            "scalePlexAssignmentMethod": "fc",
            "genome": "s3://bucket/ref/GRCh38.json",
        }
        _, info = validate_scale_workflow_info(params)
        assert any("GRCh38" in m for m in info)


class TestValidateScaleSamplesCsv:
    """Tests for validate_scale_samples_csv."""

    def test_no_forbidden_columns_passes(self):
        """No errors when forbidden columns are absent."""
        columns = ["sample", "barcodes", "libIndex2", "scalePlexLibIndex2"]
        errors = validate_scale_samples_csv(columns)
        assert errors == []

    def test_scaleplexbarcodes_column_is_error(self):
        """Error when scalePlexBarcodes column is present."""
        columns = ["sample", "barcodes", "libIndex2", "scalePlexBarcodes"]
        errors = validate_scale_samples_csv(columns)
        assert len(errors) == 1
        assert "scalePlexBarcodes" in errors[0]


class TestValidateScaleCbTag:
    """Tests for validate_scale_cb_tag."""

    def test_all_true_passes(self):
        """No errors when all CRAM files have cb_tag=True."""
        read_metadata = {
            "sample1.cram": {"cb_tag": True},
            "sample2.cram": {"cb_tag": True},
        }
        errors = validate_scale_cb_tag(read_metadata)
        assert errors == []

    def test_false_cb_tag_is_error(self):
        """Error reported when cb_tag is False."""
        read_metadata = {
            "sample1.cram": {"cb_tag": True},
            "sample2.cram": {"cb_tag": False},
        }
        errors = validate_scale_cb_tag(read_metadata)
        assert len(errors) == 1
        assert "sample2.cram" in errors[0]
        assert "cb_tag=False" in errors[0]

    def test_missing_cb_tag_key_is_error(self):
        """Error when cb_tag key is absent from metadata."""
        read_metadata = {
            "sample1.cram": {"read_count": 100},
        }
        errors = validate_scale_cb_tag(read_metadata)
        assert len(errors) == 1
        assert "sample1.cram" in errors[0]
        assert "cb_tag=None" in errors[0]

    def test_unmatched_cram_skipped(self):
        """Unmatched CRAMs (both hyphen and underscore forms) are not checked for cb_tag."""
        read_metadata = {
            "sample1_GEX_QSR-5-unmatched.cram": {"cb_tag": False},
            "sample1_hash_oligo_QSR-5-SCALEPLEX-unmatched.cram": {"cb_tag": False},
            "sample1_GEX_QSR-5_unmatched.cram": {"cb_tag": False},
            "sample1_hash_oligo_QSR-5-SCALEPLEX_unmatched.cram": {"cb_tag": False},
            "sample1_GEX_QSR-5.cram": {"cb_tag": True},
        }
        errors = validate_scale_cb_tag(read_metadata)
        assert errors == []

    def test_cram_metadata_json_skipped(self):
        """Files ending in .cram-metadata.json are not checked."""
        read_metadata = {
            "sample1.cram-metadata.json": {"cb_tag": False},
        }
        errors = validate_scale_cb_tag(read_metadata)
        assert errors == []


class TestValidateScaleProcessedFiles:
    """Tests for validate_scale_processed_files."""

    def test_all_files_present(self):
        """No missing files when all expected per-sample and sublibrary files exist."""
        samples_info = {
            "samples": ["S1"],
            "sublibraries": {"S1": ["QSR-1", "QSR-2"]},
        }
        proc_files = [
            "proj/group/processed/run/samples/S1_anndata.h5ad",
            "proj/group/processed/run/samples/S1.merged.allCells.csv",
            "proj/group/processed/run/samples/S1.QSR-1_anndata.h5ad",
            "proj/group/processed/run/samples/S1.QSR-2_anndata.h5ad",
        ]
        result = validate_scale_processed_files(proc_files, samples_info)
        assert result["errors"] == []
        assert result["missing_files"] == []

    def test_merged_anndata_missing(self):
        """Merged anndata missing is flagged."""
        samples_info = {
            "samples": ["S1"],
            "sublibraries": {"S1": ["QSR-1"]},
        }
        proc_files = [
            "proj/group/processed/run/samples/S1.merged.allCells.csv",
            "proj/group/processed/run/samples/S1.QSR-1_anndata.h5ad",
        ]
        result = validate_scale_processed_files(proc_files, samples_info)
        assert any("S1_anndata.h5ad" in e for e in result["errors"])
        assert any(m["file"] == "S1_anndata.h5ad" for m in result["missing_files"])

    def test_sublibrary_anndata_missing(self):
        """Per-sublibrary anndata missing is flagged."""
        samples_info = {
            "samples": ["S1"],
            "sublibraries": {"S1": ["QSR-1", "QSR-2"]},
        }
        proc_files = [
            "proj/group/processed/run/samples/S1_anndata.h5ad",
            "proj/group/processed/run/samples/S1.merged.allCells.csv",
            "proj/group/processed/run/samples/S1.QSR-1_anndata.h5ad",
        ]
        result = validate_scale_processed_files(proc_files, samples_info)
        assert any("S1.QSR-2_anndata.h5ad" in e for e in result["errors"])
        assert any(
            m["file"] == "S1.QSR-2_anndata.h5ad" for m in result["missing_files"]
        )

    def test_allcells_csv_missing(self):
        """Merged allCells.csv missing is flagged."""
        samples_info = {
            "samples": ["S1"],
            "sublibraries": {"S1": ["QSR-1"]},
        }
        proc_files = [
            "proj/group/processed/run/samples/S1_anndata.h5ad",
            "proj/group/processed/run/samples/S1.QSR-1_anndata.h5ad",
        ]
        result = validate_scale_processed_files(proc_files, samples_info)
        assert any("S1.merged.allCells.csv" in e for e in result["errors"])
        assert any(
            m["file"] == "S1.merged.allCells.csv" for m in result["missing_files"]
        )
