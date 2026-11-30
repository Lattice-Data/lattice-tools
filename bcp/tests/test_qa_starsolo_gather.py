"""
Tests for the STARsolo side of qa_gather: routing between Cell Ranger and
STARsolo, the order-level folders, trimmed/ and fastqc/, and locating the
FASTQs STAR read -- including ones pooled from another order.

Uses the same MockS3Client as test_qa_gather, so no network access.
"""

from __future__ import annotations

import json

import pytest

from qa_gather import gather_qa_data
from qa_starsolo import (
    validate_starsolo_group,
    validate_starsolo_order,
    validate_trimmed_group,
)
from tests.qa_starsolo_helpers import (
    RUN_DIR,
    fastq,
    resolved_run_text,
    run_files,
    run_texts,
    stem,
    trimmed_files,
    trimmer_stats_text,
)
from tests.test_qa_gather import MockS3Client, _make_ctx

ORDER = "proj/ORD01/"
OTHER_ORDER = "proj/ORD02/"


def _sidecar(count: int) -> str:
    return json.dumps({"read_count": count})


class Delivery:
    """Accumulates the keys, sizes and contents of a mock order."""

    def __init__(self) -> None:
        self.keys: list[str] = []
        self.sizes: dict[str, int] = {}
        self.contents: dict[str, str] = {}

    def add(self, key: str, content: str | None = None, size: int = 1_000) -> None:
        self.keys.append(key)
        self.sizes[key] = size
        if content is not None:
            self.contents[key] = content

    def starsolo(
        self,
        group: str = "G1",
        *,
        order: str = ORDER,
        run_dir: str = RUN_DIR,
        texts: dict[str, str] | None = None,
        fastqc_in_run: bool = True,
    ) -> None:
        base = f"{order}{group}/processed/starsolo/{run_dir}/"
        texts = texts if texts is not None else run_texts(group)
        for rel, size in run_files(group, fastqc_in_run=fastqc_in_run).items():
            self.add(base + rel, texts.get(rel), size)

    def trimmed(self, group: str = "G1", *, order: str = ORDER) -> None:
        folder = f"{order}{group}/trimmed/"
        s = stem(group)
        contents = {
            # 1000 of 1250 raw reads survive trimming, and STAR reads those 1000.
            f"{fastq(group, 'R1')}-metadata.json": _sidecar(1000),
            f"{fastq(group, 'R2')}-metadata.json": _sidecar(1000),
            f"{s}_unmatched.cram-metadata.json": _sidecar(250),
            f"{s}_trimmer-stats.csv": trimmer_stats_text(
                input_reads=1250, failed=250, trimmed=1000
            ),
            f"{s}_S1_L001_R1_001.csv": "PCT_PF_Q30_bases\t87.00\n",
            f"{s}_S1_L001_R2_001.csv": "PCT_PF_Q30_bases\t55.00\n",
        }
        for name in trimmed_files(group):
            self.add(folder + name, contents.get(name))

    def raw_cram(
        self, group: str = "G1", *, order: str = ORDER, count: int = 1250
    ) -> None:
        folder = f"{order}{group}/raw/"
        self.add(f"{folder}{stem(group)}.cram")
        self.add(f"{folder}{stem(group)}.cram-metadata.json", _sidecar(count))

    def raw_fastq(
        self,
        group: str = "G1",
        *,
        order: str = ORDER,
        wafer: str = "400001",
        count: int = 1000,
    ) -> None:
        folder = f"{order}{group}/raw/"
        for read in ("R1", "R2"):
            name = fastq(group, read, wafer)
            self.add(folder + name)
            self.add(f"{folder}{name}-metadata.json", _sidecar(count))

    def cellranger(self, group: str = "G1", *, order: str = ORDER) -> None:
        self.add(f"{order}{group}/processed/cellranger/Run_2000-01-10/outs/config.csv")

    def s3(self) -> MockS3Client:
        return MockS3Client(
            keys=self.keys, file_contents=self.contents, sizes=self.sizes
        )


def _gather(delivery: Delivery, **ctx_kwargs):
    ctx_kwargs.setdefault("raw_assay", "10x_cram")
    ctx_kwargs.setdefault("proj", "proj")
    ctx_kwargs.setdefault("listing_prefix", ORDER)
    return gather_qa_data(_make_ctx(**ctx_kwargs), delivery.s3())


def _trimmed_order() -> Delivery:
    d = Delivery()
    d.raw_cram()
    d.trimmed()
    d.starsolo()
    return d


class TestRouting:
    def test_a_starsolo_group_is_gathered_as_starsolo_not_cellranger(self):
        data = _gather(_trimmed_order())
        assert list(data.starsolo_runs) == ["G1"]
        assert data.all_proc_files == {}
        assert data.has_processed is True
        assert data.processed_pipelines == {"G1": ["starsolo"]}
        assert not any("cellranger/ MISSING" in w for w in data.gathering_warnings)

    def test_the_run_listing_carries_relative_paths_and_sizes(self):
        run = _gather(_trimmed_order()).starsolo_runs["G1"]
        assert run["run_dir"] == RUN_DIR
        assert run["files"]["star/Aligned.sortedByCoord.out.bam"] == 2_000_000
        assert "star/resolved_run.txt" in run["texts"]
        assert run["unreadable"] == {}

    def test_a_gathered_run_passes_validation_end_to_end(self):
        data = _gather(_trimmed_order())
        result = validate_starsolo_group("G1", data.starsolo_runs["G1"])
        assert result["errors"] == []
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_a_cellranger_group_is_untouched(self):
        d = Delivery()
        d.raw_cram()
        d.cellranger()
        data = _gather(d)
        assert data.starsolo_runs == {}
        assert list(data.all_proc_files) == ["G1"]

    def test_both_pipelines_without_a_choice_stop_the_run(self):
        d = _trimmed_order()
        d.cellranger()
        with pytest.raises(ValueError, match="both cellranger/ and starsolo/.*G1"):
            _gather(d)

    def test_the_ambiguity_is_raised_before_anything_is_downloaded(self):
        """So a 100-group order fails in seconds, not after its sidecars."""
        d = _trimmed_order()
        d.cellranger()
        d.contents.clear()  # any download would raise FileNotFoundError
        with pytest.raises(ValueError, match="processed_pipeline"):
            _gather(d)

    def test_both_pipelines_with_starsolo_chosen(self):
        d = _trimmed_order()
        d.cellranger()
        data = _gather(d, processed_pipeline="starsolo")
        assert list(data.starsolo_runs) == ["G1"]
        assert data.all_proc_files == {}

    def test_both_pipelines_with_cellranger_chosen(self):
        d = _trimmed_order()
        d.cellranger()
        data = _gather(d, processed_pipeline="cellranger")
        assert data.starsolo_runs == {}
        assert list(data.all_proc_files) == ["G1"]

    def test_starsolo_requested_but_absent_is_a_warning(self):
        d = Delivery()
        d.raw_cram()
        d.cellranger()
        data = _gather(d, processed_pipeline="starsolo")
        assert data.starsolo_runs == {}
        assert data.all_proc_files == {}
        assert any("starsolo/ MISSING" in w for w in data.gathering_warnings)

    def test_several_run_folders_validate_the_newest_and_say_so(self):
        d = _trimmed_order()
        d.starsolo(run_dir="Run_1999_12_01_biohub")
        data = _gather(d)
        assert data.starsolo_runs["G1"]["run_dir"] == RUN_DIR
        assert data.starsolo_runs["G1"]["run_dirs"] == [
            "Run_1999_12_01_biohub",
            RUN_DIR,
        ]
        assert any("MULTIPLE starsolo runs" in w for w in data.gathering_warnings)


class TestOrderLevel:
    def _order(self) -> Delivery:
        d = _trimmed_order()
        d.add(f"{ORDER}starsolo_sample_map.csv", "G1,G1\n")
        d.add(
            f"{ORDER}STARSolo/{RUN_DIR}/run_summary.csv", "Sample,Cells Called\nG1,7\n"
        )
        d.add(f"{ORDER}STARSolo/{RUN_DIR}/run_qc_flags.csv", "run_label,sample\n")
        d.add(f"{ORDER}STARSolo/{RUN_DIR}/reports/multiqc/multiqc_report.html")
        d.add(f"{ORDER}pipeline_info/trace.txt")
        return d

    def test_order_level_folders_are_not_sample_groups(self):
        data = _gather(self._order())
        assert data.sample_groups == ["G1"]
        assert set(data.fastq_log) == {"G1"}
        assert not any("MISSING" in w for w in data.gathering_warnings)

    def test_the_order_level_run_folder_and_sample_map_are_read(self):
        order = _gather(self._order()).starsolo_order
        assert order["run_dirs"] == [RUN_DIR]
        assert "run_qc_flags.csv" in order["files"][RUN_DIR]
        assert order["run_summary"][RUN_DIR] == [{"Sample": "G1", "Cells Called": "7"}]
        assert order["sample_map"] == ["G1"]

    def test_no_sample_map_is_none_not_empty(self):
        assert _gather(_trimmed_order()).starsolo_order["sample_map"] is None

    def test_trimmed_and_fastqc_do_not_count_as_extra_subdirs(self):
        d = _trimmed_order()
        d.add(f"{ORDER}G1/fastqc/{fastq()[: -len('.fastq.gz')]}_fastqc.html")
        data = _gather(d)
        assert not any("EXTRA subdirs" in w for w in data.gathering_warnings)

    def test_an_unknown_third_folder_is_still_extra(self):
        d = _trimmed_order()
        d.add(f"{ORDER}G1/scratch/notes.txt")
        assert any("EXTRA subdirs" in w for w in _gather(d).gathering_warnings)

    def test_group_level_fastqc_is_attached_to_the_run(self):
        d = Delivery()
        d.raw_cram()
        d.trimmed()
        d.starsolo(fastqc_in_run=False)
        names = [
            f"{fastq(read=r)[: -len('.fastq.gz')]}_fastqc.{ext}"
            for r in ("R1", "R2")
            for ext in ("html", "zip")
        ]
        for name in names:
            d.add(f"{ORDER}G1/fastqc/{name}")
        data = _gather(d)
        assert data.starsolo_runs["G1"]["group_fastqc"] == sorted(names)
        result = validate_starsolo_group("G1", data.starsolo_runs["G1"])
        assert result["proc_missing"] == []


class TestTrimmed:
    def test_counts_stats_and_q30_are_read(self):
        info = _gather(_trimmed_order()).trimmed_info["G1"]
        s = stem()
        assert info["read_counts"] == {
            fastq(): 1000,
            fastq(read="R2"): 1000,
            f"{s}_unmatched.cram": 250,
        }
        assert info["raw_read_counts"] == {f"{s}.cram": 1250}
        assert info["trimmer_stats"][s]["trimmed"] == 1000
        assert info["q30"] == {
            f"G1/trimmed/{s}_S1_L001_R1_001.csv": 87.0,
            f"G1/trimmed/{s}_S1_L001_R2_001.csv": 55.0,
        }
        assert info["star_inputs"] == [fastq(), fastq(read="R2")]

    def test_a_gathered_trimmed_folder_passes_validation(self):
        info = _gather(_trimmed_order()).trimmed_info["G1"]
        result = validate_trimmed_group("G1", info)
        assert result["errors"] == []
        assert result["warnings"] == []
        assert result["rows"][0]["trimmed_pct"] == 80.0

    def test_trimmed_is_gathered_without_a_starsolo_run(self):
        """The trimmed checks do not depend on which pipeline ran."""
        d = Delivery()
        d.raw_cram()
        d.trimmed()
        d.cellranger()
        data = _gather(d)
        assert list(data.trimmed_info) == ["G1"]
        assert data.trimmed_info["G1"]["star_inputs"] == []

    def test_a_group_without_trimmed_has_no_entry(self):
        d = Delivery()
        d.raw_fastq()
        d.starsolo(
            texts=run_texts()
            | {"star/resolved_run.txt": resolved_run_text(library_id="raw")}
        )
        assert _gather(d, raw_assay="10x").trimmed_info == {}


class TestInputLocation:
    def test_inputs_are_found_in_trimmed_first(self):
        d = _trimmed_order()
        run = _gather(d).starsolo_runs["G1"]
        assert run["inputs"] == {
            fastq(): {
                "read_count": 1000,
                "location": "s3://czi-novogene/proj/ORD01/G1/trimmed",
            }
        }

    def _raw_order(self) -> Delivery:
        d = Delivery()
        d.raw_fastq()
        d.starsolo(
            texts=run_texts()
            | {"star/resolved_run.txt": resolved_run_text(library_id="raw")}
        )
        return d

    def test_without_trimmed_the_raw_sidecar_is_used(self):
        run = _gather(self._raw_order(), raw_assay="10x").starsolo_runs["G1"]
        assert run["inputs"][fastq()] == {
            "read_count": 1000,
            "location": "s3://czi-novogene/proj/ORD01/G1/raw",
        }
        assert validate_starsolo_group("G1", run)["errors"] == []

    def test_read_count_source_restricts_the_lookup(self):
        """trimmed/ holds the file, but raw was asked for and has none."""
        data = _gather(_trimmed_order(), read_count_source="raw")
        assert data.starsolo_runs["G1"]["inputs"][fastq()] == {
            "read_count": None,
            "location": None,
        }

    def _pooled(self) -> tuple[Delivery, str]:
        """G1 in ORD01, with a second wafer's FASTQs in ORD02."""
        second = fastq(wafer="400002")
        d = Delivery()
        d.raw_fastq(count=600)
        d.raw_fastq(order=OTHER_ORDER, wafer="400002", count=400)
        d.starsolo(
            texts=run_texts()
            | {
                "star/resolved_run.txt": resolved_run_text(
                    library_id="raw",
                    r1=[fastq(), second],
                    r2=[fastq(read="R2"), fastq(read="R2", wafer="400002")],
                )
            }
        )
        return d, second

    def test_an_input_in_another_order_is_not_located_by_default(self):
        d, second = self._pooled()
        run = _gather(d, raw_assay="10x").starsolo_runs["G1"]
        assert run["inputs"][second] == {"read_count": None, "location": None}
        errors = validate_starsolo_group("G1", run)["errors"]
        assert any(e.startswith("STARSOLO INPUT NOT LOCATED") for e in errors)
        assert not any(e.startswith("READ COUNT ERROR") for e in errors)

    def test_a_project_search_root_finds_it_in_the_sibling_order(self):
        d, second = self._pooled()
        run = _gather(
            d,
            raw_assay="10x",
            starsolo_input_search_roots=("s3://czi-novogene/proj",),
        ).starsolo_runs["G1"]
        assert run["inputs"][second] == {
            "read_count": 400,
            "location": "s3://czi-novogene/proj/ORD02/G1/raw",
        }
        assert run["inputs"][fastq()]["read_count"] == 600

    def test_an_order_search_root_is_searched_directly(self):
        d, second = self._pooled()
        run = _gather(
            d,
            raw_assay="10x",
            starsolo_input_search_roots=("s3://czi-novogene/proj/ORD02",),
        ).starsolo_runs["G1"]
        assert run["inputs"][second]["read_count"] == 400

    def test_a_search_root_without_the_file_leaves_it_unlocated(self):
        d, second = self._pooled()
        run = _gather(
            d,
            raw_assay="10x",
            starsolo_input_search_roots=("s3://czi-novogene/proj/ORD09",),
        ).starsolo_runs["G1"]
        assert run["inputs"][second] == {"read_count": None, "location": None}


class TestDeepChecks:
    def _order(self) -> Delivery:
        d = _trimmed_order()
        key = f"{ORDER}G1/processed/starsolo/{RUN_DIR}/report/G1_per_cell_metadata.csv"
        d.contents[key] = "barcode,total_umi\n" + "ACGT,5\n" * 7
        return d

    def test_the_per_cell_csv_is_not_read_by_default(self):
        assert _gather(self._order()).starsolo_runs["G1"]["per_cell_rows"] is None

    def test_deep_checks_count_its_rows(self):
        run = _gather(self._order(), starsolo_deep_checks=True).starsolo_runs["G1"]
        assert run["per_cell_rows"] == 7
        assert "report/G1_per_cell_metadata.csv" not in run["texts"]


class TestUnreadable:
    def test_a_listed_stats_file_that_cannot_be_read_is_recorded(self):
        d = _trimmed_order()
        del d.contents[f"{ORDER}G1/processed/starsolo/{RUN_DIR}/star/Log.out"]
        run = _gather(d).starsolo_runs["G1"]
        assert "star/Log.out" in run["unreadable"]
        errors = validate_starsolo_group("G1", run)["errors"]
        assert any("cannot read star/Log.out" in e for e in errors)


class TestManifestMode:
    def _manifest(self, tmp_path, d: Delivery) -> str:
        path = tmp_path / "manifest.tsv"
        path.write_text("".join(f"s3://czi-novogene/{k}\n" for k in d.keys))
        return str(path)

    def _ctx(self, tmp_path, d: Delivery, **kwargs) -> dict:
        return {
            "data_source": "manifest",
            "manifest_path": self._manifest(tmp_path, d),
            "listing_prefix": "",
            **kwargs,
        }

    def test_starsolo_keys_are_routed_out_of_the_cellranger_listing(self, tmp_path):
        d = Delivery()
        d.raw_fastq()
        d.starsolo(
            texts=run_texts()
            | {"star/resolved_run.txt": resolved_run_text(library_id="raw")}
        )
        data = _gather(d, raw_assay="10x", **self._ctx(tmp_path, d))
        assert data.all_proc_files == {}
        # The notebook takes validate_processed from this; with every processed
        # key routed to STARsolo it must still say there is processed output.
        assert data.has_processed is True
        run = data.starsolo_runs["G1"]
        assert run["run_dir"] == RUN_DIR
        # A manifest carries no sizes, so the size checks have nothing to judge.
        assert set(run["files"].values()) == {None}
        assert run["inputs"][fastq()]["read_count"] == 1000
        result = validate_starsolo_group("G1", run)
        assert result["errors"] == []
        assert result["proc_missing"] == []
        assert result["process_extra"] == []

    def test_solo_out_raw_matrices_are_processed_files_not_raw_ones(self, tmp_path):
        """STARsolo's own raw/ matrix folders sit under processed/; only the
        group's raw/ folder is the raw delivery."""
        d = Delivery()
        d.raw_fastq()
        d.starsolo()
        data = _gather(d, raw_assay="10x", **self._ctx(tmp_path, d))
        assert all("/processed/" not in k for k in data.all_raw_files)
        assert len(data.all_raw_files) == 4
        files = data.starsolo_runs["G1"]["files"]
        assert "star/Solo.out/SJ/raw/matrix.mtx.gz" in files

    def test_both_pipelines_in_a_manifest_need_a_choice(self, tmp_path):
        d = Delivery()
        d.starsolo()
        d.cellranger()
        with pytest.raises(ValueError, match="both cellranger/ and starsolo/"):
            _gather(d, raw_assay="10x", **self._ctx(tmp_path, d))

    def test_cellranger_chosen_keeps_only_the_cellranger_keys(self, tmp_path):
        d = Delivery()
        d.starsolo()
        d.cellranger()
        data = _gather(
            d,
            raw_assay="10x",
            **self._ctx(tmp_path, d, processed_pipeline="cellranger"),
        )
        assert data.starsolo_runs == {}
        assert data.all_proc_files == {
            "G1": [f"{ORDER}G1/processed/cellranger/Run_2000-01-10/outs/config.csv"]
        }

    def _starsolo_only(self, tmp_path, *, fastqc_in_run: bool = True):
        d = Delivery()
        d.raw_fastq()
        d.starsolo(
            texts=run_texts()
            | {"star/resolved_run.txt": resolved_run_text(library_id="raw")},
            fastqc_in_run=fastqc_in_run,
        )
        return _gather(d, raw_assay="10x", **self._ctx(tmp_path, d))

    def test_order_level_checks_are_skipped_not_failed(self, tmp_path):
        """A manifest lists neither STARSolo/ nor the sample map; their absence
        from it says nothing about the order."""
        data = self._starsolo_only(tmp_path)
        assert data.starsolo_order == {"available": False}
        results = {
            g: validate_starsolo_group(g, run) for g, run in data.starsolo_runs.items()
        }
        out = validate_starsolo_order(data.starsolo_order, results, data.sample_groups)
        assert out["errors"] == []
        assert [w.split(":")[0] for w in out["warnings"]] == ["REFERENCE PROVENANCE"]
        assert any(
            n.startswith("ORDER-LEVEL STARSOLO CHECKS SKIPPED") for n in out["notes"]
        )
        assert any(n.startswith("REFERENCE:") for n in out["notes"])

    def test_fastqc_beside_raw_is_unknown_not_missing(self, tmp_path):
        """The manifest loader drops the group's fastqc/ folder."""
        data = self._starsolo_only(tmp_path, fastqc_in_run=False)
        run = data.starsolo_runs["G1"]
        assert run["group_fastqc"] is None
        assert validate_starsolo_group("G1", run)["proc_missing"] == []

    def test_an_incomplete_fastqc_set_in_the_run_folder_is_still_missing(
        self, tmp_path
    ):
        data = self._starsolo_only(tmp_path)
        run = data.starsolo_runs["G1"]
        gone = f"fastqc/{fastq(read='R2')[: -len('.fastq.gz')]}_fastqc.zip"
        del run["files"][gone]
        assert validate_starsolo_group("G1", run)["proc_missing"] == [
            {"group": "G1", gone: "Y"}
        ]

    def test_a_cellranger_only_manifest_leaves_the_order_info_empty(self, tmp_path):
        d = Delivery()
        d.cellranger()
        data = _gather(d, raw_assay="10x", **self._ctx(tmp_path, d))
        assert data.starsolo_order == {}
        assert data.has_processed is True


class TestSearchRootListing:
    def test_a_project_root_is_listed_once_for_all_inputs(self):
        """The cache is what keeps a 100-group order from listing the project
        100 times; the listing itself now happens outside the lock."""
        d = Delivery()
        for group in ("G1", "G2", "G3"):
            d.raw_fastq(group, count=600)
            d.raw_fastq(group, order=OTHER_ORDER, wafer="400002", count=400)
            d.starsolo(
                group,
                texts=run_texts(group)
                | {
                    "star/resolved_run.txt": resolved_run_text(
                        group,
                        library_id="raw",
                        r1=[fastq(group), fastq(group, wafer="400002")],
                        r2=[],
                    )
                },
            )
        s3 = d.s3()
        data = gather_qa_data(
            _make_ctx(
                raw_assay="10x",
                proj="proj",
                listing_prefix=ORDER,
                starsolo_input_search_roots=("s3://czi-novogene/proj",),
            ),
            s3,
        )
        for group in ("G1", "G2", "G3"):
            located = data.starsolo_runs[group]["inputs"][fastq(group, wafer="400002")]
            assert located["read_count"] == 400
        project_listings = [c for c in s3.listing_calls if c[1] == "proj/"]
        # Workers may race to the first listing, but never one listing per input.
        assert 1 <= len(project_listings) <= 3
