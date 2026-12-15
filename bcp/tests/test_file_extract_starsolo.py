"""STARsolo support in file_extract (TOOLS-407): h5 pipeline choice, STARsolo
derived_from, re-sequencing across pipelines, and the trimmed_fastq mode."""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any
from unittest.mock import patch

import pytest

from file_extract.cli import main
from file_extract.constants import (
    FASTQ_COLUMNS,
    SHEET_HELPER_COLUMNS,
    SEQUENCE_FILE_COLUMNS,
    SEQUENCE_FILE_SET_COLUMNS,
)
from file_extract.fastq import extract_fastq
from file_extract.h5 import (
    choose_pipelines,
    extract_h5,
    parse_resolved_run_fastqs,
    pipeline_for_key,
    processed_parent,
    sample_for_key,
    starsolo_run_prefix,
)
from file_extract.models import ListedObject
from file_extract.orders import (
    OrderPrefix,
    resolve_h5s,
    scan_order_folders,
    scope_to_pipelines,
)
from file_extract.trimmed import (
    is_trimmed_fastq,
)
from tests.file_extract_helpers import MockS3Client

BUCKET = "example-bucket"
PROJ = "proj/"
CR_H5 = "sample_filtered_feature_bc_matrix.h5"
SS_H5 = "filtered_feature_bc_matrix.h5"
RUN = "Run_2026-01-01_biohub"


def _cr_h5(order: str, group: str, sample: str = "S1") -> str:
    return (
        f"{PROJ}{order}/{group}/processed/cellranger/Run_2026-01-01/outs/"
        f"per_sample_outs/{sample}/{CR_H5}"
    )


def _ss_run(order: str, group: str, run: str = RUN) -> str:
    return f"{PROJ}{order}/{group}/processed/starsolo/{run}/"


def _ss_h5(order: str, group: str, run: str = RUN, name: str = SS_H5) -> str:
    return f"{_ss_run(order, group, run)}h5/{name}"


def _resolved(r1: list[str], r2: list[str]) -> str:
    return "\n".join(
        [
            "sample=x",
            "merged_star_opts=--soloType CB_UMI_Simple",
            "r1_files=" + ",".join(r1),
            "r2_files=" + ",".join(r2),
            "",
        ]
    )


def _client(keys: list[str], bodies: dict[str, str] | None = None) -> MockS3Client:
    return MockS3Client(
        keys=keys + list(bodies or {}),
        sizes={k: 10 for k in keys},
        crc_by_key={k: "crc==" for k in keys},
        object_bodies={
            **{f"{k}-metadata.json": '{"read_count": 7}' for k in keys},
            **(bodies or {}),
        },
    )


def _run_h5(
    client: MockS3Client,
    argv: list[str],
    tmp_path: Path,
    *,
    uri: str = f"s3://{BUCKET}/{PROJ}ORDER_A",
) -> int:
    with patch("file_extract.cli.boto3.client", return_value=client):
        return main(
            [
                "h5",
                uri,
                "--lab",
                "example-lab",
                "--no-introspect",
                "--no-md5",
                "-o",
                str(tmp_path / "ORDER_A_h5_info.tsv"),
                "-q",
                *argv,
            ]
        )


def _rows(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return {row["s3_uri"]: row for row in csv.DictReader(fh, delimiter="\t")}


def _uri(key: str) -> str:
    return f"s3://{BUCKET}/{key}"


# --- pure helpers ------------------------------------------------------------


def test_pipeline_for_key() -> None:
    assert pipeline_for_key(_ss_h5("O", "G")) == "starsolo"
    assert pipeline_for_key(_cr_h5("O", "G")) == "cellranger"
    # Anything else under processed/ is Cell Ranger, as before.
    assert pipeline_for_key("p/G/processed/outs/x.h5") == "cellranger"
    assert pipeline_for_key("p/G/processed/STARsolo/Run/h5/x.h5") == "starsolo"
    # A file named starsolo directly in processed/ is not a STARsolo folder.
    assert pipeline_for_key("p/G/processed/starsolo") == "cellranger"
    assert pipeline_for_key("p/G/raw/x.fastq.gz") is None


def test_processed_parent_and_run_prefix() -> None:
    assert processed_parent(_ss_h5("O", "G")) == f"{PROJ}O/G"
    assert processed_parent("processed/x.h5") is None
    assert processed_parent("p/raw/x") is None
    assert starsolo_run_prefix(_ss_h5("O", "G")) == _ss_run("O", "G")
    assert starsolo_run_prefix(_cr_h5("O", "G")) is None
    assert starsolo_run_prefix("p/G/processed/starsolo/x.h5") is None


def test_sample_is_the_group_for_starsolo() -> None:
    assert sample_for_key(_ss_h5("O", "GRP_1")) == "GRP_1"
    assert sample_for_key(_cr_h5("O", "GRP_1", "S9")) == "S9"


def test_parse_resolved_run_fastqs() -> None:
    text = _resolved(["a_R1.fastq.gz", " s3://b/x/b_R1.fastq.gz "], ["a_R2.fastq.gz"])
    assert parse_resolved_run_fastqs(text) == [
        "a_R1.fastq.gz",
        "b_R1.fastq.gz",
        "a_R2.fastq.gz",
    ]
    assert parse_resolved_run_fastqs("r1_files=\nr2_files=,") == []


def test_choose_pipelines() -> None:
    present = {"A": {"cellranger"}, "B": {"starsolo"}, "C": {"cellranger", "starsolo"}}
    auto = choose_pipelines(present, None)
    assert auto.chosen == {"A": "cellranger", "B": "starsolo"}
    assert auto.ambiguous == {"C": ("cellranger", "starsolo")}
    picked = choose_pipelines(present, "starsolo")
    assert picked.chosen == {"B": "starsolo", "C": "starsolo"}
    assert picked.missing == ["A"]
    assert not picked.ambiguous


# --- single-order h5 ---------------------------------------------------------


def _starsolo_order() -> tuple[list[str], dict[str, str]]:
    """GRP_1: STARsolo read trimmed/ FASTQs. GRP_2: Cell Ranger only."""
    keys = [
        f"{PROJ}ORDER_A/GRP_1/raw/L1.cram",
        f"{PROJ}ORDER_A/GRP_1/trimmed/L1_S1_L001_R1_001.fastq.gz",
        f"{PROJ}ORDER_A/GRP_1/trimmed/L1_S1_L001_R2_001.fastq.gz",
        _ss_h5("ORDER_A", "GRP_1"),
        _ss_h5("ORDER_A", "GRP_1", name="raw_feature_bc_matrix.h5"),
        f"{_ss_run('ORDER_A', 'GRP_1')}sj/sj_filtered_bc_matrix.h5",
        _cr_h5("ORDER_A", "GRP_2"),
        f"{PROJ}ORDER_A/GRP_2/raw/G2_R1_001.fastq.gz",
        f"{PROJ}ORDER_A/STARSolo/{RUN}/run_summary.csv",
        f"{PROJ}ORDER_A/starsolo_sample_map.csv",
    ]
    bodies = {
        f"{_ss_run('ORDER_A', 'GRP_1')}star/resolved_run.txt": _resolved(
            ["L1_S1_L001_R1_001.fastq.gz"], ["L1_S1_L001_R2_001.fastq.gz"]
        )
    }
    return keys, bodies


def test_single_order_writes_each_groups_own_pipeline(tmp_path: Path) -> None:
    keys, bodies = _starsolo_order()
    assert _run_h5(_client(keys, bodies), [], tmp_path) == 0
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    # Only the default names: no raw or SJ matrix.
    assert set(rows) == {
        _uri(_ss_h5("ORDER_A", "GRP_1")),
        _uri(_cr_h5("ORDER_A", "GRP_2")),
    }
    ss = rows[_uri(_ss_h5("ORDER_A", "GRP_1"))]
    assert ss["pipeline"] == "starsolo"
    assert ss["library"] == ss["sample"] == "GRP_1"
    # The trimmed FASTQs STAR read, not the raw CRAM.
    assert json.loads(ss["derived_from"]) == [
        "example-lab:L1_S1_L001_R1_001.fastq.gz",
        "example-lab:L1_S1_L001_R2_001.fastq.gz",
    ]
    cr = rows[_uri(_cr_h5("ORDER_A", "GRP_2"))]
    assert cr["pipeline"] == "cellranger"
    assert cr["sample"] == "S1"
    assert json.loads(cr["derived_from"]) == ["example-lab:G2_R1_001.fastq.gz"]


def test_target_filename_selects_the_starsolo_raw_matrix(tmp_path: Path) -> None:
    keys, bodies = _starsolo_order()
    argv = ["--pipeline", "starsolo", "--target-filename", "raw_feature_bc_matrix.h5"]
    assert _run_h5(_client(keys, bodies), argv, tmp_path) == 0
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    assert list(rows) == [
        _uri(_ss_h5("ORDER_A", "GRP_1", name="raw_feature_bc_matrix.h5"))
    ]


def _mixed_group() -> tuple[list[str], dict[str, str]]:
    keys = [
        _cr_h5("ORDER_A", "GRP_1"),
        _ss_h5("ORDER_A", "GRP_1"),
        # Cell Ranger count output shares STARsolo's basename.
        f"{PROJ}ORDER_A/GRP_1/processed/cellranger/Run_2026-01-01/outs/{SS_H5}",
        f"{PROJ}ORDER_A/GRP_1/raw/R_R1_001.fastq.gz",
        f"{PROJ}ORDER_A/GRP_1/trimmed/R_S1_L001_R1_001.fastq.gz",
    ]
    bodies = {
        f"{_ss_run('ORDER_A', 'GRP_1')}star/resolved_run.txt": _resolved(
            ["R_S1_L001_R1_001.fastq.gz"], []
        )
    }
    return keys, bodies


def test_mixed_group_without_pipeline_stops_before_any_read(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys, bodies = _mixed_group()
    client = _client(keys, bodies)
    assert _run_h5(client, [], tmp_path) == 1
    err = capsys.readouterr().err
    assert "both Cell Ranger and STARsolo" in err
    assert f"{PROJ}ORDER_A/GRP_1/processed/" in err
    assert "--pipeline" in err
    assert list(tmp_path.iterdir()) == []
    assert client.get_object_calls == []


@pytest.mark.parametrize(
    ("pipeline", "expected_key", "derived"),
    [
        (
            "starsolo",
            _ss_h5("ORDER_A", "GRP_1"),
            ["example-lab:R_S1_L001_R1_001.fastq.gz"],
        ),
        ("cellranger", _cr_h5("ORDER_A", "GRP_1"), ["example-lab:R_R1_001.fastq.gz"]),
    ],
)
def test_mixed_group_with_pipeline_writes_only_that_pipeline(
    pipeline: str, expected_key: str, derived: list[str], tmp_path: Path
) -> None:
    keys, bodies = _mixed_group()
    assert _run_h5(_client(keys, bodies), ["--pipeline", pipeline], tmp_path) == 0
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    assert list(rows) == [_uri(expected_key)]
    assert rows[_uri(expected_key)]["pipeline"] == pipeline
    assert json.loads(rows[_uri(expected_key)]["derived_from"]) == derived


def test_pipeline_flag_warns_about_groups_without_it(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys, bodies = _starsolo_order()
    assert _run_h5(_client(keys, bodies), ["--pipeline", "starsolo"], tmp_path) == 0
    assert "1 GroupID(s) have processed/ output but none from STARsolo" in (
        capsys.readouterr().out
    )
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    assert list(rows) == [_uri(_ss_h5("ORDER_A", "GRP_1"))]


@pytest.mark.parametrize("strict", [False, True])
def test_missing_resolved_run_empties_derived_from_and_fails_strict(
    strict: bool, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys = [_ss_h5("ORDER_A", "GRP_1"), f"{PROJ}ORDER_A/GRP_1/raw/x_R1.fastq.gz"]
    argv = ["--strict"] if strict else []
    assert _run_h5(_client(keys), argv, tmp_path) == (1 if strict else 0)
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    # Never a guess from raw/: STAR may have read trimmed/ FASTQs.
    assert rows[_uri(keys[0])]["derived_from"] == "[]"
    out = capsys.readouterr().out
    assert "star/resolved_run.txt could not be read" in out
    assert "derived_from:" in out


def test_empty_resolved_run_is_a_failure() -> None:
    key = _ss_h5("ORDER_A", "GRP_1")
    client = _client(
        [key],
        {f"{_ss_run('ORDER_A', 'GRP_1')}star/resolved_run.txt": "sample=x\n"},
    )
    summary = extract_h5(
        client,
        BUCKET,
        f"{PROJ}ORDER_A/",
        "/dev/null",
        lab="example-lab",
        do_introspect=False,
        do_md5=False,
        show_progress=False,
    )
    assert summary.has_failures
    assert any("lists no r1_files or r2_files" in w for w in summary.warnings)


def test_star_inputs_from_another_order_are_kept_and_warned(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys = [
        _ss_h5("ORDER_A", "GRP_1"),
        f"{PROJ}ORDER_A/GRP_1/raw/A_R1_001.fastq.gz",
    ]
    bodies = {
        f"{_ss_run('ORDER_A', 'GRP_1')}star/resolved_run.txt": _resolved(
            ["A_R1_001.fastq.gz", "B_R1_001.fastq.gz"], []
        )
    }
    assert _run_h5(_client(keys, bodies), [], tmp_path) == 0
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    assert json.loads(rows[_uri(keys[0])]["derived_from"]) == [
        "example-lab:A_R1_001.fastq.gz",
        "example-lab:B_R1_001.fastq.gz",
    ]
    out = capsys.readouterr().out
    assert "1 FASTQ(s) that STAR read" in out
    assert "B_R1_001.fastq.gz" in out


def test_two_starsolo_runs_in_one_group_warn(tmp_path: Path) -> None:
    keys = [
        _ss_h5("ORDER_A", "GRP_1"),
        _ss_h5("ORDER_A", "GRP_1", run="Run_2026-02-01_biohub"),
    ]
    bodies = {
        f"{_ss_run('ORDER_A', 'GRP_1', run)}star/resolved_run.txt": _resolved(
            ["a.fastq.gz"], []
        )
        for run in (RUN, "Run_2026-02-01_biohub")
    }
    summary = extract_h5(
        _client(keys, bodies),
        BUCKET,
        f"{PROJ}ORDER_A/",
        str(tmp_path / "out.tsv"),
        lab="example-lab",
        do_introspect=False,
        do_md5=False,
        show_progress=False,
    )
    assert summary.total == 2
    assert any("holds 2 STARsolo runs" in w for w in summary.warnings)


def test_metrics_is_cell_ranger_only(tmp_path: Path) -> None:
    keys, bodies = _starsolo_order()
    assert (
        _run_h5(
            _client(keys, bodies), ["--pipeline", "starsolo", "--metrics"], tmp_path
        )
        == 0
    )
    row = _rows(tmp_path / "ORDER_A_h5_info.tsv")[_uri(_ss_h5("ORDER_A", "GRP_1"))]
    assert "Cell Ranger only" in row["metrics_error"]


# --- re-sequencing -----------------------------------------------------------


def _reseq_pair() -> tuple[list[str], dict[str, str]]:
    """GRP_1 is shared: STARsolo in the main order, a Cell Ranger re-run in B.

    STAR pooled the main order's trimmed FASTQs with B's raw FASTQs.
    """
    keys = [
        f"{PROJ}ORDER_A/GRP_1/raw/A1.cram",
        f"{PROJ}ORDER_A/GRP_1/trimmed/A1_S1_L001_R1_001.fastq.gz",
        _ss_h5("ORDER_A", "GRP_1"),
        f"{PROJ}ORDER_A/STARSolo/{RUN}/run_summary.csv",
        f"{PROJ}ORDER_A/pipeline_info/report.html",
        f"{PROJ}ORDER_A/starsolo_sample_map.csv",
        f"{PROJ}ORDER_B/GRP_1/raw/B1_R1_001.fastq.gz",
        _cr_h5("ORDER_B", "GRP_1"),
    ]
    bodies = {
        f"{_ss_run('ORDER_A', 'GRP_1')}star/resolved_run.txt": _resolved(
            ["A1_S1_L001_R1_001.fastq.gz", "B1_R1_001.fastq.gz"], []
        )
    }
    return keys, bodies


RESEQ = ["--resequencing-orders", f"s3://{BUCKET}/{PROJ}ORDER_B"]


def test_reseq_shared_group_with_two_pipelines_needs_pipeline(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys, bodies = _reseq_pair()
    assert _run_h5(_client(keys, bodies), RESEQ, tmp_path) == 1
    err = capsys.readouterr().err
    assert "GroupID GRP_1 (ORDER_A: STARsolo; ORDER_B: Cell Ranger)" in err
    assert list(tmp_path.iterdir()) == []


def test_reseq_pipeline_starsolo_takes_the_main_orders_run(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys, bodies = _reseq_pair()
    assert (
        _run_h5(_client(keys, bodies), [*RESEQ, "--pipeline", "starsolo"], tmp_path)
        == 0
    )
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    assert list(rows) == [_uri(_ss_h5("ORDER_A", "GRP_1"))]
    row = rows[_uri(_ss_h5("ORDER_A", "GRP_1"))]
    assert row["source_order"] == "ORDER_A"
    assert row["pipeline"] == "starsolo"
    # Every FASTQ STAR pooled, from both orders, and no warning: B is searched.
    assert json.loads(row["derived_from"]) == [
        "example-lab:A1_S1_L001_R1_001.fastq.gz",
        "example-lab:B1_R1_001.fastq.gz",
    ]
    out = capsys.readouterr().out
    assert "that STAR read" not in out
    # The root STARSolo/ and pipeline_info/ folders are not GroupIDs.
    assert "STARSolo" not in out
    assert "pipeline_info" not in out


def test_reseq_pipeline_cellranger_takes_the_reseq_orders_run(tmp_path: Path) -> None:
    keys, bodies = _reseq_pair()
    assert (
        _run_h5(_client(keys, bodies), [*RESEQ, "--pipeline", "cellranger"], tmp_path)
        == 0
    )
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    assert list(rows) == [_uri(_cr_h5("ORDER_B", "GRP_1"))]
    row = rows[_uri(_cr_h5("ORDER_B", "GRP_1"))]
    assert row["source_order"] == "ORDER_B"
    # Cell Ranger keeps #392's rule: every order's {GroupID}/raw/ FASTQs.
    assert json.loads(row["derived_from"]) == ["example-lab:B1_R1_001.fastq.gz"]
    assert not (tmp_path / "ORDER_B_h5_info.tsv").exists()


def _order(prefix: str, primary: bool = False) -> OrderPrefix:
    return OrderPrefix(BUCKET, prefix, prefix.strip("/").rsplit("/", 1)[-1], primary)


def _listed(*keys: str) -> list[ListedObject]:
    return [ListedObject(k, 1) for k in keys]


def test_scan_order_folders_skips_order_level_folders() -> None:
    order = _order(f"{PROJ}ORDER_A/", primary=True)
    folders = scan_order_folders(
        order,
        _listed(
            f"{PROJ}ORDER_A/STARSolo/{RUN}/run_summary.csv",
            f"{PROJ}ORDER_A/pipeline_info/x.html",
            f"{PROJ}ORDER_A/starsolo_sample_map.csv",
            _ss_h5("ORDER_A", "GRP_1"),
            _cr_h5("ORDER_A", "GRP_2"),
            f"{PROJ}ORDER_A/GRP_3/raw/x.cram",
        ),
    )
    assert folders.group_ids == {"GRP_1", "GRP_2", "GRP_3"}
    assert folders.processed == {"GRP_1", "GRP_2"}
    assert folders.pipelines == {"GRP_1": {"starsolo"}, "GRP_2": {"cellranger"}}


def test_scope_to_pipelines_keeps_only_the_chosen_pipeline() -> None:
    main_order = _order(f"{PROJ}ORDER_A/", primary=True)
    reseq = _order(f"{PROJ}ORDER_B/")
    mixed = [
        scan_order_folders(main_order, _listed(_ss_h5("ORDER_A", "GRP_1"))),
        scan_order_folders(reseq, _listed(_cr_h5("ORDER_B", "GRP_1"))),
    ]
    starsolo = scope_to_pipelines(mixed, {"GRP_1": "starsolo"})
    assert [f.processed for f in starsolo] == [{"GRP_1"}, set()]
    # --pipeline stands in for a GroupID with no choice; none keeps all.
    assert [f.processed for f in scope_to_pipelines(mixed, {}, "cellranger")] == [
        set(),
        {"GRP_1"},
    ]
    assert [f.processed for f in scope_to_pipelines(mixed, {})] == [
        {"GRP_1"},
        {"GRP_1"},
    ]


def test_resolve_h5s_ignores_the_other_pipelines_processed() -> None:
    # The main order has STARsolo and raw/; the re-sequencing order has only
    # Cell Ranger. With STARsolo chosen, ORDER_B's processed/ is not "unused".
    main_order = _order(f"{PROJ}ORDER_A/", primary=True)
    reseq = _order(f"{PROJ}ORDER_B/")
    main_objs = _listed(
        _ss_h5("ORDER_A", "GRP_1"), f"{PROJ}ORDER_A/GRP_1/raw/A_R1_001.fastq.gz"
    )
    reseq_objs = _listed(_cr_h5("ORDER_B", "GRP_1"))
    folders = [
        scan_order_folders(main_order, main_objs),
        scan_order_folders(reseq, reseq_objs),
    ]
    listings = [(main_order, main_objs[:1]), (reseq, [])]
    unscoped = resolve_h5s(listings, folders, include_new=False)
    assert any("is not used" in e for e in unscoped.errors)
    scoped = resolve_h5s(
        listings, scope_to_pipelines(folders, {"GRP_1": "starsolo"}), include_new=False
    )
    assert scoped.errors == []
    assert scoped.listings[0][1] == main_objs[:1]


# --- trimmed_fastq -----------------------------------------------------------


def test_trimmed_helpers() -> None:
    assert is_trimmed_fastq("o/G/trimmed/x_S1_L001_R1_001.fastq.gz")
    assert not is_trimmed_fastq("o/G/trimmed/fastqc/x_R1_001.fastq.gz")
    assert not is_trimmed_fastq("o/G/raw/x_R1_001.fastq.gz")
    assert not is_trimmed_fastq("o/G/trimmed/x_unmatched_R1_001.fastq.gz")
    assert not is_trimmed_fastq("o/G/trimmed/x_S1_L001_R1_001.csv")


def _trimmed_keys() -> list[str]:
    return [
        f"{PROJ}ORDER_A/GRP_1/raw/L1.cram",
        f"{PROJ}ORDER_A/GRP_1/raw/L1_unmatched.cram",
        f"{PROJ}ORDER_A/GRP_1/trimmed/L1_S1_L001_R1_001.fastq.gz",
        f"{PROJ}ORDER_A/GRP_1/trimmed/L1_S1_L001_R2_001.fastq.gz",
        f"{PROJ}ORDER_A/GRP_1/trimmed/L1_S1_L001_R1_001.csv",
        f"{PROJ}ORDER_A/GRP_2/trimmed/L2_S1_L001_R1_001.fastq.gz",
        f"{PROJ}ORDER_A/GRP_2/raw/OTHER.cram",
        f"{PROJ}ORDER_A/GRP_3/raw/L3_R1_001.fastq.gz",
    ]


def _inline(func: Any):
    def run(*args: Any, **kwargs: Any) -> Any:
        kwargs["inline"] = True
        return func(*args, **kwargs)

    return run


def _run_trimmed(
    client: MockS3Client, argv: list[str], tmp_path: Path, *, out_dir: bool = True
) -> int:
    with (
        patch("file_extract.cli.boto3.client", return_value=client),
        patch("file_extract.cli.extract_fastq", _inline(extract_fastq)),
    ):
        return main(
            [
                "trimmed_fastq",
                f"s3://{BUCKET}/{PROJ}ORDER_A",
                "--lab",
                "/labs/example-lab/",
                "--cro-order",
                "ORDER_A",
                "--is-pilot-order",
                "false",
                "--sequencing-platform",
                "Example Platform",
                "-o",
                str(tmp_path / "ORDER_A_trimmed_fastq_info.tsv"),
                *(["--out-dir", str(tmp_path)] if out_dir else []),
                "-q",
                *argv,
            ]
        )


def _sheet(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def test_trimmed_fastq_writes_sequence_file_rows(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    assert _run_trimmed(_client(_trimmed_keys()), [], tmp_path) == 0
    sheet_path = tmp_path / "ORDER_A_trimmed_SequenceFile.tsv"
    assert sheet_path.read_text().splitlines()[0].split("\t") == SEQUENCE_FILE_COLUMNS
    rows = _sheet(sheet_path)
    assert [r["aliases"] for r in rows] == [
        '["example-lab:L1_S1_L001_R1_001.fastq.gz"]',
        '["example-lab:L1_S1_L001_R2_001.fastq.gz"]',
        '["example-lab:L2_S1_L001_R1_001.fastq.gz"]',
    ]
    # The raw uCRAMs are not wrangled: no derived_from link to them.
    assert all(r["derived_from"] == "" for r in rows)
    assert all(r["file_format"] == "fastq" for r in rows)
    assert all(r["read_count"] == "7" for r in rows)
    assert all(r["crc64nvme_base64"] == "crc==" for r in rows)
    assert all(r["lab"] == "/labs/example-lab/" for r in rows)
    # A SequenceFileSet sheet too, like the fastq mode, named apart from it.
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "ORDER_A_trimmed_SequenceFile.tsv",
        "ORDER_A_trimmed_SequenceFileSet.tsv",
        "ORDER_A_trimmed_fastq_info.tsv",
    ]
    set_path = tmp_path / "ORDER_A_trimmed_SequenceFileSet.tsv"
    assert set_path.read_text().splitlines()[0].split("\t") == SEQUENCE_FILE_SET_COLUMNS
    sets = _sheet(set_path)
    assert [r["aliases"] for r in sets] == [
        '["example-lab:L1_S1_L001"]',
        '["example-lab:L2_S1_L001"]',
    ]
    assert sets[0]["read1"] == "example-lab:L1_S1_L001_R1_001.fastq.gz"
    assert sets[0]["read2"] == "example-lab:L1_S1_L001_R2_001.fastq.gz"
    assert sets[0]["CRO_order"] == "ORDER_A"
    assert sets[0]["sequencing_platform"] == "Example Platform"

    info = (tmp_path / "ORDER_A_trimmed_fastq_info.tsv").read_text().splitlines()
    columns = FASTQ_COLUMNS + SHEET_HELPER_COLUMNS
    assert info[0].split("\t") == columns
    # sample_dir is the GroupID, not "trimmed".
    sample_dir = columns.index("sample_dir")
    assert [line.split("\t")[sample_dir] for line in info[1:]] == [
        "GRP_1",
        "GRP_1",
        "GRP_2",
    ]
    out = capsys.readouterr().out
    assert "derived_from" not in out and ".cram" not in out
    assert "By read: R1=2, R2=1" in out


def test_trimmed_fastq_strict_fails_on_metadata_errors(tmp_path: Path) -> None:
    keys = _trimmed_keys()
    client = _client(keys)
    del client._object_bodies[f"{keys[2]}-metadata.json"]
    assert _run_trimmed(client, ["--strict"], tmp_path) == 1
    rows = _sheet(tmp_path / "ORDER_A_trimmed_SequenceFile.tsv")
    assert rows[0]["read_count"] == ""


def test_trimmed_fastq_with_no_matches_writes_nothing(tmp_path: Path) -> None:
    keys = [f"{PROJ}ORDER_A/GRP_3/raw/L3_R1_001.fastq.gz"]
    assert _run_trimmed(_client(keys), [], tmp_path) == 0
    assert list(tmp_path.iterdir()) == []


def test_trimmed_fastq_sheet_defaults_beside_the_info_tsv(tmp_path: Path) -> None:
    assert _run_trimmed(_client(_trimmed_keys()), [], tmp_path, out_dir=False) == 0
    assert (tmp_path / "ORDER_A_trimmed_SequenceFile.tsv").exists()


def test_trimmed_fastq_refuses_alias_collisions(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys = [
        f"{PROJ}ORDER_A/GRP_1/trimmed/L1_S1_L001_R1_001.fastq.gz",
        f"{PROJ}ORDER_A/GRP_2/trimmed/L1_S1_L001_R1_001.fastq.gz",
    ]
    client = _client(keys)
    assert _run_trimmed(client, [], tmp_path) == 1
    assert "Alias collisions" in capsys.readouterr().err
    assert client.get_object_calls == []


# --- review findings ---------------------------------------------------------


def test_console_folder_marker_is_no_pipeline(tmp_path: Path) -> None:
    keys, bodies = _starsolo_order()
    keys += [f"{PROJ}ORDER_A/GRP_1/processed/", f"{PROJ}ORDER_A/GRP_1/processed/x/"]
    assert pipeline_for_key(f"{PROJ}ORDER_A/GRP_1/processed/x/") is None
    assert _run_h5(_client(keys, bodies), [], tmp_path) == 0
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    assert _uri(_ss_h5("ORDER_A", "GRP_1")) in rows


def test_console_folder_marker_in_reseq_scan() -> None:
    order = _order(f"{PROJ}ORDER_A/", primary=True)
    folders = scan_order_folders(
        order, _listed(f"{PROJ}ORDER_A/GRP_1/processed/", _ss_h5("ORDER_A", "GRP_1"))
    )
    assert folders.pipelines == {"GRP_1": {"starsolo"}}


def test_reseq_pipeline_flag_skips_duplicates_of_the_other_pipeline(
    tmp_path: Path,
) -> None:
    # GRP_2 has Cell Ranger output in both orders, but --pipeline starsolo
    # reads none of it.
    keys, bodies = _reseq_pair()
    keys += [
        _cr_h5("ORDER_A", "GRP_2"),
        _cr_h5("ORDER_B", "GRP_2"),
    ]
    argv = [*RESEQ, "--pipeline", "starsolo"]
    assert _run_h5(_client(keys, bodies), argv, tmp_path) == 0
    rows = _rows(tmp_path / "ORDER_A_h5_info.tsv")
    assert not any(CR_H5 in uri for uri in rows)


def test_left_out_new_group_with_two_pipelines_needs_no_choice(tmp_path: Path) -> None:
    keys, bodies = _reseq_pair()
    keys += [_cr_h5("ORDER_B", "GRP_9"), _ss_h5("ORDER_B", "GRP_9")]
    # GRP_1 still needs a choice; GRP_9 is new and left out by default.
    argv = [*RESEQ, "--pipeline", "starsolo"]
    assert _run_h5(_client(keys, bodies), argv, tmp_path) == 0
    assert _run_h5(_client(keys, bodies), RESEQ, tmp_path) == 1


def test_left_out_new_group_alone_does_not_stop_the_run(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys = [
        _cr_h5("ORDER_A", "GRP_1"),
        f"{PROJ}ORDER_A/GRP_1/raw/A_R1_001.fastq.gz",
        _cr_h5("ORDER_B", "GRP_9"),
        _ss_h5("ORDER_B", "GRP_9"),
    ]
    assert _run_h5(_client(keys), RESEQ, tmp_path) == 0
    assert "both Cell Ranger and STARsolo" not in capsys.readouterr().err
    with_new = [*RESEQ, "--resequencing-contains-new", "true"]
    assert _run_h5(_client(keys), with_new, tmp_path) == 1


def test_reseq_misplaced_processed_is_refused_not_dropped(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    keys, bodies = _reseq_pair()
    keys.append(
        f"{PROJ}ORDER_B/GRP_1/extra/processed/cellranger/R/outs/per_sample_outs/"
        f"S1/{CR_H5}"
    )
    argv = [*RESEQ, "--pipeline", "cellranger"]
    assert _run_h5(_client(keys, bodies), argv, tmp_path) == 1
    assert "not in the 10x layout" in capsys.readouterr().err


def test_trimmed_skips_processed_and_keeps_sample_stems() -> None:
    assert not is_trimmed_fastq(
        "o/G/processed/starsolo/Run/trimmed/L1_S1_L001_R1_001.fastq.gz"
    )
    assert is_trimmed_fastq("o/G/trimmed/Lib_Sample1_S1_L001_R1_001.fastq.gz")
    assert not is_trimmed_fastq("o/G/trimmed/Lib_UNMATCHED_S1_L001_R1_001.fastq.gz")


def test_one_failure_entry_per_h5() -> None:
    key = _ss_h5("ORDER_A", "GRP_1")
    client = _client([key])
    client._crc_by_key.clear()  # the CRC fails too
    summary = extract_h5(
        client,
        BUCKET,
        f"{PROJ}ORDER_A/",
        "/dev/null",
        lab="example-lab",
        do_introspect=False,
        do_md5=False,
        show_progress=False,
    )
    assert [f[0] for f in summary.failures] == [key]
    assert "derived_from:" in summary.failures[0][2]
    assert summary.failures[0][1]


def test_narrow_prefix_does_not_report_every_input_missing() -> None:
    keys, bodies = _starsolo_order()
    summary = extract_h5(
        _client(keys, bodies),
        BUCKET,
        _ss_run("ORDER_A", "GRP_1"),
        "/dev/null",
        lab="example-lab",
        do_introspect=False,
        do_md5=False,
        show_progress=False,
    )
    assert summary.total == 1
    assert not any("that STAR read" in w for w in summary.warnings)


# --- PR review bot findings ---------------------------------------------------


def test_reseq_pipeline_starsolo_passes_strict(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # ORDER_B holds only Cell Ranger output, which --pipeline starsolo leaves
    # out: that is not an empty order, so --strict must not fail.
    keys, bodies = _reseq_pair()
    argv = [*RESEQ, "--pipeline", "starsolo", "--strict"]
    assert _run_h5(_client(keys, bodies), argv, tmp_path) == 0
    out = capsys.readouterr().out
    assert "has only Cell Ranger output, which --pipeline leaves out" in out
    assert "matched no files" not in out


def test_reseq_truly_empty_order_still_fails_strict(tmp_path: Path) -> None:
    keys, bodies = _reseq_pair()
    # FASTQs only for a GroupID new to the main order: not a reads-only
    # top-up, so ORDER_B really matched nothing.
    keys = [k for k in keys if "/ORDER_B/" not in k]
    keys.append(f"{PROJ}ORDER_B/GRP_7/raw/B7_R1_001.fastq.gz")
    argv = [*RESEQ, "--pipeline", "starsolo", "--strict"]
    assert _run_h5(_client(keys, bodies), argv, tmp_path) == 1


def test_starsolo_h5_outside_a_run_folder_is_not_guessed_from_raw() -> None:
    key = f"{PROJ}ORDER_A/GRP_1/processed/starsolo/{SS_H5}"
    raw = f"{PROJ}ORDER_A/GRP_1/raw/A_R1_001.fastq.gz"
    summary = extract_h5(
        _client([key, raw]),
        BUCKET,
        f"{PROJ}ORDER_A/",
        "/dev/null",
        lab="example-lab",
        do_introspect=False,
        do_md5=False,
        show_progress=False,
    )
    assert summary.total == 1
    assert [f[0] for f in summary.failures] == [key]
    assert any("directly in processed/starsolo/" in w for w in summary.warnings)


def test_resolved_run_space_separated_values_are_split() -> None:
    text = "r1_files=a_R1.fastq.gz b_R1.fastq.gz\nr2_files=a_R2.fastq.gz, b_R2.fastq.gz"
    assert parse_resolved_run_fastqs(text) == [
        "a_R1.fastq.gz",
        "b_R1.fastq.gz",
        "a_R2.fastq.gz",
        "b_R2.fastq.gz",
    ]


def test_reseq_order_with_chosen_pipeline_but_no_h5_still_fails_strict(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # ORDER_B has an incomplete STARsolo run (no h5) for new GRP_5, plus Cell
    # Ranger output: it is empty for --pipeline starsolo, not "other only".
    # ORDER_B's raw/ FASTQs for shared GRP_1 would make it a reads-only
    # top-up, which is never empty; drop them.
    keys, bodies = _reseq_pair()
    keys = [k for k in keys if k != f"{PROJ}ORDER_B/GRP_1/raw/B1_R1_001.fastq.gz"]
    keys.append(f"{_ss_run('ORDER_B', 'GRP_5')}star/Log.out")
    argv = [*RESEQ, "--pipeline", "starsolo", "--strict"]
    assert _run_h5(_client(keys, bodies), argv, tmp_path) == 1
    out = capsys.readouterr().out
    assert "matched no files" in out
    assert "has only Cell Ranger output" not in out


def test_cellranger_count_sample_is_the_group_id(tmp_path: Path) -> None:
    # Not multiplexed: no per_sample_outs/, one sample per GroupID folder.
    count = f"{PROJ}ORDER_A/GRP_4/processed/cellranger/R/outs/{CR_H5}"
    multi = _cr_h5("ORDER_A", "GRP_2")
    out = tmp_path / "count.tsv"
    extract_h5(
        _client([count, multi]),
        BUCKET,
        f"{PROJ}ORDER_A/",
        str(out),
        lab="example-lab",
        do_introspect=False,
        do_md5=False,
        show_progress=False,
    )
    rows = _rows(out)
    assert rows[_uri(count)]["sample"] == rows[_uri(count)]["library"] == "GRP_4"
    assert rows[_uri(multi)]["sample"] == "S1"
