"""Tests for bcp.sci_hash_names. All names, oligos and paths are made up."""

from __future__ import annotations

import io
from collections import Counter
from pathlib import Path

import pytest

from sci_hash_names import cli
from sci_hash_names.core import (
    NO_HASH_TABLE_NOTE,
    check_against_s3,
    find_repeats,
    load_experiment,
    resolve,
)
from sci_hash_names.hash_sheets import HashSheetError, parse_hash_sheet
from sci_hash_names.metadata import (
    MetadataSheetError,
    fetch_sheet_csv,
    find_bbi_defects,
    parse_metadata_csv,
)
from sci_hash_names.names import dot_name, has_non_ascii
from sci_hash_names.s3io import count_csv_column, describe_s3_error, is_token_problem

ROOT = "s3://bucket/labalpha-seahub-bcp"


class FakeStore:
    """In-memory stand-in for S3Store: uri -> text."""

    def __init__(self, objects: dict[str, str]):
        self.objects = objects

    def list_uris(self, prefix_uri):
        return sorted(u for u in self.objects if u.startswith(prefix_uri))

    def read_text(self, uri):
        return self.objects[uri]

    def count_column(self, uri, column):
        return count_csv_column(io.StringIO(self.objects[uri]), column, uri)


def name_file(exp, lib, ps, names):
    uri = f"{ROOT}/{exp}/processed/{lib}/Run_1/analyze_out/{ps}-001/{ps}-001.hashumis/{ps}-001.hashumis_hashes.txt"
    return {uri: "".join(f"{n}\n" for n in names)}


def hash_table(exp, lib, ps, cells):
    uri = f"{ROOT}/{exp}/processed/{lib}/Run_1/analyze_out/{ps}-001/{ps}-001_hash_table.raw.csv"
    body = "cell,hash_umis,top_oligo,best_hash_umi\n" + "".join(
        f"C{i},9,{n},1.5\n" for i, n in enumerate(cells)
    )
    return {uri: body}


def bbi_experiment():
    """Lab that names hashes after treatments; pseudosample is the BBI_ID."""
    objects = {
        f"{ROOT}/EXPB/processing_resources/hash_samplesheet-RNA3-000-25.0001": (
            "DrugX_1.0h_24h.1\tAAAA\t1\r\nTGF-β1.0h_24h.2\tCCCC\t1\r\n"
        ),
        f"{ROOT}/EXPB/processing_resources/hash_samplesheet-RNA3-000-25.0002": (
            "2DG.0h_120h.1\tAAAA\t1\r\nIWP-2.48h\tCCCC\t1"
        ),
    }
    objects |= name_file(
        "EXPB", "L1", "25.0001", ["DrugX.1.0h.24h.1", "TGF.β1.0h.24h.2"]
    )
    objects |= name_file("EXPB", "L1", "25.0002", ["2DG.0h.120h.1", "IWP.2.48h"])
    objects |= hash_table(
        "EXPB", "L1", "25.0001", ["DrugX.1.0h.24h.1"] * 3 + ["TGF.β1.0h.24h.2"]
    )
    objects |= hash_table("EXPB", "L2", "25.0001", ["DrugX.1.0h.24h.1"] * 2)
    objects |= hash_table("EXPB", "L1", "25.0002", ["2DG.0h.120h.1", "IWP.2.48h"])
    return objects


BBI_SHEET = (
    "notes,,,\n"
    "sample_name,nuclear_hash_oligo,BBI_ID,other\n"
    "#comment,,,\n"
    "Example_Day7,ZZZZ,99.0001,x\n"
    "EXPB_P01_A1_Bl1,AAAA,25.0001,x\n"
    "EXPB_P01_B1_Bl1,CCCC,25.0001,x\n"
    "EXPB_P01_A1_Bl2,AAAA,25.0002,x\n"
    "EXPB_P01_B1_Bl2,CCCC,25.0002,x\n"
)


def bbi_rows(text=BBI_SHEET):
    return parse_metadata_csv(
        text, sheet="sheet1", example_sample_names=frozenset({"Example_Day7"})
    )


# --- dot rule ---------------------------------------------------------------


@pytest.mark.parametrize(
    "name,expected",
    [
        ("EXPA_P01_A1_Bl1", "EXPA.P01.A1.Bl1"),
        ("17β-estradiol.0h_120h.1", "17β.estradiol.0h.120h.1"),
        ("TNF-α", "TNF.α"),
        ("2DG.0h_120h.1", "2DG.0h.120h.1"),
        ("IWP-2", "IWP.2"),
        ("IWP_2", "IWP.2"),
        ("a b/c", "a.b.c"),
    ],
)
def test_dot_name(name, expected):
    assert dot_name(name) == expected


def test_has_non_ascii():
    assert has_non_ascii("TGF.β1")
    assert not has_non_ascii("TGF.beta1")


# --- hash sample sheets -----------------------------------------------------


def test_parse_handles_crlf_mixed_endings_and_both_shapes():
    lines = parse_hash_sheet(
        "n1\tAAAA\t1\r\nn2\tCCCC\t1\n\nPS\tn3\tGGGG\t1", source="f"
    )
    assert [(ln.line_no, ln.first_column, ln.name, ln.oligo) for ln in lines] == [
        (1, None, "n1", "AAAA"),
        (2, None, "n2", "CCCC"),
        (4, "PS", "n3", "GGGG"),
    ]


def test_parse_rejects_other_column_counts():
    with pytest.raises(HashSheetError, match="line 1"):
        parse_hash_sheet("only two\tAAAA", source="f")


def test_three_column_sheet_needs_a_pseudosample_when_there_are_several():
    objects = {
        f"{ROOT}/EXPA/processed/L1/Run_1/hash_sample_sheet_1.txt": "n\tAAAA\t1\n"
    }
    objects |= name_file("EXPA", "L1", "Bl1", ["n"])
    objects |= name_file("EXPA", "L1", "Bl2", ["n"])
    with pytest.raises(HashSheetError, match="does not end with a pseudosample"):
        load_experiment(FakeStore(objects), f"{ROOT}/EXPA/")


def test_identical_copies_are_set_aside_not_called_duplicates():
    sheet = "EXPA_P01_A1_Bl1\tAAAA\t1\r\n"
    objects = {
        f"{ROOT}/EXPA/processed/{lib}/Run_1/hash_sample_sheet_1.txt": sheet
        for lib in ("L1", "L2", "L3")
    }
    objects |= name_file("EXPA", "L1", "Bl1", ["EXPA.P01.A1.Bl1"])
    exp = load_experiment(FakeStore(objects), f"{ROOT}/EXPA/")
    assert len(exp.lines) == 1
    assert len(exp.copies) == 2
    assert find_repeats([exp]) == []


def block_experiment_with_two_shapes(second_name="EXPA_P01_A1_Bl1"):
    objects = {
        f"{ROOT}/EXPA/processed/L1/Run_1/analyze_out/hash_sample_sheet_1.txt": (
            "EXPA_Bl1\tEXPA_P01_A1_Bl1\tAAAA\t1\nEXPA_Bl2\tEXPA_P01_A1_Bl2\tAAAA\t1\n"
        ),
        f"{ROOT}/EXPA/processed/L1/Run_1/analyze_out/Bl1-001/hash_sample_sheet_1_Bl1.txt": (
            f"{second_name}\tAAAA\t1\n"
        ),
    }
    objects |= name_file("EXPA", "L1", "Bl1", ["EXPA.P01.A1.Bl1"])
    objects |= name_file("EXPA", "L1", "Bl2", ["EXPA.P01.A1.Bl2"])
    return objects


@pytest.mark.parametrize("second,agree", [("EXPA_P01_A1_Bl1", True), ("OTHER", False)])
def test_whole_experiment_and_per_block_sheets_repeat_each_oligo(second, agree):
    exp = load_experiment(
        FakeStore(block_experiment_with_two_shapes(second)), f"{ROOT}/EXPA/"
    )
    (dup,) = find_repeats([exp])
    assert {dup.first.columns, dup.other.columns} == {3, 4}
    assert dup.first.pseudosample == "Bl1" and dup.first.oligo == "AAAA"
    assert dup.names_agree is agree
    assert dup.is_duplicate is not agree


# --- metadata sheet ---------------------------------------------------------


def test_metadata_rows_skip_header_notes_comments_and_examples():
    rows = bbi_rows()
    assert [r.sample_name for r in rows][0] == "EXPB_P01_A1_Bl1"
    assert [r.row_no for r in rows] == [5, 6, 7, 8]
    assert rows[0].bbi_id == "25.0001" and rows[0].block == "Bl1"


def test_metadata_needs_the_oligo_column():
    with pytest.raises(MetadataSheetError, match="nuclear_hash_oligo"):
        parse_metadata_csv("sample_name,BBI_ID\nx,1\n", sheet="s")


def test_bbi_defects_are_listed_with_a_guess_and_never_repaired():
    rows = bbi_rows(
        BBI_SHEET.replace("EXPB_P01_A1_Bl2,AAAA,25.0002", "EXPB_P01_A1_Bl2,AAAA,25.015")
    )
    (defect,) = find_bbi_defects(rows)
    assert (defect.row_no, defect.value_as_written, defect.likely_intended_guess) == (
        7,
        "25.015",
        "25.0150",
    )
    assert rows[2].bbi_id == "25.015"  # as written
    exp = load_experiment(FakeStore(bbi_experiment()), f"{ROOT}/EXPB/")
    _, unresolved = resolve(rows, [exp])
    assert [u.row.sample_name for u in unresolved] == ["EXPB_P01_A1_Bl2"]


def test_sign_in_page_is_reported_as_not_readable():
    class Resp:
        headers = {"Content-Type": "text/html; charset=utf-8"}

        def read(self):
            return b"<html>"

        def __enter__(self):
            return self

        def __exit__(self, *a):
            return False

    with pytest.raises(MetadataSheetError, match="not readable by link"):
        fetch_sheet_csv(
            "https://docs.google.com/spreadsheets/d/abc123/edit",
            opener=lambda req: Resp(),
        )


# --- lookup and checks ------------------------------------------------------


def test_same_oligo_gives_a_different_name_per_pseudosample():
    exp = load_experiment(FakeStore(bbi_experiment()), f"{ROOT}/EXPB/")
    resolved, unresolved = resolve(bbi_rows(), [exp])
    assert unresolved == []
    assert [(r.row.sample_name, r.identifier) for r in resolved] == [
        ("EXPB_P01_A1_Bl1", "DrugX.1.0h.24h.1"),
        ("EXPB_P01_B1_Bl1", "TGF.β1.0h.24h.2"),
        ("EXPB_P01_A1_Bl2", "2DG.0h.120h.1"),
        ("EXPB_P01_B1_Bl2", "IWP.2.48h"),
    ]


def test_row_with_unknown_oligo_is_unresolved():
    exp = load_experiment(FakeStore(bbi_experiment()), f"{ROOT}/EXPB/")
    rows = bbi_rows(BBI_SHEET.replace("EXPB_P01_B1_Bl2,CCCC", "EXPB_P01_B1_Bl2,TTTT"))
    _, unresolved = resolve(rows, [exp])
    assert len(unresolved) == 1 and "TTTT" in unresolved[0].reason


def test_two_rows_on_one_line_are_unresolved():
    exp = load_experiment(FakeStore(bbi_experiment()), f"{ROOT}/EXPB/")
    rows = bbi_rows(BBI_SHEET + "EXPB_P02_A1_Bl1,AAAA,25.0001,x\n")
    resolved, unresolved = resolve(rows, [exp])
    assert {u.row.sample_name for u in unresolved} == {
        "EXPB_P01_A1_Bl1",
        "EXPB_P02_A1_Bl1",
    }
    assert len(resolved) == 3


def test_checks_pass_and_cells_are_summed_over_libraries():
    store = FakeStore(bbi_experiment())
    exp = load_experiment(store, f"{ROOT}/EXPB/")
    resolved, _ = resolve(bbi_rows(), [exp])
    checked = check_against_s3(store, resolved, [exp])
    assert checked.leftovers == []
    assert checked.identifier_totals == {"EXPB": 4}
    assert checked.cells[("EXPB", "25.0001")] == Counter(
        {"DrugX.1.0h.24h.1": 5, "TGF.β1.0h.24h.2": 1}
    )


def test_leftovers_are_reported_on_both_sides():
    objects = bbi_experiment()
    key = next(u for u in objects if u.endswith("25.0002-001.hashumis_hashes.txt"))
    objects[key] = "2DG.0h.120h.1\nNOBODY\n"
    store = FakeStore(objects)
    exp = load_experiment(store, f"{ROOT}/EXPB/")
    resolved, _ = resolve(bbi_rows(), [exp])
    sides = {
        (x.side, x.name)
        for x in check_against_s3(store, resolved, [exp], count_cells=False).leftovers
    }
    assert sides == {
        ("calculated, not in the hash matrix names", "IWP.2.48h"),
        ("in the hash matrix names, not calculated", "NOBODY"),
    }


# --- command line -----------------------------------------------------------


def run_cli(tmp_path: Path, store, sheet_text, *extra):
    args = cli.build_parser().parse_args(
        [
            "--sheet",
            "link",
            "--out",
            str(tmp_path),
            "--example-sample-name",
            "Example_Day7",
            *extra,
        ]
    )
    said: list[str] = []
    code = cli.run(args, store=store, fetch=lambda link: sheet_text, say=said.append)
    return code, said


def read(tmp_path, name):
    lines = (tmp_path / name).read_text(encoding="utf-8").splitlines()
    return [line.split("\t") for line in lines]


def test_cli_writes_mapping_and_review_in_utf8(tmp_path):
    code, _ = run_cli(
        tmp_path,
        FakeStore(bbi_experiment()),
        BBI_SHEET,
        "--experiment",
        f"{ROOT}/EXPB/",
        "--expect",
        "EXPB=4",
    )
    assert code == cli.EXIT_OK
    assert read(tmp_path, "mapping.sheet1.tsv")[1:3] == [
        ["EXPB_P01_A1_Bl1", "DrugX.1.0h.24h.1"],
        ["EXPB_P01_B1_Bl1", "TGF.β1.0h.24h.2"],
    ]
    review = read(tmp_path, "review.EXPB.tsv")
    assert review[1] == [
        "EXPB_P01_A1_Bl1",
        "25.0001",
        "AAAA",
        "DrugX.1.0h.24h.1",
        "5",
        "",
        "",
    ]
    assert review[2][3:] == ["TGF.β1.0h.24h.2", "1", "", "non-ASCII"]
    assert "β".encode("utf-8") in (tmp_path / "review.EXPB.tsv").read_bytes()


def test_cli_wrong_expected_number_fails(tmp_path):
    code, said = run_cli(
        tmp_path,
        FakeStore(bbi_experiment()),
        BBI_SHEET,
        "--experiment",
        f"{ROOT}/EXPB/",
        "--expect",
        "EXPB=5",
    )
    assert code == cli.EXIT_CHECK_FAILED
    assert any("MISMATCH" in line for line in said)


TWO_BLOCK_SHEET = (
    "sample_name,nuclear_hash_oligo\nEXPA_P01_A1_Bl1,AAAA\nEXPA_P01_A1_Bl2,AAAA\n"
)


def test_cli_same_name_in_two_files_is_listed_and_the_run_continues(tmp_path):
    code, _ = run_cli(
        tmp_path,
        FakeStore(block_experiment_with_two_shapes()),
        TWO_BLOCK_SHEET,
        "--experiment",
        f"{ROOT}/EXPA/",
        "--expect",
        "EXPA=2",
    )
    assert code == cli.EXIT_OK
    assert read(tmp_path, "mapping.sheet1.tsv")[1] == [
        "EXPA_P01_A1_Bl1",
        "EXPA.P01.A1.Bl1",
    ]
    rep = read(tmp_path, "repeated_lines.tsv")
    assert len(rep) == 2 and rep[1][4] == "1" and rep[1][7] == "1"
    assert rep[1][9:] == ["yes", "same name in two files"]


def test_cli_aborts_when_two_files_give_different_names(tmp_path):
    code, _ = run_cli(
        tmp_path,
        FakeStore(block_experiment_with_two_shapes("OTHER")),
        TWO_BLOCK_SHEET,
        "--experiment",
        f"{ROOT}/EXPA/",
    )
    assert code == cli.EXIT_DUPLICATES
    assert not (tmp_path / "mapping.sheet1.tsv").exists()
    assert read(tmp_path, "repeated_lines.tsv")[1][9:] == [
        "no",
        "DUPLICATE: different names",
    ]


def test_cli_aborts_when_an_oligo_is_twice_in_one_file_even_with_one_name(tmp_path):
    objects = {
        f"{ROOT}/EXPA/processed/L1/Run_1/hash_sample_sheet_1.txt": (
            "EXPA_P01_A1_Bl1\tAAAA\t1\nEXPA_P01_A1_Bl1\tAAAA\t1\n"
        )
    }
    objects |= name_file("EXPA", "L1", "Bl1", ["EXPA.P01.A1.Bl1"])
    code, _ = run_cli(
        tmp_path,
        FakeStore(objects),
        "sample_name,nuclear_hash_oligo\nEXPA_P01_A1_Bl1,AAAA\n",
        "--experiment",
        f"{ROOT}/EXPA/",
    )
    assert code == cli.EXIT_DUPLICATES
    assert read(tmp_path, "repeated_lines.tsv")[1][9:] == [
        "yes",
        "DUPLICATE: twice in one file",
    ]


def test_cli_no_hash_table_leaves_count_empty_with_note(tmp_path):
    objects = {
        f"{ROOT}/EXPA/processed/L1/Run_1/hash_sample_sheet_1.txt": "EXPA_P01_A1_Bl1\tAAAA\t1\n"
    }
    objects |= name_file("EXPA", "L1", "Bl1", ["EXPA.P01.A1.Bl1"])
    sheet = "sample_name,nuclear_hash_oligo\nEXPA_P01_A1_Bl1,AAAA\n"
    code, _ = run_cli(
        tmp_path,
        FakeStore(objects),
        sheet,
        "--experiment",
        f"{ROOT}/EXPA/",
        "--compare-to-sample-name",
    )
    assert code == cli.EXIT_OK
    assert read(tmp_path, "review.EXPA.tsv")[1] == [
        "EXPA_P01_A1_Bl1",
        "Bl1",
        "AAAA",
        "EXPA.P01.A1.Bl1",
        "",
        NO_HASH_TABLE_NOTE,
        "",
        "yes",
    ]


def test_cli_aborts_on_unresolved_rows(tmp_path):
    sheet = BBI_SHEET.replace("EXPB_P01_B1_Bl2,CCCC", "EXPB_P01_B1_Bl2,TTTT")
    code, _ = run_cli(
        tmp_path, FakeStore(bbi_experiment()), sheet, "--experiment", f"{ROOT}/EXPB/"
    )
    assert code == cli.EXIT_UNRESOLVED
    assert not (tmp_path / "mapping.sheet1.tsv").exists()
    assert read(tmp_path, "unresolved_rows.tsv")[1][2] == "EXPB_P01_B1_Bl2"


# --- sheets that hold two experiments, and the pseudosample column ----------


def two_block_experiments():
    objects = {}
    for exp in ("EXPA", "EXPC"):
        objects[f"{ROOT}/{exp}/processed/L1/Run_1/hash_sample_sheet_1.txt"] = (
            f"{exp}_P01_A1_Bl1\tAAAA\t1\n"
        )
        objects |= name_file(exp, "L1", "Bl1", [f"{exp}.P01.A1.Bl1"])
    return objects


TWO_EXPERIMENT_SHEET = (
    "property,sample_name,experiment_name,nuclear_hash_oligo,pseudosample\n"
    "#example,Example_Day7,X,ZZZZ,Bl1\n"
    ",EXPA_P01_A1_Bl1,EXPA_x,AAAA,bl1\n"
    ",EXPC_P01_A1_Bl1,EXPC_x,AAAA,bl1\n"
)


def test_experiment_name_keeps_two_experiments_apart(tmp_path):
    code, _ = run_cli(
        tmp_path,
        FakeStore(two_block_experiments()),
        TWO_EXPERIMENT_SHEET,
        "--experiment",
        f"EXPA_x={ROOT}/EXPA/",
        "--experiment",
        f"EXPC_x={ROOT}/EXPC/",
    )
    assert code == cli.EXIT_OK
    assert read(tmp_path, "mapping.sheet1.tsv")[1:] == [
        ["EXPA_P01_A1_Bl1", "EXPA.P01.A1.Bl1"],
        ["EXPC_P01_A1_Bl1", "EXPC.P01.A1.Bl1"],
    ]


def test_rows_of_an_experiment_not_given_are_left_out_with_empty_identifier(tmp_path):
    code, said = run_cli(
        tmp_path,
        FakeStore(two_block_experiments()),
        TWO_EXPERIMENT_SHEET,
        "--experiment",
        f"EXPA_x={ROOT}/EXPA/",
    )
    assert code == cli.EXIT_OK
    assert any("1 sample rows left out" in line for line in said)
    assert read(tmp_path, "mapping.sheet1.tsv")[2] == ["EXPC_P01_A1_Bl1", ""]


def test_without_experiment_name_two_block_experiments_cannot_be_told_apart(tmp_path):
    code, _ = run_cli(
        tmp_path,
        FakeStore(two_block_experiments()),
        TWO_EXPERIMENT_SHEET,
        "--experiment",
        f"{ROOT}/EXPA/",
        "--experiment",
        f"{ROOT}/EXPC/",
    )
    assert code == cli.EXIT_UNRESOLVED


def test_pseudosample_column_is_used_as_written_and_checked_for_lost_zeros():
    sheet = (
        "sample_name,nuclear_hash_oligo,pseudosample\n"
        "EXPB_P01_A1_Bl9,AAAA,25.0001\n"
        "EXPB_P01_A1_Bl8,AAAA,25.002\n"
    )
    rows = parse_metadata_csv(sheet, sheet="s")
    exp = load_experiment(FakeStore(bbi_experiment()), f"{ROOT}/EXPB/")
    resolved, unresolved = resolve(rows, [exp])
    assert [r.identifier for r in resolved] == ["DrugX.1.0h.24h.1"]
    assert [u.row.pseudosample for u in unresolved] == ["25.002"]
    (defect,) = find_bbi_defects(rows)
    assert (defect.column, defect.likely_intended_guess) == ("pseudosample", "25.0020")


# --- review findings on the pull request ------------------------------------


def test_no_cell_counts_does_not_claim_the_hash_table_is_missing(tmp_path):
    code, _ = run_cli(
        tmp_path,
        FakeStore(bbi_experiment()),
        BBI_SHEET,
        "--experiment",
        f"{ROOT}/EXPB/",
        "--no-cell-counts",
    )
    assert code == cli.EXIT_OK
    review = read(tmp_path, "review.EXPB.tsv")
    assert {tuple(row[4:6]) for row in review[1:]} == {("", "cell counts not read")}


def test_aborted_run_removes_the_outputs_of_an_earlier_run(tmp_path):
    store = FakeStore(bbi_experiment())
    (tmp_path / "notes.txt").write_text("mine", encoding="utf-8")
    code, _ = run_cli(tmp_path, store, BBI_SHEET, "--experiment", f"{ROOT}/EXPB/")
    assert code == cli.EXIT_OK and (tmp_path / "mapping.sheet1.tsv").exists()
    broken = BBI_SHEET.replace("EXPB_P01_B1_Bl2,CCCC", "EXPB_P01_B1_Bl2,TTTT")
    code, said = run_cli(tmp_path, store, broken, "--experiment", f"{ROOT}/EXPB/")
    assert code == cli.EXIT_UNRESOLVED
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "bbi_id_defects.tsv",
        "hash_sheet_copies.tsv",
        "notes.txt",
        "repeated_lines.tsv",
        "unresolved_rows.tsv",
    ]
    assert any("Removed" in line for line in said)


class FakeClientError(Exception):
    def __init__(self, code, message):
        super().__init__(message)
        self.response = {"Error": {"Code": code, "Message": message}}


def test_permission_error_on_an_sso_role_is_not_called_an_expired_token():
    denied = FakeClientError(
        "AccessDenied",
        "User: arn:aws:sts::000000000000:assumed-role/AWSReservedSSO_Reader_abc/me "
        "is not authorized to perform: s3:ListBucket",
    )
    assert not is_token_problem(denied)
    message = describe_s3_error(denied, "biohub")
    assert "expired" not in message and "aws sso login" not in message
    assert "not authorized to perform: s3:ListBucket" in message


def test_expired_token_gets_the_login_hint_and_keeps_the_original_text():
    expired = FakeClientError("ExpiredToken", "The provided token has expired.")
    UnauthorizedSSOTokenError = type("UnauthorizedSSOTokenError", (Exception,), {})
    for exc in (expired, UnauthorizedSSOTokenError("refresh failed")):
        message = describe_s3_error(exc, "biohub")
        assert "aws sso login --profile lattice" in message
        assert str(exc) in message


def test_two_names_with_the_same_identifier_are_unresolved():
    objects = {
        f"{ROOT}/EXPA/processed/L1/Run_1/hash_sample_sheet_1.txt": (
            "IWP-2\tAAAA\t1\nIWP_2\tCCCC\t1\nOther\tGGGG\t1\n"
        )
    }
    objects |= name_file("EXPA", "L1", "Bl1", ["IWP.2", "Other"])
    exp = load_experiment(FakeStore(objects), f"{ROOT}/EXPA/")
    assert find_repeats([exp]) == []
    rows = parse_metadata_csv(
        "sample_name,nuclear_hash_oligo\nS_A1_Bl1,AAAA\nS_B1_Bl1,CCCC\nS_C1_Bl1,GGGG\n",
        sheet="s",
    )
    resolved, unresolved = resolve(rows, [exp])
    assert [r.identifier for r in resolved] == ["Other"]
    assert {u.row.sample_name for u in unresolved} == {"S_A1_Bl1", "S_B1_Bl1"}
    assert all("share identifier 'IWP.2'" in u.reason for u in unresolved)


def test_experiments_that_disagree_on_a_name_leave_the_row_unresolved():
    objects = {}
    for exp, name in (("EXPB", "DrugX_1"), ("EXPD", "DrugY_1")):
        objects[
            f"{ROOT}/{exp}/processing_resources/hash_samplesheet-RNA3-000-25.0009"
        ] = f"{name}\tAAAA\t1\n"
        objects |= name_file(exp, "L1", "25.0009", [name.replace("_", ".")])
    store = FakeStore(objects)
    experiments = [load_experiment(store, f"{ROOT}/{e}/") for e in ("EXPB", "EXPD")]
    rows = parse_metadata_csv(
        "sample_name,nuclear_hash_oligo,BBI_ID\nS_A1_Bl1,AAAA,25.0009\n", sheet="s"
    )
    resolved, unresolved = resolve(rows, experiments)
    assert resolved == []
    (problem,) = unresolved
    assert "experiments disagree on the name" in problem.reason
    assert "EXPB DrugX.1" in problem.reason and "EXPD DrugY.1" in problem.reason
