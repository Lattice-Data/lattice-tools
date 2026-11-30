"""
Structural invariants of qa.ipynb.

Why this module exists
---------------------
The SeaHub cells were originally inserted in the middle of the notebook, between
the "extra raw files" cell and the CellRanger cell. That moved CellRanger
validation from cell index 13 to 17, and a partially-executed run therefore
produced a ``*_errors.txt`` missing every CellRanger finding -- which was
reported as a 10x regression and cost a day to trace back to layout rather than
code.

The fix is that all SeaHub cells form one contiguous block at the very end,
tagged ``seahub``. These tests pin that, so inserting an assay-specific cell in
the middle of the shared pipeline fails loudly instead of silently renumbering
everything after it.

They check cell ORDER and dataflow only. Whether a reordered notebook still runs
end to end is a separate question that only executing it can answer.
"""

from __future__ import annotations

import ast
import json
import os

import pytest

NOTEBOOK_PATH = os.path.join(os.path.dirname(os.path.dirname(__file__)), "qa.ipynb")
SEAHUB_TAG = "seahub"


@pytest.fixture(scope="module")
def notebook():
    with open(NOTEBOOK_PATH) as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def cells(notebook):
    return notebook["cells"]


def _source(cell) -> str:
    return "".join(cell["source"])


def _tags(cell) -> list[str]:
    return cell.get("metadata", {}).get("tags", [])


def _seahub_indices(cells) -> list[int]:
    return [i for i, c in enumerate(cells) if SEAHUB_TAG in _tags(c)]


def _bound_names(source: str) -> set[str]:
    """Every name a cell binds: assignment, loop target, comprehension, import."""
    tree = ast.parse(source)
    names: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            names.add(node.id)
        elif isinstance(node, (ast.Import, ast.ImportFrom)):
            names.update((a.asname or a.name).split(".")[0] for a in node.names)
        elif isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            names.add(node.name)
        elif isinstance(node, ast.arg):
            names.add(node.arg)
    return names


def _loaded_names(source: str) -> set[str]:
    tree = ast.parse(source)
    return {
        node.id
        for node in ast.walk(tree)
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Load)
    }


def _index_of(cells, needle: str) -> int:
    matches = [i for i, c in enumerate(cells) if needle in _source(c)]
    assert len(matches) == 1, (
        f"expected exactly one cell containing {needle!r}, got {matches}"
    )
    return matches[0]


class TestSeahubBlockIsTrailing:
    def test_the_seahub_block_is_non_empty_and_tagged(self, cells):
        assert _seahub_indices(cells), (
            "no cell carries the 'seahub' tag; SeaHub cells must be tagged so "
            "this invariant is checkable"
        )

    def test_the_seahub_block_is_contiguous_and_at_the_end(self, cells):
        indices = _seahub_indices(cells)
        assert indices == list(range(indices[0], len(cells))), (
            f"seahub-tagged cells are at {indices} but the block must run to the "
            f"end of the notebook ({len(cells)} cells). An assay-specific cell in "
            "the middle of the shared pipeline renumbers every cell after it."
        )

    def test_cellranger_and_scale_validation_precede_the_seahub_block(self, cells):
        first_seahub = _seahub_indices(cells)[0]
        cellranger = _index_of(cells, "### Go through cellranger logs")
        scale_first = _index_of(cells, "### Scale cb_tag validation")

        assert cellranger < first_seahub
        assert scale_first < first_seahub

    def test_no_untagged_cell_is_seahub_specific(self, cells):
        """A SeaHub cell that forgot its tag would defeat every test above.

        Five cells legitimately mention SeaHub outside the block: cell 0 imports
        the SeaHub modules for the whole notebook, and the parameter block, the
        processed-validation override, the Q30 skip set and the wafer table's
        discovered_wafers comment each reference the assay. Anything else naming
        SeaHub belongs in the tagged block.
        """
        allowed_untagged = {
            0,
            _index_of(cells, "# Choose data source:"),
            _index_of(cells, "### Gather all raw + processed file listings"),
            _index_of(cells, "### Validate sublibrary Q30"),
            _index_of(cells, "### Wafer-level summary:"),
        }
        offenders = [
            i
            for i, c in enumerate(cells)
            if SEAHUB_TAG not in _tags(c)
            and i not in allowed_untagged
            and "seahub" in _source(c).lower()
        ]
        assert offenders == [], f"untagged SeaHub-specific cells at {offenders}"


class TestSharedPipelineIsIndependentOfTheSeahubBlock:
    def test_no_shared_cell_reads_a_name_bound_only_in_the_seahub_block(self, cells):
        """The dataflow condition that makes the trailing placement legal.

        If a shared cell consumed something only the SeaHub block defines, moving
        the block to the end would break every non-SeaHub run.

        Names the shared cells bind for themselves don't count, however common
        they are in the SeaHub block too -- a loop variable called ``group`` in
        both places is not a dependency. Hence the AST rather than a regex, which
        also stops comments and string literals registering as uses.
        """
        seahub = set(_seahub_indices(cells))
        shared = [
            c
            for i, c in enumerate(cells)
            if i not in seahub and c["cell_type"] == "code"
        ]

        seahub_binds = set()
        for i in seahub:
            if cells[i]["cell_type"] == "code":
                seahub_binds |= _bound_names(_source(cells[i]))
        assert seahub_binds, "the SeaHub block binds no names; the check is vacuous"

        shared_binds: set[str] = set()
        for cell in shared:
            shared_binds |= _bound_names(_source(cell))

        seahub_only = seahub_binds - shared_binds
        offenders = {
            i: sorted(_loaded_names(_source(cells[i])) & seahub_only)
            for i, c in enumerate(cells)
            if i not in seahub
            and c["cell_type"] == "code"
            and _loaded_names(_source(c)) & seahub_only
        }
        assert offenders == {}, f"shared cells depend on SeaHub-only names: {offenders}"

    def test_the_processed_validation_override_stays_in_the_gather_cell(self, cells):
        """``validate_processed = False`` for SeaHub must precede the branches.

        Cells 13-16 branch on validate_processed, so this override cannot move
        into the trailing SeaHub block even though it is SeaHub-specific.
        """
        gather = _index_of(cells, "### Gather all raw + processed file listings")
        source = _source(cells[gather])

        # Quote-agnostic: notebooks are excluded from ruff (pyproject.toml), so
        # their quote style is whatever the author used and must not be asserted.
        assert "raw_assay ==" in source
        assert "seahub_sci" in source
        assert "validate_processed = False" in source
        assert gather < _seahub_indices(cells)[0]


class TestParameterBlock:
    def test_the_untrimmed_search_root_parameter_is_a_list(self, cells):
        """Several roots may be needed, so it cannot be a scalar.

        It replaced ``untrimmed_s3_paths``, which named vendor *orders*: a
        delivery is now located by the wafers inside it, so the operator gives a
        project to search rather than a list of orders to trust.
        """
        params = _source(cells[_index_of(cells, "# Choose data source:")])

        assert "untrimmed_search_roots = []" in params
        assert "untrimmed_search_root =" not in params
        assert "untrimmed_s3_paths" not in params

    def test_sibling_expansion_defaults_on(self, cells):
        """Off, a whole never-trimmed plate reads as a clean upload."""
        params = _source(cells[_index_of(cells, "# Choose data source:")])

        assert "untrimmed_search_siblings = True" in params

    def test_the_seahub_block_gates_on_seahub_active(self, cells):
        """Every SeaHub code cell must self-skip for other assays."""
        for i in _seahub_indices(cells):
            if cells[i]["cell_type"] != "code":
                continue
            assert "seahub_active" in _source(cells[i]), f"cell {i} has no gate"

    def test_gather_cell_truncates_errors_txt_at_run_start(self, cells):
        """A clean run's errors must not survive a later broken one."""
        gather = _source(cells[2])
        assert "with open(f'{output_dir}/{order}_errors.txt', 'w'):" in gather


class TestCellZero:
    def test_every_import_in_the_first_cell_resolves(self, cells):
        """Cell 0 is shared by every assay: an ImportError here kills the notebook.

        Only the import statements are executed -- constructing the boto3 client
        would require AWS configuration that a unit test should not need.
        """
        source = _source(cells[0])
        tree = ast.parse(source)
        imports = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom))]

        assert imports, "cell 0 has no imports; the notebook layout changed"

        module = ast.Module(body=imports, type_ignores=[])
        exec(compile(module, filename="qa.ipynb#cell0", mode="exec"), {})

    def test_the_first_cell_is_imports_only(self, cells):
        """Keeps cell 0 cheap to validate and free of side effects beyond the client."""
        tree = ast.parse(_source(cells[0]))
        non_imports = [
            n for n in tree.body if not isinstance(n, (ast.Import, ast.ImportFrom))
        ]
        assert [type(n).__name__ for n in non_imports] == ["Assign"], (
            "cell 0 should contain imports plus the single s3client assignment"
        )


class TestTheProseDefersToTheDoc:
    """Every SeaHub markdown cell must point at the doc that carries the detail.

    The cells were cut to tables, templates and pointers, on the review's grounds
    that the table summary is what an operator needs inline and the reasoning
    belongs in one place. That only holds while the pointer survives: a later prose
    edit that drops it leaves the reader with a table and nowhere to go, and
    orphans the doc.
    """

    def test_every_seahub_markdown_cell_links_the_doc(self, cells):
        markdown = [
            i for i in _seahub_indices(cells) if cells[i]["cell_type"] == "markdown"
        ]
        assert markdown, "no seahub markdown cells found"

        missing = [i for i in markdown if "SEAHUB_QA.md" not in _source(cells[i])]
        assert missing == [], f"markdown cells with no doc link: {missing}"

    def test_the_seahub_prose_stays_within_its_budget(self, cells):
        """It was 11,151 characters -- 91% of all prose in the notebook.

        A ceiling rather than a ratio, because the rest of the notebook carries
        almost no markdown, so a ratio would pass at almost any size. The number
        is generous against the 6.6k it was cut to; tripping it means the
        reasoning is migrating back out of SEAHUB_QA.md.
        """
        seahub = set(_seahub_indices(cells))
        chars = sum(
            len(_source(c))
            for i, c in enumerate(cells)
            if i in seahub and c["cell_type"] == "markdown"
        )

        assert chars < 8000, f"SeaHub prose is {chars} characters"


class TestTheGatherCellLogsWhatItSkipped:
    """A run that silently skipped a check must not leave a clean error log.

    Several gathering warnings say exactly that -- LISTING TRUNCATED (a folder
    listing that saw at most 1000 entries), METADATA UNREADABLE and TRIM FAIL
    UNREADABLE (a sidecar the pool could not read, so read-count QA did not run
    for that well), EXPERIMENT UNKNOWN. All were printed to the cell and written
    nowhere, so the archived log of such a run was indistinguishable from a clean
    one. Asserted on the cell source because ``_run_section`` runs only the
    SeaHub block, and this is the shared gather cell.
    """

    def test_warnings_are_written_to_the_error_file_not_only_printed(self, cells):
        gather = _source(cells[_index_of(cells, "### Gather all raw + processed")])

        block = gather[gather.index("for msg in data.gathering_warnings:") :]
        head = block[: block.index("for e in data.gathering_errors:")]
        assert "file.write" in head, "warnings are printed but never written"


class TestSequencingType:
    """The Illumina switch must reach every cell whose check is Ultima-only.

    A parameter that is declared but never read is worse than no parameter:
    an operator who sets sequencing_type='Illumina' would be told the delivery
    was validated against Illumina expectations when it was not.
    """

    def test_the_parameter_is_declared_and_defaults_to_ultima(self, cells):
        params = _source(cells[_index_of(cells, "# Choose data source:")])

        assert "sequencing_type = " in params
        assert "Ultima" in params

    def test_the_parameter_reaches_the_run_context(self, cells):
        params = _source(cells[_index_of(cells, "# Choose data source:")])

        # Passed in, so it is validated, and read back off ctx, so the cells
        # below see the normalized value rather than the raw keystrokes.
        assert "sequencing_type=sequencing_type," in params
        assert "sequencing_type = ctx.sequencing_type" in params

    @pytest.mark.parametrize(
        "needle",
        [
            "### Plots distribution of sequencing and trimming fail rates",
            "### Validate sublibrary Q30",
            "### Wafer-level summary:",
        ],
    )
    def test_the_ultima_only_cells_gate_on_it(self, cells, needle):
        """Trimmer stats, Q30 and the wafer table do not exist on Illumina."""
        assert "sequencing_type" in _source(cells[_index_of(cells, needle)])

    def test_the_raw_file_checks_receive_it(self, cells):
        expected = _source(cells[_index_of(cells, "### Checking for expected files")])
        extra = _source(cells[_index_of(cells, "### Extra raw files:")])

        assert "sequencing_type=sequencing_type" in expected
        assert "planned_reads=illumina_planned_reads" in expected
        assert "sequencing_type=sequencing_type" in extra

    def test_the_flowcell_report_shares_the_wafer_summary_cell(self, cells):
        """Deliberate placement, pinned so a later split is a choice.

        The flowcell table is the Illumina counterpart of the wafer table --
        same role, same slot. Giving it a cell of its own would renumber every
        cell below it, which is the failure this module's docstring records.
        """
        wafer_cell = _index_of(cells, "### Wafer-level summary:")

        assert _index_of(cells, "summarize_illumina_flowcells(") == wafer_cell


class TestStarsoloCells:
    """The STARsolo and trimmed cells belong to the shared pipeline: after the
    Cell Ranger and Scale cells they parallel, before the trailing SeaHub block,
    and placed so that neither renumbers the cells before them."""

    def test_the_cells_sit_between_scale_and_seahub(self, cells):
        trimmed = _index_of(cells, "### Trimmed FASTQs (trimmed/)")
        starsolo = _index_of(cells, "### STARsolo outputs:")
        scale_last = _index_of(cells, "### Scale processed files validation")
        assert scale_last < trimmed < starsolo < _seahub_indices(cells)[0]

    def test_cellranger_keeps_its_cell_index(self, cells):
        """Adding STARsolo must not move the Cell Ranger cell (see module doc)."""
        assert _index_of(cells, "### Go through cellranger logs") == 12

    def test_the_parameters_reach_the_run_context(self, cells):
        params = _source(cells[_index_of(cells, "# Choose data source:")])
        for name in (
            "processed_pipeline",
            "read_count_source",
            "starsolo_input_search_roots",
            "starsolo_deep_checks",
        ):
            assert f"{name}={name}" in params, f"{name} is not passed on"
        assert "min_trimmed_pct = MIN_TRIMMED_PCT" in params

    def test_the_gather_cell_unpacks_what_the_cells_read(self, cells):
        gather = _source(cells[_index_of(cells, "### Gather all raw + processed")])
        for name in (
            "starsolo_runs",
            "starsolo_order",
            "trimmed_info",
            "sample_groups",
        ):
            assert f"{name} = data.{name}" in gather

    def test_pipeline_flags_stay_out_of_the_error_log(self, cells):
        """Most groups carry a pipeline warn/fail; they go to their own CSV."""
        source = _source(cells[_index_of(cells, "### STARsolo outputs:")])
        assert "_starsolo_alerts.csv" in source
        assert 'starsolo_alerts.extend(result["alerts"])' in source
        written = [ln for ln in source.splitlines() if "file.write(" in ln]
        assert written and not any("alert" in ln for ln in written)
