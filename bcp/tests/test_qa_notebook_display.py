"""
Tables in qa.ipynb must reach the executed report (TOOLS-405).

Jupyter shows only the value of a cell's last top-level expression. A bare
``df`` inside an ``if`` block is evaluated and thrown away, so the report shows
the "Table of missing items" warning with nothing under it. Tables built inside
a block must go through ``display()``.
"""

from __future__ import annotations

import ast
import json
import os

import pytest

NOTEBOOK_PATH = os.path.join(os.path.dirname(os.path.dirname(__file__)), "qa.ipynb")

# Expression statements that are fine anywhere: calls (display(), print(), ...),
# docstrings and other constants, and awaits.
_ALLOWED_EXPR_VALUES = (ast.Call, ast.Constant, ast.Await)

# Calls are allowed because most are run for their effect (print, to_csv, ...).
# These pandas methods only return a view of the table, so a bare call to one
# inside a block is the same mistake as a bare ``df``.
_VIEW_ONLY_METHODS = frozenset(
    {"head", "tail", "sample", "describe", "value_counts", "to_frame", "style"}
)


def _is_discarded_view_call(value: ast.expr) -> bool:
    return (
        isinstance(value, ast.Call)
        and isinstance(value.func, ast.Attribute)
        and value.func.attr in _VIEW_ONLY_METHODS
    )


def _parse_cell(source: str) -> ast.Module:
    """Parse cell source, blanking IPython magic and shell lines (% and !)."""
    lines = [
        "" if line.lstrip().startswith(("%", "!")) else line
        for line in source.splitlines()
    ]
    return ast.parse("\n".join(lines))


def discarded_expressions(source: str) -> list[tuple[int, str]]:
    """Return (line, text) for each bare expression Jupyter would not display.

    That is any expression statement nested inside a block (if, for, with, try,
    def, ...), plus any top-level one that is not the last statement of the cell.
    """
    tree = _parse_cell(source)
    last = tree.body[-1] if tree.body else None
    found = []
    for node in ast.walk(tree):
        if not isinstance(node, ast.Expr) or node is last:
            continue
        if isinstance(node.value, _ALLOWED_EXPR_VALUES) and not _is_discarded_view_call(
            node.value
        ):
            continue
        found.append((node.lineno, ast.unparse(node)))
    return found


@pytest.fixture(scope="module")
def code_cells():
    with open(NOTEBOOK_PATH) as fh:
        cells = json.load(fh)["cells"]
    return [
        (i, "".join(c["source"]))
        for i, c in enumerate(cells)
        if c["cell_type"] == "code"
    ]


def test_checker_flags_the_ticket_repro():
    src = (
        "import pandas as pd\nif True:\n    df = pd.DataFrame([{'g': 'G1'}])\n    df\n"
    )
    assert discarded_expressions(src) == [(4, "df")]


def test_checker_allows_display_and_a_final_top_level_expression():
    src = "if True:\n    display(df)\nelse:\n    print('x')\ndf\n"
    assert discarded_expressions(src) == []


def test_checker_flags_a_top_level_expression_that_is_not_last():
    assert discarded_expressions("df\nx = 1\n") == [(1, "df")]


def test_checker_flags_a_discarded_view_call_but_not_side_effect_calls():
    src = "if x:\n    df.head()\n    df.to_csv('a.csv')\n    print(df)\n"
    assert discarded_expressions(src) == [(2, "df.head()")]


def test_checker_tolerates_ipython_magic_lines():
    assert discarded_expressions("%matplotlib inline\n!ls\nif x:\n    df\n") == [
        (4, "df")
    ]


def test_no_cell_discards_a_bare_expression(code_cells):
    problems = [
        f"cell {i} line {line}: {text}"
        for i, src in code_cells
        for line, text in discarded_expressions(src)
    ]
    assert not problems, (
        "Bare expressions inside a block are never shown in the report; "
        "use display(...) instead:\n" + "\n".join(problems)
    )


@pytest.mark.parametrize(
    "csv_suffix, frame",
    [
        ("_raw_missing.csv", "df"),
        ("_process_alerts.csv", "alerts_df"),
        ("_process_missing.csv", "df"),
        ("_scale_missing.csv", "df"),
    ],
)
def test_each_missing_or_alerts_table_is_displayed(code_cells, csv_suffix, frame):
    """The table written to each CSV is also displayed, in the same block."""
    # The statement list holding the to_csv call is the block to check. Matching
    # on the call, not on raw text, ignores comments or prints naming the file.
    writing = [
        b
        for _, src in code_cells
        for b in _statement_lists(_parse_cell(src))
        if any(_is_to_csv(s) and csv_suffix in ast.unparse(s) for s in b)
    ]
    assert len(writing) == 1, f"expected one block in the notebook writing {csv_suffix}"
    assert any(ast.unparse(s) == f"display({frame})" for s in writing[0]), (
        f"the block writing {csv_suffix} does not call display({frame})"
    )


def _is_to_csv(stmt: ast.stmt) -> bool:
    return (
        isinstance(stmt, ast.Expr)
        and isinstance(stmt.value, ast.Call)
        and isinstance(stmt.value.func, ast.Attribute)
        and stmt.value.func.attr == "to_csv"
    )


def _statement_lists(tree: ast.AST) -> list[list[ast.stmt]]:
    lists = []
    for node in ast.walk(tree):
        for field in ("body", "orelse", "finalbody"):
            stmts = getattr(node, field, None)
            if isinstance(stmts, list) and stmts and isinstance(stmts[0], ast.stmt):
                lists.append(stmts)
    return lists
