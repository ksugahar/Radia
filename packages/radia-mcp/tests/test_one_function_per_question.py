"""Each question is answered by one function, not by copies that drift apart.

Guards: no two functions in ``radia_mcp`` with the same arguments and the
same body of 8 or more statements lines (docstrings ignored). Shared answers
live in ``common/`` or ``_shared/`` (number readers in
``_shared/numbers.py``).
Also: number readers live only in ``_shared/numbers.py``; no module defines
its own ``_finite`` or ``_number``, the names under which near-copies with
drifting messages and bool handling had grown.
Assumes: copies worth catching are textually identical after ``ast.unparse``.
"""

from __future__ import annotations

import ast
from collections import defaultdict
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "src" / "radia_mcp"
MIN_LINES = 8


def _body(node: ast.FunctionDef | ast.AsyncFunctionDef) -> list[ast.stmt]:
    first = node.body[0] if node.body else None
    has_doc = isinstance(first, ast.Expr) and isinstance(getattr(first, "value", None), ast.Constant) \
        and isinstance(first.value.value, str)
    return node.body[1:] if has_doc else node.body


def test_no_function_is_a_copy_of_another():
    copies: dict[str, list[str]] = defaultdict(list)
    for path in sorted(SOURCE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            text = "\n".join(ast.unparse(statement) for statement in _body(node))
            if text.count("\n") + 1 < MIN_LINES:
                continue
            key = ast.unparse(node.args) + "\n" + text
            copies[key].append(f"{path.relative_to(SOURCE).as_posix()}:{node.lineno} {node.name}")
    repeated = sorted(sites for sites in copies.values() if len(sites) > 1)
    assert repeated == [], "move each to one shared function and import it:\n" + "\n".join(map(str, repeated))


def test_number_readers_live_in_one_module():
    local = []
    for path in sorted(SOURCE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        local += [f"{path.relative_to(SOURCE).as_posix()}:{node.lineno} {node.name}"
                  for node in ast.walk(tree)
                  if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.name in ("_finite", "_number")]
    assert local == [], "import the reader from radia_mcp._shared.numbers instead: " + ", ".join(local)
