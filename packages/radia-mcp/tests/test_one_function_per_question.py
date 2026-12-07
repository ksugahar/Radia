"""Each question is answered by one function, not by copies that drift apart.

Guards: no two functions in ``radia_mcp`` share a body of 4 or more lines once
their parameter and local names are renamed in order and their string
constants are blanked (docstrings ignored). That catches copies whose names,
messages or labels drifted while the code stayed the same. Shared answers live
in ``common/`` or ``_shared/`` (number readers in ``_shared/numbers.py``).
``SAME_SHAPE`` lists groups kept on purpose, with the reason; it is empty and
may only shrink, so a new same-shape pair becomes a shared helper or factory.
Also: no module defines its own ``_finite`` or ``_number``.
Assumes: copies worth catching keep the same statements and call structure.
"""

from __future__ import annotations

import ast
from collections import defaultdict
from pathlib import Path

SOURCE = Path(__file__).resolve().parents[1] / "src" / "radia_mcp"
MIN_LINES = 4

SAME_SHAPE: dict[frozenset[str], str] = {}


class _Normalize(ast.NodeTransformer):
    def __init__(self, names: dict[str, str]):
        self.names = names

    def visit_Name(self, node):
        node.id = self.names.get(node.id, node.id)
        return node

    def visit_arg(self, node):
        node.arg = self.names.get(node.arg, node.arg)
        node.annotation = None
        return node

    def visit_Constant(self, node):
        if isinstance(node.value, str):
            node.value = "S"
        return node

    def visit_JoinedStr(self, node):
        return ast.Constant("S")


def _shape(function: ast.FunctionDef | ast.AsyncFunctionDef) -> tuple[str, int] | None:
    names: dict[str, str] = {}
    arguments = function.args
    for arg in (*arguments.posonlyargs, *arguments.args, *arguments.kwonlyargs, arguments.vararg, arguments.kwarg):
        if arg is not None:
            names.setdefault(arg.arg, f"a{len(names)}")
    for node in ast.walk(function):
        if isinstance(node, ast.Name) and isinstance(node.ctx, ast.Store):
            names.setdefault(node.id, f"v{len(names)}")
    body = function.body
    if body and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant):
        body = body[1:]
    if not body:
        return None
    normalize = _Normalize(names)
    text = "\n".join(ast.unparse(normalize.visit(ast.parse(ast.unparse(statement)).body[0])) for statement in body)
    signature = ast.unparse(normalize.visit(ast.parse(f"def f({ast.unparse(arguments)}): pass").body[0]).args)
    return signature + "\n" + text, text.count("\n") + 1


def _functions():
    for path in sorted(SOURCE.rglob("*.py")):
        tree = ast.parse(path.read_text(encoding="utf-8-sig"))
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                yield path.relative_to(SOURCE).as_posix(), node


def test_no_function_is_a_near_copy_of_another():
    groups: dict[str, set[str]] = defaultdict(set)
    for rel, node in _functions():
        shape = _shape(node)
        if shape is not None and shape[1] >= MIN_LINES:
            groups[shape[0]].add(f"{rel}:{node.name}")
    repeated = {frozenset(sites) for sites in groups.values() if len(sites) > 1}
    unexplained = sorted(sorted(group) for group in repeated - set(SAME_SHAPE))
    assert unexplained == [], "move each group to one shared function and import it:\n" + "\n".join(map(str, unexplained))
    gone = sorted(sorted(group) for group in set(SAME_SHAPE) - repeated)
    assert gone == [], f"no longer the same shape, remove from SAME_SHAPE: {gone}"


def test_number_readers_live_in_one_module():
    local = [f"{rel}:{node.lineno} {node.name}" for rel, node in _functions() if node.name in ("_finite", "_number")]
    assert local == [], "import the reader from radia_mcp._shared.numbers instead: " + ", ".join(local)
