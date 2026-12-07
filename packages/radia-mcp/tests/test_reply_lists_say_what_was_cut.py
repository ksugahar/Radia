"""A reply that shows part of a list says how much it left out and where the rest is.

Guards: ``radia_mcp.common.capped`` and that no reply dict cuts a list with a
bare ``[:n]`` slice. Cutting a message string is allowed and listed below.
Assumes: reply dicts are built as literals or by subscript assignment.
"""

from __future__ import annotations

import ast
from pathlib import Path

import pytest

from radia_mcp.common.capped import capped

SOURCE = Path(__file__).resolve().parents[1] / "src" / "radia_mcp"

# Slices of message strings, not lists. The list may only shrink: an entry
# whose slice is gone fails the test.
STRING_CUTS = {
    ("build123d/server.py", "str(best.get('error') or '')[:300]"),
    ("build123d/server.py", "str(e)[:200]"),
    ("cubit/server.py", "str(best_rec.get('error') or '')[:300]"),
    ("cubit/server.py", "doc['heading'][:120]"),
    ("cubit/server.py", "(first_err or '').strip()[:600]"),
    ("cubit/web_docs.py", "(post.get('blurb') or '')[:400]"),
    ("radia_ngsolve/server.py", "str(exc)[:800]"),
}


def _head_slice(node: ast.AST) -> bool:
    return (isinstance(node, ast.Subscript) and isinstance(node.slice, ast.Slice)
            and node.slice.lower is None and node.slice.upper is not None
            and node.slice.step is None)


def _reply_values(tree: ast.AST):
    for node in ast.walk(tree):
        if isinstance(node, ast.Dict):
            yield from node.values
        elif isinstance(node, ast.Call) and getattr(node.func, "id", None) == "dict":
            yield from (k.value for k in node.keywords)
        elif isinstance(node, ast.Assign) and any(isinstance(t, ast.Subscript) for t in node.targets):
            yield node.value


def _cuts() -> set[tuple[str, str]]:
    found = set()
    for path in SOURCE.rglob("*.py"):
        rel = path.relative_to(SOURCE).as_posix()
        if rel == "common/capped.py":
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        found |= {(rel, ast.unparse(v)) for v in _reply_values(tree) if _head_slice(v)}
    return found


def test_no_reply_cuts_a_list_without_saying_so():
    cuts = _cuts()
    unexplained = sorted(cuts - STRING_CUTS)
    assert unexplained == [], f"use radia_mcp.common.capped.capped for these: {unexplained}"
    gone = sorted(STRING_CUTS - cuts)
    assert gone == [], f"no longer present, remove from STRING_CUTS: {gone}"


def test_a_cut_list_says_how_many_were_left_out_and_how_to_read_them():
    reply = capped("failed", range(12), 10, rest="see index.json")
    assert reply == {"failed": list(range(10)), "failed_omitted": 2, "failed_rest": "see index.json"}


def test_a_list_within_the_limit_carries_no_omission_keys():
    assert capped("failed", [1, 2], 10, rest="see index.json") == {"failed": [1, 2]}


def test_a_cut_without_a_way_to_the_rest_is_refused():
    with pytest.raises(ValueError, match="rest"):
        capped("failed", [1], 0, rest="")
