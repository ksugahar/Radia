"""Guards: tracked source and copyable examples name an inverse backend."""

import ast
from collections import Counter
import io
import json
from pathlib import Path
import re
import subprocess
import tokenize

from radia_mcp.radia_ngsolve._inverse_calls import inverse_calls, is_pardiso


ROOT = Path(__file__).resolve().parents[3]
ALLOWLIST = Path(__file__).with_name("inverse_solver_allowlist.json")
CALL = re.compile(r"\.[ \t]*Inverse[ \t]*\(")


def fragment_calls(source):
    """Recover call arguments in embedded snippets, even with surrounding prose."""
    lines = source.splitlines(keepends=True)
    for match in CALL.finditer(source):
        line = source.count("\n", 0, match.start()) + 1
        arguments = source[match.end() - 1:].splitlines(keepends=True)
        depth = 0
        try:
            for token in tokenize.generate_tokens(iter(arguments).__next__):
                if token.type != tokenize.OP:
                    continue
                if token.string == "(":
                    depth += 1
                if token.string == ")":
                    depth -= 1
                    if depth == 0:
                        row, col = token.end
                        call = "x.Inverse" + "".join(arguments[:row - 1]) + arguments[row - 1][:col]
                        for _, backend in inverse_calls(call):
                            yield line, lines[line - 1].strip(), backend
                        break
        except (SyntaxError, tokenize.TokenError):
            continue


def source_calls(source):
    for call, backend in inverse_calls(source):
        yield call.lineno, source.splitlines()[call.lineno - 1].strip(), backend
    # Knowledge and prompt snippets in Python modules live in string literals.
    for token in tokenize.generate_tokens(io.StringIO(source).readline):
        if token.type != tokenize.STRING or not CALL.search(token.string):
            continue
        try:
            value = ast.literal_eval(token.string)
        except (ValueError, SyntaxError):
            continue
        if isinstance(value, str):
            for line, offending, backend in fragment_calls(value):
                yield token.start[0] + line - 1, offending, backend


def tracked_sources():
    paths = subprocess.check_output(
        ["git", "ls-files", "-z", "--", "src", "packages/radia-mcp/src",
         "docs", "samples", "examples", "*.md"],
        cwd=ROOT,
    ).decode().split("\0")
    for name in paths:
        path = ROOT / name
        if path.suffix not in {".py", ".md", ".ipynb"} or not path.is_file():
            continue
        source = path.read_text(encoding="utf-8-sig")
        if not CALL.search(source):
            continue
        if path.suffix == ".ipynb":
            for index, cell in enumerate(json.loads(source)["cells"], 1):
                if cell["cell_type"] == "code":
                    yield name, f":cell {index}", fragment_calls("".join(cell["source"]))
        elif path.suffix == ".py":
            yield name, "", source_calls(source)
        else:
            yield name, "", fragment_calls(source)


def test_direct_inverse_backend_is_explicit():
    allowlist = json.loads(ALLOWLIST.read_text(encoding="utf-8"))
    expected = Counter({(name, call): 1 for name, calls in allowlist.items()
                        for call, reason in calls.items() if reason.strip()})
    seen = Counter()
    failures = []
    for name, cell, calls in tracked_sources():
        for line, offending, backend in calls:
            key = name, offending
            if is_pardiso(backend):
                failures.append(f"{name}{cell}:{line}: PARDISO requested: {offending}")
            elif backend is None and key in expected:
                seen[key] += 1
            elif backend is None:
                failures.append(f"{name}{cell}:{line}: missing inverse backend: {offending}")
    assert seen == expected, f"Inverse allow-list entries must each match once: {seen} != {expected}"
    assert not failures, "\n".join(failures)
