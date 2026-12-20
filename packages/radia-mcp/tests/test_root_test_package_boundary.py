"""Keep the standalone Radia test tree independent of radia-mcp."""

from pathlib import Path
import re

import pytest


def test_root_tests_do_not_import_radia_mcp():
    root_tests = Path(__file__).resolve().parents[3] / "tests"
    if not (root_tests / "test_tier_manifest.json").is_file():
        pytest.skip("requires the repository test tree")
    import_line = re.compile(r"^\s*(?:from|import) radia_mcp\b", re.MULTILINE)
    violations = [
        path.relative_to(root_tests).as_posix()
        for path in sorted(root_tests.rglob("*.py"))
        if import_line.search(path.read_text(encoding="utf-8"))
    ]
    assert not violations, violations
