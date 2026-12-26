"""Guards: required imports cannot silently turn tests into skips."""

import ast
from pathlib import Path
import re
import tomllib

ROOT = Path(__file__).resolve().parents[2]
MODULE_NAMES = {"ngsolve-radia": "ngsolve", "netgen-mesher-radia": "netgen"}
# Owned by the HDiv-MMM work order.
LEGACY = {("tests/feec/test_hdiv_vim_prism_field.py", "ngsolve"): 1}


def test_required_dependencies_are_not_skipped():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    required = {"radia"}
    for dependency in project["project"]["dependencies"]:
        name = re.match(r"[\w.-]+", dependency)[0]
        required.add(MODULE_NAMES.get(name, name.replace("-", "_")))
    remaining = LEGACY.copy()
    violations = []
    for path in sorted((ROOT / "tests").rglob("*.py")):
        relative = path.relative_to(ROOT).as_posix()
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8-sig"), filename=relative)):
            if not isinstance(node, ast.Call):
                continue
            function = node.func
            if not (isinstance(function, ast.Attribute) and function.attr == "importorskip"
                    or isinstance(function, ast.Name) and function.id == "importorskip"):
                continue
            argument = node.args[0] if node.args else next(
                (kw.value for kw in node.keywords if kw.arg == "modname"), None
            )
            if not isinstance(argument, ast.Constant) or not isinstance(argument.value, str):
                violations.append(f"{relative}:{node.lineno}: use a literal module name")
                continue
            module = argument.value
            key = relative, module
            if remaining.get(key, 0):
                remaining[key] -= 1
            elif module.partition(".")[0] in required:
                violations.append(f"{relative}:{node.lineno}: import {module} directly")
    assert not violations, "\n".join(violations)
