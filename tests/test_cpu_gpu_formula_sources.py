"""Guards: declared shared formula edges and CUDA source inventory.

Assumes: the repository source tree is present.
"""

import ast
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

def _includes(path):
    return set(re.findall(r'^\s*#\s*include\s*["<]([^">]+)[">]',
                          path.read_text(encoding="utf-8"), re.MULTILINE))

def test_cpu_gpu_formula_sources():
    manifest = json.loads((ROOT / "tests/cpu_gpu_formula_sources.json").read_text(encoding="utf-8"))
    observed = {
        path.relative_to(ROOT).as_posix()
        for path in (ROOT / manifest["native_root"]).rglob("*")
        if path.is_file() and path.suffix in manifest["extensions"]
    }
    reviewed = set(manifest["reviewed_files"])
    assert observed == reviewed, (
        "Update tests/cpu_gpu_formula_sources.json after reviewing formula sources. "
        f"Add: {sorted(observed - reviewed)}. Remove: {sorted(reviewed - observed)}."
    )
    for category in ("duplicated_formulas", "different_algorithms"):
        for route, reason in manifest[category].items():
            assert reason.strip() and len(reason.splitlines()) == 1, (
                f"Add a one-line reason for {route} in {category}."
            )
    for cpu, gpu, header in manifest["shared_includes"]:
        assert (ROOT / "src/core" / header).is_file(), header
        for path in {cpu, gpu}:
            if path != f"src/core/{header}":
                assert header in _includes(ROOT / path), (
                    f"Restore the shared include of {header} in {path}, or update "
                    "tests/cpu_gpu_formula_sources.json with the new shared source."
                )
    for path, module, name in manifest["shared_python_imports"]:
        tree = ast.parse((ROOT / path).read_text(encoding="utf-8"))
        assert any(isinstance(node, ast.ImportFrom)
                   and "." * node.level + (node.module or "") == module
                   and any(alias.name == name for alias in node.names)
                   for node in ast.walk(tree)), (path, module, name)

if __name__ == "__main__":
    test_cpu_gpu_formula_sources()
