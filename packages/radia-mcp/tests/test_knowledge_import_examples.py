"""Guards: the knowledge references name Python modules in the Radia source tree."""

from pathlib import Path
import re
import runpy


PACKAGE = Path(__file__).resolve().parents[1]
AUDIT = runpy.run_path(str(PACKAGE / "tools" / "check_knowledge_api.py"))

def test_knowledge_import_examples():
    radia_source = PACKAGE.parents[1] / "src"
    build = (radia_source.parent / "CMakeLists.txt").read_text(encoding="utf-8")
    native_modules = {
        f"radia.{name}" for name in re.findall(r"\badd_ngsolve_python_module\(\s*(\w+)", build)
    }
    package = PACKAGE / "src" / "radia_mcp"
    failures = []
    for path in sorted(package.rglob("*.py")):
        if "knowledge" not in path.parts and "knowledge" not in path.stem:
            continue
        for module in sorted(set(AUDIT["cited_modules"](path.read_bytes()))):
            candidate = radia_source.joinpath(*module.split("."))
            if module in native_modules or candidate.is_dir():
                continue
            if not any(p.is_file() for p in (
                candidate.with_suffix(".py"),
                candidate.with_suffix(".pyi"),
            )):
                failures.append(f"{path.relative_to(package)}: {module}")
    assert not failures, "\n" + "\n".join(failures)
