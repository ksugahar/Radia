"""Audit shipped Python knowledge references against a Radia installation."""

import ast
import importlib
from importlib.metadata import version
import importlib.util
from pathlib import Path
import re


IMPORT = re.compile(
    r"(?m)^\s*(?:from\s+(radia(?:\.\w+)+)\s+import\b|"
    r"(?:import\s+|python\s+-m\s+)(radia(?:\.\w+)+)\b)"
)
REFERENCE = re.compile(r"\bradia\.([a-z][a-z_0-9]*)(?![\w-])")
# MATLAB namespaces, schema/file names, and deliberately abbreviated families.
NON_PYTHON_MODULES = {"esim_", "ngsbem_", "ngsolve", "peec_", "python", "simulink", "vol", "yml"}


def cited_modules(source):
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            for from_module, module in IMPORT.findall(node.value):
                yield from_module or module
            prose = node.value.replace("radia.motor.angle_periodic.v1", "")
            for name in REFERENCE.findall(prose):
                if name not in NON_PYTHON_MODULES:
                    yield f"radia.{name}"


def check_installed():
    package = Path(__file__).resolve().parents[1] / "src" / "radia_mcp"
    failures = []
    for path in sorted(package.rglob("*.py")):
        if "knowledge" not in path.parts and "knowledge" not in path.stem:
            continue
        for module in sorted(set(cited_modules(path.read_bytes()))):
            try:
                importlib.import_module(module)
            except ImportError as error:
                # URN is present in the wheel and imports with the dedicated extra.
                if (
                    module == "radia.urn"
                    and importlib.util.find_spec(module) is not None
                    and importlib.util.find_spec("torch") is None
                ):
                    continue
                failures.append(f"{path.relative_to(package)}: {module}: {error}")
    if failures:
        raise SystemExit("\n".join(failures))
    print(f"Knowledge API audit passed with Radia {version('radia')}.")


if __name__ == "__main__":
    check_installed()
