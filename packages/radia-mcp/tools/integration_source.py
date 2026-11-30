"""Bind Radia integration checks to the intended Radia checkout."""
from __future__ import annotations

import argparse
import importlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

def source_environment(root: Path, inherited: dict[str, str]) -> dict[str, str]:
    root = root.resolve()
    env = dict(inherited)
    env.pop("RADIA_MCP_CI_SELECTION_JSON", None)
    # Integration tests build their own temporary add-on; never inherit an installed one.
    env.pop("RADIA_OPTUNA_ADDON_ROOT", None)
    env["PYTHONPATH"] = str(root / "packages/radia-mcp/src")
    env["PYTHONNOUSERSITE"] = "1"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTEST_DISABLE_PLUGIN_AUTOLOAD"] = "1"
    env["RADIA_REPO_ROOT"] = str(root)
    return env


def identity_command(root: Path, report: Path) -> list[str]:
    return [sys.executable, str(Path(__file__).resolve()), "--root", str(root.resolve()),
            "--report", str(report.resolve())]


def checked_identity(root: Path) -> dict:
    root = root.resolve()
    module = importlib.import_module("radia_mcp")
    actual = Path(module.__file__).resolve()
    expected = (root / "packages/radia-mcp/src/radia_mcp/__init__.py").resolve()
    if actual != expected:
        raise ValueError(f"Wrong integration source for radia_mcp: actual={actual}, expected={expected}")
    wheel = importlib.util.find_spec("radia_optuna")
    if wheel is not None:
        raise ValueError(f"A radia_optuna Python package is importable ({wheel.origin}); radia-optuna "
                         "ships only a MATLAB add-on, so integration checks refuse to run beside it")

    sha = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"],
                                  text=True).strip()
    return {"schema": "radia.integration-source.v3", "source_sha": sha,
            "interpreter": sys.executable, "imports": {"radia_mcp": str(actual)},
            "radia_optuna_importable": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    # An exception exits nonzero before any integration test is launched.
    result = checked_identity(args.root)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result))


if __name__ == "__main__":
    main()
