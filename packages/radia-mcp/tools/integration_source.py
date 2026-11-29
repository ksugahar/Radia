"""Bind repository integration checks to one checkout and the pinned Optuna source.

radia-optuna ships only a MATLAB add-on, so no ``radia_optuna`` Python package
may be importable here. The pinned source checkout (``RADIA_OPTUNA_SOURCE``,
the git root of ksugahar/optuna at the SHA in ``optuna_pin.json``) supplies
the oracle evidence. This test-runner helper does not change normal MCP
runtime package selection.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

_EVIDENCE_PATH = Path(__file__).resolve().parents[1] / "src/radia_mcp/matlab/optuna_evidence.py"
_spec = importlib.util.spec_from_file_location("radia_mcp_optuna_pin_evidence", _EVIDENCE_PATH)
optuna_evidence = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(optuna_evidence)

PIN = optuna_evidence.PIN
OPTUNA_SOURCE_SHA = PIN["source"]["sha"]
SOURCE_ENV = optuna_evidence.SOURCE_ENV


def optuna_source(environment: dict[str, str]) -> Path:
    """Return the checked checkout root named by ``environment``; raise otherwise."""
    configured = environment.get(SOURCE_ENV, "").strip()
    if not configured:
        raise ValueError(f"Set {SOURCE_ENV} to the root of the pinned ksugahar/optuna checkout "
                         f"({OPTUNA_SOURCE_SHA})")
    optuna_evidence.checked_source(configured)
    return Path(configured).resolve()


def source_environment(root: Path, inherited: dict[str, str]) -> dict[str, str]:
    root = root.resolve()
    env = dict(inherited)
    env.pop("RADIA_MCP_CI_SELECTION_JSON", None)
    # Integration tests build their own temporary add-on; never inherit an installed one.
    env.pop(optuna_evidence.ADDON_ENV, None)
    env[SOURCE_ENV] = str(optuna_source(env))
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

    # Use the package's own evidence verifier: no producer execution or source rescue.
    from radia_mcp.matlab.optuna_evidence import checked_evidence, checked_source
    package = checked_source(os.environ.get(SOURCE_ENV, ""))
    evidence = checked_evidence(package)
    records = {key: {"path": str(path), "sha256": hashlib.sha256(
        path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()}
        for key, path in evidence.items()}
    sha = subprocess.check_output(["git", "-C", str(root), "rev-parse", "HEAD"],
                                  text=True).strip()
    return {"schema": "radia.integration-source.v2", "source_sha": sha,
            "optuna_source_sha": OPTUNA_SOURCE_SHA, "optuna_pin": PIN,
            "interpreter": sys.executable, "imports": {"radia_mcp": str(actual)},
            "radia_optuna_importable": False, "hash_basis": "utf8-lf-bytes", "evidence": records}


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
