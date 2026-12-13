"""Fast placement guards for the PEEC solver benchmark evidence."""

from __future__ import annotations

import hashlib
import json
import re
import subprocess
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
BENCHMARKS = ROOT / "validation_test" / "solver_benchmarks"
LEGACY_METHOD = re.compile(r"\b(?:rad|radia)\.Solve\([^\n]*,\s*[12]\s*[,)]")
UNVERIFIED_SOURCE_NAMES = {
    "bench_peec_dense.py",
    "bench_peec_hacapk.py",
    "bench_peec_mna_crossover.py",
    "findings_peec_mna_crossover.md",
}


def test_solver_benchmarks_are_script_and_json_validation_artifacts():
    assert not list(BENCHMARKS.glob("*.ipynb"))

    manifest = json.loads(
        (BENCHMARKS / "peec_solver_benchmarks_results.json").read_text(
            encoding="utf-8"
        )
    )
    assert manifest["schema"] == "radia.validation.peec-solver-benchmarks.v2"
    assert manifest["policy"]["validation_json_required"] is True
    assert manifest["policy"]["validation_notebook_required"] is False

    for artifact in manifest["raw_benchmark_files"]:
        path = ROOT / artifact["path"]
        assert hashlib.sha256(path.read_bytes()).hexdigest() == artifact["sha256"], path

    unverified_sources = set()
    for artifact in manifest["source_files"]:
        path = ROOT / artifact["path"]
        assert path.parent == BENCHMARKS, path
        payload = path.read_text(encoding="utf-8").encode("utf-8")
        binding = artifact["source_binding"]
        if binding["status"] == "unverified":
            assert path.name in UNVERIFIED_SOURCE_NAMES, path
            assert binding["reason"] and binding["searched_variants"], path
            revisions = binding["searched_revisions"]
            assert revisions and all(re.fullmatch(r"[0-9a-f]{40}", rev) for rev in revisions), path
            unverified_sources.add(path.name)
            continue

        assert binding["status"] == "verified", path
        revision = binding["matching_revision"]
        assert re.fullmatch(r"[0-9a-f]{40}", revision), path
        if (path.name == "validate_peec_circuit_hacapk.py"
                and revision == "d431474e3690bfc7ffda92f278b0a7dc08017a33"):
            # The recorded revision predates the public history. Undo only
            # the two method renames from 4de624e3 in memory, then verify
            # every byte against the original digest even in shallow clones.
            assert payload.count(b".ComputePortImpedance(") == 2, path
            payload = payload.replace(b".ComputePortImpedance(", b".compute_port_impedance(")
        elif hashlib.sha256(payload).hexdigest() != artifact["sha256"]:
            payload = subprocess.check_output(
                ["git", "show", f"{revision}:{artifact['path']}"], cwd=ROOT
            )
        assert hashlib.sha256(payload).hexdigest() == artifact["sha256"], path
    assert unverified_sources == UNVERIFIED_SOURCE_NAMES


def test_current_solver_benchmarks_do_not_restore_retired_solve_methods():
    offenders = []
    for path in sorted(BENCHMARKS.glob("*.py")):
        if LEGACY_METHOD.search(path.read_text(encoding="utf-8")):
            offenders.append(path.name)
    assert not offenders, "retired rad.Solve method routes: " + ", ".join(offenders)
