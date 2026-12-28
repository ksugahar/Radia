"""Run recorded adoption protections against the exact installed Radia wheel."""
import argparse
import cmath
import importlib.metadata
import json
import math
import os
from pathlib import Path
import runpy
import subprocess
import sys
import zipfile

from ci_fork_wheels import digest
from check_validation_records import check_adoption_criterion

ROOT = Path(__file__).resolve().parents[1]
def adopted_records(root=ROOT):
    records = {}
    for path in sorted((root / "validation_records").rglob("record.json")):
        doc = json.loads(path.read_text(encoding="utf-8"))
        if "adoption" in doc:
            records[path.parent.relative_to(root / "validation_records").as_posix()] = doc["adoption"]
    return records


def verify_install(wheel):
    import radia

    prefix = Path(sys.prefix).resolve()
    actual = Path(radia.__file__).resolve()
    if sys.prefix == sys.base_prefix or not actual.is_relative_to(prefix):
        raise ValueError(f"Radia was imported outside the isolated wheel environment: {actual}")
    distribution = importlib.metadata.distribution("radia")
    with zipfile.ZipFile(wheel) as archive:
        names = [name for name in archive.namelist()
                 if name.startswith("radia/") and not name.endswith("/")]
        if "radia/__init__.py" not in names or len(names) != len(set(names)):
            raise ValueError("Invalid Radia wheel payload")
        if Path(distribution.locate_file("radia/__init__.py")).resolve() != actual:
            raise ValueError("Imported Radia is not the installed wheel distribution")
        for name in names:
            installed = Path(distribution.locate_file(name)).resolve()
            if not installed.is_relative_to(prefix) or installed.read_bytes() != archive.read(name):
                raise ValueError(f"Installed wheel member differs: {name}")


def esim_levels(criterion):
    import numpy as np
    from scipy.constants import mu_0
    from threadpoolctl import threadpool_limits
    from radia.esim_cell_problem import ESIMFiniteSlabSolver

    phase_entry = (ROOT / "validation_records/induction_heating"
                   / "20261023_esim_slab_phase/entry.py")
    profile_error = runpy.run_path(str(phase_entry))["profile_error"]
    rows = {}
    mu = float(mu_0) * 100
    gamma = cmath.sqrt(1j * 2 * math.pi * 222e3 * mu * 5e6)
    reference = gamma * cmath.tanh(gamma * 0.005) / 5e6
    with threadpool_limits(limits=1):
        for level in criterion["series"][0]["level_ids"]:
            solver = ESIMFiniteSlabSolver(0.005, sigma=5e6, frequency=222e3, mu_r=100,
                                         geometry="slab", n_nodes=int(level.removeprefix("A")))
            result = solver._solve_on_mesh(1000., tol=1e-6, max_iter=200, relaxation=.5)
            mesh = np.asarray(result["mesh_points"])
            rows[level] = {
                "h_max_over_half_depth": float(np.diff(mesh).max() / .005),
                "residual": float(solver._last_linear_residual),
                "converged": bool(result["converged"]),
                "impedance": abs(complex(result["Z"]) - reference) / abs(reference),
                "phase": profile_error(np, mesh, np.asarray(result["H_solution"]), mu, 32)["relative_complex_L2"],
            }
    return rows


def esim_gate(criterion, rows, metric):
    series, = criterion["series"]
    if (series["axis"], series["direction"], series["rate_model"], series["monotonicity"],
            series["finest_threshold"]["operator"], criterion["saturation_policy"]) != (
                "h_max_over_half_depth", "decreasing", "log-ratio", "strict-decrease", "le", "blocks-pass"):
        raise ValueError("Unsupported ESIM acceptance criterion")
    levels = [rows[level] for level in series["level_ids"]]
    rates = []
    for coarse, fine in zip(levels, levels[1:]):
        first, second = coarse[metric], fine[metric]
        h_first, h_second = coarse[series["axis"]], fine[series["axis"]]
        rates.append(math.log(first / second) / math.log(h_first / h_second)
                     if first > second > 0 and h_first > h_second > 0 else None)
    passed = (
        len(levels) >= 2
        and all(level["converged"] and 0 <= level["residual"] <= criterion["residual_threshold"] for level in levels)
        and all(rate is not None and rate >= series["minimum_rate"] for rate in rates)
        and levels[-1][metric] <= series["finest_threshold"]["value"]
    )
    return {"status": "passed" if passed else "failed", "levels": levels, "rates": rates}



def run_threshold_case(entry, criterion):
    check_adoption_criterion(criterion)
    return runpy.run_path(str(entry))["run"](criterion)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    report = {"schema": "radia.adopted-cpu-wheel.v1", "wheel": args.wheel.name,
              "sha256": digest(args.wheel), "source_sha": os.environ["GITHUB_SHA"],
              "run_id": os.environ["GITHUB_RUN_ID"], "run_attempt": os.environ["GITHUB_RUN_ATTEMPT"],
              "passed": False, "cases": {}}
    env = dict(os.environ, RADIA_TEST_INSTALLED_WHEEL="1", RADIA_TESTS_ALLOW_PARTIAL="0")
    for key in ("PYTHONPATH", "PYTEST_ADDOPTS", "RADIA_SOURCE_ONLY_CONTRACTS"):
        env.pop(key, None)
    outcomes = {}
    rows = None
    try:
        verify_install(args.wheel)
        for case, adoption in adopted_records().items():
            paths = tuple(adoption["protected_by"])
            if paths not in outcomes:
                result = subprocess.run(
                    [sys.executable, "-I", "-m", "pytest", *paths, "-q"], cwd=ROOT, env=env)
                outcomes[paths] = result.returncode
            short_name = case.split("/")[-1]
            try:
                if short_name in {"20261023_esim_slab_impedance", "20261023_esim_slab_phase"}:
                    if rows is None:
                        rows = esim_levels(adoption["criterion"])
                    record = esim_gate(adoption["criterion"], rows, short_name.rsplit("_", 1)[-1])
                    if outcomes[paths]:
                        record["status"] = "failed"
                elif short_name == "20261024_ams_linear_slab":
                    from adopted_f1_cpu import run as run_f1
                    record = run_f1(args.output.parent)
                    if outcomes[paths]:
                        record["status"] = "failed"
                elif short_name == "20261228_high_order_ams_slab":
                    from adopted_f1_cpu import run as run_f1
                    record = run_f1(args.output.parent, high_order=True)
                    if outcomes[paths]:
                        record["status"] = "failed"
                elif short_name == "20261116_fin_peec_axisym_p2":
                    entry = ROOT / "validation_records" / case / "release" / "entry.py"
                    record = runpy.run_path(str(entry))["run"](adoption["criterion"])
                    if outcomes[paths]:
                        record["status"] = "failed"
                elif adoption["criterion"].get("kind") == "threshold":
                    entry = ROOT / "validation_records" / case / "entry.py"
                    record = run_threshold_case(entry, adoption["criterion"])
                    if outcomes[paths]:
                        record["status"] = "failed"
                else:
                    record = {"status": "blocked", "reason": "Full exact-wheel runner is undeclared."}
            except Exception as error:
                record = {"status": "failed", "reason": f"{type(error).__name__}: {error}"}
            report["cases"][case] = {
                **record,
                "protection": list(paths),
                "protection_exit": outcomes[paths],
            }
        report["passed"] = bool(report["cases"]) and all(
            case["status"] == "passed" for case in report["cases"].values())
    finally:
        report["counts"] = {state: sum(case["status"] == state for case in report["cases"].values())
                            for state in ("passed", "failed", "blocked")}
        args.output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return int(not report["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
