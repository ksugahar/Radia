"""Validate matched HDiv CPU/GPU agreement receipts without rerunning a solver.

Decision of 2026-12-10. The small matched ACA cases use eps=1e-4.
The exact tet cube alone may use a validation-only nonlinear stop of 1e-12.
"""
import argparse
import json
import math
from pathlib import Path


CASES = ("tet", "hex", "tet-far", "hex-far")
ACA_EPS = 1e-4
ACA_STATE = 1e-3
ACA_PROBE = 1e-4
TRUE_RESIDUAL = 1e-6
EXACT_STATE = 1e-6
TET_VALIDATION_STOP = 1e-12


def within(value, limit):
    return type(value) in (int, float) and math.isfinite(value) and 0 <= value <= limit


def check(cpu, gpu, summary, tet_cpu, tet_gpu):
    """Check source, mesh, matched ownership, and the user-approved limits."""
    reports = (cpu, gpu, summary, tet_cpu, tet_gpu)
    source = cpu["source_sha"]
    if len(source) != 40 or any(c not in "0123456789abcdef" for c in source):
        raise ValueError("Invalid source identity")
    if any(report["source_sha"] != source for report in reports):
        raise ValueError("Receipts must share a source SHA")
    if len({r["cpu_sha256"] for r in (cpu, gpu, tet_cpu, tet_gpu)}) != 1:
        raise ValueError("CPU binary identity differs")
    if len({gpu["gpu_sha256"], summary["gpu_binary_sha"], tet_gpu["gpu_sha256"]}) != 1:
        raise ValueError("GPU binary identity differs")
    if any(set(r["cases"]) != set(CASES) for r in (cpu, gpu, summary)):
        raise ValueError("Expected all four small cases")
    if any(set(r["cases"]) != {"tet"} or r["nonlinear_limit"] != TET_VALIDATION_STOP
           for r in (tet_cpu, tet_gpu)):
        raise ValueError("Tight stop is authorized only for the exact tet cube")

    result = {}
    for name in CASES:
        c, g, s = (report["cases"][name] for report in (cpu, gpu, summary))
        if c["mesh_sha256"] != g["mesh_sha256"]:
            raise ValueError(f"Mesh identity differs for {name}")
        if not g["aca"]["partition_matched"]:
            raise ValueError(f"ACA ownership was not matched for {name}")
        probe_errors = s["aca_per_probe_relative"]
        magnitudes = s["aca_reference_probe_magnitudes_T"]
        probes_valid = (len(probe_errors) == len(magnitudes) == 3
                        and all(0 < v < math.inf for v in magnitudes))
        if name == "tet":
            x, y = (r["cases"][name] for r in (tet_cpu, tet_gpu))
            if x["mesh_sha256"] != c["mesh_sha256"] or y["mesh_sha256"] != c["mesh_sha256"]:
                raise ValueError("Exact tet replay mesh differs")
            stop = TET_VALIDATION_STOP
        else:
            x, y, stop = c, g, TRUE_RESIDUAL
        result[name] = {
            "exact": (within(y["exact"]["state_reference_relative_l2"], EXACT_STATE)
                      and within(x["exact"]["residual"], stop)
                      and within(y["exact"]["residual"], stop)),
            "aca": (within(s["aca_cpu_gpu_state"], ACA_STATE) and probes_valid
                    and all(within(v, ACA_PROBE) for v in probe_errors)
                    and within(c["aca"]["residual"], TRUE_RESIDUAL)
                    and within(g["aca"]["residual"], TRUE_RESIDUAL)),
        }
    return {"source_sha": source, "cases": result,
            "passed": all(all(case.values()) for case in result.values())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("cpu", "gpu", "summary", "tet_cpu", "tet_gpu"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--aca-eps", required=True, type=float, choices=[ACA_EPS],
                        help="Recorded ACA epsilon of the supplied four-case run")
    args = parser.parse_args()
    files = (args.cpu, args.gpu, args.summary, args.tet_cpu, args.tet_gpu)
    result = check(*(json.loads(path.read_text(encoding="utf-8")) for path in files))
    print(json.dumps(result, indent=2))
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
