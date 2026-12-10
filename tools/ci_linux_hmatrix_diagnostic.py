"""Collect hosted H-matrix exactness evidence without changing the pytest gate."""
import json
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET


NODE = ("tests/test_topology_optimization.py::"
        "test_configured_hmatrix_preserves_active_principal_submatrix")
MKL_SINGLE = {"MKL_NUM_THREADS": "1", "MKL_DYNAMIC": "FALSE"}
NGSOLVE_SINGLE = {"NGS_NUM_THREADS": "1", "RADIA_TEST_NGSOLVE_THREADS": "1"}
VARIANTS = {
    "baseline": {},
    "mkl-compatible": {"MKL_CBWR": "COMPATIBLE"},
    "mkl-single": MKL_SINGLE,
    "ngsolve-single": NGSOLVE_SINGLE,
    "combined": {"MKL_CBWR": "COMPATIBLE", **MKL_SINGLE, **NGSOLVE_SINGLE},
}
ENV_KEYS = ("OMP_NUM_THREADS", "MKL_THREADING_LAYER", "MKL_CBWR",
            "MKL_NUM_THREADS", "MKL_DYNAMIC", "NGS_NUM_THREADS",
            "RADIA_TEST_NGSOLVE_THREADS", "MKL_VERBOSE")


def diagnose(evidence, env):
    evidence.mkdir()
    summary = {}
    for name, overrides in VARIANTS.items():
        variant_env = dict(env, **overrides, MKL_VERBOSE="1")
        junit = evidence / f"{name}.xml"
        arrays = evidence / f"{name}-comparisons.json"
        command = [sys.executable, "-I", __file__, str(junit), str(arrays)]
        with (evidence / f"{name}.log").open("w", encoding="utf-8") as log:
            process = subprocess.Popen(command, env=variant_env, text=True,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            gemm = None
            with process:
                for line in process.stdout:
                    if line.startswith("MKL_VERBOSE") and "(" in line:
                        if gemm is None and "DGEMM(" in line:
                            gemm = line.strip()
                            log.write(line)
                        continue
                    log.write(line)
                status = process.wait()
        cases = list(ET.parse(junit).iter("testcase"))
        if (status not in (0, 1) or len(cases) != 1 or
                cases[0].get("name") != NODE.split("::")[1] or
                cases[0].find("skipped") is not None or cases[0].find("error") is not None or
                (cases[0].find("failure") is not None) != (status == 1) or
                not arrays.is_file() or gemm is None):
            raise RuntimeError(f"{name} did not capture the requested test and MKL DGEMM")
        summary[name] = {
            "exit_code": status,
            "environment": {key: variant_env.get(key) for key in ENV_KEYS},
            "first_dgemm": gemm,
            "comparisons": json.loads(arrays.read_text(encoding="utf-8")),
        }
        print(f"H-matrix diagnostic {name}: pytest exit {status}", flush=True)
    return summary


def run_node(junit, comparisons):
    import numpy as np
    import pytest

    target, function = NODE.split("::")
    source = Path(target).resolve()
    assert_lines = [number for number, line in enumerate(
        source.read_text(encoding="utf-8").splitlines(), 1)
        if line.strip() in (
            "np.testing.assert_array_equal(pruned[:,~active],0.0)",
            "np.testing.assert_array_equal(pruned_dirty,pruned)",
            "np.testing.assert_array_equal(explicitly_full,full)",
        ) or line.strip().startswith("assert np.all(row_relative <= row_limit),")]
    if len(assert_lines) != 4:
        raise RuntimeError("Expected the H-matrix row-norm assertion and three exact checks")

    def observe(frame, event, arg):
        if event != "line" or frame.f_lineno != assert_lines[0]:
            return observe
        module_path = Path(sys.modules["radia"].__file__).resolve()
        if not module_path.is_relative_to(Path(sys.prefix).resolve()):
            raise RuntimeError(f"Diagnostic imported Radia outside the acceptance venv: {module_path}")
        local = frame.f_locals
        active = local["active"]
        pruned, full = local["pruned"], local["full"]
        pairs = ((pruned[:, active], full[:, active]),
                 (pruned[:, ~active], 0.0), (local["pruned_dirty"], pruned),
                 (local["explicitly_full"], full))
        checks = []
        for line, (actual, expected) in zip(assert_lines, pairs, strict=True):
            difference = actual - expected
            checks.append({"line": line, "entries": actual.size,
                           "different": int(np.count_nonzero(actual != expected)),
                           "max_abs": float(np.max(np.abs(difference)))})
        checks[0]["relative_row_differences"] = local["row_relative"].tolist()
        checks[0]["relative_row_limit"] = local["row_limit"]
        comparisons.write_text(json.dumps({
            "assertions": checks,
            "radia_module": str(module_path),
            "full_leaf_counts": local["full_stats"],
            "pruned_leaf_counts": local["active_stats"],
        }, indent=2) + "\n", encoding="utf-8")
        return None

    def trace(frame, event, arg):
        if event == "call" and frame.f_code.co_name == function and frame.f_code.co_filename == str(source):
            return observe
        return None

    sys.settrace(trace)
    try:
        return pytest.main([NODE, "-vv", "-s", "--tb=long", f"--junitxml={junit}"])
    finally:
        sys.settrace(None)


if __name__ == "__main__":
    raise SystemExit(run_node(*(Path(arg) for arg in sys.argv[1:])))
