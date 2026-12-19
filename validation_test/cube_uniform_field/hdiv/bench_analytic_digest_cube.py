"""Run linear cube scaling against the installed source-bound Radia wheel."""

import argparse
import importlib.metadata
import json
import os
from pathlib import Path

import ngsolve as ng
import numpy as np
import psutil
import radia  # Load the installed package before the benchmark adjusts sys.path.

from bench_hdiv_cube import CUBE_SIZE, DEFAULT_MU_R, H_EXT, _apply_nonlinear_profile, run_case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sha", required=True)
    parser.add_argument("--wheel-hash", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sizes", type=int, nargs="+", default=[20, 25, 30, 35, 40])
    ns = parser.parse_args()
    ng.SetNumThreads(6)
    args = argparse.Namespace(
        mesh_kind="hex", cube_size=CUBE_SIZE, h_ext=H_EXT, mu_r=DEFAULT_MU_R,
        gram_eps=1e-4, leaf=32, eta=2.0, tol=1e-8, maxit=4000,
        linear_solver="auto", preconditioner="mass-riesz", retries=1,
        nonlinear_profile="strict", newton_cg_x0=False, nl_tol=None, nl_maxit=None,
        newton_inner_tol=None, newton_warmstart=None, newton_continuation=None,
        newton_tangent_reuse=None,
    )
    _apply_nonlinear_profile(args)
    data = {
        "source_sha": ns.sha, "wheel_sha256": ns.wheel_hash,
        "order_3": f"order 3 not supported by the production capability table at {ns.sha}",
        "versions": {"radia": radia.__version__, **{
            key: importlib.metadata.version(key) for key in
            ("ngsolve-radia", "netgen-mesher-radia", "mkl")
        }},
        "threads": 6, "mkl_threads": os.environ.get("MKL_NUM_THREADS"),
        "affinity": "processor group 1, logical CPUs 8-19",
        "material": "linear", "mesh": "structured unit cube, hexahedra",
        "mu_r": DEFAULT_MU_R, "H_ext_A_per_m": H_EXT,
        "gram_eps": args.gram_eps, "leafsize": args.leaf, "eta": args.eta,
        "requested_sizes": ns.sizes, "results": [],
    }
    for size in ns.sizes:
        print(f"N={size}", flush=True)
        available = psutil.virtual_memory().available
        case = run_case(args, size, "linear", None)
        residual = case["linear_true_relative_residual"]
        if not np.isfinite(residual) or residual > 1e-6:
            raise ArithmeticError(f"Linear true relative residual: {residual:.6g}")
        case["available_memory_before_bytes"] = available
        case["demag_minus_one_third"] = case["demag"] - 1 / 3
        data["results"].append(case)
        if len(data["results"]) > 1:
            dofs = np.log([row["ndof"] for row in data["results"]])
            data["log_log_time_exponents"] = {
                key: float(np.polyfit(dofs, np.log([row[key] for row in data["results"]]), 1)[0])
                for key in ("wall_s", "setup_wall_s", "solve_wall_s")
            }
        ns.output.write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n",
            encoding="utf-8", newline="\n",
        )


if __name__ == "__main__":
    main()
