"""Compare CPU lattice-FFT and H-matrix on a voxel body with two voids."""

import argparse
import importlib.metadata
import json
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import ngsolve as ng
import numpy as np
import psutil
from radia import Solve
from radia.vim.lattice_topology import _lattice_mesh
from radia.vim import LatticeSolve, _lattice
from radia.vim._field_batch import field_from_solution


PROBES = np.array([
    (0, 0, .75), (.75, 0, 0), (0, .75, 0), (.6, .6, .6),
    (-.6, .6, -.6), (.6, -.6, .6),
])
OCCUPANCY_RULE = (
    "Start with all N^3 cells. Remove the central floor(N/2) by floor(N/2) "
    "square for every z index. Remove a closed cubic cavity of side floor(N/6) "
    "starting at x index 1 and centered in y and z (floor the lower index)."
)


def occupancy(n):
    if n < 16:
        raise ValueError("N must be at least 16 to separate the two voids")
    occupied = np.ones((n, n, n), dtype=bool)
    width = n // 2
    lo = (n - width) // 2
    occupied[lo:lo + width, lo:lo + width, :] = False
    k = n // 6
    center = (n - k) // 2
    occupied[1:1 + k, center:center + k, center:center + k] = False
    return occupied


def measure(n, limit, hmatrix=False):
    setup = {"kernel_generation_s": 0.0}
    native = getattr(_lattice._vim._rp, "_LatticeChargeGram", None)

    def instrument(logical, count, indices, weights, budget, generate):
        generated = 0

        def timed_generate(*args):
            nonlocal generated
            start = perf_counter()
            values = generate(*args)
            setup["kernel_generation_s"] += perf_counter() - start
            generated += 1
            if generated % 25 == 0:
                print(f"Generated {generated} kernel pairs", flush=True)
            return values

        start = perf_counter()
        operator = native(logical, count, indices, weights, budget, timed_generate)
        setup["fft_setup_including_native_overhead_s"] = (
            perf_counter() - start - setup["kernel_generation_s"]
        )
        return operator

    start = perf_counter()
    mask = occupancy(n)
    mesh = _lattice_mesh(mask, np.full(3, -0.5), 1 / n)
    field = ng.CF((0, 0, 200_000))
    with ng.TaskManager():
        options = dict(
            order=1, mu_r=1000, H_ext=field, preconditioner="mass-riesz",
            tol=1e-8, maxit=4000, leaf=32, eta=2.0, gram_eps=1e-4,
        )
        if hmatrix:
            result = Solve(mesh, **options)
        else:
            if native is None:
                raise RuntimeError("CPU lattice charge Gram requires a oneMKL-enabled Radia build")
            with patch.object(_lattice._vim._rp, "_LatticeChargeGram", instrument):
                result = LatticeSolve(mesh, Backend="cpu", ByteLimit=limit, **options)
        elapsed = perf_counter() - start
        gf = result["gfM"]
        coeff = gf.vec.FV().NumPy().copy()
        load = ng.LinearForm(gf.space)
        load += field * gf.space.TestFunction() * ng.dx
        load.Assemble()
        rhs = load.vec.FV().NumPy()
        gram = result["_charge_gram"]
        lhs = gram.apply_configured_demag(coeff, True) + gram.apply_configured_geometry_mass(coeff) / 999
        residual = float(np.linalg.norm(lhs - rhs) / np.linalg.norm(rhs))
    if not np.isfinite(residual) or residual > 1e-6:
        raise ArithmeticError(f"Linear true relative residual: {residual:.6g}")
    with ng.TaskManager():
        induced = np.asarray(field_from_solution(result, PROBES, algorithm="direct"))
    flux = 4e-7 * np.pi * (induced + np.array([0, 0, 200_000]))
    return {
        "occupied_cells": int(mask.sum()), "exterior_B_T": flux.tolist(),
        "N": n, "unknowns": int(result["ndof"]), "iterations": int(result["iters"]),
        "linear_true_relative_residual": residual, "demag": float(result["demag"]),
        "M_avg_A_per_m": np.asarray(result["M_avg"]).tolist(), **setup,
        "setup_s": result["setup_wall_s"], "solve_s": result["solve_wall_s"], "total_s": elapsed,
        "peak_working_set_bytes": psutil.Process().memory_info().peak_wset, "ByteLimit": None if hmatrix else limit,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int)
    parser.add_argument("--limit", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--hmatrix", action="store_true")
    args = parser.parse_args()
    ng.SetNumThreads(6)
    reference = json.loads(args.reference.read_text(encoding="utf-8"))
    installed = importlib.metadata.distribution("radia")
    direct_url = json.loads(installed.read_text("direct_url.json") or "{}")
    digest = direct_url.get("archive_info", {}).get("hashes", {}).get("sha256")
    if digest != reference["wheel_sha256"]:
        raise ValueError("Installed Radia wheel hash differs from the H-matrix reference")
    row = measure(args.N, args.limit, args.hmatrix)
    result = {
        "source_sha": reference["source_sha"], "wheel_sha256": reference["wheel_sha256"],
        "versions": {key: importlib.metadata.version(key) for key in reference["versions"]},
        "order_3": reference["order_3"], "threads": 6,
        "affinity": "processor group 0, logical CPUs 40-51",
        "mesh": "voxel body in unit cube", "occupancy_rule": OCCUPANCY_RULE, "exterior_probe_points_m": PROBES.tolist(), "order": 1, "mu_r": 1000,
        "H_ext_A_per_m": 200000, "backend": "hmatrix" if args.hmatrix else "lattice-fft", "preconditioner": "mass-riesz",
        "tol": 1e-8, "result": row,
    }
    args.output.write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n",
        encoding="utf-8", newline="\n",
    )


if __name__ == "__main__":
    main()
