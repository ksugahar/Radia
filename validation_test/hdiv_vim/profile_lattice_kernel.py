"""Diagnostic timing of unchanged native lattice kernel entries by offset route."""

import argparse
import json
from collections import defaultdict
from importlib.metadata import distribution, version
from math import prod
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import ngsolve as ng
import numpy as np
import psutil
from radia.vim import LatticeSolve, _lattice
from radia.vim.lattice_topology import _lattice_mesh


def profiles(n, budget):
    shape = (2*n + 1,) * 3
    width = prod(shape)
    wrapped = np.indices(shape).reshape(3, -1).T
    offsets = -np.where(wrapped <= n, wrapped, wrapped - (2*n + 1))
    half = np.full((4, 3), .5)
    half[1:, :] -= .5 * np.eye(3)
    labels = ("far", "near_disjoint", "touching", "self")
    process = psutil.Process()
    counts = defaultdict(int)
    times = defaultdict(float)
    kernel_times = []
    native = _lattice._vim._rp._LatticeChargeGram
    make_gram = _lattice._vim._new_hex_gram
    evidence = {}
    bounds = {}

    def slices(family_a, family_b):
        key = (family_a, family_b)
        if key not in bounds:
            a, b = half[family_a], half[family_b]
            # Cartesian-host radii are half-diagonals. Use the closed near band
            # with the native near-grade default of 1, plus all touching boxes.
            delta = offsets + b - a
            distance = np.linalg.norm(delta, axis=1)
            near = distance <= np.linalg.norm(a) + np.linalg.norm(b) + 1e-12
            touching = np.all(np.abs(delta) <= a+b+1e-12, axis=1)
            index = np.where(touching, 2, near.astype(np.int8))
            if family_a == family_b:
                index[0] = 3
            ends = np.r_[0, np.flatnonzero(np.diff(index)) + 1, width]
            bounds[key] = [(int(i), int(j), labels[index[i]]) for i, j in zip(ends[:-1], ends[1:])]
        return bounds[key]

    class InstrumentedGram:
        def __init__(self, gram):
            self.gram = gram

        def _FillLatticeKernel(self, target, source, stride, output):
            families = [0, 8, 12, 16]
            a = families.index(target // width)
            b = families.index(source // width)
            for i, j, label in slices(a, b):
                start = perf_counter()
                self.gram._FillLatticeKernel(target, source + i*stride, stride, output[i:j])
                times[label] += perf_counter() - start
                counts[label] += j-i

    def build_native(logical, count, indices, weights, limit, generate):
        canonical = None

        def wrap_gram(*args, **kwargs):
            nonlocal canonical
            canonical = make_gram(*args, **kwargs)
            return InstrumentedGram(canonical)

        def timed(a, b, padded):
            if tuple(padded) != shape:
                raise ValueError(f"Unexpected padded shape: {padded}")
            start = perf_counter()
            values = generate(a, b, padded)
            kernel_times.append(perf_counter() - start)
            if len(kernel_times) % 25 == 0:
                print("generated pairs", len(kernel_times), flush=True)
            return values

        initial = {t.id: t.user_time + t.system_time for t in process.threads()}
        start = perf_counter()
        with patch.object(_lattice._vim, "_new_hex_gram", wrap_gram):
            operator = native(logical, count, indices, weights, limit, timed)
        elapsed = perf_counter() - start
        threads = sorted(
            (t.user_time + t.system_time - initial.get(t.id, 0) for t in process.threads()),
            reverse=True,
        )
        evidence.update(
            padded_shape=shape, kernel_pairs=len(kernel_times), entries=sum(counts.values()),
            kernel_seconds=sum(kernel_times), time_per_entry_s=sum(kernel_times)/sum(counts.values()),
            constructor_overhead_and_fft_s=elapsed-sum(kernel_times), thread_cpu_s=threads,
            native_canonical_stats=dict(canonical.stats()), offsets={
                k: {"entries": counts[k], "fill_s": times[k]} for k in labels
            },
        )
        return operator

    field = ng.CF((0, 0, 200_000))
    mesh = _lattice_mesh(np.ones((n, n, n), dtype=bool), np.full(3, -.5), 1/n)
    with ng.TaskManager():
        with patch.object(_lattice._vim._rp, "_LatticeChargeGram", build_native):
            result = LatticeSolve(
                mesh, Backend="cpu", ByteLimit=budget, H_ext=field, mu_r=1000, order=1,
                preconditioner="mass-riesz", tol=1e-8, maxit=4000, leaf=32, eta=2, gram_eps=1e-4,
            )
        gram = result["_charge_gram"]
        gf = result["gfM"]
        m = gf.vec.FV().NumPy().copy()
        load = ng.LinearForm(gf.space)
        load += field * gf.space.TestFunction() * ng.dx
        load.Assemble()
        rhs = load.vec.FV().NumPy()
        residual = float(np.linalg.norm(
            gram.apply_configured_demag(m, True) + gram.apply_configured_geometry_mass(m)/999 - rhs
        ) / np.linalg.norm(rhs))
    if not np.isfinite(residual) or residual > 1e-6:
        raise ArithmeticError(f"Linear true relative residual: {residual:.6g}")
    evidence.update(
        N=n, solve_s=result["solve_wall_s"], cpp_solve_timings=result.get("cpp_solve_timings"),
        demag=float(result["demag"]), M_avg_A_per_m=np.asarray(result["M_avg"]).tolist(),
        linear_true_relative_residual=residual, peak_working_set_bytes=process.memory_info().peak_wset,
        ByteLimit=budget,
    )
    return evidence


if __name__ == "__main__":
    import os
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("N", type=int)
    parser.add_argument("--limit", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    ng.SetNumThreads(6)
    digest = json.loads(distribution("radia").read_text("direct_url.json"))["archive_info"]["hashes"]["sha256"]
    if digest != "09c495519842a07a204258a472983247da2b9121d2a84227caacb90aec47a998":
        raise ValueError("Unexpected wheel")
    os.environ["RADIA_HDIV_BLOCK_CACHE_STATS"] = "1"
    record = {
        "source_sha": "c41d76985b455eb69f042e8765cca4aac6e6ab2a", "wheel_sha256": digest,
        "versions": {k: version(k) for k in ("radia", "ngsolve-radia", "netgen-mesher-radia", "mkl")},
        "affinity": "processor group 0, logical CPUs 40-51", "threads": 6,
        "diagnostics": "Native cache counters enabled; ordered contiguous calls split at offset class boundaries.",
        "memory_traffic": None,
        "case": profiles(args.N, args.limit),
    }
    args.output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")
