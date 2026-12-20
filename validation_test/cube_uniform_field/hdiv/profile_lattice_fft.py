"""Profile the CPU FFT charge Gram on the fixed-box comparison masks."""

import argparse
import json
import os
from pathlib import Path
from statistics import median
from time import perf_counter

import ngsolve as ng
import numpy as np
import psutil
from threadpoolctl import threadpool_info

from radia.vim import _lattice
from radia.vim.lattice_topology import _lattice_mesh


def patterns(n):
    rng = np.random.default_rng(20261220)
    random_mask = rng.random((n, n, n)) < 0.5
    ijk = np.indices(random_mask.shape)
    connected = np.sum((ijk - (n - 1) / 2) ** 2, axis=0) <= (
        n * (3 / (8 * np.pi)) ** (1 / 3)
    ) ** 2
    for axis in range(3):
        line = [n // 2] * 3
        line[axis] = slice(None)
        connected[tuple(line)] = True
    return (("A", random_mask), ("B", connected))


def profile(mask, repeats):
    n = mask.shape[0]
    mesh = _lattice_mesh(mask, np.full(3, -0.5), 1 / n)
    binding = _lattice._vim._rp
    original = binding._LatticeChargeGram
    capture = {}

    def build(logical, count, indices, weights, byte_limit, generate):
        capture.update(logical=logical, charges=count, scatter_weights=len(weights))
        return original(logical, count, indices, weights, byte_limit, generate)

    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=1, RT=False, discontinuous=True)
        binding._LatticeChargeGram = build
        try:
            operator = _lattice._build_lattice_charge_gram(
                fes, int(psutil.virtual_memory().available * 0.8)
            )[1]
        finally:
            binding._LatticeChargeGram = original

    charge = np.random.default_rng(0).standard_normal(capture["charges"])
    with ng.TaskManager():
        expected = operator.matvec_sym(charge)
        samples = []
        production_samples = []
        for _ in range(repeats):
            start = perf_counter()
            operator.matvec_sym(charge)
            production_samples.append(perf_counter() - start)
            start = perf_counter()
            actual, phases = operator._profile_matvec_sym(charge)
            elapsed = perf_counter() - start
            np.testing.assert_allclose(actual, expected, rtol=0, atol=0)
            phases["binding_and_unattributed_s"] = elapsed - sum(phases.values())
            phases["total_s"] = elapsed
            samples.append(phases)

    grid = [2 * width - 1 for width in capture["logical"]]
    channels = 20
    frequencies = grid[0] * grid[1] * (grid[2] // 2 + 1)
    pair_count = channels * (channels + 1) // 2
    return dict(
        capture,
        active_cells=int(mask.sum()),
        padded_grid=grid,
        charge_types=channels,
        real_fft_library="oneMKL DFTI",
        transform="r2c/c2r",
        product_flops=8 * channels**2 * frequencies,
        product_symbol_bytes_minimum=16 * pair_count * frequencies,
        median_s={key: median(row[key] for row in samples) for key in samples[0]},
        production_matvec_median_s=median(production_samples),
        samples=samples,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int, choices=(20, 30))
    parser.add_argument("output", type=Path)
    parser.add_argument("--threads", type=int, default=8, choices=range(1, 9))
    args = parser.parse_args()
    ng.SetNumThreads(args.threads)
    rows = {label: profile(mask, 12) for label, mask in patterns(args.n)}
    record = dict(
        n=args.n,
        affinity=psutil.Process().cpu_affinity(),
        ngsolve_threads=args.threads,
        mkl_num_threads=os.environ.get("MKL_NUM_THREADS"),
        runtime_pools=threadpool_info(),
        patterns=rows,
    )
    args.output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
