"""Guards: canonical lattice host-block channel and offset placement.

Assumes: the Windows CPU lattice entry rules captured from c41d7698.
"""

from pathlib import Path

import ngsolve as ng
import numpy as np
import pytest

from radia.vim import _lattice
from radia.vim.lattice_topology import _lattice_mesh


def test_lattice_kernel_matches_pinned_direct_table(monkeypatch):
    binding = _lattice._vim._rp
    if not hasattr(binding, "_LatticeChargeGram"):
        pytest.skip("CPU lattice charge Gram requires oneMKL")
    mesh = _lattice_mesh(np.ones((2, 2, 2), dtype=bool), np.full(3, -0.5), 0.5)
    rows = []

    def capture(logical, count, indices, weights, byte_limit, generate):
        shape = tuple(2 * size - 1 for size in logical)
        for a in range(20):
            for b in range(a, 20):
                rows.append(generate(a, b, shape))

    monkeypatch.setattr(binding, "_LatticeChargeGram", capture)
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=1, RT=False, discontinuous=True)
        _lattice._build_lattice_charge_gram(fes, 2**30)
    # radia 5.6.0 cp312 Windows CPU wheel at c41d7698,
    # SHA-256 09c495519842a07a204258a472983247da2b9121d2a84227caacb90aec47a998.
    with np.load(Path(__file__).with_name("lattice_kernel_c41d7698.npz")) as fixture:
        np.testing.assert_allclose(rows, fixture["kernels"], rtol=1e-12, atol=0)