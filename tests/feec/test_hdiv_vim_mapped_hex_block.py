"""Mapped HEX charge-Gram assembly contracts.

Guards: one integration per cached self block, and counters bounded to HACApK fill.
Assumes: the production BDM2 route and an isolated, warped Q2 cell.
"""

import pytest

ng = pytest.importorskip("ngsolve")

from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402
from radia.vim import _vim  # noqa: E402


def test_bdm2_mapped_hex_entries_share_one_cell_block():
    mesh = MakeStructured3DMesh(
        hexes=True, nx=1, ny=1, nz=1,
        mapping=lambda x, y, z: (x + 0.2*y*z, y, z),
    )
    mesh.Curve(2)
    with ng.TaskManager():
        _, gram, _, _ = _vim._build_charge_gram_hex(
            ng.HDiv(mesh, order=2), build_hmatrix=False,
            glout_n=3, glin_n=3,
        )

    before = gram.stats()
    assert before["hex_affine_cells"] == 0
    assert gram.entry(0, 0) > 0
    first = gram.stats()
    assert first["hex_blk_general_near"] == before["hex_blk_general_near"] + 1
    assert first["hex_general_shared_misses"] == before["hex_general_shared_misses"] + 1

    assert gram.entry(0, 1) == pytest.approx(gram.entry(1, 0), rel=1e-14)
    assert gram.entry(26, 26) > 0
    after = gram.stats()
    assert after["hex_blk_general_near"] == first["hex_blk_general_near"]
    assert after["hex_general_shared_misses"] == first["hex_general_shared_misses"]

def test_hacapk_build_counts_exclude_later_entry_requests():
    mesh = MakeStructured3DMesh(
        hexes=True, nx=1, ny=1, nz=1,
        mapping=lambda x, y, z: (x + 0.2*y*z, y, z),
    )
    mesh.Curve(2)
    with ng.TaskManager():
        _, gram, _, _ = _vim._build_charge_gram_hex(
            ng.HDiv(mesh, order=2), glout_n=3, glin_n=3,
        )

    stats = gram.stats()
    assert stats["build_entry_requests"] == stats["build_dense_entries"] > 0
    assert stats["build_aca_samples"] == 0
    assert stats["build_directed_galerkin_integrals"] >= 27**2
    assert stats["build_entry_requests_over_n_squared"] == pytest.approx(
        stats["build_entry_requests"] / stats["n_dof"]**2
    )
    gram.entry(0, 26)
    assert gram.stats()["build_entry_requests"] == stats["build_entry_requests"]
