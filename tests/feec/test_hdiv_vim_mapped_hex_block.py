"""The public entry oracle evaluates a mapped HEX self block only once."""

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