"""Reflection reuse for directed mapped HEX BDM2 charge-Gram blocks."""

import numpy as np
import ngsolve as ng
from ngsolve.meshes import MakeStructured3DMesh
from radia.vim import _vim as vim


def _cell_gram(monkeypatch, *, perturb=False, direct=False):
    mesh = MakeStructured3DMesh(
        hexes=True, nx=2, ny=1, nz=1,
        mapping=lambda x, y, z: (x, y + 0.2*x*(1-x)*z, z),
    )
    mesh.Curve(2)
    new_gram = vim._new_hex_gram

    def cell_only(captured, **kwargs):
        data = dict(captured)
        cell = np.asarray(data["kind"]) == 0
        data["kind"] = np.asarray(data["kind"])[cell]
        data["host"] = np.asarray(data["host"])[cell]
        data["expo"] = np.asarray(data["expo"]).reshape(-1, 3)[cell].ravel()
        nodes = np.asarray(data["cell_nodes"]).reshape(2, 27, 3).copy()
        if perturb:
            nodes[1, 13, 0] += 1e-8
        if direct:
            # A distant, uncharged cell shifts the bounding-box center without
            # changing the nodes, local bases or quadrature of either charged cell.
            nodes = np.concatenate((nodes, nodes[:1] + np.array([4., 5., 6.])))
        data["cell_nodes"] = nodes.ravel()
        data["n_el"] = len(nodes)
        data["face_nodes"] = np.empty(0)
        data["n_bf"] = 0
        return new_gram(data, **kwargs)

    with monkeypatch.context() as scoped:
        scoped.setattr(vim, "_new_hex_gram", cell_only)
        with ng.TaskManager():
            _, gram, _, _ = vim._build_charge_gram_hex(
                ng.HDiv(mesh, order=2), build_hmatrix=False, glout_n=3, glin_n=3,
            )
    matrix = np.asarray([[gram.entry(i, j) for j in range(54)] for i in range(54)])
    return matrix, gram.stats()


def test_curved_mirror_pair_matches_direct_gram(monkeypatch):
    """Guards: reflection pullback and block reuse. Assumes: two mirrored Q2 cells."""
    reused, stats = _cell_gram(monkeypatch)
    direct, direct_stats = _cell_gram(monkeypatch, direct=True)
    assert stats["hex_affine_cells"] == 0
    assert stats["hex_mirror_maps"] > 0
    assert stats["hex_mirror_reused_blocks"] > 0
    assert direct_stats["hex_mirror_reused_blocks"] == 0
    assert np.linalg.norm(reused-direct) <= 1e-12*np.linalg.norm(direct)


def test_displaced_node_breaks_mirror_pair(monkeypatch):
    """Guards: node-level tolerance. Assumes: one displaced interior Q2 node."""
    actual, stats = _cell_gram(monkeypatch, perturb=True)
    direct, direct_stats = _cell_gram(monkeypatch, perturb=True, direct=True)
    assert stats["hex_mirror_reused_blocks"] == direct_stats["hex_mirror_reused_blocks"] == 0
    assert np.linalg.norm(actual-direct) <= 1e-12*np.linalg.norm(direct)
