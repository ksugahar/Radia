"""Flat HEX pairs must leave the exponentially convergent BDM1 pair rules.

The pair-domain Duffy rule and the plain pair product rule converge
exponentially on well-shaped hosts, but each sees a feature of relative width
1/AR on a host of aspect ratio AR -- the gap in the product rule, the angular
1/X of the cone in the Duffy rule -- so their rate is divided by AR.  Measured
2026-09-20 against analytic-reduced references (constant-monomial entries of a
single a x a x a/AR hex, a = 0.1 m), relative error:

    AR                         1      3      8     20     100
    side-face self (Duffy)   4e-9   8e-6   3e-4   1e-2    9e-2
    opposite faces (product) 2e-9   4e-5   9e-3   1e-1    1e+0
    graded near tensor       2e-6   6e-5   8e-5   2e-5    5e-5

Those block errors cost the assembled Gram its definiteness: with the Duffy
family on every near pair the smallest eigenvalue of one flattened unit hex ran
+2.5e-7 at AR 12 and -9.2e-5 at AR 14, and a 100 x 100 x 1 mm shield cell
reached -3.46 against a largest eigenvalue of 26.8, which broke the shield solve
down in CG at iteration 11.  Above the measured boundary the graded near tensor
rule is used instead; it restores definiteness and is flat in AR.

Definiteness is not accuracy: up to AR 12 the Gram stays definite, but a plate
magnetized across its thickness was 14 % high at AR 10.  The threshold is
therefore 5.  A flatter pair has no consistent shape derivative and raises there.
"""

from __future__ import annotations

import numpy as np
import pytest

from tests import isolated_radia_script

import ngsolve

import ngsolve as ng
from ngsolve.meshes import MakeStructured3DMesh

SHAPE_LIMIT = 5.0


def _gram(aspect_ratio, nx=1, ny=1):
    from radia.vim._vim import _charge_basis_hex, build_charge_gram

    mesh = MakeStructured3DMesh(
        hexes=True, nx=nx, ny=ny, nz=1,
        mapping=lambda x, y, z: (x, y, z / aspect_ratio))
    fes = ng.HDiv(mesh, order=1)
    with ng.TaskManager():
        _charge_basis_hex(fes, cob_quad=3)
        _, gram, _ = build_charge_gram(fes, eps=1e-10, leafsize=256, eta=2.0)
    n = int(gram.stats()["n_dof"])
    dense = np.array([[gram.entry(i, j) for j in range(n)] for i in range(n)])
    return gram, 0.5 * (dense + dense.T)


@pytest.mark.parametrize("aspect_ratio", [1.0, 5.0])
def test_up_to_the_shape_limit_nothing_is_routed(aspect_ratio):
    gram, dense = _gram(aspect_ratio)
    stats = gram.stats()
    assert stats["hex_exponential_rule_max_anisotropy"] == pytest.approx(SHAPE_LIMIT, rel=1e-6)
    assert stats["hex_pair_anisotropy_graded"] == 0.0, (
        "a pair at or below the shape limit must stay on the "
        "Duffy family, which is the only one with a consistent shape "
        "derivative")
    assert np.linalg.eigvalsh(dense)[0] > 0.0


@pytest.mark.parametrize("aspect_ratio", [8.0, 14.0, 20.0, 100.0])
def test_beyond_the_limit_routing_restores_definiteness(aspect_ratio):
    gram, dense = _gram(aspect_ratio)
    assert gram.stats()["hex_pair_anisotropy_graded"] > 0.0
    smallest = np.linalg.eigvalsh(dense)[0]
    assert smallest > 0.0, (
        f"flat hex AR {aspect_ratio} still indefinite: lambda_min {smallest:.3e}")


def test_a_plate_of_aspect_ten_has_the_order_two_magnetization():
    """Guards: accuracy inside the range where the exponential rules stay definite; the magnetization was 14 % high.
    Assumes: the reference is the divided BDM2 solve of the same mesh, 0.2 % away for BDM1."""
    import radia
    mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=2, nz=1, mapping=lambda x, y, z: (x, y, z / 20.0))
    result = radia.Solve(mesh, order=1, mu_r=1000.0, H_ext=ng.CF((0, 0, 1e5)), tol=1e-10)
    value = float(np.asarray(result["M_avg"])[2])
    assert abs(value / 117008.5685 - 1.0) < 5e-3, value


def test_the_duffy_family_is_what_loses_definiteness(monkeypatch):
    """The routing is load-bearing, not incidental.

    Raising the threshold puts the flat pair back on the Duffy family, which is
    the configuration that produced the negative eigenvalues; the knob exists
    so that comparison runs on one binary.
    """
    monkeypatch.setenv("RADIA_HDIV_HEX_MAX_ANISOTROPY", "1e9")
    import os
    import subprocess
    import sys
    from pathlib import Path

    root = Path(__file__).resolve().parents[2]
    script = (
        "import numpy as np, ngsolve as ng\n"
        "from ngsolve.meshes import MakeStructured3DMesh\n"
        "from radia.vim._vim import _charge_basis_hex, build_charge_gram\n"
        "m = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1,"
        " mapping=lambda x, y, z: (x, y, z/20.0))\n"
        "f = ng.HDiv(m, order=1)\n"
        "with ng.TaskManager():\n"
        "    _charge_basis_hex(f, cob_quad=3)\n"
        "    _, g, _ = build_charge_gram(f, eps=1e-10, leafsize=256, eta=2.0)\n"
        "n = int(g.stats()['n_dof'])\n"
        "G = np.array([[g.entry(i, j) for j in range(n)] for i in range(n)])\n"
        "print(np.linalg.eigvalsh(0.5*(G+G.T))[0])\n")
    script = isolated_radia_script(script)
    out = subprocess.run([sys.executable, "-I", "-c", script], capture_output=True,
                         text=True, encoding="utf-8", errors="replace",
                         cwd=str(root), check=False)
    assert out.returncode == 0, out.stderr
    assert float(out.stdout.strip().splitlines()[-1]) < 0.0, (
        "the Duffy family no longer loses definiteness on a flat hex, so this "
        "routing may no longer be needed")


def test_a_routed_pair_refuses_its_shape_derivative():
    """A Gram block integrated on the graded rule has no consistent
    directional derivative, so it must raise rather than return a 2 %
    inconsistent gradient."""
    from radia.vim._vim import _charge_basis_hex, build_charge_gram

    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1,
                                mapping=lambda x, y, z: (x, y, z / 20.0))
    fes = ng.HDiv(mesh, order=1)
    with ng.TaskManager():
        cb = _charge_basis_hex(fes, cob_quad=3)
        _, gram, _ = build_charge_gram(fes, eps=1e-10, leafsize=256, eta=2.0)
    cells = np.asarray(cb["cell_nodes"]).reshape(-1, 27, 3)
    faces = np.asarray(cb["face_nodes"]).reshape(-1, 9, 3)
    velocity = np.array([0.021, -0.017, 0.013])
    with pytest.raises(RuntimeError, match=r"length-scale ratio .* > 5\.0.*BDM1 \(order 1\)"):
        gram.hex_charge_gram_directional_derivative(
            np.zeros_like(cells) + velocity, np.zeros_like(faces) + velocity)


def test_the_dilation_identity_still_holds_below_the_limit():
    """Euler homogeneity of degree -1 on a pair that stays on the Duffy
    family, which is what the routing must not disturb."""
    from radia.vim._vim import _charge_basis_hex, build_charge_gram

    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1,
                                mapping=lambda x, y, z: (x, y, z / 4.0))
    fes = ng.HDiv(mesh, order=1)
    with ng.TaskManager():
        cb = _charge_basis_hex(fes, cob_quad=3)
        _, gram, _ = build_charge_gram(fes, eps=1e-10, leafsize=256, eta=2.0)
    cells = np.asarray(cb["cell_nodes"]).reshape(-1, 27, 3)
    faces = np.asarray(cb["face_nodes"]).reshape(-1, 9, 3)
    scaling = np.asarray(
        gram.hex_charge_gram_directional_derivative(cells, faces))
    n = scaling.shape[0]
    value = np.array([[gram.entry(i, j) for j in range(n)] for i in range(n)])
    np.testing.assert_allclose(scaling, -value, rtol=3e-10, atol=3e-13)


@pytest.mark.parametrize("curvature", [0.0, 1e-8, 0.1])
def test_touching_pairs_equal_their_pointwise_derivative(curvature):
    """Guards: the sum-factorized touching rule, on straight and on slightly curved edges. Assumes: a kernel 1/r under
    dilation, so that the derivative, which takes the same points one by one, is minus the matrix."""
    from radia.vim import _vim

    mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=2, nz=1,
                                mapping=lambda x, y, z: (x + 0.2 * x * y, y + 0.2 * y * z, z + 0.2 * z * x))
    with ng.TaskManager():
        basis = dict(_vim._charge_basis_hex(ng.HDiv(mesh, order=1), cob_quad=3))
        for name in ("cell_nodes", "face_nodes"):
            nodes = np.array(basis[name], dtype=float).reshape(-1, 3)
            nodes[:, 0] += curvature * nodes[:, 1]**2
            basis[name] = nodes.reshape(np.shape(basis[name]))
        gram = _vim._new_hex_gram(basis, glout_n=4, glin_n=5, glnear_n=8, glin_self_n=8, glpair_n=6, glpair_affine_n=6)
        scaling = np.asarray(gram.hex_charge_gram_directional_derivative(
            np.asarray(basis["cell_nodes"]).reshape(-1, 27, 3), np.asarray(basis["face_nodes"]).reshape(-1, 9, 3)))
        value = np.array([[gram.entry(i, j) for j in range(len(scaling))] for i in range(len(scaling))])
    assert gram.stats()["hex_pair_anisotropy_graded"] == 0.0
    hosts = [np.asarray(basis["cell_nodes"]).reshape(-1, 27, 3), np.asarray(basis["face_nodes"]).reshape(-1, 9, 3)]
    corners = [{tuple(p) for p in np.round(hosts[k][h], 9)} for k, h in zip(np.asarray(basis["kind"]), np.asarray(basis["host"]))]
    touching = np.array([[not a.isdisjoint(b) for b in corners] for a in corners])
    assert 0 < touching.sum() < touching.size
    error = np.abs(scaling + value) / np.sqrt(np.outer(np.diag(value), np.diag(value))) * touching
    assert error.max() < 1e-12, (error.max(), np.unravel_index(error.argmax(), error.shape))
