"""Guards: the matrix-free Biot-Savart operator equals the stored assembly.
Assumes: both use the same NGSolve integration rule (order = FE order)."""

from types import SimpleNamespace

import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")

from radia.panels import calc_streamfunction as cs  # noqa: E402
from radia.stream_function import RegularizedTSVD, ACATruncatedSingularValueDecomposition  # noqa: E402

pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


PTS = np.array([[x, y, z] for x in (-0.01, 0.0, 0.01)
                for y in (-0.008, 0.012) for z in (-0.02, 0.0, 0.015)])


def _coil(quads=False):
    from netgen.occ import Cylinder, OCCGeometry, Pnt, Z
    face = Cylinder(Pnt(0, 0, -0.1), Z, r=0.05, h=0.2).faces[0]
    ngmesh = OCCGeometry(face).GenerateMesh(maxh=0.03, quad_dominated=quads)
    mesh = ng.Mesh(ngmesh)
    mesh.Curve(3)
    return mesh


def _problem(order, quads, comps):
    mesh = _coil(quads)
    fes = ng.H1(mesh, order=order, definedon=mesh.Boundaries(".*"),
                dirichlet_bbnd=".*")
    n = ng.specialcf.normal(3)
    R = cs._dof_reduction_R(SimpleNamespace(confine="on"), mesh, fes)
    dense = np.asarray((R.T @ cs._assemble_biot_savart(
        fes, n, PTS, comps).T).T)
    return fes, R, dense, cs._BiotSavartOperator(fes, n, PTS, comps, R)


@pytest.mark.parametrize("order", [1, 2, 3])
@pytest.mark.parametrize("quads", [False, True])
@pytest.mark.parametrize("comps", [[2], [0, 1, 2]])
def test_operator_equals_stored_matrix(order, quads, comps):
    _, _, dense, op = _problem(order, quads, comps)
    scale = np.abs(dense).max()
    assert op.shape == dense.shape
    rows = np.array([op._row(i) for i in range(dense.shape[0])])
    cols = np.array([op._col(j) for j in range(dense.shape[1])]).T
    assert np.abs(rows - dense).max() < 1e-12 * scale
    assert np.abs(cols - dense).max() < 1e-12 * scale
    psi = np.random.default_rng(0).normal(size=dense.shape[1])
    expected = dense @ psi
    assert np.linalg.norm(op @ psi - expected) < 1e-11 * np.linalg.norm(expected)


def test_aca_on_operator_reproduces_the_stored_solution():
    fes, R, dense, op = _problem(2, False, [2])
    M, N = dense.shape
    kw = dict(modes=M, kmax=min(M, N), aca_eps=1e-10)
    S = (R.T @ cs._seminorm(fes, "h1") @ R).tocsr()
    B = PTS[:, 2]
    phi = []
    for entry in (lambda i, j: float(dense[i, j]), op.entry):
        base = ACATruncatedSingularValueDecomposition(M, N, entry, **kw)
        alpha = 1e-3 * np.sum(base.S ** 2) / N
        phi.append(RegularizedTSVD.FromStiffness(base, S).solve(B, alpha=alpha))
    assert np.linalg.norm(phi[1] - phi[0]) < 1e-8 * np.linalg.norm(phi[0])
    assert 0.0 < op.release() <= 1.0
    assert op._rows == {} and op._cols == {}
