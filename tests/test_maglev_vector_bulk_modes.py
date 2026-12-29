"""Guards the slow-pole selection and residues against a rectangular-box solution."""
import math

import numpy as np
import pytest


def test_vector_bulk_box_poles_and_uniform_drive():
    """Assumes a homogeneous rectangular conductor with zero tangential trace."""
    from ngsolve import TaskManager
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.maglev.mixed_galerkin import BulkFosterVectorViaEigen

    mesh = MakeStructured3DMesh(hexes=False, nx=10, ny=4, nz=2,
                                mapping=lambda x, y, z: (5*x, 2*y, z))
    with TaskManager():
        lam, tau, residues, volume, leading, capture = BulkFosterVectorViaEigen(
            mesh, 1.0, 1.0, order=3, conductor_bnd=".*", return_capture=True)

    assert volume == pytest.approx(10)
    np.testing.assert_allclose(lam[:3], math.pi**2 * np.array([0.29, 0.41, 0.61]),
                               rtol=5e-4)
    np.testing.assert_allclose([leading[k] for k in range(3)],
                               1 / (math.pi**2 * np.array([1.04, 0.41, 1.16])),
                               rtol=1e-3)
    diagonal = np.diagonal(residues, axis1=1, axis2=2)
    assert np.max(np.abs(residues[0])) < 1e-6
    for k, expected in enumerate(np.array([40, 250, 250]) / math.pi**4):
        at_leading = np.isclose(tau, leading[k], rtol=1e-5, atol=0)
        assert diagonal[at_leading, k].sum() == pytest.approx(expected, rel=2e-3)
    assert np.all(capture > 0)
    assert np.all(capture <= 1)


@pytest.mark.parametrize("order, subdivisions, tolerance", [(1, 1, 0.45), (3, 2, 1e-3)])
def test_dominant_vector_bulk_poles_under_rotation(order, subdivisions, tolerance):
    from ngsolve import TaskManager
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.maglev.mixed_galerkin import BulkFosterVectorViaEigen

    exact = 1 / (math.pi**2 * np.array([1.04, 0.41, 1.16]))
    for angle in (-1, 1):
        c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
        mesh = MakeStructured3DMesh(
            hexes=False, nx=5*subdivisions, ny=2*subdivisions, nz=subdivisions,
            mapping=lambda x, y, z: (5*c*x-2*s*y, 5*s*x+2*c*y, z))
        with TaskManager():
            _, _, _, _, leading = BulkFosterVectorViaEigen(
                mesh, 1.0, 1.0, order=order, conductor_bnd=".*")
        np.testing.assert_allclose([leading[k] for k in range(3)], exact,
                                   rtol=tolerance)


def test_dominant_vector_bulk_combines_degenerate_residues():
    from radia.maglev.mixed_galerkin.vector_bulk import (
        _complete_pole_clusters, _dominant_pole_times,
    )

    lam = np.array([1., 2., 2.])
    coupling = np.array([[1., 1., 1.], [0.8, 0.8, 0.8], [0.8, -0.8, 0.8]])
    rotation = np.array([[1., -1.], [1., 1.]]) / math.sqrt(2)
    for rotated in (coupling[1:], rotation @ coupling[1:]):
        residues = np.vstack((coupling[:1], rotated))**2
        clusters = _complete_pole_clusters(lam, len(lam), full_spectrum=True)
        leading, winning = _dominant_pole_times(1 / lam, residues, clusters)
        assert leading == pytest.approx({0: 0.5, 1: 0.5, 2: 0.5})
        np.testing.assert_allclose(winning, 1.28)


@pytest.mark.parametrize("count, angle, scale", [(1, 0, 1), (2, 0, 1), (3, 37, 1e-3), (4, 37, 100)])
def test_vector_bulk_certifies_box_from_small_start(count, angle, scale):
    from ngsolve import TaskManager
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.maglev.mixed_galerkin import BulkFosterVectorViaEigen

    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    mesh = MakeStructured3DMesh(
        hexes=False, nx=10, ny=4, nz=2,
        mapping=lambda x, y, z: (scale*(5*c*x-2*s*y), scale*(5*s*x+2*c*y), scale*z))
    with TaskManager():
        lam, _, _, _, leading, capture = BulkFosterVectorViaEigen(
            mesh, 1., 1., n_per_dir=count, order=3, conductor_bnd=".*", return_capture=True)
    exact = 1 / (math.pi**2 * np.array([0.41 if angle else 1.04, 0.41, 1.16]))
    np.testing.assert_allclose(np.array(list(leading.values())) / scale**2, exact, rtol=1e-3)
    assert len(lam) > count
    assert np.all(capture > 0.5)


@pytest.mark.parametrize("hexes, scale", [(False, 100), (True, 1e-3)])
def test_vector_bulk_certifies_cube_or_reports_limit(hexes, scale):
    from ngsolve import TaskManager
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.maglev.mixed_galerkin import BulkFosterVectorViaEigen

    c, s = math.cos(math.radians(37)), math.sin(math.radians(37))
    mesh = MakeStructured3DMesh(
        hexes=hexes, nx=3, ny=3, nz=3,
        mapping=lambda x, y, z: (scale*(c*x-s*y), scale*(s*x+c*y), scale*z))
    with TaskManager():
        with pytest.raises(RuntimeError, match=r"after [0-9]+ kept modes.*kept fraction.*max_modes"):
            BulkFosterVectorViaEigen(
                mesh, 1., 1., n_per_dir=4, max_modes=4, order=3, conductor_bnd=".*")
        _, _, _, _, leading = BulkFosterVectorViaEigen(
            mesh, 1., 1., n_per_dir=4, order=3, conductor_bnd=".*")
    np.testing.assert_allclose(np.array(list(leading.values())) / scale**2,
                               1 / (5 * math.pi**2), rtol=3e-3)


@pytest.mark.parametrize("shape", ["box-hex", "box-tet", "sphere"])
def test_vector_bulk_discrete_sum_rule_matches_static_integral(shape):
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh
    from netgen.occ import OCCGeometry, Pnt, Sphere
    from radia.maglev.mixed_galerkin import BulkFosterVectorViaEigen

    if shape == "sphere":
        mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1)).GenerateMesh(maxh=0.7))
    else:
        mesh = MakeStructured3DMesh(
            hexes=shape == "box-hex", nx=3, ny=2, nz=2,
            mapping=lambda x, y, z: (2*x, 1.5*y, z))
    vertices = np.array([list(v.point) for v in mesh.vertices])
    cx, cy, cz = (vertices.min(axis=0) + vertices.max(axis=0)) / 2
    x, y, z = ng.x-cx, ng.y-cy, ng.z-cz
    drives = ((0, -z, y), (z, 0, -x), (-y, x, 0))
    fes = ng.HCurl(mesh, order=2, dirichlet=".*")
    u, v = fes.TnT()
    mass = ng.BilinearForm(fes)
    mass += u*v*ng.dx
    moments = []
    with ng.TaskManager():
        _, _, residues, _, _, capture = BulkFosterVectorViaEigen(
            mesh, 1., 1., order=2, conductor_bnd=".*", return_capture=True)
        mass.Assemble()
        inverse = mass.mat.Inverse(fes.FreeDofs(), inverse="sparsecholesky")
        static = ng.GridFunction(fes)
        for components in drives:
            load = ng.LinearForm(fes)
            load += (ng.CoefficientFunction(components) / 2) * v * ng.dx
            load.Assemble()
            static.vec.data = inverse * load.vec
            moments.append(ng.Integrate(static*static, mesh, order=10))
    np.testing.assert_allclose(np.diagonal(residues.sum(axis=0)) / capture,
                               moments, rtol=1e-8)

def test_vector_bulk_keeps_partial_cluster_in_unseen_budget():
    from radia.maglev.mixed_galerkin.vector_bulk import (
        _complete_pole_clusters, _dominant_pole_times,
    )

    lam = 1 + 1e-7 * np.array([0, .75, 1.25, 2, 10])
    residues = np.tile(np.array([.4, .01, .30, .24, .05])[:, None], (1, 3))
    partial = _complete_pole_clusters(lam[:3], 3, full_spectrum=False)
    end = partial[-1].stop
    assert end == 2
    _, winning = _dominant_pole_times(1 / lam[:end], residues[:end], partial)
    assert np.all(winning < residues[end:].sum(axis=0))

    complete = _complete_pole_clusters(lam, 3, full_spectrum=False)
    end = complete[-1].stop
    assert end == 4
    _, winning = _dominant_pole_times(1 / lam[:end], residues[:end], complete)
    np.testing.assert_allclose(winning, .54)
    assert np.all(winning >= residues[end:].sum(axis=0))


@pytest.mark.parametrize("count", [5, 12, 100])
def test_vector_bulk_accepts_full_positive_dimension(count):
    from ngsolve import TaskManager
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.maglev.mixed_galerkin import BulkFosterVectorViaEigen

    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1,
                                mapping=lambda x, y, z: (2.7*x, 1.4*y, z))
    with TaskManager():
        lam, _, _, _, _, capture = BulkFosterVectorViaEigen(
            mesh, 1., 1., n_per_dir=count, order=2, conductor_bnd=".*",
            return_capture=True)
    assert len(lam) == 5
    assert np.all(lam > 0)
    np.testing.assert_allclose(capture, 1, atol=1e-12)
