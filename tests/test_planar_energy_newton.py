"""Guards: closed-ball constitutive derivatives on both sides of saturation."""
import numpy as np
import pytest

from radia import MU0
from radia.vim._planar_energy import _PlanarMaterial


@pytest.mark.parametrize("q", [np.array([[1., 2.]]), np.array([[1.7, 2.3]])])
def test_planar_energy_material_derivatives(q):
    law = _PlanarMaterial([[0., 0.], [1., 3. * MU0], [2., 5. * MU0]])
    direction = np.array([[0.6, -0.8]])
    epsilon = 1e-5
    gradient, tangent, _ = law.evaluate(q)
    plus, _, upper = law.evaluate(q + epsilon * direction)
    minus, _, lower = law.evaluate(q - epsilon * direction)
    assert (upper - lower) / (2 * epsilon) == pytest.approx(
        np.sum(gradient * direction), rel=1e-8)
    np.testing.assert_allclose((plus - minus) / (2 * epsilon),
                               np.einsum("nij,nj->ni", tangent, direction), rtol=1e-8)


@pytest.mark.parametrize("geometry_order", [1, 2])
def test_planar_energy_uniform_cylinder_saturation(geometry_order):
    """Guards: the public solve enforces the finite-field saturation plateau."""
    import ngsolve as ng
    import radia
    from netgen.geom2d import SplineGeometry

    from radia.vim._planar_energy import _PlanarEnergy

    geometry = SplineGeometry()
    geometry.AddCircle((0, 0), 1.)
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=0.4))
    mesh.Curve(geometry_order)
    table = [[0., 0.], [1., 3. * MU0], [2., 5. * MU0]]
    with ng.TaskManager():
        full = radia.Solve(mesh, H_ext=ng.CoefficientFunction((6., 0.)),
                           bh_table=table, newton_tangent_reuse=False)
        result = radia.Solve(mesh, H_ext=ng.CoefficientFunction((6., 0.)), bh_table=table)
        energy = _PlanarEnergy(result["body"].fes, table)
        energy.evaluate(result["m"])
        samples = energy.samples.vec.FV().NumPy().reshape(2, -1).T
        if geometry_order == 1:
            assert energy.vertices is not None
            vertices = energy.vertices.sample(energy.magnetization)
            assert np.all(np.linalg.norm(vertices, axis=1) <= energy.vertices.caps)
    # H_int = H_ext - M/2 for a long circular cylinder in transverse H.
    # At M=3, H_int=4.5 is beyond the last table row (H=2).
    np.testing.assert_allclose(result["M_avg"], [3., 0.], atol=3e-5)
    assert np.all(np.linalg.norm(samples, axis=1) <= energy.caps)
    assert result["solve_timings"]["tangent_assemblies"] <= result["iters"]
    assert full["solve_timings"]["tangent_assemblies"] == full["iters"]
    assert np.linalg.norm(result["m"] - full["m"]) <= 1e-6 * np.linalg.norm(full["m"])

def test_energy_tangent_refresh_tracks_contraction():
    """Guards: tangent refresh follows accepted residual contraction."""
    from radia.vim._solve import _refresh_energy_tangent

    residuals = [10., 5., 0.4, 0.05, 0.001]
    previous = [None, *residuals[:-1]]
    assert [_refresh_energy_tangent(True, p, r) for p, r in zip(previous, residuals)] == [
        True, True, False, True, False]
    assert all(_refresh_energy_tangent(False, p, r) for p, r in zip(previous, residuals))


def test_planar_static_material_setup_tracks_table_content():
    """Guards: a body reuses equal material data and rebuilds after an in-place edit."""
    import ngsolve as ng
    import radia
    from netgen.geom2d import SplineGeometry

    geometry = SplineGeometry()
    geometry.AddCircle((0, 0), 1.)
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=0.4))
    applied = ng.CoefficientFunction((1., 0.))
    table = [[0., 0.], [1., 3. * MU0], [2., 6. * MU0]]
    with ng.TaskManager():
        first = radia.Solve(mesh, H_ext=applied, bh_table=table)
        body = first["body"]
        load = body.project(applied)
        prepared = body._material_energy[1]
        repeated, _, _ = body.SolveNonlinear([row[:] for row in table], load)
        assert body._material_energy[1] is prepared
        assert np.linalg.norm(repeated - first["m"]) <= 1e-6 * np.linalg.norm(first["m"])

        table[1][1] = 4. * MU0
        table[2][1] = 8. * MU0
        changed, _, _ = body.SolveNonlinear(table, load)
        assert body._material_energy[1] is not prepared
        fresh = radia.Solve(mesh, H_ext=applied, bh_table=table)
        assert np.linalg.norm(changed - fresh["m"]) <= 1e-6 * np.linalg.norm(fresh["m"])
