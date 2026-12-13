"""Guards: closed-ball constitutive derivatives on both sides of saturation."""
import numpy as np
import pytest

from radia import MU0
from radia.vim._planar_energy import _PlanarMaterial


@pytest.mark.parametrize("q", [np.array([[1., 2.]]), np.array([[12., 15.]])])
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
    if np.linalg.norm(q) > 10.:
        projected = q - gradient / law.penalty
        assert np.linalg.norm(projected) == pytest.approx(law.cap)


def test_planar_energy_uniform_cylinder_saturation():
    """Guards: the public solve enforces the finite-field saturation plateau."""
    import ngsolve as ng
    import radia
    from netgen.geom2d import SplineGeometry

    from radia.vim._planar_energy import _PlanarEnergy

    geometry = SplineGeometry()
    geometry.AddCircle((0, 0), 1.)
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=0.4))
    mesh.Curve(2)
    table = [[0., 0.], [1., 3. * MU0], [2., 5. * MU0]]
    with ng.TaskManager():
        result = radia.Solve(mesh, H_ext=ng.CoefficientFunction((6., 0.)), bh_table=table)
        energy = _PlanarEnergy(result["body"].fes, table)
        energy.evaluate(result["m"])
        samples = energy.samples.vec.FV().NumPy().reshape(2, -1).T
    # H_int = H_ext - M/2 for a long circular cylinder in transverse H.
    # At M=3, H_int=4.5 is beyond the last table row (H=2).
    np.testing.assert_allclose(result["M_avg"], [3., 0.], atol=3e-5)
    assert np.all(np.linalg.norm(samples, axis=1) <= energy.caps)
