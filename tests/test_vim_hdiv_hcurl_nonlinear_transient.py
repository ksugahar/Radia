"""Guards: nonlinear DC equivalence, plateau saturation and tangent reuse."""

import ngsolve as ng
import numpy as np
import pytest

import radia
from radia.vim import PrepareHDivTransientEddy
from tests.test_vim_hdiv_hcurl_transient import _mesh


pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def test_held_mixed_material_drive_matches_dc():
    mesh = _mesh()
    h = np.array([0., .5, 1., 2., 5., 40.])
    table = np.column_stack((h, radia.MU0 * (h + np.minimum(1.5*h, 3.))))
    laws = {"inner": table, "outer": 2.}
    materials = {name: {"magnetic": law, "conductivity": 2e6 if name == "inner" else 0.}
                 for name, law in laws.items()}
    applied = ng.CF((0., 0., 1.))
    owner = PrepareHDivTransientEddy(mesh, materials, TimeStep=.1, Backend="cpu", InitialH=applied)
    initial = owner._lift(owner._m).copy()
    result = owner.Advance(applied, (0., 0., 0.), Tolerance=1e-8)
    dc = radia.Solve(mesh, bh_table=laws, H_ext=applied, order=1, nl_tol=1e-8,
                     gram_eps=1e-10, ho_far_factor=float("inf"))
    np.testing.assert_allclose(result["m"], dc["gfM"].vec.FV().NumPy(), atol=1e-7, rtol=1e-5)
    np.testing.assert_allclose(result["m"], initial, atol=1e-7, rtol=1e-5)
    assert np.linalg.norm(result["j"]) < 1e-7
    assert abs(ng.Integrate(ng.InnerProduct(result["J"], result["J"]), mesh,
                            definedon=mesh.Materials("outer"))) < 1e-14


def test_chord_and_fresh_tangents_agree_through_reversal():
    mesh = _mesh()
    h = np.array([0., .5, 1., 2., 5., 40.])
    table = np.column_stack((h, radia.MU0 * (h + np.minimum(1.5*h, 3.))))
    materials = {"inner": {"magnetic": table, "conductivity": 2e6},
                 "outer": {"magnetic": 2., "conductivity": 0.}}
    owners = [PrepareHDivTransientEddy(mesh, materials, TimeStep=.2, Backend="cpu") for _ in range(2)]
    for amplitude in (1., 5., 5.001, -5.):
        field_a = (-radia.MU0 * amplitude * ng.y, radia.MU0 * amplitude * ng.x, 0.)
        left, right = [owner.Advance((0., 0., amplitude), field_a, TangentReuse=reuse)
                       for owner, reuse in zip(owners, (True, False))]
        np.testing.assert_allclose(left["m"], right["m"], atol=2e-6, rtol=5e-6)
        np.testing.assert_allclose(left["j"], right["j"], atol=2e-6, rtol=5e-6)
        assert left["magnetic_relative_residual"] < 1e-6
        assert right["magnetic_relative_residual"] < 1e-6
        assert left["magnetic_solver"]["tangent_assemblies"] <= right["magnetic_solver"]["tangent_assemblies"]
