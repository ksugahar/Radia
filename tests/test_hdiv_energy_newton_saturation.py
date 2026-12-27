"""Regression for the default HDiv energy-Newton inner PCG."""

from time import perf_counter

import numpy as np
import pytest


def test_hdiv_energy_newton_deep_saturation(request):
    """Guards: the default preconditioner reaches a certified saturated state.

    Assumes: order-one HDiv on a coarse sphere and a saturating soft-iron law.
    """
    import ngsolve as ng
    import netgen.occ as occ
    from radia import Solve

    fields = [0, 50, 100, 200, 500, 1e3, 2e3, 5e3, 1e4, 3e4, 1e5, 3e5, 1e6]
    flux = [0, 0.30, 0.60, 1.0, 1.45, 1.7, 1.9, 2.0, 2.05, 2.1, 2.15, 2.25, 2.5]
    saturation = flux[-1] / (4e-7 * np.pi) - fields[-1]
    start = perf_counter()
    geometry = occ.OCCGeometry(occ.Sphere(occ.Pnt(0, 0, 0), 1))
    mesh = ng.Mesh(geometry.GenerateMesh(maxh=1.6, curvaturesafety=1.0))
    with pytest.warns(RuntimeWarning, match="magnetization M=B/mu0-H falls"), ng.TaskManager():
        result = Solve(mesh, bh_table=list(zip(fields, flux)), order=1,
                       H_ext=ng.CoefficientFunction((0, 0, 3e6)))
    request.node.user_properties.append(("elapsed_seconds", perf_counter() - start))
    stats = result["nonlinear_solve_stats"]
    assert stats["nonlinear_converged_final_stage"]
    assert stats["nonlinear_final_relative_residual"] <= 1e-6
    assert 0.95 * saturation < result["M_avg"][2] < 1.03 * saturation


@pytest.mark.parametrize("element", ["hex", "tet"])
def test_mirror_cut_cone_newton_reaches_reference_tolerance(tmp_path, element):
    """Guards: order-two cone Newton converges on both mirror-cut meshes.

    Assumes: the CPU side of the device agreement fixtures, with the same
    saturating material, loading and reference residual tolerance.
    """
    from tests import test_hdiv_gpu_images_device as hex_cases
    from tests import test_hdiv_gpu_images_tet_device as tet_cases

    lower, upper = (0., -.01, -.01), (.02, .01, .01)
    mesh_path = tmp_path / "cut.vol"
    if element == "hex":
        mesh = hex_cases._box(mesh_path, lower, upper, (2, 1, 1))
        tolerance = hex_cases.REFERENCE_NL_TOL
        result, _ = hex_cases._cpu_solve(
            mesh, 2, bh_table=hex_cases._BH, nl_tol=tolerance, image="-x")
    else:
        from netgen.occ import Box, Pnt

        mesh = tet_cases._occ(mesh_path, Box(Pnt(*lower), Pnt(*upper)), 0.012)
        tolerance = tet_cases.REFERENCE_NL_TOL
        _, result = tet_cases._cpu_solve(
            mesh, 2, 1, bh_table=tet_cases._BH, nl_tol=tolerance, image="-x")
    stats = result["nonlinear_solve_stats"]
    actual = stats["nonlinear_final_relative_residual"]
    assert stats["nonlinear_converged_final_stage"]
    assert actual <= tolerance, f"{element}: residual {actual:.3e} exceeds {tolerance:.3e}"


def test_saturated_corner_iron_converges():
    """Guards: the saturation solve converges on order-two tetrahedra with sharp corners.

    Assumes: a cube of six tetrahedra near saturation in an oblique field. A path that keeps
    every iterate inside the magnetization cap has not converged after 120 steps here.
    """
    import ngsolve as ng
    import radia
    from ngsolve.meshes import MakeStructured3DMesh

    mesh = MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1)
    h = np.array([0., 100., 300., 1e3, 3e3, 1e4, 3e4, 1e5, 2e5])
    m = 1.7e6 * h / (h + 800.)
    table = np.column_stack((h, radia.MU0 * (h + m)))
    with ng.TaskManager():
        result = radia.Solve(mesh, order=2, bh_table=table, H_ext=ng.CF((9e4, 0., 3e5)),
                             tol=1e-8, nl_tol=1e-7, nl_maxit=60, newton_continuation=1)
    stats = result["nonlinear_solve_stats"]
    assert stats["nonlinear_final_relative_residual"] <= 1e-7, stats
    assert stats["nonlinear_constraint_max_ratio"] <= 1., stats
    assert .6 * m[-1] < np.linalg.norm(result["M_avg"]) < m[-1], (result["M_avg"], m[-1])


def test_two_saturating_materials_meet_the_material_laws():
    """Guards: a body of two capped materials converges and satisfies the equation with H(M) of each law.

    Assumes: practically equal tables in both halves of a block, so the result is that of one material
    with M free to jump at the interface; the average M then agrees within the mesh error.
    """
    import ngsolve as ng
    import radia
    from netgen.occ import Box, Glue, OCCGeometry, Pnt

    halves = Box(Pnt(0, 0, 0), Pnt(1, 1, 1)), Box(Pnt(1, 0, 0), Pnt(2, 1, 1))
    for half, name in zip(halves, "ab"):
        half.mat(name)
    mesh = ng.Mesh(OCCGeometry(Glue(list(halves))).GenerateMesh(maxh=1.))
    h = np.array([0., 100., 300., 1e3, 3e3, 1e4, 3e4, 1e5, 2e5])
    table = np.column_stack((h, radia.MU0 * (h + 1.7e6 * h / (h + 800.))))
    other = np.column_stack((h, radia.MU0 * (h + 1.700001e6 * h / (h + 800.))))
    results = []
    for tables in (table, {"a": table, "b": other}):
        with ng.TaskManager():
            results.append(radia.Solve(mesh, order=1, bh_table=tables, H_ext=ng.CF((3e5, 0., 0.)),
                                       tol=1e-8, nl_tol=1e-7, nl_maxit=80, newton_continuation=1))
    for result in results:
        stats = result["nonlinear_solve_stats"]
        assert stats["nonlinear_final_relative_residual"] <= 1e-7, stats
        assert stats["nonlinear_constraint_max_ratio"] <= 1., stats
    one, two = (np.asarray(result["M_avg"]) for result in results)
    assert np.linalg.norm(two - one) < .03 * np.linalg.norm(one), (one, two)


@pytest.mark.parametrize("slopes, loads", [([1.], [1e-8]), ([1e-10, 1e4], [1e-11, 1e-9])],
                         ids=["weak", "weak-beside-strong"])
def test_accepted_state_meets_the_material_law_itself(slopes, loads):
    """Guards: a magnetization below the cap meets H(M), not a penalized law, also beside a stronger one.

    Assumes: uncoupled sites with H(M) = slope M and no demagnetization, so M = load / slope.
    """
    from radia.vim._planar_energy import _PlanarEnergy, _ProximalSites

    slopes, loads = np.array(slopes), np.array(loads)

    class Energy(_PlanarEnergy):
        def __init__(self):
            self.mass, self.mat = self, True

        def Assemble(self):
            pass

        def _stage(self, state, multiplier, penalty, margin):
            ones = np.ones(slopes.size)
            return [_ProximalSites(
                state[:, None], ones, ones, multiplier and multiplier[0], penalty, margin,
                lambda size, points: (slopes[points] * size, slopes[points], .5 * slopes[points] * size**2))]

        def _change(self, direction):
            return [direction[:, None]]

        def evaluate(self, state, stage=None, change=None, fraction=0.):
            [(self.tensor, density)] = self._respond(stage, change, fraction)
            return density.sum(), stage[0].field.ravel()

    class Body:
        ndof = slopes.size
        last_solve_timings = {}

        def apply_demag(self, state):
            return np.zeros_like(state)

        def _solve_mass_preconditioned_tangent(self, mass, right):
            return right / energy.tensor[:, 0, 0], np.zeros_like(right)

    energy = Energy()
    state, _, _ = energy.solve(Body(), loads, 1e-7, 40)
    np.testing.assert_allclose(state, loads / slopes, rtol=1e-6)


@pytest.mark.parametrize("field", [4e5, 1.5e6])
def test_saturated_lattice_adjoint_matches_solves_at_changed_inputs(field):
    """Guards: the lattice adjoint uses the tangent of the solved problem and holds |M| at the cap.

    Assumes: four cells partly at the cap; the references are central differences of two solves.
    A uniform density factor r on all cells equals dividing H of the material and the load by r.
    """
    import ngsolve as ng
    import radia
    from radia.vim.lattice_topology import _LatticeTopologyProblem

    h = np.array([0., 100., 300., 1e3, 3e3, 1e4, 3e4, 1e5, 2e5])
    m = 1.7e6 * h / (h + 800.)
    cells, target, step = np.ones((2, 2, 1), dtype=bool), np.zeros((1, 3)), 1e-4

    def solve(load=1., density=1., gradient=False):
        table = np.column_stack((h / density, radia.MU0 * (h / density + m)))
        applied = np.array([.3 * field, 0., field]) * load / density
        problem = _LatticeTopologyProblem(cells, np.zeros(3), np.full(3, .01), [[.03, .005, .02]],
                                          applied, table, 1 << 30)
        return problem, problem.evaluate(cells, target, gradient=gradient)

    with ng.TaskManager():
        problem, result = solve(gradient=True)
        by_load = [np.sum(solve(load=scale)[1][0]**2) for scale in (1. + step, 1. - step)]
        by_density = [np.sum((scale * solve(density=scale)[1][0])**2) for scale in (1. + step, 1. - step)]
    np.testing.assert_allclose(np.asarray(result[3]) @ problem.load, np.diff(by_load[::-1])[0] / (2. * step), rtol=5e-6)
    np.testing.assert_allclose(result[1].sum(), np.diff(by_density[::-1])[0] / (2. * step), rtol=5e-6)


def test_mixed_saturation_pointwise_cap():
    """Guards: low-weight sites meet the cap within the multiplier budget.

    Assumes: a transition cube with a pyramid between hex and tet elements.
    """
    import ngsolve as ng
    import radia
    from validation_test.hmatrix_cuda.hdiv_mixed_meshes import transition_cube

    table = [[0., 0.], [200., .8], [1000., 1.4], [5000., 1.7], [50000., 1.95], [500000., 2.6]]
    with ng.TaskManager():
        result = radia.Solve(transition_cube(), order=1, bh_table=table,
                             H_ext=ng.CF((0., 0., 8e5)), gram_eps=1e-10)
    stats = result["nonlinear_solve_stats"]
    assert stats["nonlinear_converged_final_stage"]
    assert stats["nonlinear_constraint_max_ratio"] <= 1.
    assert stats["nonlinear_final_relative_residual"] <= 1e-6
