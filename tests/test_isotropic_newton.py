"""Guards: explicit Newton matrices and public solves agree with the energy AD."""

import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
from radia._isotropic_newton import radial_hessian_form
from radia.scalar_potential_solver import _build_bh_spline_law
from radia.vector_potential_solver import VectorPotentialSolver, _coercive_bh_law
from tests.test_mixed_omega_newton import case, run
from tests.test_vector_potential_newton_source_quadrature import _tet_mesh


@pytest.mark.parametrize("route", ["omega", "a"])
def test_radial_hessian_at_origin_knot_and_tail(route):
    table = [[0., 0.], [100., 0.5], [2000., 1.]]
    if route == "omega":
        _, energy, endpoint = _build_bh_spline_law(table)
        knot, smoothing = 2000., 1e-24
    else:
        _, energy, tail = _coercive_bh_law(*np.asarray(table)[:, ::-1].T)
        endpoint = tail["B_max_ext"]
        knot, smoothing = 1., 1e-12

    mesh = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=1.))
    fes = ng.VectorL2(mesh, order=0)
    u, v = fes.TnT()
    state = ng.GridFunction(fes)
    radius = ng.sqrt(ng.InnerProduct(u, u) + smoothing)
    reference = ng.BilinearForm(fes)
    reference += ng.SymbolicEnergy(energy(radius))
    tangent = ng.BilinearForm(fes)
    tangent += ng.SymbolicBFI(radial_hessian_form(energy, state, u, v, smoothing))

    for field in (0., knot * (1 - 1e-8), knot, knot * (1 + 1e-8), 2 * endpoint):
        state.Set(ng.CF((field, 0., 0.)))
        reference.AssembleLinearization(state.vec)
        tangent.Assemble()
        expected = reference.mat.AsVector().FV().NumPy()
        actual = tangent.mat.AsVector().FV().NumPy()
        relative = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
        assert relative <= 1e-12, (route, field, relative)


def _newton_against_ad(monkeypatch, solve):
    """Use the live residual integrators as the previous assembly oracle."""
    assemble = ng.BilinearForm.Assemble
    apply = ng.BilinearForm.Apply
    energy = ng.BilinearForm.Energy
    linearize = ng.BilinearForm.AssembleLinearization
    current = None
    ad_calls = 0

    def remember_apply(form, vec, out):
        nonlocal current
        current = form, vec
        return apply(form, vec, out)

    def remember_energy(form, vec):
        nonlocal current
        current = form, vec
        return energy(form, vec)

    def assemble_ad(form, *args, **kwargs):
        nonlocal ad_calls
        result = assemble(form, *args, **kwargs)
        if current is not None:
            residual, vec = current
            linearize(residual, vec)
            form.mat.AsVector().data = residual.mat.AsVector()
            ad_calls += 1
        return result

    def unexpected_ad(*args, **kwargs):
        pytest.fail("Newton tangent called AssembleLinearization")

    with monkeypatch.context() as patch:
        patch.setattr(ng.BilinearForm, "AssembleLinearization", unexpected_ad)
        actual, stats = solve()

    with monkeypatch.context() as patch:
        patch.setattr(ng.BilinearForm, "Apply", remember_apply)
        patch.setattr(ng.BilinearForm, "Energy", remember_energy)
        patch.setattr(ng.BilinearForm, "Assemble", assemble_ad)
        expected, reference = solve()
    assert ad_calls == reference["iterations"] > 0
    relative = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
    assert relative <= 1e-12, relative
    assert stats["iterations"] == reference["iterations"]
    for key in ("linear_iterations", "cg_iterations"):
        assert [row.get(key) for row in stats["history"]] == [
            row.get(key) for row in reference["history"]]


def test_mixed_omega_newton_ad_parity(case, monkeypatch):
    def solve():
        result = run(case, order=2, condense_matching_trace=True, linear_solver="cg")
        points = [(0.5, 0.1, 0.2), (-0.5, 0.1, 0.2)]
        return np.array([result["B_cf"](case[0](*p)) for p in points]), result["nonlinear_stats"]

    _newton_against_ad(monkeypatch, solve)


def test_reduced_a_newton_ad_parity(monkeypatch):
    mesh = _tet_mesh()

    def solve():
        solver = VectorPotentialSolver(mesh, iron_domains="iron", order=1)
        solver.SetSourceCoefficientFunction(ng.CF((0.1, 0., 0.7)))
        solver.SolveNonlinearNewton(
            [[0., 0.], [100., 0.25], [2000., 1.]], dirichlet="outer",
            solver="ams", verbose=False, task_manager=ng.TaskManager)
        field = solver.GetFluxDensity()
        return np.array([np.asarray(ng.Integrate(field[i], mesh, element_wise=True))
                         for i in range(3)]), solver._last_nonlinear_stats

    _newton_against_ad(monkeypatch, solve)
