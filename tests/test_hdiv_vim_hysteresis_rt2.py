"""BDM2 B-input history state lives on NGSolve integration-rule points."""

import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

import radia
from radia import vim  # noqa: E402
from tests._ngsolve_2607 import curve_mesh  # noqa: E402


MU0 = 4.0e-7*np.pi


class _TrackingLinearMaterial:
    """Linear B-input law whose committed scalar records local Bz."""

    def InitialState(self):
        return np.zeros(1)

    def ReluctivityBound(self):
        return 1.0/(MU0*50.0)

    def Forward(self, flux_density, states):
        return np.asarray(flux_density, dtype=float)/(MU0*50.0)

    def Commit(self, flux_density, states):
        committed = np.asarray(states, dtype=float).copy()
        committed[:, 0] = np.asarray(flux_density, dtype=float)[:, 2]
        return committed


def _curved_hex():
    mesh = MakeStructured3DMesh(
        hexes=True, nx=1, ny=1, nz=1,
        mapping=lambda x, y, z: (x-0.5, y-0.5, z-0.5))
    curve_mesh(mesh, 2)
    return mesh


def _play_material():
    radius = np.linspace(0.0, 1.5, 31)
    slope = 1.0/(MU0*80.0)
    eta = np.asarray([0.0, 0.25])
    return radia.PlayHysteresisMaterial(
        2, eta,
        [(radius, slope*radius), (radius, -0.12*slope*radius)])


def _energy_stop_material():
    eta = np.asarray([0.2, 0.5])
    tables = [
        (np.linspace(0.0, radius, 17),
         np.linspace(0.0, peak, 17))
        for radius, peak in zip(eta, (2.0e4, 4.0e4))
    ]
    return vim.EnergyStopMaterial(
        eta, tables, alpha=5.0, gamma=0.0, b_max=1.2)


def test_rt2_history_uses_quadrature_state_and_restarts():
    mesh = _curved_hex()
    material = _TrackingLinearMaterial()
    varying_field = ng.CF((0.0, 0.0, 2.0e4*(1.0 + 0.4*ng.x)))
    with ng.TaskManager():
        solver = radia.SoftIron(mesh, order=2)
        first = radia.SolveHysteresis(solver,
            [varying_field], material=material,
            tol=1.0e-10, maxit=500, nl_tol=1.0e-8)

    assert first["order"] == 2
    assert first["state_layout"] == "quadrature"
    assert first["state_quadrature_order"] == 3
    assert first["state_points"] > first["n_el"]
    states = first["state"]["material_states"]
    assert states.shape == (first["state_points"], 1)
    assert np.std(states[:, 0]) > 1.0e-3
    assert first["steps"][0]["M"].shape == (first["n_el"], 3)

    with ng.TaskManager():
        continued = radia.SolveHysteresis(solver,
            [[0.0, 0.0, 1.0e4]], material=material,
            initial_state=first["state"], tol=1.0e-10, maxit=500,
            nl_tol=1.0e-8)

    assert continued["state"]["material_states"].shape == states.shape
    assert continued["state"]["state_layout"] == "quadrature"
    assert continued["operator_reused"] is True
    assert solver.operator_build_count == 1
    assert continued["_charge_gram"] is first["_charge_gram"]
    assert continued["charge_gram_wall_s"] == 0.0


@pytest.mark.parametrize(
    ("material_factory", "expected_model", "expected_level"),
    [
        (_play_material, "simplified-play", 3),
        (_energy_stop_material, "b-input-energy-stop", 4),
    ],
)
def test_curved_rt2_production_hysteresis_models_reuse_quadrature_state(
        material_factory, expected_model, expected_level):
    """Actual Play/EnergyStop models run through the curved BDM2 solver."""
    mesh = _curved_hex()
    material = material_factory()
    with ng.TaskManager():
        solver = radia.SoftIron(mesh, order=2, curve_order=2)
        first = radia.SolveHysteresis(solver,
            [[0.0, 0.0, 1.0e4]], material=material,
            tol=1.0e-10, maxit=500, nl_tol=1.0e-7)
        continued = radia.SolveHysteresis(solver,
            [[0.0, 0.0, -5.0e3]], material=material,
            initial_state=first["state"],
            tol=1.0e-10, maxit=500, nl_tol=1.0e-7)

    assert first["order"] == continued["order"] == 2
    assert first["state_layout"] == continued["state_layout"] == "quadrature"
    assert first["state_points"] > first["n_el"]
    assert first["permanent_magnet_model"] == expected_model
    assert first["permanent_magnet_level"] == expected_level
    assert continued["operator_reused"] is True
    assert solver.operator_build_count == 1
    assert continued["charge_gram_wall_s"] == 0.0
    assert np.isfinite(continued["state"]["material_states"]).all()


@pytest.mark.parametrize("element", ["tet", "prism", "hex"])
@pytest.mark.parametrize("rule_order", [3, 5, 6, 8])
def test_quadrature_coupling_keeps_point_order(element, rule_order):
    """The state coupling integrates a point-sampled polynomial exactly.

    Guards: ``_QuadratureCoupling`` pairs every state value with its own point.
    The NGSolve SIMD evaluator mixes up tensor-rule points from order 5 on.
    Assumes: affine elements and a source and BDM2 test functions whose
    products the lowest rule integrates exactly.
    """
    from radia.vim._hysteresis import _QuadratureCoupling

    mesh = MakeStructured3DMesh(
        hexes=element != "tet", prism=element == "prism", nx=2, ny=1, nz=1)
    source = ng.CF((2+ng.x, 1-ng.y, ng.x+3*ng.z))
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=2)
        coupling = _QuadratureCoupling(fes, rule_order)
        values = coupling.evaluate_coefficient(source)
        load = coupling.weak_load(values)
        volumes = ng.Integrate(ng.CF(1), mesh, element_wise=True).NumPy()
        average = coupling.element_average(values, volumes)
        exact_load = ng.LinearForm(source*fes.TestFunction()*ng.dx(bonus_intorder=4)).Assemble()
        exact_average = np.column_stack([
            ng.Integrate(source[i], mesh, element_wise=True).NumPy()/volumes
            for i in range(3)])

    expected = exact_load.vec.FV().NumPy()
    load_error = np.linalg.norm(load-expected)/np.linalg.norm(expected)
    average_error = np.linalg.norm(average-exact_average)/np.linalg.norm(exact_average)
    assert load_error < 1e-11, f"weak load relative error {load_error:.3e}"
    assert average_error < 1e-11, f"element average relative error {average_error:.3e}"
