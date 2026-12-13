"""Energy-POD workflow over Radia's prepared HDiv operator, on a tiny cube.

Guards: radia_mcp.radia_ngsolve.hdiv_energy_pod (basis, reduced Newton, kH
increments, ECSW, opt-in continuation) against Radia's full-order solves.
Assumes: radia >= the prepared-operator hooks; ngsolve; exact-dense Gram.
Solver-backed, so it lives in the validation lane; these are code guards,
not accuracy validation.
"""
import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
radia = pytest.importorskip("radia")
if not hasattr(getattr(radia, "vim", None), "PrepareHDivMaterialOperator"):
    pytest.skip("radia lacks the prepared HDiv operator", allow_module_level=True)

from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

from radia_mcp.radia_ngsolve import hdiv_energy_pod as pod  # noqa: E402


@pytest.fixture(scope="module")
def case():
    mesh = MakeStructured3DMesh(hexes=False, nx=2, ny=2, nz=2)
    space = ng.HDiv(mesh, order=1)
    h = np.array([0., 10., 100., 1000., 10000., 100000.])
    table = np.column_stack((h, radia.MU0 * (h + 1e6 * h / (h + 300.))))
    with ng.TaskManager():
        owner = radia.vim.PrepareHDivMaterialOperator(
            space, table, Backend="cpu", GramBackend="exact-dense", ExactDenseMemoryMB=64)
        load = owner.AssembleLoad(ng.CF((2000., 300., 0.)))
        linear, nu0 = pod.LinearState(owner, load)
        training = [owner.Solve(d * load) for d in (0.5, 1.5)]
        truth = owner.Solve(1.0 * load)
    return dict(mesh=mesh, owner=owner, load=load, linear=linear, nu0=nu0,
                training=training, truth=truth)


def _reduced_state(owner, basis, load, drive, elements=None, weights=None):
    with ng.TaskManager():
        reduced = owner.PrepareReducedAssembly(basis, Elements=elements, Weights=weights)
        coords, info = pod.SolveReduced(reduced, basis.T @ (drive * load))
    assert info["relative_residual"] <= pod.RESIDUAL_LIMIT, info
    return basis @ coords, coords


def test_full_basis_reduced_newton_reproduces_full_order_solve(case):
    owner, load = case["owner"], case["load"]
    identity = np.eye(owner.Space.ndof)
    state, _ = _reduced_state(owner, identity, load, 1.0)
    error = np.linalg.norm(state - case["truth"]) / np.linalg.norm(case["truth"])
    assert error < 1e-5, error


def test_energy_basis_is_orthonormal_and_spans_its_snapshots(case):
    owner = case["owner"]
    with ng.TaskManager():
        basis, info = pod.EnergyBasis(owner, case["training"], anchor=case["linear"])
        assert info["orthonormality_error"] < 1e-8, info["orthonormality_error"]
        # Each snapshot lies in the span: its energy-projection residual vanishes.
        for snap in case["training"]:
            products, _ = owner.ProjectEnergyMetric(np.column_stack((basis, snap)))
            remainder = snap - basis @ products[:-1, -1]
            norm, _ = owner.ProjectEnergyMetric(np.column_stack((remainder, snap)))
            assert norm[0, 0] <= 1e-12 * norm[1, 1], (norm[0, 0], norm[1, 1])
    assert np.allclose(basis[:, 0] / np.linalg.norm(basis[:, 0]),
                       case["linear"] / np.linalg.norm(case["linear"]))


def test_training_drive_is_recovered_by_its_own_basis(case):
    owner, load = case["owner"], case["load"]
    with ng.TaskManager():
        basis, _ = pod.EnergyBasis(owner, case["training"], anchor=case["linear"])
    state, _ = _reduced_state(owner, basis, load, 1.5)
    error = np.linalg.norm(state - case["training"][1]) / np.linalg.norm(case["training"][1])
    assert error < 1e-5, error


def test_secant_increments_build_a_converging_basis(case):
    owner, load = case["owner"], case["load"]
    with ng.TaskManager():
        increments = pod.SecantIncrements(owner, load, case["linear"], case["nu0"], 1.0, steps=3)
        assert len(increments) == 3
        assert all(np.isfinite(step).all() for step in increments)
        # Independent first secant step through the public material inverse.
        start = case["linear"]
        field = owner.SampleMagnetization(start) * case["nu0"]
        chi = np.linalg.norm(owner.EvaluateMagnetization(field), axis=1) / np.linalg.norm(field, axis=1)
        first = owner.SolveWithReluctivity(load, 1.0 / chi, Initial=start)
        np.testing.assert_allclose(start + increments[0], first, rtol=1e-6,
                                   atol=1e-6 * np.abs(first).max())
        basis, info = pod.EnergyBasis(owner, increments, anchor=case["linear"])
    assert info["rank"] >= 2
    _reduced_state(owner, basis, load, 1.0)


def test_ecsw_controls(case):
    owner, load, mesh = case["owner"], case["load"], case["mesh"]
    elements = np.array([el.nr for el in mesh.Elements(ng.VOL)])
    with ng.TaskManager():
        basis, _ = pod.EnergyBasis(owner, case["training"], anchor=case["linear"])
        full = owner.PrepareReducedAssembly(basis)
        unit = owner.PrepareReducedAssembly(basis, Elements=elements, Weights=np.ones(elements.size))
        training = [pod.SolveReduced(full, basis.T @ (d * load))[0] for d in (0.5, 1.5)]
        probe = 0.7 * training[1] + 0.1 * np.linspace(-1., 1., basis.shape[1]) * np.abs(training[1]).max()
        a = full.Evaluate(probe, ReducedLoad=basis.T @ load)
        b = unit.Evaluate(probe, ReducedLoad=basis.T @ load)
        # All-element unit-weight control equals the full rule.
        assert np.isclose(a[0], b[0], rtol=1e-12)
        np.testing.assert_allclose(a[1], b[1], rtol=1e-10, atol=1e-12 * np.abs(a[1]).max())
        chosen, weights, info = pod.TrainECSW(full, training, elements, batch=7)
    assert info["candidates"] == elements.size and 0 < info["sample_size"] <= elements.size
    assert np.all(weights > 0) and len(np.unique(chosen)) == chosen.size
    with ng.TaskManager():
        sampled = owner.PrepareReducedAssembly(basis, Elements=chosen, Weights=weights)
        for coords in training:
            full_e, full_r, _ = full.Evaluate(coords, Tangent=False)
            samp_e, samp_r, _ = sampled.Evaluate(coords, Tangent=False)
            # Training states are fitted: the sample reproduces their full-rule equations.
            assert abs(samp_e - full_e) <= 1e-6 * abs(full_e), (samp_e, full_e)
            assert np.linalg.norm(samp_r - full_r) <= 1e-6 * np.linalg.norm(full_r)
    # The sampled ROM still converges at a held-out drive (accuracy is reported, not gated).
    _reduced_state(owner, basis, load, 1.0, elements=chosen, weights=weights)


def test_continuation_is_opt_in_and_keeps_its_record(case):
    owner, load = case["owner"], case["load"]
    calls = []

    class Flaky:
        def Solve(self, rhs, *, Initial=None):
            calls.append(Initial is None)
            if len(calls) == 1:
                raise RuntimeError("CG limit")
            return owner.Solve(rhs, Initial=Initial)

    with ng.TaskManager():
        states, record = pod.ContinuationSolve(Flaky(), load, [1.0])
    assert [row["ok"] for row in record] == [False, True, True]
    assert record[0]["error"] == "CG limit"
    error = np.linalg.norm(states[0] - case["truth"]) / np.linalg.norm(case["truth"])
    assert error < 1e-5, error
