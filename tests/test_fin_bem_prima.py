"""CPU terminal BEM PRIMA preserves the original impedance-EFIE."""
import os

import numpy as np
import pytest


pytestmark = pytest.mark.skipif(
    os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1",
    reason="BEM PRIMA tests require the native Radia and NGSolve runtime",
)


def test_terminal_bem_prima_matches_dense_saddle_at_band_points():
    from radia.bem.coil_inductance_ngsolve import MU_0, _solve_terminal_prima

    rng = np.random.default_rng(17)
    A = rng.normal(size=(8, 8))
    B = rng.normal(size=(8, 8))
    D = rng.normal(size=(3, 8))
    g = np.array([1.0, -0.6, -0.4])
    SL = 1e-9 * (A.T @ A + np.eye(8)) / MU_0
    M = B.T @ B + np.eye(8)
    shift = 2*np.pi*150e3
    for frequency in (50e3, 150e3, 500e3):
        omega = 2*np.pi*frequency
        impedance = (1+1j)*np.sqrt(omega*MU_0/(2*5.8e7))
        J, info = _solve_terminal_prima(SL, M, D, g, omega, impedance, 11, shift)
        system = np.block([[1j*omega*MU_0*SL + impedance*M, D.T],
                           [D, np.zeros((3, 3))]])
        expected = np.linalg.solve(system, np.r_[np.zeros(8), g])
        np.testing.assert_allclose(J, expected[:8], rtol=1e-7, atol=1e-9)
        assert info["impedance"] == pytest.approx(-g @ expected[8:], rel=1e-7)
        assert info["max_solve_residual"] <= 1e-6


def test_surface_fin_bem_prima_rejects_missing_projected_mass(monkeypatch):
    from radia import peec_matrices
    from radia.bem.coil_inductance_ngsolve import MU_0, _solve_terminal_prima

    native = peec_matrices.bem_prima_reduce

    def omit_projected_mass(*args):
        result = native(*args)
        result["M"].fill(0)
        return result

    monkeypatch.setattr(peec_matrices, "bem_prima_reduce", omit_projected_mass)
    omega = 2*np.pi*150e3
    impedance = (1+1j)*np.sqrt(omega*MU_0/(2*5.8e7))
    with pytest.raises(RuntimeError, match="reconstructed saddle residual"):
        _solve_terminal_prima(np.diag([1., 2., 4.])*1e-3, np.eye(3),
                             np.ones((1, 3)), np.ones(1), omega, impedance, 4, omega)


def test_mesh_terminal_prima_matches_dense_and_rejects_mutation(monkeypatch):
    ng = pytest.importorskip("ngsolve")
    pytest.importorskip("ngsolve.bem")
    from netgen.occ import Box, OCCGeometry, Pnt, X
    from radia import peec_matrices
    from radia.bem.coil_inductance_ngsolve import MU_0, compute_inductance_source_sink

    conductor = Box(Pnt(0, 0, 0), Pnt(0.010, 0.002, 0.002))
    conductor.faces.Min(X).name = "source"
    conductor.faces.Max(X).name = "sink"
    mesh = ng.Mesh(OCCGeometry(conductor).GenerateMesh(maxh=0.003))
    omega = 2 * np.pi * 150e3
    impedance = (1 + 1j) * np.sqrt(omega * MU_0 / (2 * 5.8e7))
    kwargs = {"omega": omega, "Z_s_complex": impedance}
    with ng.TaskManager():
        dense = compute_inductance_source_sink(mesh, **kwargs)
        reduced = compute_inductance_source_sink(mesh, solver="prima", prima_order=24, **kwargs)

    assert np.linalg.norm(reduced["J"] - dense["J"]) / np.linalg.norm(dense["J"]) < 1e-6
    for key in ("R", "L"):
        assert reduced[key] == pytest.approx(dense[key], rel=1e-6)

    native = peec_matrices.bem_prima_reduce

    def omit_projected_mass(*args):
        model = native(*args)
        model["M"].fill(0)
        return model

    monkeypatch.setattr(peec_matrices, "bem_prima_reduce", omit_projected_mass)
    with ng.TaskManager(), pytest.raises(RuntimeError, match="reconstructed saddle residual"):
        compute_inductance_source_sink(mesh, solver="prima", prima_order=24, **kwargs)


def test_on_demand_hmatrix_prima_matches_dense_without_exporting_matrices(monkeypatch):
    ng = pytest.importorskip("ngsolve")
    pytest.importorskip("ngsolve.bem")
    from netgen.occ import Box, OCCGeometry, Pnt, X
    from radia.bem import coil_inductance_ngsolve as bema

    conductor = Box(Pnt(0, 0, 0), Pnt(0.010, 0.002, 0.002))
    conductor.faces.Min(X).name = "source"
    conductor.faces.Max(X).name = "sink"
    mesh = ng.Mesh(OCCGeometry(conductor).GenerateMesh(maxh=0.003))
    mesh.Curve(2)
    omega = 2 * np.pi * 150e3
    impedance = (1 + 1j) * np.sqrt(omega * bema.MU_0 / (2 * 5.8e7))
    kwargs = {"omega": omega, "Z_s_complex": impedance}
    with ng.TaskManager():
        dense = bema.compute_inductance_source_sink(mesh, **kwargs)

    def reject_dense(_):
        pytest.fail("HACApK PRIMA exported a dense matrix")

    monkeypatch.setattr(bema, "_to_dense", reject_dense)
    with ng.TaskManager():
        reduced = bema.compute_inductance_source_sink(
            mesh, solver="hacapk_prima", prima_order=24, **kwargs)

    assert reduced["solver"]["hmatrix"]["source_dense_bytes"] == 0
    assert reduced["solver"]["hmatrix"]["construction_route"] == "hdiv-entry-on-demand"
    assert np.linalg.norm(reduced["J"] - dense["J"]) / np.linalg.norm(dense["J"]) < 1e-5
    for key in ("R", "L"):
        assert reduced[key] == pytest.approx(dense[key], rel=1e-6)

    prepare = bema._prepare_hmatrix_terminal_prima

    def omit_projected_mass(*args):
        model, *full = prepare(*args)
        model["M"].fill(0)
        return model, *full

    monkeypatch.setattr(bema, "_prepare_hmatrix_terminal_prima", omit_projected_mass)
    with ng.TaskManager(), pytest.raises(RuntimeError, match="reconstructed saddle residual"):
        bema.compute_inductance_source_sink(mesh, solver="hacapk_prima", prima_order=24, **kwargs)
