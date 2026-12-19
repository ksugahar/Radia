"""C++ PRIMA reduction of the fin volume-lattice PEEC port model."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

FIXTURES = Path(__file__).resolve().parent / "coil_from_cad" / "fixtures"
F_OP = 222e3
F_RANGE = 1e3


@pytest.fixture(scope="module")
def small_fin():
    """84-branch lattice; box_order 4 keeps setup short (the reduction, not
    the kernel, is under test)."""
    from radia.fin_volume import _assemble_fin_volume

    _sweep, lat, _builder, topo, _energy = _assemble_fin_volume(
        FIXTURES / "beak_fin_short.step", sigma=5.8e7, n_layers=1, n_lanes=8,
        n_stations=5, lane_grading="uniform", box_order=4)
    return lat, topo


class _DenseL:
    """ApplyInductance shim so the Python PRIMA reference runs on the identical L."""

    def __init__(self, L):
        self.L = np.asarray(L, dtype=float)
        self.N = self.L.shape[0]

    def ApplyInductance(self, x):
        return self.L @ x


def _python_prima(topo, q):
    import scipy.sparse as sp
    from radia.prima_hacapk import _descriptor_prima

    br = np.asarray(topo["segment_nodes"], dtype=np.int64)
    n, n_nodes = len(br), int(topo["n_nodes"])
    plus, minus = int(topo["ports"][0][0]), int(topo["ports"][0][1])
    A = sp.csr_matrix((np.r_[-np.ones(n), np.ones(n)],
                       (np.r_[br[:, 0], br[:, 1]], np.r_[np.arange(n), np.arange(n)])),
                      shape=(n_nodes, n))
    keep = np.array([k for k in range(n_nodes) if k != minus])
    e = np.zeros(n_nodes)
    e[plus], e[minus] = 1.0, -1.0
    R = np.asarray(topo["R"], dtype=float)
    return _descriptor_prima(_DenseL(topo["L"]), R, A[keep, :], e[keep], q, inv_R=1.0 / R)


def test_cpp_prima_matches_python_reference_on_identical_inputs(small_fin):
    """Guards: the C++ block Arnoldi spans the same Krylov space as the
    verified Python descriptor PRIMA and projects the same reduced
    E, G, B (compared through the subspace angle and the reduced port
    impedance over DC..1 MHz).
    Assumes: one port, expansion at s0 = 0 (the Python reference's point)."""
    from radia.fin_prima import ReduceTopology

    _lat, topo = small_fin
    q = 8
    model, info = ReduceTopology(topo, q)
    V_py, E_py, G_py, B_py, q_py = _python_prima(topo, q)
    assert info["q"] == q_py == q
    assert info["max_solve_residual"] <= 1e-10, info

    from radia.peec_matrices import prima_reduce
    raw = prima_reduce(np.asarray(topo["L"]), np.asarray(topo["R"]),
                       np.asarray(topo["segment_nodes"], dtype=np.int32), int(topo["n_nodes"]),
                       [topo["ports"][0][0]], [topo["ports"][0][1]], q)
    cosines = np.linalg.svd(raw["V"].T @ V_py, compute_uv=False)
    assert cosines.min() > 1 - 1e-8, cosines
    for f in (0.0, 1e3, F_OP, 1e6):
        s = 2j * math.pi * f
        z_py = complex(B_py @ np.linalg.solve(G_py + s * E_py, B_py.astype(complex)))
        z_cpp = complex(model.Response(s)[0, 0])
        assert abs(z_cpp - z_py) <= 1e-8 * abs(z_py), (f, z_cpp, z_py)


def test_full_reference_matches_the_verified_circuit_solver(small_fin):
    """Guards: the numpy unreduced MNA used for order selection gives the
    same port impedance as the verified C++ circuit solver.
    Assumes: the circuit solver uses DC branch resistance (Zs=None)."""
    from radia.fin_prima import FullPortImpedance
    from radia.peec_topology import PEECCircuitSolver

    _lat, topo = small_fin
    z = FullPortImpedance(topo["L"], topo["R"], topo["segment_nodes"], topo["n_nodes"],
                            [topo["ports"][0][:2]], F_OP)[0, 0]
    z_ref = complex(PEECCircuitSolver(topo).ComputePortImpedance(F_OP))
    assert abs(z - z_ref) <= 1e-9 * abs(z_ref), (z, z_ref)


def test_reduced_matches_unreduced_and_is_passive(small_fin):
    """Guards: the PRIMA port impedance converges to the unreduced one at
    222 kHz as the order grows (exact once the Krylov space is complete),
    and the congruence keeps E >= 0 and G + G^T >= 0 (passivity).
    Assumes: small lattice, dense full solve affordable."""
    from radia.fin_prima import OrderErrorTable, ReduceTopology, SelectOrder

    _lat, topo = small_fin
    full = len(topo["R"]) + int(topo["n_nodes"]) - 1
    table = OrderErrorTable(topo, [1, 2, 4, 8, 16, full], F_OP)
    err = [row["rel_error"] for row in table["rows"]]
    assert err[-1] <= 1e-9, table
    assert err[3] <= 5e-3 * err[0], err  # q=8; user-approved 2026-11-21 (was 1e-3)
    assert SelectOrder(table, 1e-6)["q"] <= 16, err
    with pytest.raises(ValueError, match="no PRIMA order"):
        SelectOrder({"frequency_Hz": F_OP, "rows": table["rows"][:1]}, 1e-12)
    with pytest.raises(ValueError, match="explicit tolerance"):
        SelectOrder(table, None)

    model, _ = ReduceTopology(topo, 8)
    G = -model.A
    for sym in (model.E, G + G.T):
        ev = np.linalg.eigvalsh(0.5 * (sym + sym.T))
        assert ev.min() >= -1e-12 * abs(ev).max(), ev


def _ladder(n_rungs=4):
    """Two rails with rungs: a small multi-port graph with exact R and a
    positive definite L (independent of the partial-element kernel)."""
    branches = []
    for k in range(n_rungs):
        branches += [(2 * k, 2 * k + 2), (2 * k + 1, 2 * k + 3), (2 * k + 2, 2 * k + 3)]
    branches = np.array(branches, dtype=np.int32)
    n = len(branches)
    rng = np.random.default_rng(7)
    X = rng.standard_normal((n, n))
    L = 1e-9 * (X @ X.T / n + np.eye(n))
    L = 0.5 * (L + L.T)
    R = 1e-3 * (1.0 + rng.random(n))
    return L, R, branches, 2 * n_rungs + 2


def test_block_arnoldi_two_ports_reaches_the_exact_impedance_matrix():
    """Guards: block (multi-port) start vectors, deflation and projection:
    a complete Krylov basis reproduces the full 2x2 impedance matrix.
    Assumes: ports (0, 1) and (2k+3, 1) share ground node 1."""
    from radia.fin_prima import FullPortImpedance
    from radia.peec_matrices import prima_reduce

    L, R, br, n_nodes = _ladder()
    ports = [(0, 1), (n_nodes - 1, 1)]
    r = prima_reduce(L, R, br, n_nodes, [p[0] for p in ports], [p[1] for p in ports],
                     len(R) + n_nodes - 1)
    assert r["B"].shape[1] == 2 and r["q"] > 2, r["q"]
    s = 2j * math.pi * F_OP
    z_q = r["B"].T @ np.linalg.solve(r["G"] + s * r["E"], r["B"].astype(complex))
    z = FullPortImpedance(L, R, br, n_nodes, ports, F_OP)
    assert np.linalg.norm(z_q - z) <= 1e-9 * np.linalg.norm(z), (z_q, z)
    r2 = prima_reduce(L, R, br, n_nodes, [p[0] for p in ports], [p[1] for p in ports], 2)
    assert r2["q"] == 2 and r2["B"].shape == (2, 2)
    with pytest.raises(ValueError, match="start-block rank"):
        prima_reduce(L, R, br, n_nodes, [p[0] for p in ports], [p[1] for p in ports], 1)


def test_prima_rejects_unsupported_input():
    """Guards: fail-loud input contract (no silent repair).
    Assumes: nothing beyond the C++ validation messages.  The parallel-edge
    case has a zero-incidence loop (1, -1) with negative energy that the
    reduced-E check cannot see; only the full-L admission rejects it."""
    from radia.peec_matrices import prima_reduce

    L, R, br, n_nodes = _ladder()
    ok = dict(L=L, R=R, branch_nodes=br, n_nodes=n_nodes, port_plus=[0], port_minus=[1], order=4)
    prima_reduce(**ok)
    bad_L = L.copy()
    bad_L[0, 1] += 1e-20
    cases = [
        (dict(L=bad_L), "symmetric"),
        (dict(R=np.where(np.arange(len(R)) == 2, 0.0, R)), "R\\[2\\]"),
        (dict(order=0), "order"),
        (dict(s0=-1.0), "s0"),
        (dict(port_plus=[1]), "port 0"),
        (dict(branch_nodes=np.vstack([br[:-1], [[0, 0]]]).astype(np.int32)), "self-loop"),
        (dict(n_nodes=n_nodes + 1), "Schur"),   # an isolated node: disconnected graph
    ]
    for change, message in cases:
        with pytest.raises((ValueError, RuntimeError), match=message):
            prima_reduce(**{**ok, **change})
    par = np.array([[1, 0], [1, 0]], dtype=np.int32)
    with pytest.raises(RuntimeError, match="L is not positive definite"):
        prima_reduce(np.array([[0.0, 1e-9], [1e-9, 0.0]]), np.full(2, 1e-3), par, 2,
                     [1], [0], 2)
    indefinite = L - 2.0 * np.linalg.eigvalsh(L).max() * np.eye(len(R))
    with pytest.raises(RuntimeError, match="positive definite|negative energy"):
        prima_reduce(**{**ok, "L": indefinite, "s0": 2 * math.pi * F_OP})


def test_solve_fin_volume_prima_matches_dense_and_gates_low_order():
    """Guards: the opt-in ``prima_order`` route of ``SolveFinVolume``
    recovers the dense branch currents from the PRIMA basis expanded at the
    operating frequency, records q and its residuals, and an order too low to
    pass the shared KCL/KVL true-residual gate raises instead of returning.
    Assumes: the two-layer fixture lattice; at order 24 its Krylov space is
    complete enough to meet the 1e-6 residual limit."""
    from radia.fin_volume import SolveFinVolume

    kw = dict(frequency=F_RANGE, sigma=5.8e7, current_A=10.0, n_layers=2, n_lanes=8,
              n_stations=5, n_outline=128, tip_lanes=8, lane_grading="uniform", box_order=16)
    step = FIXTURES / "beak_fin_straight.step"
    dense = SolveFinVolume(step, **kw)
    red = SolveFinVolume(step, prima_order=24, **kw)
    err = np.linalg.norm(red["current"] - dense["current"]) / np.linalg.norm(dense["current"])
    assert err < 1e-6, (err, red["prima"])
    assert red["prima"]["s0"] == pytest.approx(2 * math.pi * F_RANGE)
    assert red["coil_true_residual"]["kvl_relative"] <= 1e-6
    assert dense["prima"] is None
    with pytest.raises(RuntimeError, match="true relative residual"):
        SolveFinVolume(step, prima_order=1, **kw)
    with pytest.raises(ValueError, match="CPU-only"):
        SolveFinVolume(step, prima_order=4, backend="gpu", **kw)


def test_fin_prima_sweep_builds_once_and_gates_each_frequency(monkeypatch):
    """Guards: one assembly and basis, correct restored currents, and fail-loud gating."""
    from radia import fin_volume, peec_matrices

    step = FIXTURES / "beak_fin_straight.step"
    points = (2 * F_RANGE, F_RANGE / 2, F_RANGE)
    kw = dict(sigma=5.8e7, current_A=10., n_layers=2, n_lanes=8,
              n_stations=5, n_outline=128, tip_lanes=8, lane_grading="uniform", box_order=16)
    dense = [fin_volume.SolveFinVolume(step, frequency=f, **kw) for f in points]
    assembled = fin_volume._assemble_fin_volume
    reduce = peec_matrices.prima_reduce
    calls = {"assembly": 0, "basis": 0}

    def count_assembly(*args, **kwargs):
        calls["assembly"] += 1
        return assembled(*args, **kwargs)

    def count_basis(*args, **kwargs):
        calls["basis"] += 1
        return reduce(*args, **kwargs)

    monkeypatch.setattr(fin_volume, "_assemble_fin_volume", count_assembly)
    monkeypatch.setattr(peec_matrices, "prima_reduce", count_basis)
    sweep = fin_volume.SolveFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmSweep(
        step, frequencies=points, expansion_frequency=F_RANGE, prima_order=24, **kw)
    assert calls == {"assembly": 1, "basis": 1}
    assert len(sweep["points"]) == len(points)
    assert [p["frequency_hz"] for p in sweep["points"]] == list(points)
    for point, reference in zip(sweep["points"], dense):
        result = point["solution"]
        error = np.linalg.norm(result["I_fil"] - reference["I_fil"]) / np.linalg.norm(reference["I_fil"])
        assert error <= 1e-6, (point["frequency_hz"], error)
        assert max(result["coil_true_residual"][k] for k in ("kcl_relative", "kvl_relative")) <= 1e-6
        assert result["prima"]["s0"] == pytest.approx(2 * math.pi * F_RANGE)

    for invalid in (14.5, True, 0, -3, "14"):
        with pytest.raises(ValueError, match="positive integer"):
            fin_volume.SolveFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmSweep(
                step, frequencies=points, expansion_frequency=F_RANGE, prima_order=invalid, **kw)
    assert calls == {"assembly": 1, "basis": 1}
    with pytest.raises(RuntimeError, match="true relative residual"):
        fin_volume.SolveFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmSweep(
            step, frequencies=points, expansion_frequency=F_RANGE, prima_order=1, **kw)



def test_fin_prima_sweep_rejects_a_later_residual_failure(monkeypatch):
    """Guards: an invalid restored current at the second point aborts the sweep."""
    from radia import fin_volume

    points = (F_RANGE, 2 * F_RANGE, F_RANGE / 2)
    evaluate = fin_volume._evaluate_fin_prima
    evaluated = []

    def restore_with_second_point_failure(reduced, branch_count, frequency, current_A):
        current, info = evaluate(reduced, branch_count, frequency, current_A)
        evaluated.append(frequency)
        if frequency == points[1]:
            current = np.zeros_like(current)
        return current, info

    monkeypatch.setattr(fin_volume, "_evaluate_fin_prima", restore_with_second_point_failure)
    with pytest.raises(RuntimeError, match="true relative residual"):
        fin_volume.SolveFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmSweep(
            FIXTURES / "beak_fin_straight.step", frequencies=points,
            expansion_frequency=F_RANGE, prima_order=24, sigma=5.8e7, current_A=10.0,
            n_layers=2, n_lanes=8, n_stations=5, n_outline=128, tip_lanes=8, lane_grading="uniform", box_order=16)
    assert evaluated == list(points[:2])



def test_uniform_field_emf_obeys_faraday_and_terminal_gauge():
    """Guards: directed flux, three field axes and collapsed-terminal closure."""
    from types import SimpleNamespace

    from radia.fin_prima import _uniform_field_emf_columns

    # Orthogonal loop edges of length 2 m and 3 m.
    corners = np.array([[0., 0., 0.], [1.2, 1.6, 0.], [1.2, 1.6, 3.], [0., 0., 3.]])
    branches = np.array([[0, 1], [1, 2], [2, 3], [3, 0]])
    bars = corners[branches]
    nodes = corners.copy()
    nodes[0] = [0.2, 0.3, 0.4]
    model = SimpleNamespace(nodes=nodes, branches=branches, branch_xyz=bars)
    emf = _uniform_field_emf_columns(model)
    expected_area = np.array([4.8, -3.6, 0.])
    np.testing.assert_allclose(emf.sum(axis=0), -4e-7 * np.pi * expected_area,
                               rtol=1e-13, atol=1e-19)
    shift = np.array([2., -4., 8.])
    shifted = SimpleNamespace(nodes=nodes + shift, branches=branches,
                              branch_xyz=bars + shift)
    shifted_emf = _uniform_field_emf_columns(shifted)
    node_step = nodes[branches[:, 1]] - nodes[branches[:, 0]]
    np.testing.assert_allclose(shifted_emf - emf,
                               -2e-7 * np.pi * np.cross(shift, node_step),
                               rtol=1e-13, atol=1e-19)
    omega = 2 * np.pi * F_OP
    impedance = 2.0 + 1j * omega * 8e-6
    drives = np.column_stack((np.eye(3), [0.4, -0.9, 0.6]))
    expected = -1j * omega * 4e-7 * np.pi * (expected_area @ drives) / impedance
    for columns in (emf, shifted_emf):
        current = 1j * omega * (columns.sum(axis=0) @ drives) / impedance
        np.testing.assert_allclose(current, expected, rtol=1e-13, atol=1e-14)



@pytest.mark.parametrize("field_free", [False, True], ids=["mixed", "field-free"])
def test_uniform_field_sweep_matches_dense_mna(monkeypatch, field_free):
    """Guards: a single basis handles the four inputs and gates lifted currents."""
    from types import SimpleNamespace

    from radia import fin_volume

    nodes = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    branches = np.array([[0, 1], [0, 2], [0, 3], [1, 2], [1, 3], [2, 3]])
    lat = SimpleNamespace(nodes=nodes, branches=branches, branch_xyz=nodes[branches])
    rng = np.random.default_rng(3)
    factor = rng.normal(size=(6, 6))
    L = 1e-6 * (factor.T @ factor + np.eye(6))
    R = np.linspace(.1, .2, 6)
    topology = {"L": L, "R": R, "ports": [(1, 0)],
                "segment_nodes": branches, "n_nodes": len(nodes)}
    calls = []

    def assemble(*args, **kwargs):
        calls.append(kwargs["max_branches"])
        return None, lat, None, topology, fin_volume.RequireEnergyAdmissible(L)

    monkeypatch.setattr(fin_volume, "_assemble_fin_volume", assemble)
    field = np.zeros(3) if field_free else np.array([.2 + .4j, -.9, .6])
    drive = 1.5
    frequencies = (F_OP / 2, F_OP, 2 * F_OP)
    trial = fin_volume.SolveFinVolumePassiveReducedOrderInterconnectMacromodelingAlgorithmSweep(
        None, frequencies=frequencies, expansion_frequency=F_OP, prima_order=8,
        sigma=5.8e7, current_A=drive, n_layers=2, n_lanes=8, n_stations=5,
        max_branches=13000, uniform_field_A_per_m=field)
    assert calls == [12000]
    assert tuple(p["frequency_hz"] for p in trial["points"]) == frequencies

    if field_free:
        legacy_basis = fin_volume._build_fin_prima(topology, 8, F_OP)

    # Independently assemble grounded MNA and straight-segment Faraday sources.
    incidence = (np.eye(4)[branches[:, 1]] - np.eye(4)[branches[:, 0]]).T[1:]
    flux_rhs = np.r_[np.zeros(3), -2e-7 * np.pi * field[[2, 1, 0]] * [1, -1, 1]]
    for point in trial["points"]:
        s = 2j * np.pi * point["frequency_hz"]
        matrix = np.block([[np.diag(R) + s * L, -incidence.T],
                           [incidence, np.zeros((3, 3))]])
        reference = np.linalg.solve(matrix, np.r_[s * flux_rhs, -drive, 0., 0.])[:6]
        result = point["solution"]
        np.testing.assert_allclose(result["I_fil"], reference, rtol=1e-6, atol=1e-10)
        if field_free:
            legacy, _ = fin_volume._evaluate_fin_prima(
                legacy_basis, len(branches), point["frequency_hz"], drive)
            np.testing.assert_allclose(result["I_fil"], legacy, rtol=1e-6, atol=1e-10)
        assert max(result["prima"]["kcl_relative"]) <= 1e-6
        assert max(result["prima"]["kvl_relative"]) <= 1e-6
        assert result["coil_power_W"] == pytest.approx(.5 * np.vdot(reference, R * reference).real)


def test_shifted_multiport_prima_projects_dense_branch_energy():
    """Check the batched energy projection against explicit full-state products."""
    from radia.peec_matrices import prima_reduce

    L, R, branches, n_nodes = _ladder()
    plus, minus = [0, n_nodes - 1], [1, 2]
    reduced = prima_reduce(L, R, branches, n_nodes, plus, minus, 7, 2 * math.pi * F_OP)

    n = len(R)
    incidence = np.zeros((n_nodes, n))
    columns = np.arange(n)
    incidence[branches[:, 0], columns] = -1
    incidence[branches[:, 1], columns] = 1
    drives = np.zeros((n_nodes, 2))
    drives[plus, np.arange(2)] = 1
    drives[minus, np.arange(2)] = -1
    keep = np.arange(n_nodes) != minus[0]
    A = incidence[keep]
    E = np.zeros((n + len(A), n + len(A)))
    E[:n, :n] = L
    G = np.block([[np.diag(R), A.T], [-A, np.zeros((len(A), len(A)))]])
    B = np.vstack((np.zeros((n, 2)), drives[keep]))
    V = reduced["V"]

    # The basis must contain both independent shifted port start vectors.
    start = np.linalg.solve(G + 2 * math.pi * F_OP * E, B)
    np.testing.assert_allclose(V @ (V.T @ start), start, rtol=0,
                               atol=1e-12 * np.linalg.norm(start))
    assert reduced["q"] == 7
    np.testing.assert_allclose(reduced["E"], V.T @ E @ V, rtol=1e-12, atol=1e-22)
    np.testing.assert_allclose(reduced["G"], V.T @ G @ V, rtol=1e-12, atol=1e-15)
    np.testing.assert_allclose(reduced["B"], V.T @ B, rtol=1e-12, atol=1e-15)
