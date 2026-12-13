"""Analytic checks of radia_mcp.streamfunction.coil_design (no Radia import)."""
import math

import numpy as np
import pytest

from radia_mcp.streamfunction import coil_design as cd


def test_schedule_grows_to_cap():
    p, eta = cd.PNormSchedule(0)
    assert p == pytest.approx(2.5) and eta == pytest.approx(1 / 1.5)
    assert cd.PNormSchedule(100) == (30.0, pytest.approx(1 / 29))


def test_weight_update_formula_and_normalisation():
    g = np.array([1.0, 0.5, 0.25, 1e-6])
    j = np.array([2.0, 1.0, 0.0, 2.0])
    p, eta = cd.PNormSchedule(3)
    raw = g ** (1 - eta) * np.maximum(j / 2.0, 1e-3) ** (eta * (p - 2))
    expected = np.maximum(raw / raw.max(), 1e-5)
    assert np.allclose(cd.PNormWeightUpdate(g, j, 3), expected, rtol=1e-14)
    flat = cd.PNormWeightUpdate(np.ones(5), np.full(5, 7.0), 0)
    assert np.array_equal(flat, np.ones(5))


def test_weight_update_rejects_bad_input():
    with pytest.raises(ValueError):
        cd.PNormWeightUpdate(np.ones(3), np.zeros(3), 0)
    with pytest.raises(ValueError):
        cd.PNormWeightUpdate(np.array([1.0, 0.0]), np.ones(2), 0)


def test_gain_corrected_error_ignores_gain():
    t = np.linspace(-1, 1, 11)
    assert cd.GainCorrectedMaxError(3.0 * t, t) == pytest.approx(0, abs=1e-15)
    b = t.copy(); b[-1] += 0.1
    s = (b @ t) / (b @ b)
    assert cd.GainCorrectedMaxError(b, t) == pytest.approx(np.abs(s * b - t).max())


def test_strength_bound_of_linear_field():
    x = np.linspace(-2.5e-3, 2.5e-3, 41)
    r = cd.StrengthBound(4e-3 * x, x, phi_ptp=2.0, jmax=500.0, gap=1.43e-3)
    assert r["slope"] == pytest.approx(4e-3)
    assert r["G_bound"] == pytest.approx(cd.MU0 * 4e-3 / (500.0 * 1.43e-3))
    assert r["N_gap"] == pytest.approx(2.0 / (500.0 * 1.43e-3))
    assert r["G_per_turn"] * r["N_gap"] == pytest.approx(r["G_bound"])


def test_resample_uniform():
    q = cd.Resample(np.array([[0, 0], [0, 0], [1e-3, 0]]), 2e-4)
    assert q.shape == (6, 2) and np.allclose(np.diff(q[:, 0]), 2e-4)


def _circle(radius, n=4000, turns=1.0):
    t = np.linspace(0, 2 * np.pi * turns, n)
    return np.c_[radius * np.cos(t), radius * np.sin(t), np.zeros(n)]


def test_bend_radius_of_circle():
    assert cd.BendRadius(_circle(5e-3)) == pytest.approx(5.0, rel=5e-3)
    assert cd.BendRadius(np.array([[0, 0, 0], [1e-4, 0, 0]])) == 0.0


def test_smooth_open_removes_corner_and_keeps_ends():
    corner = np.array([[0, 0], [5e-3, 0], [5e-3, 5e-3]])
    out = cd.SmoothOpen(corner, 1.1e-3)
    assert np.allclose(out[0], corner[0]) and np.allclose(out[-1], corner[-1])
    assert cd._discrete_radius(out).min() >= 1.1e-3
    assert cd.BendRadius(np.c_[out, np.zeros(len(out))]) > 0.9


def test_self_gap_of_hairpin():
    leg = np.linspace(0, 10e-3, 201)
    hairpin = np.r_[np.c_[leg, np.zeros_like(leg), np.zeros_like(leg)],
                    np.c_[leg[::-1], np.full_like(leg, 1.5e-3), np.zeros_like(leg)]]
    gap, _ = cd.SelfGap(hairpin)
    assert gap == pytest.approx(1.5, abs=1e-9)
    assert cd.SelfGap(np.c_[leg, 0 * leg, 0 * leg]) == (None, None)


def test_winding_gap_combines_pieces_and_leads():
    s = np.linspace(0, 10e-3, 101)
    a = np.c_[s, 0 * s, 0 * s]
    b = np.c_[s, 0 * s + 2e-3, 0 * s]
    assert cd.WindingGap([a, b]) == pytest.approx(2.0)
    lead = np.c_[s, 0 * s - 0.8e-3, 0 * s - 1e-3]
    assert cd.WindingGap([a, b], [lead]) == pytest.approx(math.hypot(0.8, 1.0))
    far = np.c_[s, 0 * s + 50e-3, 0 * s]
    assert cd.WindingGap([a], [far + [0, 0, 1]]) == 9.0
    assert math.isnan(cd.MinDistance(np.zeros((0, 3)), a))


class _DenseReg:
    """Dense metric TSVD with Radia's RegularizedTSVD interface (test double)."""

    def __init__(self, A, S):
        L = np.linalg.cholesky(S)
        Li = np.linalg.inv(L)
        U, s, Vt = np.linalg.svd(A @ Li.T, full_matrices=False)
        self.U, self.Sigma, self.V = U, s, Li.T @ Vt.T

    def FilterFactors(self, alpha=0.0, k_mode=None):
        k = self.Sigma.size if k_mode is None else max(1, min(k_mode, self.Sigma.size))
        s = self.Sigma[:k]
        return s / (s * s + alpha)

    def Solve(self, B, k_mode=None, alpha=0.0):
        w = self.FilterFactors(alpha, k_mode)
        return self.V[:, :w.size] @ (w * (self.U[:, :w.size].T @ B))

    def BisectAlpha(self, B, tolerance, k_mode=None):
        lo, hi = -20.0, 5.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if cd.ResponseError(self, B, 10.0 ** mid, k_mode) <= tolerance:
                lo = mid
            else:
                hi = mid
        return 10.0 ** lo


def _problem(seed=0, m=12, n=8):
    rng = np.random.default_rng(seed)
    return rng.standard_normal((m, n)), rng.standard_normal(m)


def test_response_error_matches_dense_residual():
    A, B = _problem()
    reg = _DenseReg(A, np.eye(8))
    for alpha, k in ((0.0, None), (0.3, None), (0.0, 3), (0.1, 5)):
        r = A @ reg.Solve(B, k, alpha) - B
        assert cd.ResponseError(reg, B, alpha, k) == pytest.approx(np.abs(r).max() / np.abs(B).max(), rel=1e-12)


def test_reweighted_design_updates_metric_weights_and_keeps_best():
    A, B = _problem(1, m=6, n=10)
    seen = []

    def regularize(g):
        seen.append(g.copy())
        return _DenseReg(A, np.diag(g))

    out = cd.ReweightedDesign(regularize, np.abs, B, 1e-3, np.ones(10),
                              spacing=lambda p: -np.abs(p).max(), max_steps=5)
    assert out["steps"] == 5 and len(seen) == 5
    assert np.array_equal(seen[0], np.ones(10))
    psi1 = out["history"][0]["psi"]
    assert np.allclose(seen[1], cd.PNormWeightUpdate(np.ones(10), np.abs(psi1), 0), rtol=1e-14)
    sp = [h["spacing"] for h in out["history"]]
    assert out["spacing"] == max(sp) and out["best_step"] == int(np.argmax(sp))
    stop = cd.ReweightedDesign(regularize, np.abs, B, 1e-3, np.ones(10),
                               spacing=lambda p: -np.abs(p).max(), target_spacing=-1e9, max_steps=5)
    assert stop["steps"] == 1


def test_target_correction_converges_on_a_linear_realization():
    A, B0 = _problem(2, m=10, n=10)
    reg = _DenseReg(A, np.eye(10))
    distort = np.eye(10) + 0.05 * np.random.default_rng(3).standard_normal((10, 10))
    rows = cd.TargetCorrection(B0, lambda T, it: reg.Solve(T), lambda p: distort @ p,
                               lambda w: 2.0 * (A @ w), iterations=8)
    errs = [r["err_design"] for r in rows]
    assert len(rows) == 9 and errs[-1] < 1e-3 * errs[0]
    F0 = 2.0 * (A @ (distort @ reg.Solve(B0)))
    assert rows[0]["gain"] == pytest.approx((F0 @ B0) / (F0 @ F0), rel=1e-12)

    def fail_late(p, calls=[0]):
        calls[0] += 1
        if calls[0] > 2:
            raise cd.WindingFailure("gap")
        return p

    rows = cd.TargetCorrection(B0, lambda T, it: reg.Solve(T), fail_late, lambda w: A @ w)
    assert [r["it"] for r in rows] == [0, 1, 2] and rows[-1] == {"it": 2, "fail": "gap"}


def test_correction_sweep_and_bound_cases():
    assert list(cd.CorrectionSweep(3, lambda t: t, low=-5, high=2, minimum=1)) == [1, 2, 3, 4, 5]
    assert cd.TSVDCases(3, [2], [0.0, 1e-2]) == [(0.0, 1), (0.0, 2), (0.0, 3), (1e-2, 2)]
    A, B = _problem(4)
    reg = _DenseReg(A, np.eye(8))
    rows = cd.BoundSweep(reg, B, lambda p: {"n": float(np.linalg.norm(p))}, cd.TikhonovCases([0.0, 1.0]))
    assert rows[0]["K"] is None and rows[1]["n"] < rows[0]["n"]
    assert rows[1]["err_design"] == pytest.approx(cd.ResponseError(reg, B, 1.0))
    x = np.linspace(-1, 1, 21)
    r = cd.BoundRow(3 * x, x, 2.0, 5.0, 0.1)
    assert r["err"] == pytest.approx(0, abs=1e-15) and r["slope"] == pytest.approx(3)
