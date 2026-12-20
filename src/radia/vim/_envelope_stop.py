"""Coefficient-driven energy-envelope Stop material core.

This module contains only the generic numerical model.  Applications must
provide a finite nonnegative coefficient vector and its supported flux-density
range explicitly; no material measurements or fitted defaults are bundled.

The scalar (``dim=1``) path is the supported production mode.  Multidimensional
use is available only through an explicit ``allow_unvalidated_rotation=True``
opt-in because the isotropic vector lift has structural tests but no rotational
material-accuracy validation.
"""

from __future__ import annotations

import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.interpolate import BSpline, PPoly

__all__ = [
    "EnvelopeStopVector3D",
    "envelope_stop_scalar_H",
    "envelope_stop_full_design",
]

from radia import MU0 as _MU0
from radia._radia_pybind import _envelope_stop_batch

# ---------------------------------------------------------------------------
# I-spline shape bases
# ---------------------------------------------------------------------------


def build_ispline_knots(degree=3, n_internal=8):
    """Clamped knot vector on [0, 1] and the number of I-spline bases."""
    knots_int = np.linspace(0.0, 1.0, n_internal + 2)[1:-1]
    t = np.concatenate([np.zeros(degree + 1), knots_int, np.ones(degree + 1)])
    return t, len(t) - degree - 1


def eval_ispline(z, t_knots, n_basis, degree=3):
    """I-spline basis values ``I_j(z) = int_0^z B_j``; shape ``(len(z), n_basis)``."""
    z = np.clip(np.asarray(z, dtype=float), 0.0, 1.0)
    out = np.empty((z.size, n_basis))
    for j in range(n_basis):
        c = np.zeros(n_basis)
        c[j] = 1.0
        anti = BSpline(t_knots, c, degree, extrapolate=False).antiderivative()
        out[:, j] = anti(z) - anti(0.0)
    return out


# ---------------------------------------------------------------------------
# Model configuration (must stay identical to the reference parameterization)
# ---------------------------------------------------------------------------

FIXED_LINEAR = 0.0          # no separately fixed alpha*B background
ALPHA = FIXED_LINEAR
MARGIN = 2.0                # parameterization tangent lower bound dH/dB >= MARGIN (A/m/T)
Bs = 1.6
Q = 10
M_RAW = 32                  # clamped cubic B-splines on [-Bs, Bs]
M = M_RAW // 2              # 16 even-folded pairs -> H exactly odd
K = 150
eta = np.linspace(0.01, 1.5, K)
_en = (eta - eta.min()) / (eta.max() - eta.min())
_ec = np.linspace(0, 1, Q)
_ew = 1.0 / Q * 1.3
Rband = np.exp(-((_en[None, :] - _ec[:, None]) / _ew) ** 2)
wq = np.gradient(eta)
wq = wq / wq.mean()
degree, n_internal = 4, 8
t_knots, P = build_ispline_knots(degree=degree, n_internal=n_internal)
zg = np.linspace(0, 1, 300)
Ig = eval_ispline(np.minimum(zg, 1 - 1e-9), t_knots, P, degree=degree)
IIg = cumulative_trapezoid(Ig, zg, axis=0, initial=0.0)
Pqm = P * Q * M
DSTATIC = P
DPAR = Pqm + DSTATIC
bc = np.linspace(-Bs, Bs, M_RAW)
_bspl_t = np.concatenate([[bc[0]] * 3, np.linspace(bc[0], bc[-1], M_RAW - 2), [bc[-1]] * 3])
_bspl = [BSpline(_bspl_t, np.eye(M_RAW)[m], 3) for m in range(M_RAW)]
_bspl_d = [s.derivative() for s in _bspl]


def psi(x):
    """Even-folded envelope basis ``psi~_m = psi_m + psi_{M_RAW-1-m}`` and its
    derivative, each of shape (M, N)."""
    xc = np.clip(x, bc[0], bc[-1])
    ps = np.stack([s(xc) for s in _bspl])
    dp = np.stack([s(xc) for s in _bspl_d])
    return ps[:M] + ps[:M - 1 - M_RAW:-1], dp[:M] + dp[:M - 1 - M_RAW:-1]


# ---------------------------------------------------------------------------
# Scalar design (the identification-side definition of the same model)
# ---------------------------------------------------------------------------


def stop_trajectory(Bw):
    """Scalar Stop states ``s_k(t)`` for the flux-density waveform ``Bw``."""
    Bw = np.asarray(Bw, float)
    s = np.empty((len(Bw), K))
    s[0] = np.clip(Bw[0], -eta, eta)
    for i in range(1, len(Bw)):
        s[i] = np.clip(s[i - 1] + (Bw[i] - Bw[i - 1]), -eta, eta)
    return s


def _SR_JR(Bc, sc):
    N = len(Bc)
    zk = np.clip(sc / eta[None, :], -1, 1)
    az = np.abs(zk)
    sg = np.sign(sc)
    sg[sc == 0] = 0
    az_flat = az.reshape(-1)
    Ik = eval_ispline(np.minimum(az_flat, 1 - 1e-9), t_knots, P, degree=degree).reshape(N, K, P)
    Sp = (sg[:, :, None] * Ik).transpose(0, 2, 1)
    Jp = np.empty((N, P, K))
    for pp in range(P):
        Jp[:, pp, :] = eta[None, :] * np.interp(az_flat, zg, IIg[:, pp]).reshape(N, K)
    SR = np.einsum('npk,qk,k->npq', Sp, Rband, wq)
    JR = np.einsum('npk,qk,k->npq', Jp, Rband, wq)
    return SR, JR


def design_hysteretic(Bw, chunk=2400):
    """(N, 2080) history-dependent design matrix."""
    Bw = np.asarray(Bw, float)
    outs = []
    s_all = stop_trajectory(Bw)
    for i0 in range(0, len(Bw), chunk):
        sl = slice(i0, min(i0 + chunk, len(Bw)))
        Bc = Bw[sl]
        SR, JR = _SR_JR(Bc, s_all[sl])
        ps, dps = psi(Bc)
        outs.append((SR[:, :, :, None] * ps.T[:, None, None, :]
                     + JR[:, :, :, None] * dps.T[:, None, None, :]).reshape(len(Bc), Pqm))
    return np.vstack(outs)


def state_independent_design(Bw):
    """(N, 13) odd B-only field bases with even nonnegative tangents."""
    Bw = np.asarray(Bw, dtype=float)
    z = np.minimum(np.clip(np.abs(Bw) / Bs, 0.0, 1.0), 1.0 - 1e-9)
    return np.sign(Bw)[:, None] * eval_ispline(z, t_knots, P, degree=degree)


def envelope_stop_full_design(Bw, chunk=2400):
    """(N, 2093) total-energy design: history block followed by B-only block."""
    return np.hstack([design_hysteretic(Bw, chunk=chunk), state_independent_design(Bw)])


def envelope_stop_scalar_H(Bw, theta):
    """Scalar response ``H(t)`` for an explicit coefficient vector."""
    return envelope_stop_full_design(Bw) @ np.ravel(np.asarray(theta, float))


# ---------------------------------------------------------------------------
# Cached evaluators used by the vector material
# ---------------------------------------------------------------------------


def _polynomial_table(splines):
    """Pack SciPy splines in interval, descending power, basis order."""
    polynomials = [PPoly.from_spline(spline) for spline in splines]
    knots = polynomials[0].x
    intervals = np.diff(knots) > 0
    coefficients = np.stack([poly.c[:, intervals].T for poly in polynomials], axis=-1)
    return np.unique(knots), np.ascontiguousarray(coefficients)


def _build_native_tables():
    folded = [
        BSpline(_bspl_t, _bspl[i].c + _bspl[M_RAW - 1 - i].c, 3)
        for i in range(M)
    ]
    shapes = [
        BSpline(t_knots, coefficient, degree, extrapolate=False).antiderivative()
        for coefficient in np.eye(P)
    ]
    return (
        *_polynomial_table(folded),
        *_polynomial_table(shapes),
        *_polynomial_table([shape.antiderivative() for shape in shapes]),
    )


_NATIVE_TABLES = _build_native_tables()

# ---------------------------------------------------------------------------
# Vector material (radia.SolveHysteresis duck-typed protocol)
# ---------------------------------------------------------------------------


class EnvelopeStopVector3D:
    """Isotropic vector lift of the scalar C4-even energy envelope Stop.

    Protocol: ``state0()``, ``forward(B, states)`` (pure), ``commit(B,
    states)``, ``nu_bound()``, ``b_max()``; plus ``energy``, ``tangent``
    (finite difference, audit), ``tangent_analytic`` and ``inverse``.
    State layout per point: ``[s_1..s_K (K*dim), B_last (dim)]``.

    ``theta`` is always explicit.  ``b_max_T`` records the largest flux
    density covered by the caller's coefficient validation and is consumed by
    :func:`radia.SolveHysteresis`'s fail-loud range gate.
    """

    permanent_magnet_model = "b-input-envelope-stop-c4even"
    permanent_magnet_level = 4

    def __init__(self, theta, *, b_max_T, dim=1,
                 allow_unvalidated_rotation=False):
        self.dim = int(dim)
        if self.dim < 1:
            raise ValueError("EnvelopeStopVector3D: dim must be positive")
        if self.dim > 1 and not allow_unvalidated_rotation:
            raise ValueError(
                "EnvelopeStopVector3D: multidimensional/rotational use is not "
                "validated; pass allow_unvalidated_rotation=True only for "
                "explicit experimental or structural studies")
        self.rotational_validation = (
            "unvalidated-explicit-opt-in" if self.dim > 1 else "not-applicable")
        self._b_max_T = float(b_max_T)
        if not np.isfinite(self._b_max_T) or self._b_max_T <= 0.0:
            raise ValueError("EnvelopeStopVector3D: b_max_T must be finite and positive")
        self.coefficient_set = "user"
        th = np.asarray(theta, float)
        th = np.ravel(th)
        if th.size == Pqm:
            history = th
            beta = np.zeros(P)
            self.coefficient_schema = "legacy-history-only-2080"
        elif th.size == DPAR:
            history = th[:Pqm]
            beta = th[Pqm:]
            self.coefficient_schema = "total-energy-2093"
        else:
            raise ValueError(
                "EnvelopeStopVector3D: theta must contain %d legacy history "
                "coefficients or %d total-energy coefficients, got %d" % (Pqm, DPAR, th.size))
        if not np.all(np.isfinite(th)):
            raise ValueError("EnvelopeStopVector3D: theta must be finite")
        if np.any(th < -1.0e-12):
            raise ValueError("EnvelopeStopVector3D: negative coefficients violate the "
                             "passive energy parameterization")
        T3 = history.reshape(P, Q, M)
        self._Wk = np.ascontiguousarray(np.einsum('pqm,qk,k->kpm', T3, Rband, wq))
        self._beta = beta.copy()
        self._th = th.copy()

    # -- protocol -------------------------------------------------------------
    def InitialState(self):
        return np.zeros(K * self.dim + self.dim)

    @property
    def state_size(self):
        return K * self.dim + self.dim

    def _batch(self, B, states, operation, r_tol=1.0e-12, q_tol=1.0e-12):
        B = np.asarray(B, dtype=float, order="C")
        states = np.asarray(states, dtype=float, order="C")
        if B.ndim != 2 or B.shape[1] != self.dim:
            raise ValueError("EnvelopeStopVector3D: B must have shape (n,%d)" % self.dim)
        if states.shape != (B.shape[0], self.state_size):
            raise ValueError("EnvelopeStopVector3D: states must have shape (n,%d)"
                             % self.state_size)
        return _envelope_stop_batch(
            B, states, eta, self._Wk, self._beta, Bs, _NATIVE_TABLES,
            zg, IIg, operation, r_tol, q_tol)

    def Forward(self, B, states):
        return self._batch(B, states, 0)

    def Commit(self, B, states):
        return self._batch(B, states, 3)

    def energy(self, B, states):
        """Trial stored energy density (J/m^3)."""
        return self._batch(B, states, 1)

    def stored_energy(self, B, states):
        return self.energy(B, states)

    def tangent(self, B, states, fd_eps=1.0e-6):
        """Centered finite-difference tangent for auditing the analytic tangent."""
        B = np.asarray(B, float)
        states = np.asarray(states, float)
        J = np.empty((B.shape[0], self.dim, self.dim))
        for column in range(self.dim):
            Bp = B.copy()
            Bm = B.copy()
            Bp[:, column] += fd_eps
            Bm[:, column] -= fd_eps
            J[:, :, column] = (self.Forward(Bp, states) - self.Forward(Bm, states)) / (2.0 * fd_eps)
        return J

    def tangent_analytic(self, B, states, r_tol=1.0e-12, q_tol=1.0e-12):
        """History-consistent tangent, including the skew from projected branches."""
        return self._batch(B, states, 2, r_tol, q_tol)

    # -- inverse map B(H) ------------------------------------------------------
    def inverse(self, H_target, states, B0=None, tol=1e-8, maxit=150, fd_eps=1e-6,
                allow_extrapolation=False, require_positive_tangent=True):
        """Batched inverse ``B(H)`` (Levenberg-Marquardt on :meth:`forward`) and
        the differential permeability ``inv(dH/dB)`` at the solution.

        Fails loudly on non-convergence, on a result beyond ``b_max`` (unless
        ``allow_extrapolation``) and, by default, on a non-positive symmetric
        tangent.  ``fd_eps`` is accepted for call-site compatibility.
        """
        H_target = np.asarray(H_target, float)
        n = H_target.shape[0]
        B = np.zeros((n, self.dim)) if B0 is None else np.asarray(B0, float).copy()
        Bn0 = np.linalg.norm(B, axis=1)
        warmstart_radius = 0.95 * self._b_max_T
        far = Bn0 > warmstart_radius
        if far.any():
            B[far] *= (warmstart_radius / Bn0[far])[:, None]
        scale = max(1.0, float(np.max(np.linalg.norm(H_target, axis=1))))
        I3 = np.eye(self.dim)
        lam = np.full(n, 10.0)
        H0 = self.Forward(B, states)
        rn = np.linalg.norm(H0 - H_target, axis=1) / scale
        for _it in range(maxit):
            if np.all(rn < tol):
                if (not allow_extrapolation) and float(np.max(np.linalg.norm(B, axis=1))) > self._b_max_T:
                    raise RuntimeError("EnvelopeStopVector3D.inverse: converged outside the "
                                       "validated |B| <= %.3g T range" % self._b_max_T)
                J = self.tangent_analytic(B, states)
                Jsym = 0.5 * (J + np.transpose(J, (0, 2, 1)))
                if require_positive_tangent:
                    mineig = np.linalg.eigvalsh(Jsym)[:, 0]
                    if np.any(mineig <= 0.0):
                        worst = int(np.argmin(mineig))
                        raise RuntimeError(
                            "EnvelopeStopVector3D.inverse: non-positive vector material "
                            "tangent at row %d (lambda_min=%.6g A/m/T)" % (worst, mineig[worst]))
                return B, np.linalg.inv(J)
            J = self.tangent_analytic(B, states)
            better = np.zeros(n, dtype=bool)
            for _ in range(30):
                Jl = J + lam[:, None, None] * I3[None, :, :]
                step = np.linalg.solve(Jl, (H0 - H_target)[..., None])[..., 0]
                Bn = B - step
                Hn = self.Forward(Bn, states)
                rnn = np.linalg.norm(Hn - H_target, axis=1) / scale
                better = (rnn <= rn) | (rnn < tol)
                if better.all():
                    break
                lam[~better] = np.minimum(lam[~better] * 10.0, 1.0e8)
            B = np.where(better[:, None], Bn, B)
            H0 = np.where(better[:, None], Hn, H0)
            rn = np.where(better, rnn, rn)
            lam = np.where(better, np.maximum(lam * 0.3, 1e-3), lam)
        raise RuntimeError(
            "EnvelopeStopVector3D.inverse: LM-Newton did not converge in %d iterations "
            "(worst rel residual %.2e); H may be outside the validated/invertible range"
            % (maxit, float(rn.max())))

    # -- Hantila bound ---------------------------------------------------------
    def ReluctivityBound(self, safety=1.5, seed=3):
        """Scanned sup of directional ``|dH|/|dB|`` times ``safety``.

        Empirical scan over validation-style drives and random directions, not a
        closed-form certificate; SolveHysteresis's convergence guard remains
        the backstop.
        """
        if getattr(self, "_nu_cache", None) is not None:
            return self._nu_cache * safety / self._nu_safety
        if self.dim != 3:
            raise NotImplementedError("EnvelopeStopVector3D.ReluctivityBound: the scan drives are "
                                      "defined for dim=3 only")
        rng = np.random.default_rng(seed)
        drives = []
        for a in (0.5, 0.9, 1.3, 1.44):
            bx = np.concatenate([np.linspace(0, a, 60), np.linspace(a, -a, 120),
                                 np.linspace(-a, a, 120)])
            D3 = np.zeros((bx.size, 3))
            D3[:, 2] = bx
            drives.append(D3)
        th = np.linspace(0, 4 * np.pi, 240)
        for a in (0.6, 0.9, 1.2):
            R3 = np.stack([a * np.cos(th), np.zeros_like(th), a * np.sin(th)], 1)
            drives.append(np.vstack([np.linspace(0, 1, 40)[:, None] * R3[0], R3]))
        eps = 1e-6
        dirs = np.vstack([np.eye(3), rng.normal(size=(5, 3))])
        dirs /= np.linalg.norm(dirs, axis=1)[:, None]
        worst = ALPHA
        for D in drives:
            st = self.InitialState()[None, :]
            for nstep in range(len(D)):
                Bc = D[nstep][None, :]
                H0 = self.Forward(Bc, st)
                for d in dirs:
                    H1 = self.Forward(Bc + eps * d[None, :], st)
                    worst = max(worst, float(np.linalg.norm(H1 - H0) / eps))
                st = self.Commit(Bc, st)
        self._nu_cache = worst * safety
        self._nu_safety = safety
        return self._nu_cache

    def MaximumFluxDensity(self):
        return self._b_max_T
