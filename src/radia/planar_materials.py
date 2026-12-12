"""radia.planar_materials -- shared 2D soft-iron constitutive laws.

ONE source of truth for the material side so a new law is written ONCE:

  * B-H table parse/validate           -> ``FieldStrengthMagnetizationArrays`` (H, M, chi0)
  * anhysteretic isotropic scalar law  -> ``LawFromTable`` (M_of_h, chi_sec, chi0)
  * per-region (multi-grade) laws      -> ``PerRegionChi`` / ``PerRegionLaw`` (element-mats list)
  * anisotropic linear susceptibility  -> ``radia.LinearMaterial``

The HDiv-VIM planar layer imposes M = X.H (X = chi I for isotropic) via a per-element
(secant) susceptibility.  Dense planar helpers such as anisotropic and hysteresis solvers reuse the
same stateless laws.  Mesh-specific glue (extracting element material names) stays outside this module;
these functions take a plain ``mats`` list of per-element material names.
"""
from __future__ import annotations

import numpy as np

from radia import MU0 as _MU0


# ---- B-H table -> anhysteretic isotropic law ----------------------------------------------------

def FieldStrengthMagnetizationArrays(bh_table):
    """[[H,B],...] (A/m, T) -> (H, M, chi0): 0-anchored, strictly-increasing-H validated, M = B/mu0 - H,
    chi0 = M[1]/H[1] the initial susceptibility.  Raises on a non-soft-iron table (B < mu0 H)."""
    tab = np.asarray(bh_table, float)
    if tab.ndim != 2 or tab.shape[1] != 2 or tab.shape[0] < 3:
        raise ValueError("bh_table must be [[H, B], ...] (A/m, T) with >= 3 rows")
    H, Bt = tab[:, 0].copy(), tab[:, 1].copy()
    if H[0] != 0.0:
        H = np.concatenate([[0.0], H]); Bt = np.concatenate([[0.0], Bt])
    if np.any(np.diff(H) <= 0):
        raise ValueError("bh_table H column must be strictly increasing")
    M = Bt / _MU0 - H
    if np.any(M < -1e-9):
        raise ValueError("bh_table implies negative magnetization (B < mu0 H) -- not a soft iron")
    return H, M, M[1] / H[1]


def _pchip_magnetization(H, M):
    """(M_of_h, chi_sec) of the production soft-iron law (radia.bh_law, shared with the 3D HDiv-VIM and
    the FEM routes), M = B/mu0 - h, saturated at M[-1] beyond Hmax.  Monotone PCHIP of a rising M keeps
    dM/dH >= 0 without overshoot and gives a C1 curve; chi_sec(0) is its limit."""
    from radia.bh_law import MonotoneFluxDensityFieldStrengthPiecewiseCubicHermiteInterpolator
    B = MonotoneFluxDensityFieldStrengthPiecewiseCubicHermiteInterpolator(H, _MU0 * (H + M))
    chi_origin = float(B.derivative()(0.0)) / _MU0 - 1.0
    Hmax, Mmax = float(H[-1]), float(M[-1])

    def M_of_h(h):
        h = np.asarray(h, float)
        a = np.minimum(h, Hmax)
        return np.where(h > Hmax, Mmax, B(a) / _MU0 - a)

    def chi_sec(h):
        h = np.asarray(h, float)
        out = np.full_like(h, chi_origin)
        big = h > 1e-12 * Hmax
        out[big] = M_of_h(h[big]) / h[big]
        return out
    return M_of_h, chi_sec


def LawFromTable(bh_table):
    """[[H,B],...] -> (M_of_h, chi_sec, chi0).  M_of_h is the PCHIP B(H) law saturated beyond Hmax,
    chi_sec(h)=M(h)/h its secant susceptibility; chi0 = M[1]/H[1] is the first-row secant."""
    H, M, chi0 = FieldStrengthMagnetizationArrays(bh_table)
    M_of_h, chi_sec = _pchip_magnetization(H, M)
    return M_of_h, chi_sec, chi0


# ---- per-region (multi-grade) laws over an element-materials list --------------------------------

def RegionIdentifiers(mats):
    """{material_name: int-array of element indices} preserving first-seen order."""
    d = {}
    for i, m in enumerate(mats):
        d.setdefault(m, []).append(i)
    return {k: np.asarray(v, int) for k, v in d.items()}


def _check_regions(mats, provided, what):
    """Raise if any mesh region has no ``what`` entry (fail-loud, lists the missing regions)."""
    missing = set(mats) - set(provided)
    if missing:
        raise ValueError("planar_materials: mesh regions %s have no %s; provided: %s"
                         % (sorted(missing), what, sorted(provided)))


def PerRegionChi(mats, mu_r_dict):
    """Per-element chi from a {region: mu_r} dict (multi-grade linear soft iron)."""
    _check_regions(mats, mu_r_dict, "mu_r")
    chi = np.empty(len(mats))
    for name, ids in RegionIdentifiers(mats).items():
        mr = mu_r_dict[name]
        if not mr > 1.0:
            raise ValueError("planar_materials: mu_r[%r] must be > 1 (got %r)" % (name, mr))
        chi[ids] = mr - 1.0
    return chi


def PerRegionLaw(mats, bh_dict):
    """Per-element (M_of_h, chi_sec, chi0_e) from a {region: [[H,B],...]} dict (multi-grade nonlinear).
    M_of_h / chi_sec take a per-element h array and dispatch region-by-region."""
    _check_regions(mats, bh_dict, "bh_table")
    rid = RegionIdentifiers(mats)
    law = {name: LawFromTable(bh_dict[name]) for name in rid}
    chi0_e = np.empty(len(mats))
    for name, ids in rid.items():
        chi0_e[ids] = law[name][2]

    def M_of_h(h):
        out = np.empty(len(mats))
        for name, ids in rid.items():
            out[ids] = law[name][0](h[ids])
        return out

    def chi_sec(h):
        out = np.empty(len(mats))
        for name, ids in rid.items():
            out[ids] = law[name][1](h[ids])
        return out
    return M_of_h, chi_sec, chi0_e


# ---- anisotropic linear susceptibility (GO / oriented laminations) -------------------------------

class PrandtlIshlinskiiMaterial:
    """Prandtl-Ishlinskii scalar play-hysteresis operator (shared by both planar demag solvers).

    K play operators with thresholds ``eta`` (increasing) and weights ``w``: for input h (the signed
    field along the hysteresis axis) and committed play state p, the trial state is
    p_k' = clip(p_k, h - eta_k, h + eta_k) and M = sum_k w_k p_k'.  The INCREMENTAL susceptibility
    dM/dh = sum_k w_k * 1[|h - p_k| > eta_k] is always >= 0 (even on the descending branch), which is
    exactly what lets a NEWTON demag solve stay well-conditioned where a secant-chi Picard breaks.

    STATE IS EXTERNAL (functional): the solver holds p (n_site, K) and threads it, so the operator is
    reusable/immutable.  eta=0 (all thresholds) reduces to the linear anhysteretic chi = sum w_k.

        play = PrandtlIshlinskiiMaterial(eta=[0.1,0.3,0.6], w=[3,2,1])
        p = play.FreshState(n);  M = play.M(H, p);  chi = play.ChiIncident(H, p);  p = play.Advance(H, p)
    """
    def __init__(self, eta, w):
        self.eta = np.asarray(eta, float)
        self.w = np.asarray(w, float)
        if self.eta.shape != self.w.shape or self.eta.ndim != 1 or len(self.eta) < 1:
            raise ValueError("PrandtlIshlinskiiMaterial: eta, w must be equal-length 1D arrays")
        if np.any(self.eta < 0) or np.any(np.diff(self.eta) < 0):
            raise ValueError("PrandtlIshlinskiiMaterial: eta must be >= 0 and non-decreasing")
        if np.any(self.w < 0):
            raise ValueError("PrandtlIshlinskiiMaterial: weights w must be >= 0 (monotone loop)")
        self.chi0 = float(self.w.sum())               # anhysteretic initial susceptibility

    def FreshState(self, n):
        return np.zeros((int(n), len(self.eta)))

    def _trial(self, H, p):
        H = np.asarray(H, float)
        return np.minimum(np.maximum(p, H[:, None] - self.eta[None, :]), H[:, None] + self.eta[None, :])

    def M(self, H, p):
        """Magnetisation at signed field H (n,) given committed state p (n,K) -- does NOT advance."""
        return self._trial(H, p) @ self.w

    def ChiIncident(self, H, p):
        """Incremental susceptibility dM/dH (n,), >= 0 everywhere."""
        H = np.asarray(H, float)
        return (np.abs(H[:, None] - p) > self.eta[None, :]) @ self.w

    def Advance(self, H, p):
        """Return the committed play state after applying field H (n,)."""
        return self._trial(H, p)


def _chi_tensor(chi_par, chi_perp, axis):
    """Build the planar susceptibility tensor from a unit easy axis."""
    if not (chi_par > 0.0 and chi_perp > 0.0):
        raise ValueError("planar susceptibilities must be positive")
    c, s = axis
    rotation = np.array([[c, -s], [s, c]])
    return rotation @ np.diag([chi_par, chi_perp]) @ rotation.T


class _PlanarLinearMaterial:
    def __init__(self, mu_r, easy_axis):
        self.axis = np.asarray(easy_axis, dtype=float)
        if self.axis.shape != (2,) or not np.isclose(np.linalg.norm(self.axis), 1.0,
                                                     rtol=0.0, atol=8 * np.finfo(float).eps):
            raise ValueError("a planar easy axis must be a two-component unit vector")
        mu = np.asarray(mu_r, dtype=float)
        if mu.ndim == 0:
            mu = np.repeat(mu, 2)
        if mu.shape != (2,) or not np.all(np.isfinite(mu)):
            raise ValueError("mu_r must be finite and scalar or [mu_par, mu_perp]")
        self.tensor = _chi_tensor(*(mu - 1.0), self.axis)
