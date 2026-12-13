"""Manufacturable stream-function coil workflow pieces (CPU, NumPy/SciPy).

Workflow layer over Radia's stream-function solver (``radia.stream_function``):
Radia owns the field factorisation, the solve regularised in a caller-given
symmetric positive (semi)definite metric ``S`` (current-density energy, loss,
a gradient or curvature seminorm, a weighted identity or a block combination)
and the alpha search; this module owns what turns a continuous current into a
wound, buildable coil and how its limits are measured:

* p-norm reweighting of the current-density weights (``PNormWeightUpdate``)
  and its loop (``ReweightedDesign``),
* target-field correction by the wound coil's field (``TargetCorrection``,
  ``CorrectionSweep`` over added turns),
* bound sweeps over alpha and mode count (``BoundSweep``, ``TikhonovCases``,
  ``TSVDCases``, ``BoundRow``, ``ResponseError``),
* the strength bound of a continuous current (``StrengthBound``) and the
  gain-corrected max-norm field error (``GainCorrectedMaxError``),
* winding geometry checks and local bend smoothing (``Resample``,
  ``SmoothOpen``, ``BendRadius``, ``SelfGap``, ``MinDistance``).

Lengths are in metres; ``BendRadius`` and ``SelfGap`` report millimetres, as
the manufacturing limits are stated in millimetres.  Nothing here certifies a
design: measure the wound coil's field and its gap and bend radius.
"""
from __future__ import annotations

import numpy as np

MU0 = 4e-7 * np.pi


# ---------------------------------------------------------------- reweighting
def PNormSchedule(step: int, *, p_start: float = 2.0, growth: float = 1.25,
                  p_max: float = 30.0) -> tuple[float, float]:
    """Exponent and relaxation ``(P, eta)`` of reweighting step ``step`` (0-based).

    ``P = min(p_max, p_start * growth**(step + 1))`` and ``eta = 1 / (P - 1)``.
    """
    p = min(float(p_max), float(p_start) * float(growth) ** (int(step) + 1))
    return p, 1.0 / (p - 1.0)


def PNormWeightUpdate(weights, current_density, step: int, *, floor: float = 1e-3,
                      weight_floor: float = 1e-5, **schedule) -> np.ndarray:
    """One p-norm reweighting step of the local weights of a weighted metric.

    The regularisation metric ``S`` of the stream-function solve is any
    symmetric positive (semi)definite form the caller assembles, e.g.
    ``sum_q g_q w_q f(phi)_q^2`` over quadrature points; this rule only updates
    its local weights ``g`` from a local magnitude ``|f|`` of the current
    solution (the current density ``|J|`` in the gradient-coil case, but any
    quantity whose maximum should come down works):

    ``g <- g**(1 - eta) * max(|f| / max|f|, floor)**(eta (P - 2))``, then
    ``g <- max(g / max(g), weight_floor)``, with ``(P, eta)`` from
    ``PNormSchedule(step)``.  Successive weighted 2-norm solves then approach
    the p-norm minimiser with growing ``P``, which flattens ``|f|``.  With
    ``f = J`` that lowers ``max|J|`` and widens the turn spacing
    ``ptp(phi) / max|J|``.

    ``current_density`` is ``|f|`` (not squared) at the same points as
    ``weights``.  Distinct from Radia's L-infinity IRLS front: this is the
    per-step weight rule of the coil-winding compensation.
    """
    g = np.asarray(weights, dtype=np.float64)
    j = np.asarray(current_density, dtype=np.float64)
    if g.shape != j.shape:
        raise ValueError(f"weights {g.shape} and current_density {j.shape} differ")
    if np.any(g <= 0) or not np.all(np.isfinite(g)):
        raise ValueError("weights must be positive and finite")
    jmax = float(j.max())
    if not jmax > 0:
        raise ValueError("current_density is zero everywhere")
    p, eta = PNormSchedule(step, **schedule)
    new = np.exp((1.0 - eta) * np.log(g) + eta * (p - 2.0) * np.log(np.maximum(j / jmax, floor)))
    return np.maximum(new / new.max(), weight_floor)


# ---------------------------------------------------------------- bounds
def GainCorrectedMaxError(field, target) -> float:
    """``max|s B - T| / max(T)`` with the least-squares gain ``s = (B.T)/(B.B)``.

    For a gradient coil ``T`` is the target shape (e.g. the x coordinate of the
    evaluation points for Bz proportional to x); the gain is free because the
    current scales it.
    """
    b = np.asarray(field, dtype=np.float64).ravel()
    t = np.asarray(target, dtype=np.float64).ravel()
    if b.shape != t.shape:
        raise ValueError(f"field {b.shape} and target {t.shape} differ")
    bb = float(b @ b)
    if not bb > 0:
        raise ValueError("field is zero")
    return float(np.abs(b * float(b @ t) / bb - t).max() / t.max())


def StrengthBound(field, coordinate, phi_ptp: float, jmax: float, gap: float) -> dict:
    """Strength limit of a continuous current at a minimum wire spacing ``gap``.

    ``slope`` is the least-squares gradient of ``field`` (T per unit current)
    against ``coordinate`` through the origin.  With ``n`` turns the current
    per turn is ``ptp(phi) / n`` and the closest turns sit ``ptp(phi) / (n
    max|J|)`` apart, so at spacing ``gap`` at most ``N_gap = ptp(phi) / (max|J|
    gap)`` turns fit and the strength per ampere is at most
    ``G* = mu0 slope / (max|J| gap)`` (``G_per_turn = mu0 slope / ptp(phi)``).
    Ignores integer turns, bend radius and the error of splitting into contours.
    """
    b = np.asarray(field, dtype=np.float64).ravel()
    x = np.asarray(coordinate, dtype=np.float64).ravel()
    if b.shape != x.shape:
        raise ValueError(f"field {b.shape} and coordinate {x.shape} differ")
    if not (phi_ptp > 0 and jmax > 0 and gap > 0):
        raise ValueError("phi_ptp, jmax and gap must be positive")
    slope = float(b @ x) / float(x @ x)
    return {"slope": slope, "G_bound": MU0 * slope / (jmax * gap),
            "N_gap": phi_ptp / (jmax * gap), "G_per_turn": MU0 * slope / phi_ptp}


# ---------------------------------------------------------------- design loops
# ``reg`` below is any object with Radia's RegularizedTSVD interface (``U``,
# ``Sigma``, ``FilterFactors``, ``Solve``, ``BisectAlpha``), normally
# ``RegularizedTSVD.FromMetric(base, S)``; these loops never factor anything.
def ResponseError(reg, B, alpha: float = 0.0, k_mode=None) -> float:
    """``max|A psi - B| / max|B|`` of ``reg.Solve(B, k_mode, alpha)`` on the cached response.

    The error ``reg.BisectAlpha`` bisects; the part of ``B`` outside the
    retained modes counts.
    """
    B = np.asarray(B, dtype=np.float64).ravel()
    w = reg.FilterFactors(alpha, k_mode)
    k = w.size
    U = reg.U[:, :k]
    fitted = U @ (w * reg.Sigma[:k] * (U.T @ B))
    return float(np.abs(fitted - B).max() / np.abs(B).max())


def ReweightedDesign(regularize, current_density, B, tolerance: float, weights, *,
                     k_mode=None, spacing=None, target_spacing=None,
                     max_steps: int = 12) -> dict:
    """p-norm reweighting loop: re-solve in the metric of the updated weights.

    Each step builds ``reg = regularize(g)`` (the metric of weights ``g``),
    picks ``alpha = reg.BisectAlpha(B, tolerance, k_mode)``, solves
    ``psi = reg.Solve(B, k_mode, alpha)`` and updates ``g`` with
    ``PNormWeightUpdate(g, current_density(psi), step)``.

    ``spacing(psi)`` is the quantity the reweighting should raise (for a
    winding, the turn spacing per turn ``ptp(phi) / max|J|``); the best step
    by ``spacing`` is returned, and the loop stops early once it reaches
    ``target_spacing``.  Without ``spacing`` the last step is returned and all
    ``max_steps`` steps run.  ``history`` keeps every step's ``psi``, ``alpha``
    and ``spacing`` for bound sweeps.
    """
    g = np.asarray(weights, dtype=np.float64).copy()
    history, best = [], None
    for step in range(int(max_steps)):
        reg = regularize(g)
        alpha = reg.BisectAlpha(B, tolerance, k_mode)
        psi = reg.Solve(B, k_mode, alpha)
        sp = None if spacing is None else float(spacing(psi))
        history.append({"step": step, "alpha": alpha, "spacing": sp, "psi": psi, "reg": reg})
        if best is None or spacing is None or sp > best["spacing"]:
            best = history[-1]
        if target_spacing is not None and sp is not None and sp >= target_spacing:
            break
        if step + 1 < max_steps:
            g = PNormWeightUpdate(g, current_density(psi), step)
    return {"psi": best["psi"], "alpha": best["alpha"], "spacing": best["spacing"],
            "best_step": best["step"], "steps": len(history), "history": history}


class WindingFailure(RuntimeError):
    """Raised by a ``wind`` callback when a current cannot be wound."""


def TargetCorrection(B0, design, wind, field, *, iterations: int = 6,
                     beta: float = 1.0) -> list:
    """Correct the target field by the measured field of the wound coil.

    Step ``it = 0 .. iterations``: ``psi = design(T, it)`` solves for target
    ``T`` (start ``T = B0``; reweight only for ``it > 0`` if wanted), ``w =
    wind(psi)`` winds it (raise ``WindingFailure`` to stop), ``F = field(w)``
    is the wound coil's field at the design points, ``s = (F.B0)/(F.F)`` its
    gain and ``T <- T + beta (B0 - s F)``.  Rows carry ``it``, ``psi``,
    ``winding``, ``gain`` and ``err_design`` = ``max|s F - B0| / max|B0|``;
    a failed step ends the list with ``{"it", "fail"}``.
    """
    B0 = np.asarray(B0, dtype=np.float64).ravel()
    scale = np.abs(B0).max()
    T, rows = B0.copy(), []
    for it in range(int(iterations) + 1):
        psi = design(T, it)
        try:
            w = wind(psi)
        except WindingFailure as exc:
            rows.append({"it": it, "fail": str(exc)})
            break
        F = np.asarray(field(w), dtype=np.float64).ravel()
        s = float(F @ B0) / float(F @ F)
        rows.append({"it": it, "psi": psi, "winding": w, "gain": s,
                     "err_design": float(np.abs(s * F - B0).max() / scale)})
        T = T + beta * (B0 - s * F)
    return rows


def CorrectionSweep(base_turns: int, correct, *, low: int = 0, high: int = 10,
                    step: int = 1, minimum: int = 1) -> dict:
    """Run ``correct(turns)`` for ``turns = base_turns + low .. base_turns + high``.

    Adding turns to a fixed current narrows the spacing; pair it with a
    reweighting ``target_spacing`` scaled by ``turns / base_turns`` inside
    ``correct`` to win it back.
    """
    return {t: correct(t) for t in range(max(int(minimum), base_turns + low),
                                         base_turns + high + 1, int(step))}


def BoundSweep(reg, B, evaluate, cases) -> list:
    """Evaluate ``evaluate(psi)`` (a dict) for each ``(alpha, k_mode)`` in ``cases``.

    Each row also carries ``alpha``, ``K`` and ``err_design`` (``ResponseError``).
    """
    rows = []
    for alpha, k in cases:
        row = {"alpha": float(alpha), "K": k}
        row.update(evaluate(reg.Solve(B, k, alpha)))
        row["err_design"] = ResponseError(reg, B, alpha, k)
        rows.append(row)
    return rows


def TikhonovCases(alphas):
    """``(alpha, all modes)`` cases for ``BoundSweep``."""
    return [(float(a), None) for a in alphas]


def TSVDCases(modes: int, k_values, alphas):
    """Pure TSVD ``K = 1..modes`` at alpha 0, then ``K`` x positive ``alphas``."""
    return [(0.0, k) for k in range(1, int(modes) + 1)] + [
        (float(a), int(k)) for k in k_values for a in alphas if a > 0]


def BoundRow(field, coordinate, phi_ptp: float, jmax: float, gap: float) -> dict:
    """``GainCorrectedMaxError`` and ``StrengthBound`` of one continuous current."""
    row = StrengthBound(field, coordinate, phi_ptp, jmax, gap)
    row["err"] = GainCorrectedMaxError(field, coordinate)
    return row


# ---------------------------------------------------------------- geometry
def _arclength(points):
    return np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(points, axis=0), axis=1))]


def Resample(points, h: float = 2e-4, *, minimum: int = 2) -> np.ndarray:
    """Uniform arclength resampling of a polyline at spacing at most ``h``.

    Repeated points are dropped first.  Works in 2-D or 3-D.
    """
    p = np.asarray(points, dtype=np.float64)
    if p.ndim != 2 or len(p) == 0:
        raise ValueError("points must be a non-empty (n, d) array")
    s = _arclength(p)
    keep = np.r_[True, np.diff(s) > 1e-12]
    p, s = p[keep], s[keep]
    t = np.linspace(0.0, s[-1], max(int(minimum), int(np.ceil(s[-1] / h)) + 1))
    return np.column_stack([np.interp(t, s, p[:, i]) for i in range(p.shape[1])])


def _discrete_radius(p):
    u = np.diff(p, axis=0)
    lengths = np.linalg.norm(u, axis=1)
    u = u / lengths[:, None]
    return (lengths[:-1] + lengths[1:]) / 2 / np.maximum(np.linalg.norm(np.diff(u, axis=0), axis=1), 1e-12)


def SmoothOpen(points, radius: float = 1.1e-3, h: float = 2e-4, *, neighbours: int = 4,
               max_iterations: int = 4000) -> np.ndarray:
    """Locally smooth an open 2-D winding piece until every bend radius >= ``radius``.

    The piece is resampled at ``h``.  Where the discrete radius
    ``mean segment length / |du|`` is below ``radius``, that point and
    ``neighbours`` on each side get one half Laplacian step; repeat (resampling
    every 50 steps) until no point is below ``radius`` or ``max_iterations``.
    The end points never move, so leads still attach.  Pieces shorter than
    3 points or 1e-9 m are returned unchanged (the bend check then flags them).
    Check the result with ``BendRadius`` on the lifted 3-D path: lifting onto a
    curved surface changes the radius.
    """
    p = np.asarray(points, dtype=np.float64)
    if len(p) < 3 or np.linalg.norm(np.diff(p, axis=0), axis=1).sum() < 1e-9:
        return p
    p = Resample(p, h, minimum=3)
    for iteration in range(int(max_iterations)):
        bad = np.flatnonzero(_discrete_radius(p) < radius) + 1
        if not len(bad):
            break
        mark = np.zeros(len(p), bool)
        for shift in range(-int(neighbours), int(neighbours) + 1):
            mark[np.clip(bad + shift, 1, len(p) - 2)] = True
        i = np.flatnonzero(mark)
        p[i] += 0.5 * (0.5 * (p[i - 1] + p[i + 1]) - p[i])
        if iteration % 50 == 49:
            p = Resample(p, h, minimum=3)
    return p


def BendRadius(points, h: float = 3e-4) -> float:
    """Smallest bend radius (mm) of a 3-D path, sampled at arclength spacing ``h``.

    Radius at each interior sample is ``h / |u_{k+1} - u_k|`` with unit tangents
    ``u``.  Returns 0 for a path too short for three samples (treat as invalid).
    """
    q = np.asarray(points, dtype=np.float64)
    s = _arclength(q)
    keep = np.r_[True, np.diff(s) > 1e-12]
    q, s = q[keep], s[keep]
    t = np.linspace(0.0, s[-1], int(np.ceil(s[-1] / h)) + 1)
    q = np.column_stack([np.interp(t, s, q[:, i]) for i in range(q.shape[1])])
    if len(q) < 3:
        return 0.0
    u = np.diff(q, axis=0)
    u /= np.linalg.norm(u, axis=1)[:, None]
    return float((h / np.maximum(np.linalg.norm(np.diff(u, axis=0), axis=1), 1e-9)).min() * 1e3)


def SelfGap(points, separation: float = 6e-3,
            radii=(0.4e-3, 0.8e-3, 1.2e-3, 1.6e-3, 2.4e-3, 4e-3)):
    """Closest approach (mm) of a path to itself, ignoring arclength neighbours.

    Pairs of samples closer than ``separation`` along the path are the same
    stretch of wire and are skipped.  Searches the radii in order and returns
    ``(gap_mm, point_mm)`` at the first radius that has a pair, else
    ``(None, None)`` (no other wire within the largest radius).  Sample the
    path finely (e.g. ``Resample``) so the gap is resolved.
    """
    from scipy.spatial import cKDTree

    p = np.asarray(points, dtype=np.float64)
    s = _arclength(p)
    tree = cKDTree(p)
    for r in radii:
        pairs = tree.query_pairs(r, output_type="ndarray")
        pairs = pairs[np.abs(s[pairs[:, 0]] - s[pairs[:, 1]]) > separation]
        if len(pairs):
            d = np.linalg.norm(p[pairs[:, 0]] - p[pairs[:, 1]], axis=1)
            k = int(d.argmin())
            return float(d[k] * 1e3), (p[pairs[k, 0]] * 1e3).round(1).tolist()
    return None, None


def WindingGap(pieces, leads=(), *, separation: float = 6e-3, lead_trim: int = 2,
               cap: float = 9.0) -> float:
    """Smallest wire spacing (mm) of a wound coil made of surface pieces and leads.

    The minimum of: each piece's ``SelfGap`` (pieces with no other wire nearby
    or a zero gap are skipped), the distance between every two pieces, and,
    when ``leads`` are given (leads routed off the winding surface, e.g. in
    grooves on the back of the former), the distance from each lead to all
    pieces and between leads.  ``lead_trim`` samples at each lead end are
    dropped, since a lead starts on the winding it connects.  Returns ``cap``
    when nothing is closer.
    """
    pieces = [np.asarray(p, dtype=np.float64) for p in pieces]
    gaps = []
    for p in pieces:
        value, _ = SelfGap(p, separation)
        if value is not None and value != 0:
            gaps.append(value)
    for i in range(len(pieces)):
        for j in range(i + 1, len(pieces)):
            gaps.append(MinDistance(pieces[i], pieces[j]) * 1e3)
    if len(leads):
        trimmed = [np.asarray(l, dtype=np.float64)[lead_trim:len(l) - lead_trim] for l in leads]
        everything = np.concatenate(pieces)
        for l in trimmed:
            gaps.append(MinDistance(everything, l) * 1e3)
        for i in range(len(trimmed)):
            for j in range(i + 1, len(trimmed)):
                gaps.append(MinDistance(trimmed[i], trimmed[j]) * 1e3)
    return float(min(gaps + [cap]))


def MinDistance(a, b) -> float:
    """Smallest distance (m) between two point sets, e.g. a lead and the turns."""
    from scipy.spatial import cKDTree

    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    if len(a) == 0 or len(b) == 0:
        return float("nan")
    return float(cKDTree(a).query(b)[0].min())
