"""Field lines of any vector field, seeded by equal flux and checked for it.

The field is a callable field_T(points) -> values with points of shape
(k, 3) in metres and values of shape (k, 3); a non-finite row means the
point lies outside the field's data. Any source fits: an HDiv-MMM solution
evaluated by its integral operator in unmeshed air, radia.Field of a Radia
object, Biot-Savart of a coil, or an analytic field. Nothing is resampled
onto a mesh.

trace_field_lines integrates all seeds together: each RK4 stage evaluates
every active line in one call, so an expensive integral field is called
four times per trial step. Interface searches batch each round of field
probes across the lines still searching. For a radia.Field source, wrap
tracing in ngsolve.TaskManager() to enable parallel field evaluation.
The arc-length step halves where the direction turns faster than max_turn_deg, and also before
a line leaves the data or the extent, so lines end within the minimum step
of the boundary. A trial step whose RK stages meet a field null or leave
the data is retried with half the step; only at the minimum step does the
line stop there. The turn of a step is the largest turn of its RK stages
and its end, since a stage beyond a kink skews the step even when the end
stops short of it.

A turn the minimum step cannot follow is examined on the straight path of
the step. If the direction jumps there, within a bracket about 1e-12 of the
step wide (a discontinuity of B to working precision, as at a material
interface), the jump is an interface. Probes from its far side along the
new direction, at 1e-3 down to 1e-9 of the step, decide whether the line
crosses (one probe stays on the far side; tangential B may flip, as at the
equator of a magnetised ball) or reverses (every probe falls back to the
near side, as where B meets its reverse head-on). A crossing runs straight
to the jump and on along the new direction (an error of order step^2
curvature), and its end must lie on the far side: the far piece is halved
down to the probe distance that stayed there. The jump is kept as a vertex
of the line (its B is the near-side limit), so drawn lines and surface
crossings follow the broken path, and closure is tested on each piece.
Crossings are counted in the record; a reversal stops the line. There is no
threshold on the normal component. A jump located in a step that starts
within one minimum step of arc after a crossed jump (an interface curving
back across the step) stops the line as an unresolved turn; the
jump-to-jump distance may be longer, so the rule is conservative. Without a
jump the turn is smooth detail finer than the minimum step: below 90
degrees the RK step is accepted and counted as an unresolved turn (less
accurate there); at 90 degrees or more the line stops as an unresolved turn
rather than guess across it (near a field null or a separatrix).

Resolution limits: a far side that curves back within 1e-9 of the step at
every probe is reported as a reversal, and a jump that the straight path of
the minimum step does not meet falls to the smooth-turn rules.

A traced line cannot prove that the exact line closes. A line counts as
closed when, after leaving its seed, a step passes within closure_tol_m of
the seed in the seed's direction (measured on the cubic Hermite arc of the
step, not its chord); the line ends at the point of that step nearest the
seed, not at the seed, and the gap is recorded. A tolerance at
or above the drift of a non-closing line per turn (a helix of small pitch)
marks it closed.

flux_account reports how the lines represent the seeded flux: how each
ended, how often it crosses the seed surface again in the seeded sense
(drawn twice) and a flux-weighted count of its observed returns through
the opposite-sign part (a count, not a coverage). Line density stands for
flux only along lines that are complete and drawn once.

_write_field_lines_msh writes the lines as MSH 4.2 line elements with |B|
node data for display in Gmsh.

Seeding lines so that each carries equal flux is known: While and Forbes
(J. Eng. Math. 76, 81-100, 2012, doi:10.1007/s10665-011-9530-0) place seeds
in the volume from an updated density map so that the flux per line is
nearly constant; Zhong, Hu and Zou (Data Sci. J. 14, 6, 2015,
doi:10.5334/dsj-2015-006) apportion lines to the cells of a seed-surface
grid in proportion to their flux. radia.flux_seeding instead divides the
seed surface in flux coordinates so that every cell carries exactly equal
flux.

Seeding one sign of the surface flux draws each flux tube once only if
every line crosses the surface once in each sense. Magnetostatic lines need
not close: they may cover a surface or wander without returning, and then
cross again or never return. flux_account reports what the traced lines
actually do; it does not assume closure.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .flux_seeding import surface_crossings as _surface_crossings

LINE_ENDS = ("closed", "open", "truncated", "stagnation", "reversal", "unresolved")
REASONS = ("left_data", "left_extent", "closed", "stagnation", "reversal", "unresolved_turn",
           "max_steps")
_OK, _LEFT_DATA, _LEFT_EXTENT, _STAGNANT = 0, 1, 2, 3
_STATUS_REASON = {_LEFT_DATA: "left_data", _LEFT_EXTENT: "left_extent",
                  _STAGNANT: "stagnation"}


@dataclass(frozen=True)
class FieldLine:
    """One traced line; points run along +B and seed_vertex is the seed's row.

    reasons holds the termination reason of each traced direction
    ("forward", and "backward" unless the line closed or was traced one way).
    field_T holds B at the points (None when the line came without values,
    e.g. read back from a file; such a line cannot be written).
    closure_gap_m is the distance by which a closed line misses its seed.
    """

    seed_index: int
    points_m: NDArray[np.float64]
    field_T: NDArray[np.float64] | None
    seed_vertex: int
    closed: bool
    reasons: dict = field(default_factory=dict)
    closure_gap_m: float | None = None

    @property
    def end(self) -> str:
        if self.closed:
            return "closed"
        reasons = set(self.reasons.values())
        if "max_steps" in reasons:
            return "truncated"
        if "stagnation" in reasons:
            return "stagnation"
        if "reversal" in reasons:
            return "reversal"
        if "unresolved_turn" in reasons:
            return "unresolved"
        return "open"


class _Field:
    """Batched evaluation with outside, extent and stagnation status."""

    def __init__(self, field_T: Callable, extent_m, stagnation_T: float,
                 interfaces=None, margin: float = 0.0):
        self.field_T = field_T
        self.interfaces, self.margin = interfaces, margin
        self.lo = self.hi = None
        if extent_m is not None:
            self.lo, self.hi = (np.asarray(extent_m[k], dtype=float) for k in ("min", "max"))
        self.stagnation_T = stagnation_T
        self.calls = 0
        self.points = 0

    def __call__(self, points: NDArray):
        values = np.full(points.shape, np.nan)
        status = np.zeros(len(points), dtype=np.int64)
        inside = np.ones(len(points), dtype=bool)
        if self.lo is not None:
            inside = np.all((points >= self.lo) & (points <= self.hi), axis=1)
            status[~inside] = _LEFT_EXTENT
        if np.any(inside):
            at = points[inside]
            if self.interfaces is not None:
                at = _off_interfaces(self.interfaces, at, self.margin)
            got = np.asarray(self.field_T(at), dtype=float)
            if got.shape != (int(inside.sum()), 3):
                raise ValueError(f"field_T must return shape (k, 3), got {got.shape}")
            self.calls += 1
            self.points += int(inside.sum())
            values[inside] = got
        finite = np.all(np.isfinite(values), axis=1)
        status[inside & ~finite] = _LEFT_DATA
        norm = np.linalg.norm(np.where(finite[:, None], values, 0.0), axis=1)
        status[inside & finite & (norm <= self.stagnation_T)] = _STAGNANT
        return values, norm, status


def _nearest_on_step(p0, t0, p1, t1, target):
    """Point of a step nearest target, on the cubic Hermite arc of its end tangents.

    The chord would miss a point of a curved line by its sagitta (step^2
    curvature / 8); the Hermite arc follows the line to fourth order.
    Returns (s in [0, 1], point, distance).
    """
    length = float(np.linalg.norm(p1 - p0))
    m0, m1 = length * t0, length * t1

    def arc(s):
        s = np.atleast_1d(s)[:, None]
        s2, s3 = s * s, s * s * s
        return ((2 * s3 - 3 * s2 + 1) * p0 + (s3 - 2 * s2 + s) * m0
                + (3 * s2 - 2 * s3) * p1 + (s3 - s2) * m1)

    def dist(s):
        return np.linalg.norm(arc(s) - target, axis=1)

    grid = np.linspace(0.0, 1.0, 17)
    k = int(np.argmin(dist(grid)))
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    ratio = (np.sqrt(5.0) - 1) / 2
    for _ in range(60):  # golden section on the bracketing interval
        a, b = hi - ratio * (hi - lo), lo + ratio * (hi - lo)
        if dist(a)[0] <= dist(b)[0]:
            hi = b
        else:
            lo = a
    s = 0.5 * (lo + hi)
    point = arc(s)[0]
    return s, point, float(np.linalg.norm(point - target))


def _interface_step(p0, t0, ds, sign, iterations=40, jump_share=0.5,
                    probe_scales=tuple(10.0 ** -k for k in range(3, 10))):
    """Locate a direction jump on the straight path p0 + s ds t0 and step across it.

    Bisection keeps the bracket where the direction passes half its
    end-to-end turn. A jump (a discontinuity of B) keeps at least jump_share
    of that turn across a bracket 2^-iterations of the step wide; a smooth
    field's turn shrinks with the bracket, so the search stops early and
    returns None.

    At a jump, probes from the far side along the far direction, at
    distances probe_scales * ds (largest first, all above the bracket),
    show whether the line stays on the far side; a curved interface may
    bend back across a long probe but not a short one. Falling back at every
    scale is a reversal. The step then runs to the jump and on along the far
    direction; if its end is not on the far side (the interface curves
    across the straight piece), the piece is halved down to the probe
    distance that stayed there; the far piece starts where the probes start,
    so that distance is known to stay.
    A point is on the far side when its direction is nearer the far
    direction than the near one.

    Returns None (smooth or no data), ("reversal",) or ("cross", point, B,
    unit direction, step length, arc to the jump, jump point, near-side B at
    the jump, far direction). The jump point becomes a vertex of the line.
    """
    def direction(point):
        v, nv, st = yield point
        if st != _OK:
            return None, None
        return v, sign * v / nv

    def turn(u, w):
        return float(np.arccos(np.clip(u @ w, -1.0, 1.0)))

    _, u_lo = yield from direction(p0)
    _, u_hi = yield from direction(p0 + ds * t0)
    if u_lo is None or u_hi is None:
        return None
    u_start, total = u_lo, turn(u_lo, u_hi)
    if total <= 0:
        return None
    lo, hi = 0.0, 1.0
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        _, u = yield from direction(p0 + mid * ds * t0)
        if u is None:
            return None
        if turn(u_start, u) > 0.5 * total:
            hi, u_hi = mid, u
        else:
            lo, u_lo = mid, u
        if turn(u_lo, u_hi) < jump_share * total:
            return None  # the turn spreads over the path: smooth, not a jump

    def far_side(point):
        _, u = yield from direction(point)
        return None if u is None else turn(u, u_hi) < turn(u, u_lo)

    jump = p0 + hi * ds * t0
    stays = None
    for scale in probe_scales:
        side = yield from far_side(jump + scale * ds * u_hi)
        if side is None:
            return None
        if side:
            stays = scale * ds
            break
    if stays is None:
        return ("reversal",)  # the far direction leads back at every scale
    b_near, _ = yield from direction(p0 + lo * ds * t0)
    if b_near is None:
        return None
    length = max((1.0 - hi) * ds, stays)
    while length > stays:
        side = yield from far_side(jump + length * u_hi)
        if side is None:
            return None
        if side:
            break
        length = max(0.5 * length, stays)
    end = jump + length * u_hi
    v, u = yield from direction(end)
    if v is None:
        return None
    return ("cross", end, v, u, hi * ds + length, hi * ds, jump, b_near, u_hi)


def _unit(values, norm, sign):
    return sign[:, None] * values / np.where(norm > 0, norm, 1.0)[:, None]


def _distances(interfaces, points):
    pts = np.atleast_2d(np.asarray(points, dtype=float))
    values = np.column_stack([np.asarray(f(pts), dtype=float).reshape(len(pts)) for f in interfaces])
    bad = np.flatnonzero(np.any(~np.isfinite(values), axis=0))
    if bad.size:
        raise ValueError(f"interface {bad[0]} returned a non-finite signed distance")
    return values


def _region(interfaces, points):
    return _distances(interfaces, points) < 0


def _off_interfaces(interfaces, points, margin):
    """Where to evaluate B for points: at least margin off every interface, same side.

    A source may be wrong within rounding of a charged face (radia.Field of a block
    within about 1e-12 of its size), so B there is taken a margin away. A point
    that cannot move without changing side (a gap thinner than the margin) stays.
    """
    start = _distances(interfaces, points)
    near = np.flatnonzero(np.any(np.abs(start) < margin, axis=1))
    if not near.size:
        return points
    moved = points.copy()
    for w in range(len(interfaces)):
        q = moved[near]
        d = _distances(interfaces, q)[:, w]
        e = 10 * margin * np.eye(3)
        shifted = np.concatenate([q + e[a] for a in range(3)] + [q - e[a] for a in range(3)])
        d6 = _distances(interfaces, shifted)[:, w].reshape(6, -1)
        grad = (d6[:3] - d6[3:]).T
        norm = np.linalg.norm(grad, axis=1)
        go = (np.abs(d) < margin) & (norm > 0)
        out = np.where(start[near, w] < 0, -1.0, 1.0)
        shift = (out * margin - d) / np.where(norm > 0, norm, 1.0)
        moved[near[go]] = q[go] + (shift[:, None] * grad)[go]
    end = _distances(interfaces, moved[near])
    bad = np.any((end < 0) != (start[near] < 0), axis=1)
    moved[near[bad]] = points[near[bad]]
    return moved


def _rk_step(p0, t0, h, sign):
    """One RK4 step of length h on the unit direction field from p0.

    Returns (stage points and end, shape (4, 3), end B, end unit direction,
    minimum direction cosine relative to the start) or
    None when a stage or the end has no usable field.
    """
    k, pts = [t0], []
    for frac in (0.5, 0.5, 1.0):
        q = p0 + frac * h * k[-1]
        pts.append(q)
        v, nv, st = yield q
        if st != _OK:
            return None
        k.append(sign * v / nv)
    end = p0 + h / 6.0 * (k[0] + 2 * k[1] + 2 * k[2] + k[3])
    v, nv, st = yield end
    if st != _OK:
        return None
    pts.append(end)
    end_t = sign * v / nv
    return np.asarray(pts), v, end_t, min(u @ t0 for u in (*k[1:], end_t))


def _bezier_weights(intervals):
    t = np.linspace(0.0, 1.0, intervals + 1)
    u = 1.0 - t
    return np.column_stack((u**3, 3 * u**2 * t, 3 * u * t**2, t**3))


_ARC_WEIGHTS = _bezier_weights(16)
_EVENT_ARC_TOL = 1e-9


def _arc_changes_side(interfaces, sig0, controls, feature, end_event=-1, event_tol=0.0):
    """Sample a cubic at bounded arc-length spacing, including both ends."""
    # The derivative is a convex combination of three times the control edges.
    speed_bound = 3 * np.linalg.norm(np.diff(controls, axis=0), axis=1).max()
    intervals = max(16, int(np.ceil(2 * speed_bound / feature)))
    weights = _ARC_WEIGHTS if intervals == 16 else _bezier_weights(intervals)
    distances = _distances(interfaces, weights @ controls)
    changed = (distances < 0) != sig0
    if end_event >= 0:
        # Permit the known sign change only within the terminal root neighborhood.
        remaining = speed_bound * (np.arange(intervals, -1, -1) / intervals)
        at_root = (remaining <= event_tol) & (np.abs(distances[:, end_event]) <= event_tol)
        changed[at_root, end_event] = False
    return np.any(changed)


def _hermite_controls(p0, t0, p1, t1):
    third = np.linalg.norm(p1 - p0) / 3
    return np.array((p0, p0 + third * t0, p1 - third * t1, p1))


def _cross_interface(interfaces, sig0, p0, t0, b0, ds, ds_min, sign, step,
                     angle_limit, feature):
    """Step from p0 onto the first interface the RK step of length ds meets, and across it.

    The largest RK step whose stages and end all stay in the start region is
    found by bisection (no field of the far side enters it). Its end must lie
    on the interface (|sdf| <= 1e-11 step); otherwise a straight piece along the
    near-side direction, at most one minimum step long, must reach it. The far
    piece starts just beyond the interface (its remaining distance plus 1e-12
    of the step) along the interface normal, with the far-side B, which must point
    away from the interface (else a touch).

    When a stage meets the interface before the end does (a shallow approach)
    and the largest step on the start side is at least one minimum step, that
    step is returned instead, without crossing.

    Returns ("stop",), ("advance", arc taken, end, B, direction) or ("cross",
    arc taken, interface point, near-side B, near-side direction, far start,
    far B, far direction).
    """
    tol = 1e-11 * step
    arc_tol = _EVENT_ARC_TOL * step
    lo, hi, best = 0.0, ds, None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        got = yield from _rk_step(p0, t0, mid, sign)
        if got is not None and np.all(_region(interfaces, got[0]) == sig0):
            lo, best = mid, got
        else:
            hi = mid
    pe, be, te = (p0, b0, t0) if best is None else (best[0][-1], best[1], best[2])
    beyond = yield from _rk_step(p0, t0, hi, sign)
    if beyond is None:
        return ("stop",)
    changed = np.nonzero(np.any(_region(interfaces, beyond[0]) != sig0, axis=0))[0]
    if not len(changed):
        return ("stop",)
    distances = _distances(interfaces, pe)[0]
    w = changed[np.argmin(np.abs(distances[changed]))]
    taken = lo
    controls = _hermite_controls(p0, t0, pe, te)
    straight = abs(distances[w]) > tol and lo < ds_min
    end_event = w if abs(distances[w]) <= tol else -1
    if (lo and (best[3] < angle_limit or np.linalg.norm(pe - p0) < 0.5 * lo
                or _arc_changes_side(interfaces, sig0, controls, feature, end_event, arc_tol))):
        return ("retry",)

    if end_event < 0:
        if not straight:
            # a stage, not the end, met the interface first (a shallow approach): take the
            # part of the step that stays on this side and try again from its end
            return ("advance", lo, pe, be, te)
        end = pe + ds_min * te
        candidates = np.flatnonzero(_region(interfaces, end)[0] != sig0)
        if not candidates.size:
            return ("stop",)
        lower, upper = np.zeros(len(candidates)), np.full(len(candidates), ds_min)
        while np.max(upper - lower) > tol:
            mid = 0.5 * (lower + upper)
            flags = _region(interfaces, pe + mid[:, None] * te)
            near = flags[np.arange(len(candidates)), candidates] == sig0[candidates]
            lower = np.where(near, mid, lower)
            upper = np.where(near, upper, mid)
        first = np.argmin(upper)
        w = candidates[first]
        near_point, event_point = pe + lower[first] * te, pe + upper[first] * te
        if _arc_changes_side(interfaces, sig0, _hermite_controls(pe, te, event_point, te),
                             feature, w, arc_tol):
            return ("retry",)
        v, nv, st = yield near_point
        if st != _OK:
            return ("stop",)
        near_t = sign * v / nv
        if near_t @ te < angle_limit or near_t @ t0 < angle_limit:
            return ("retry",)
        controls = _hermite_controls(p0, t0, event_point, near_t)
        if (np.linalg.norm(event_point - p0) < 0.5 * (taken + upper[first])
                or _arc_changes_side(interfaces, sig0, controls, feature, w, arc_tol)):
            return ("retry",)
        pe, be, te, taken = event_point, v, near_t, taken + upper[first]

    def sdf(points):
        # Keep the original interface index in any validation error.
        return _distances(interfaces, points)[:, w]

    e = 1e-6 * step
    grad = sdf(pe + e * np.eye(3)) - sdf(pe - e * np.eye(3))
    if not np.linalg.norm(grad) > 0:
        return ("stop",)
    n_far = grad / np.linalg.norm(grad) * (1.0 if sig0[w] else -1.0)
    nudge = abs(sdf(pe)[0]) + 1e-12 * step  # past the interface by a margin far below tol
    far = pe + nudge * n_far
    v, nv, st = yield far
    if st != _OK:
        return ("stop",)
    t_far = sign * v / nv
    expected = sig0.copy()
    expected[w] = not expected[w]
    if np.any(_region(interfaces, far)[0] != expected) or t_far @ n_far <= 0:
        return ("stop",)  # not the expected side, or the far field leads back: a touch
    if _arc_changes_side(interfaces, expected, _hermite_controls(far, -t_far, pe, -t_far),
                         feature, w, 4 * tol):
        return ("retry",)
    return ("cross", taken + nudge, pe, be, te, far, v, t_far)


def _run_interface_searches(probe, searches):
    """Advance the independent searches together, one batch per probe round."""
    pending = []
    results = {}

    def advance(index, search, value):
        try:
            point = search.send(value)
        except StopIteration as done:
            results[index] = done.value
        else:
            pending.append((index, search, point))

    for index, search in searches:
        advance(index, search, None)
    while pending:
        current, pending = pending, []
        samples = probe(np.asarray([point for _, _, point in current]))
        for (index, search, _), value in zip(current, zip(*samples)):
            advance(index, search, value)
    return results


def trace_field_lines(
    field_T: Callable,
    seeds_m: ArrayLike,
    *,
    step_m: float,
    max_steps: int = 2000,
    both_directions: bool = True,
    adaptive: bool = True,
    max_turn_deg: float = 10.0,
    closure: bool = True,
    closure_tol_m: float | None = None,
    extent_m: dict | None = None,
    stagnation_T: float | None = None,
    interfaces: list | None = None,
    interface_feature_m: float | None = None,
) -> tuple[list[FieldLine], dict]:
    """Trace field lines from seeds through any callable field.

    With radia.Field as the field evaluator, evaluation runs serially unless
    the caller wraps tracing in ``with ngsolve.TaskManager():``.
    trace_field_lines never opens a TaskManager itself.

    step_m is the maximum arc-length step (metres); it halves down to
    step_m / 64. extent_m = {"min": [x, y, z], "max": [x, y, z]} stops
    lines at a box. stagnation_T is the |B| at or below which a line stops
    (default 1e-12 of the median seed |B|). closure_tol_m is the closure
    tolerance (default step_m / 1000). Returns the lines in seed order
    (seeds that produced no step are left out) and an evaluation record.

    interfaces: signed distance callables sdf(points (k, 3)) -> (k,), negative
    inside, one per material interface where B jumps. Each must be finite.
    A step whose RK stages,
    end or cubic Hermite arc change the side of any interface is not taken:
    the largest RK step that stays on the start side (bisection, so no stage
    sees the far-side field) is taken instead; when it ends on the interface, the interface
    point becomes a vertex with the near-side B, and the line restarts just
    beyond it along the interface normal with the far-side B. A far-side
    B leading back into the near side (a touch) or an interface no straight
    piece of one minimum step reaches stops the line as an unresolved turn. A
    side change seen only on the Hermite arc at the minimum step stops the
    line as unresolved_turn and increments grazing_unresolved. Each Hermite
    arc is sampled at least 17 times with spacing along the arc at most
    interface_feature_m / 2. interface_feature_m is positive and defaults to
    step_m. A region or gap thinner than this declared size along the arc is
    outside the contract. The record reports interface_feature_m used, counts
    interface_events, and lists unresolved directions that never produced a
    segment in interface_seed_stops.
    B for a point within 1e-7 step_m of an interface is evaluated 1e-7 step_m off it
    on the same side, since a source may be wrong within rounding of a face.
    The direction-only jump search above applies only without signed distance interfaces.
    """
    seeds = np.asarray(seeds_m, dtype=float)
    if seeds.ndim != 2 or seeds.shape[1] != 3 or not np.all(np.isfinite(seeds)):
        raise ValueError("seeds_m must be finite points of shape (n, 3)")
    step = float(step_m)
    if not (np.isfinite(step) and step > 0):
        raise ValueError("step_m must be positive")
    feature = step if interface_feature_m is None else float(interface_feature_m)
    if not (np.isfinite(feature) and feature > 0):
        raise ValueError("interface_feature_m must be positive and finite")
    if int(max_steps) < 1:
        raise ValueError("max_steps must be positive")
    if not 0 < float(max_turn_deg) <= 180:
        raise ValueError("max_turn_deg must be in (0, 180]")
    closure_tol = 1e-3 * step if closure_tol_m is None else float(closure_tol_m)
    if not (np.isfinite(closure_tol) and closure_tol > 0):
        raise ValueError("closure_tol_m must be positive")
    if extent_m is not None:
        if not isinstance(extent_m, dict) or set(extent_m) != {"min", "max"}:
            raise ValueError('extent_m must be {"min": [x, y, z], "max": [x, y, z]}')
        lo, hi = (np.asarray(extent_m[k], dtype=float) for k in ("min", "max"))
        if lo.shape != (3,) or hi.shape != (3,) or not np.all(lo < hi):
            raise ValueError("extent_m min must be below max in every coordinate")

    if interfaces is not None:
        interfaces = list(interfaces)
        if not interfaces or not all(callable(f) for f in interfaces):
            raise ValueError("interfaces must be a non-empty list of signed distance callables")

    probe = _Field(field_T, extent_m, 0.0, interfaces, 1e-7 * step)
    b0, n0, s0 = probe(seeds)
    if stagnation_T is None:
        good = n0[s0 == _OK]
        stagnation_T = 1e-12 * float(np.median(good)) if len(good) else 0.0
    probe.stagnation_T = float(stagnation_T)
    s0[(s0 == _OK) & (n0 <= probe.stagnation_T)] = _STAGNANT

    directions = (1.0, -1.0) if both_directions else (1.0,)
    owner = np.repeat(np.arange(len(seeds)), len(directions))
    sign = np.tile(np.asarray(directions), len(seeds))
    n = len(owner)
    p = seeds[owner].copy()
    t = np.zeros((n, 3))
    ok0 = s0[owner] == _OK
    t[ok0] = _unit(b0[owner][ok0], n0[owner][ok0], sign[ok0])
    t_start = t.copy()
    ds = np.full(n, step)
    ds_min = step / 64.0
    arc = np.zeros(n)
    steps = np.zeros(n, dtype=np.int64)
    paths = [[seeds[owner[i]].copy()] for i in range(n)]
    values = [[b0[owner[i]].copy()] for i in range(n)]
    reason = np.array([("" if ok0[i] else _STATUS_REASON[int(s0[owner[i]])]) for i in range(n)],
                      dtype=object)
    closed = np.zeros(n, dtype=bool)
    gap = np.full(n, np.nan)
    active = ok0.copy()
    angle_max = np.radians(float(max_turn_deg))
    turns = np.zeros(n, dtype=np.int64)
    crossings = np.zeros(n, dtype=np.int64)
    last_jump = np.full(n, -np.inf)  # arc length at the last crossed jump
    taken = np.zeros(n)
    kink = None
    side = _region(interfaces, p) if interfaces is not None else None
    events = np.zeros(n, dtype=np.int64)
    grazing = np.zeros(n, dtype=np.int64)

    while np.any(active):
        idx = np.nonzero(active)[0]
        # RK4 on the unit direction field, one batched evaluation per stage.
        k = [t[idx]]
        failed = np.zeros(len(idx), dtype=np.int64)
        stages = []
        for stage, frac in enumerate((0.5, 0.5, 1.0)):
            live = failed == _OK
            q = p[idx] + frac * ds[idx, None] * k[-1]
            stages.append(q)
            v, nv, st = probe(q[live])
            ks = np.zeros_like(q)
            sub = np.nonzero(live)[0]
            okv = st == _OK
            ks[sub[okv]] = _unit(v[okv], nv[okv], sign[idx][sub[okv]])
            failed[sub[~okv]] = st[~okv]
            k.append(ks)
        live = failed == _OK
        p_new = p[idx] + ds[idx, None] / 6.0 * (k[0] + 2 * k[1] + 2 * k[2] + k[3])
        v_new = np.full((len(idx), 3), np.nan)
        t_new = np.zeros((len(idx), 3))
        sub = np.nonzero(live)[0]
        v, nv, st = probe(p_new[sub])
        okv = st == _OK
        v_new[sub[okv]] = v[okv]
        t_new[sub[okv]] = _unit(v[okv], nv[okv], sign[idx][sub[okv]])
        failed[sub[~okv]] = st[~okv]

        angle = np.arccos(np.clip(np.sum(t[idx] * t_new, axis=1), -1.0, 1.0))
        # A stage beyond a kink skews the RK step even when its end stops short of it.
        for stage in k[1:]:
            angle = np.maximum(angle, np.arccos(np.clip(np.sum(k[0] * stage, axis=1), -1.0, 1.0)))
        chord = np.linalg.norm(p_new - p[idx], axis=1)
        at_min = ds[idx] <= ds_min * 1.0001
        if side is not None:
            live = np.flatnonzero(failed == _OK)
            trial = np.stack((*stages, p_new), axis=1)[live]
            changes_side = np.zeros(len(idx), dtype=bool)
            if len(live):
                flags = _region(interfaces, trial.reshape(-1, 3)).reshape(len(live), 4, -1)
                changes_side[live] = np.any(flags != side[idx[live], None, :], axis=(1, 2))
        sharp = (angle > angle_max) | (chord < 0.5 * ds[idx])
        searches = []
        if side is not None:
            angle_limit = np.cos(angle_max) if adaptive else -np.inf
            for j in np.flatnonzero(changes_side):
                i = idx[j]
                searches.append((j, _cross_interface(
                    interfaces, side[i], p[i], t[i], values[i][-1], ds[i], ds_min,
                    sign[i], step, angle_limit, feature)))
        elif adaptive:
            for j in np.flatnonzero((failed == _OK) & at_min & sharp):
                i = idx[j]
                searches.append((j, _interface_step(p[i], t[i], ds[i], sign[i])))
        search_results = _run_interface_searches(probe, searches)
        for j, i in enumerate(idx):
            if failed[j] != _OK:
                if not at_min[j]:
                    # A stage met a boundary or a null the exact line may miss: retry shorter.
                    ds[i] = max(ds_min, 0.5 * ds[i])
                    continue
                reason[i] = _STATUS_REASON[int(failed[j])]
                active[i] = False
                continue
            crossed = False
            if side is not None:
                if changes_side[j]:
                    got = search_results[j]
                    if got[0] in ("stop", "retry"):
                        if got[0] == "retry" and not at_min[j]:
                            ds[i] = max(ds_min, 0.5 * ds[i])
                            continue
                        reason[i] = "unresolved_turn"
                        active[i] = False
                        continue
                    if got[0] == "advance":
                        _, taken[i], p_new[j], v_new[j], t_new[j] = got
                    else:
                        (_, taken[i], k_point, k_near, k_tnear, p_new[j], v_new[j],
                         t_new[j]) = got
                        kink = (k_point, k_near, t_new[j].copy(), k_tnear)
                        side[i] = _region(interfaces, p_new[j])[0]
                        events[i] += 1
                    crossed = True
                else:
                    controls = _hermite_controls(p[i], t[i], p_new[j], t_new[j])
                    if _arc_changes_side(interfaces, side[i], controls, feature):
                        if not at_min[j]:
                            ds[i] = max(ds_min, 0.5 * ds[i])
                            continue
                        grazing[i] += 1
                        reason[i] = "unresolved_turn"
                        active[i] = False
                        continue
            if not crossed and adaptive and sharp[j]:
                if not at_min[j]:
                    ds[i] = max(ds_min, 0.5 * ds[i])
                    continue
                jump = search_results.get(j)
                if jump is not None and arc[i] - last_jump[i] <= 1.0001 * ds_min:
                    # Two jumps within one minimum step: the interface geometry is finer.
                    reason[i] = "unresolved_turn"
                    active[i] = False
                    continue
                if jump is not None and jump[0] == "reversal":
                    reason[i] = "reversal"
                    active[i] = False
                    continue
                if jump is not None:
                    p_new[j], v_new[j], t_new[j] = jump[1:4]
                    taken[i] = jump[4]
                    last_jump[i] = arc[i] + jump[5]
                    kink = (*jump[6:9], t[i].copy())
                    crossings[i] += 1  # an interface, stepped straight across
                elif angle[j] >= 0.5 * np.pi or chord[j] < 0.5 * ds[i]:
                    reason[i] = "unresolved_turn"  # smooth, too sharp to guess across
                    active[i] = False
                    continue
                else:
                    turns[i] += 1  # smooth detail below the minimum step: less accurate
            # Pieces of the step (start, direction, B, end, direction, B): a crossed
            # jump splits it at the jump, kept as a vertex with the near-side B.
            if kink is not None:
                k_point, k_near, k_far, k_tnear = kink
                pieces = [(p[i].copy(), t[i].copy(), values[i][-1], k_point, k_tnear, k_near),
                          (k_point, k_far, k_near, p_new[j].copy(), t_new[j].copy(),
                           v_new[j].copy())]
            else:
                pieces = [(p[i].copy(), t[i].copy(), values[i][-1], p_new[j].copy(),
                           t_new[j].copy(), v_new[j].copy())]
            kink = None
            p[i] = p_new[j]
            t[i] = t_new[j]
            walked = arc[i]
            arc[i] += taken[i] if taken[i] > 0 else ds[i]
            taken[i] = 0.0
            steps[i] += 1
            if adaptive and (side is None or not crossed) and angle[j] < 0.5 * angle_max and ds[i] < step:
                ds[i] = min(step, 2.0 * ds[i])
            seed = seeds[owner[i]]
            miss = np.inf
            for pa, ta, va, pb, tb, vb in pieces:
                paths[i].append(np.array(pb, dtype=float))
                values[i].append(np.array(vb, dtype=float))
                walked += float(np.linalg.norm(pb - pa))
                if (closure and walked > 4.0 * step and tb @ t_start[i] > 0.8
                        and np.linalg.norm(seed - pa) < 2.0 * np.linalg.norm(pb - pa)):
                    s, nearest, miss = _nearest_on_step(pa, ta, pb, tb, seed)
                    if miss <= closure_tol:
                        break
            if miss <= closure_tol:
                paths[i].pop()
                values[i].pop()
                if s > 0:  # end at the point of the piece nearest the seed
                    paths[i].append(nearest)
                    values[i].append((1 - s) * va + s * vb)
                gap[i] = miss
                closed[i] = True
                reason[i] = "closed"
                active[i] = False
                if len(directions) == 2:  # the backward partner is no longer needed
                    partner = i + 1 if sign[i] > 0 else i - 1
                    if active[partner]:
                        active[partner] = False
                        reason[partner] = "superseded"
                continue
            if steps[i] >= int(max_steps):
                reason[i] = "max_steps"
                active[i] = False

    lines = []
    width = len(directions)
    for s in range(len(seeds)):
        fwd = s * width
        if closed[fwd] or width == 1:
            if len(paths[fwd]) > 1:
                lines.append(FieldLine(s, np.asarray(paths[fwd]), np.asarray(values[fwd]), 0,
                                       bool(closed[fwd]), {"forward": str(reason[fwd])},
                                       float(gap[fwd]) if closed[fwd] else None))
            continue
        bwd = fwd + 1
        if closed[bwd]:
            # A loop closed backward: reverse it so the points run along +B.
            pts, vals = np.asarray(paths[bwd])[::-1], np.asarray(values[bwd])[::-1]
            lines.append(FieldLine(s, pts, vals, len(pts) - 1, True,
                                   {"forward": str(reason[bwd])}, float(gap[bwd])))
            continue
        merged = np.asarray(paths[bwd][::-1] + paths[fwd][1:])
        merged_values = np.asarray(values[bwd][::-1] + values[fwd][1:])
        if len(merged) > 1:
            lines.append(FieldLine(s, merged, merged_values, len(paths[bwd]) - 1, False,
                                   {"forward": str(reason[fwd]), "backward": str(reason[bwd])}))
    record = {"field_calls": probe.calls, "field_points": probe.points,
              "step_m": step, "min_step_m": ds_min, "stagnation_T": probe.stagnation_T,
              "n_seeds": len(seeds), "n_lines": len(lines),
              "closure_tol_m": closure_tol, "unresolved_turns": int(turns.sum()),
              "interface_crossings": int(crossings.sum())}
    if interfaces is not None:
        record["interface_feature_m"] = feature
        record["interface_events"] = int(events.sum())
        record["grazing_unresolved"] = int(grazing.sum())
        record["interface_seed_stops"] = [
            {"seed_index": int(owner[i]), "direction": "forward" if sign[i] > 0 else "backward",
             "reason": str(reason[i])}
            for i in np.flatnonzero((steps == 0) & (reason == "unresolved_turn"))
        ]
    return lines, record


def surface_crossings(line: FieldLine, chart) -> list[int]:
    """Signs (+1 along the chart's area normal) of a line's crossings of a seed surface.

    See radia.flux_seeding.surface_crossings; the crossing at the seed
    itself is not counted.
    """
    return _surface_crossings(line.points_m, chart, seed_vertex=line.seed_vertex,
                              closed=line.closed)


def flux_account(lines: list[FieldLine], chart, *, n_seeds: int, flux_per_line_Wb: float,
                 orientation: int, opposite_flux_Wb: float) -> tuple[dict, list[str]]:
    """How traced lines represent the seeded and the opposite flux.

    Returns the account (flux by line end, repeat and opposite crossings of
    the seed surface, the flux-weighted count of observed opposite crossings,
    which may be partial or repeated and is not a coverage, per-line detail) and
    warnings where line density stops standing for flux.
    """
    q = float(flux_per_line_Wb)
    ends = dict.fromkeys(LINE_ENDS, 0)
    per_line, repeats, opposite, one_sided = [], 0, 0, 0
    for line in lines:
        ends[line.end] += 1
        signs = surface_crossings(line, chart)
        same = sum(1 for c in signs if c == orientation)
        repeats += same
        opposite += len(signs) - same
        if not line.closed and "backward" not in line.reasons:
            one_sided += 1
        per_line.append({"seed_index": line.seed_index, "end": line.end,
                         "repeat_crossings": same, "opposite_crossings": len(signs) - same})
    not_traced = n_seeds - len(lines)
    observed = -q * opposite
    account = {
        "flux_per_line_Wb": q,
        "flux_by_end_Wb": {end: q * count for end, count in ends.items()},
        "lines_by_end": ends,
        "not_traced_lines": not_traced,
        "repeat_crossings": repeats,
        "opposite_crossings": opposite,
        "opposite_flux_Wb": opposite_flux_Wb,
        "opposite_crossing_flux_Wb": observed,
        "opposite_crossing_flux_ratio": (observed / opposite_flux_Wb if opposite_flux_Wb
                                         else None),
        "lines": per_line,
    }
    warnings = []
    if ends["truncated"]:
        warnings.append(f"{ends['truncated']} line(s) stopped at max_steps "
                        f"({abs(q) * ends['truncated']:.4g} Wb): beyond the cut the line "
                        "density under-represents flux; raise max_steps")
    if not_traced:
        warnings.append(f"{not_traced} seed(s) produced no line (outside the data or the "
                        "extent)")
    if one_sided:
        warnings.append(f"{one_sided} open line(s) were traced forward only "
                        "(both_directions=False): behind the seed surface they are missing")
    if repeats:
        warnings.append(f"lines cross the seed surface {repeats} more time(s) in the seeded "
                        "direction: there each tube is drawn again and line density "
                        "over-represents flux")
    return account, warnings


def _write_field_lines_msh(path: str | Path, lines: list[FieldLine], *,
                          length_scale: float = 1.0, name: str = "field_lines") -> dict:
    """Write lines as MSH 4.2 two-node line elements with |B| and B node data.

    Each line is its own curve entity in one physical group; a closed line
    gets one more element from its last point back to its first, spanning
    the recorded closure gap. Coordinates are written
    as points_m / length_scale (1e-3 writes millimetres). Returns counts.
    """
    from radia.gmsh_post_export import (DataField, ElementBlock, Entity, NodeBlock,
                                        PayloadV42, PhysicalGroup, _emit_v42_msh)

    if not lines:
        raise ValueError("no field lines to write")
    if any(line.field_T is None for line in lines):
        raise ValueError("every line needs field_T values to be written")
    payload = PayloadV42(groups=[PhysicalGroup(1, 1, name)])
    magnitude, vectors = [], []
    next_id = 1
    for tag, line in enumerate(lines, start=1):
        pts = line.points_m / float(length_scale)
        vals = line.field_T
        ids = list(range(next_id, next_id + len(pts)))
        connectivity = [[a, b] for a, b in zip(ids[:-1], ids[1:])]
        if line.closed:
            connectivity.append([ids[-1], ids[0]])
        lo, hi = pts.min(axis=0), pts.max(axis=0)
        payload.entities.append(Entity(1, tag, (*map(float, lo), *map(float, hi)), [1]))
        payload.node_blocks.append(NodeBlock(1, tag, next_id, [tuple(map(float, q)) for q in pts]))
        payload.element_blocks.append(ElementBlock(1, tag, 1, connectivity))
        for node, b in zip(ids, vals):
            magnitude.append((node, float(np.linalg.norm(b))))
            vectors.append((node, tuple(map(float, b))))
        next_id += len(pts)
    payload.data_fields += [DataField("$NodeData", "|B| (T)", 1, magnitude),
                            DataField("$NodeData", "B (T)", 3, vectors)]
    with open(path, "w", encoding="utf-8", newline="\n") as stream:
        _emit_v42_msh(stream, payload)
    return {"path": str(path), "n_lines": len(lines), "n_nodes": next_id - 1,
            "n_segments": sum(len(b.connectivity) for b in payload.element_blocks)}


FIELD_LINES_SCHEMA = "radia.field-lines.v1"


def WriteFieldLinesHierarchicalDataFormat5(path: str | Path, lines: list[FieldLine], *,
                         bodies: dict | None = None, provenance: dict | None = None) -> dict:
    """Write lines as a radia.field-lines.v1 HDF5 file (SI, float64, index base 0).

    /lines/offset (n + 1) delimits each line's rows in /points/xyz_m and
    /points/B_T, which keep the traced values unchanged and run along +B.
    /lines/closed, /lines/seed_index and /lines/end describe each line; a
    closed line does not repeat its first point. bodies = {name: (vertices_m
    (k, 3), triangles (m, 3))} adds surfaces to draw with the lines.
    provenance becomes root attributes. An existing file is not replaced.
    Returns counts. Needs h5py.
    """
    import h5py

    if not lines:
        raise ValueError("no field lines to write")
    for line in lines:
        if line.field_T is None:
            raise ValueError("every line needs field_T values to be written")
        if len(line.points_m) < (3 if line.closed else 2):
            raise ValueError(f"line of seed {line.seed_index} has too few points")
    reserved = {"schema", "units"} & set(provenance or {})
    if reserved:
        raise ValueError(f"provenance must not set {sorted(reserved)}")
    meshes = {}
    for name, (vertices, triangles) in (bodies or {}).items():
        vertices = np.asarray(vertices, dtype=np.float64)
        triangles = np.asarray(triangles, dtype=np.int64)
        if not name or "/" in name:
            raise ValueError(f"invalid body name {name!r}")
        if vertices.ndim != 2 or vertices.shape[1] != 3 or not np.all(np.isfinite(vertices)):
            raise ValueError(f"body {name!r}: vertices must be finite (k, 3)")
        if (triangles.ndim != 2 or triangles.shape[1] != 3 or not len(triangles)
                or triangles.min() < 0 or triangles.max() >= len(vertices)):
            raise ValueError(f"body {name!r}: triangles must be (m, 3) vertex indices")
        meshes[name] = (vertices, triangles)
    offset = np.concatenate([[0], np.cumsum([len(line.points_m) for line in lines])])
    with h5py.File(path, "x") as f:
        for key, value in (provenance or {}).items():
            f.attrs[key] = value
        f.attrs["schema"] = FIELD_LINES_SCHEMA
        f.attrs["units"] = "m, T"
        f["lines/offset"] = offset.astype(np.int64)
        f["lines/closed"] = np.array([line.closed for line in lines], dtype=np.uint8)
        f["lines/seed_index"] = np.array([line.seed_index for line in lines], dtype=np.int64)
        f["lines/end"] = np.array([line.end for line in lines], dtype=h5py.string_dtype())
        f["points/xyz_m"] = np.concatenate([line.points_m for line in lines])
        f["points/B_T"] = np.concatenate([line.field_T for line in lines])
        for name, (vertices, triangles) in meshes.items():
            f[f"bodies/{name}/vertices_m"] = vertices
            f[f"bodies/{name}/triangles"] = triangles
    return {"path": str(path), "n_lines": len(lines), "n_points": int(offset[-1]),
            "n_bodies": len(meshes)}
