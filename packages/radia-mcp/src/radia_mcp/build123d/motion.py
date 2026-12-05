"""Sweep solids of an assembly along straight or turning moves and find where they touch.

Answers mechanism questions that a single pose cannot: does the hinge turn,
does the pin come out, can the chain links be pulled apart. Distances come from
BRepExtrema on the exact B-rep, so a solid inside another counts as touching.
"""

from __future__ import annotations

import math

TOUCH_MM = 1e-6


def _distance(a, b) -> float:
    from OCP.BRepExtrema import BRepExtrema_DistShapeShape

    d = BRepExtrema_DistShapeShape(a.wrapped, b.wrapped)
    d.Perform()
    if not d.IsDone():
        raise ValueError("the distance between the solids could not be computed")
    if d.InnerSolution():
        return 0.0
    return float(d.Value())


def _pose(move: dict, fraction: float):
    from build123d import Axis, Location, Vector
    from OCP.gp import gp_Trsf

    if "translate" in move:
        return Location(Vector(*move["translate"]) * fraction)
    turn = move["rotate"]
    axis = Axis(tuple(turn["axis_point"]), tuple(turn["axis_dir"]))
    t = gp_Trsf()
    t.SetRotation(axis.wrapped, math.radians(turn["angle_deg"] * fraction))
    return Location(t)


def _check_move(move: dict) -> str | None:
    if "translate" in move:
        v = move["translate"]
        if len(v) != 3 or not all(isinstance(x, (int, float)) and math.isfinite(x) for x in v):
            return "translate needs three finite numbers"
        return None
    turn = move.get("rotate")
    if not isinstance(turn, dict):
        return "each move needs translate [dx, dy, dz] or rotate {axis_point, axis_dir, angle_deg}"
    for key, n in (("axis_point", 3), ("axis_dir", 3)):
        v = turn.get(key)
        if not isinstance(v, (list, tuple)) or len(v) != n or not all(
                isinstance(x, (int, float)) and math.isfinite(x) for x in v):
            return f"rotate.{key} needs three finite numbers"
    if math.hypot(*turn["axis_dir"]) == 0:
        return "rotate.axis_dir must not be zero"
    a = turn.get("angle_deg")
    if not isinstance(a, (int, float)) or not math.isfinite(a):
        return "rotate.angle_deg needs a finite number"
    return None


def sweep(solids, moving: list[int], moves: list[dict], steps: int = 24) -> dict:
    """Move the `moving` solids along each move from its start; the rest stay fixed."""
    from build123d import Compound

    if not moving or any(i < 0 or i >= len(solids) for i in moving):
        raise ValueError(f"moving must list solid numbers from 0 to {len(solids) - 1}")
    fixed = [s for i, s in enumerate(solids) if i not in moving]
    if not fixed:
        raise ValueError("at least one solid must stay fixed")
    if not 1 <= steps <= 200:
        raise ValueError("steps must be from 1 to 200")
    for m in moves:
        problem = _check_move(m)
        if problem:
            raise ValueError(problem)
    mover, still = Compound(children=[solids[i] for i in moving]), Compound(children=fixed)
    start = _distance(mover, still)
    results = []
    for m in moves:
        size = math.hypot(*m["translate"]) if "translate" in m else abs(m["rotate"]["angle_deg"])
        unit = "mm" if "translate" in m else "deg"
        row = {"move": m, "free": True, "min_clearance_mm": None,
               "step": round(size / steps, 4), "step_unit": unit}
        least = math.inf
        for k in range(1, steps + 1):
            f = k / steps
            d = _distance(mover.moved(_pose(m, f)), still)
            least = min(least, d)
            if d <= TOUCH_MM:
                row.update(free=False, touches_at=round(size * f, 4))
                break
        row["min_clearance_mm"] = round(least, 4)
        results.append(row)
    return {"start_clearance_mm": round(start, 4), "touching_at_start": start <= TOUCH_MM,
            "steps": steps, "moves": results}
