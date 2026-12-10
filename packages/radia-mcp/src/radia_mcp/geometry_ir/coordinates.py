"""Straight-field-line coordinates on flux surfaces: evaluate a line from its label, check stored lines.

A flux surface with ``"coordinates": {"type": "straight_field_line", "rotational_transform_per_turn": iota}`` is
doubly periodic with period 1 in u (poloidal angle theta, revolutions) and v (toroidal turns).  A field line on it
carries ``"on_surface": {"id": <surface>, "theta0": theta0}`` and is the curve u = theta0 + iota v, so a point of the
line is S(theta0 + iota v, v) from the surface, iota and theta0 alone.  v counts turns from the line's first point,
whose v lies in [-1/2, 1/2).  A mirrored line lies on the mirrored surface with the same (u, v).
"""

import numpy as np

from .ir import IRError, domain, expand_mirrors, surface_spline


def _wrap(x):
    """x mod 1 in [-1/2, 1/2)."""
    return (np.asarray(x, float) + 0.5) % 1.0 - 0.5


class SurfaceMap:
    """Evaluate an IR surface at any (u, v), both periodic with period 1."""

    def __init__(self, surface):
        self.spline = surface_spline(surface)
        self.u0 = domain(surface["knots_u"], int(surface["degree_u"]))[0]
        self.v0 = domain(surface["knots_v"], int(surface["degree_v"]))[0]

    def _uv(self, u, v):
        return np.stack([self.u0 + (np.asarray(u, float) - self.u0) % 1.0,
                         self.v0 + (np.asarray(v, float) - self.v0) % 1.0], -1)

    def __call__(self, u, v, nu=(0, 0)):
        return self.spline(self._uv(u, v), nu=nu)

    def project(self, X, grid=(256, 512), iterations=12):
        """(u, v) of the closest surface point to each row of X: grid start, then Gauss-Newton."""
        from scipy.spatial import cKDTree

        if not hasattr(self, "_tree"):
            gu, gv = (np.arange(n) / n for n in grid)
            U, V = np.meshgrid(gu, gv, indexing="ij")
            self._grid = np.stack([U.ravel(), V.ravel()], -1)
            self._tree = cKDTree(self(U.ravel(), V.ravel()))
        X = np.asarray(X, float)
        uv = self._grid[self._tree.query(X)[1]].copy()
        for _ in range(iterations):
            r = self(uv[:, 0], uv[:, 1]) - X
            Su = self(uv[:, 0], uv[:, 1], (1, 0))
            Sv = self(uv[:, 0], uv[:, 1], (0, 1))
            a, b, c = (Su * Su).sum(1), (Su * Sv).sum(1), (Sv * Sv).sum(1)
            g1, g2 = (Su * r).sum(1), (Sv * r).sum(1)
            det = a * c - b * b
            uv[:, 0] -= (c * g1 - b * g2) / det
            uv[:, 1] -= (a * g2 - b * g1) / det
        return uv


def line_points(surface, iota, theta0, v):
    """Points S(theta0 + iota v, v) of the field line labelled theta0 (v in turns)."""
    S = surface if isinstance(surface, SurfaceMap) else SurfaceMap(surface)
    v = np.asarray(v, float)
    return S(theta0 + iota * v, v)


def check_on_surface(ir, samples=400):
    """Compare every stored line that names its surface with that surface's coordinates.

    Per line, at ``samples`` points of the stored curve: the distance to the surface (closest point) and the phase
    error |u - theta0 - iota v| times the local length |dS/du| of the poloidal circle, with v unwrapped along the
    line from its first point (v there in [-1/2, 1/2)).  Returns {"lines": {id: {...}}, "max_distance_m",
    "max_phase_m"}.
    """
    from .ir import curve_spline

    full = {o["id"]: o for o in expand_mirrors(ir)["objects"]}
    maps, out = {}, {}
    for oid, o in full.items():
        tag = o.get("on_surface")
        if tag is None:
            continue
        s = full[tag["id"]]
        iota = float(s["coordinates"]["rotational_transform_per_turn"])
        if tag["id"] not in maps:
            maps[tag["id"]] = SurfaceMap(s["surface"])
        S = maps[tag["id"]]
        c = o["curve"]
        a, b = domain(c["knots"], int(c["degree"]))
        X = curve_spline(c)(np.linspace(a, b, samples))
        uv = S.project(X)
        dist = np.linalg.norm(S(uv[:, 0], uv[:, 1]) - X, axis=1)
        v = uv[:, 1].copy()
        v[0] = float(_wrap(v[0]))
        v[1:] = v[0] + np.cumsum(_wrap(np.diff(uv[:, 1])))
        du = _wrap(uv[:, 0] - float(tag["theta0"]) - iota * v)
        hu = np.linalg.norm(S(uv[:, 0], uv[:, 1], (1, 0)), axis=1)
        out[oid] = {"surface": tag["id"], "turns": float(v[-1] - v[0]),
                    "max_distance_m": float(dist.max()), "max_phase_m": float(np.abs(du * hu).max())}
    if not out:
        raise IRError("No field line names its flux surface ('on_surface'); nothing to check.")
    return {"lines": out, "max_distance_m": max(r["max_distance_m"] for r in out.values()),
            "max_phase_m": max(r["max_phase_m"] for r in out.values())}
