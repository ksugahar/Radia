"""Coils as numbers with a name: a flat closed centre line, a rectangular section, turns and current.

    "coils": {"coil": {"origin": "person", "region": "coil", "turns": 1, "current_A": -2000, "up": [0, 0, 1],
                       "width_mm": 35, "height_mm": "#ch_z", "start_mm": [...],
                       "path": [{"to_mm": [...]}, {"center_mm": [...], "angle_deg": 90}, ...]}}

Lengths are millimetres, or expressions of the recipe's variables; turns, current, angle and up are plain numbers.  The path starts at start_mm and comes back to it without a
kink.  A positive angle turns right-handed about up.  Positive current flows along the path; turns * current_A is spread evenly
over the section.  height lies along up, width across it.  region names the body that the coil alone fills: check()
compares the two.
"""
from math import degrees, radians

try:

    import numpy as np

except ModuleNotFoundError as exc:

    raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

from .model import ModelError, need, number as usable_number, usable

NEEDED = {"origin", "turns", "current_A", "up", "width_mm", "height_mm", "start_mm", "path"}
FIT = 1e-9  # m


def _coil_number(v, what, recipe=None, length=True):
    if isinstance(v, str):
        need(length, f"{what} must be a number, not an expression")
        need(recipe is not None, f"{what}: an expression needs a recipe")
        try:
            v = recipe.value(v)
        except ValueError as e:
            raise ModelError(f"{what}: {e}") from e
    need(isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool), f"{what} must be a finite number")
    try:
        v = float(v)
    except OverflowError:
        v = np.inf
    need(np.isfinite(v), f"{what} must be a finite number")
    return v


def _point(v, what, recipe=None, length=True):
    need(isinstance(v, (list, tuple)) and len(v) == 3, f"{what} needs three coordinates")
    return np.array([_coil_number(x, what, recipe, length) for x in v])


def check_row(name, row, regions=None, has_recipe=True):
    """what can be said without the recipe's variables; regions: the names that exist, None if they are not known"""
    need(isinstance(row, dict) and NEEDED <= set(row) <= NEEDED | {"region"}, f"coil {name}: needs {sorted(NEEDED)} and may have region")
    region = row.get("region")
    need(region is None or isinstance(region, str) and (regions is None or region in regions), f"coil {name}: unknown region {region!r}")
    need(isinstance(row["path"], (list, tuple)) and len(row["path"]), f"coil {name}: the path is empty")
    for q in row["path"]:
        need(isinstance(q, dict) and set(q) in ({"to_mm"}, {"center_mm", "angle_deg"}), f"coil {name}: a piece is to_mm, or center_mm with angle_deg")
    if not has_recipe:
        Coil(name, row)


def check_rows(rows, regions, has_recipe):
    need(isinstance(rows, dict), "coils must be a table of names")
    of = {}
    for name, row in rows.items():
        usable(name, "coil")
        check_row(name, row, regions, has_recipe)
        r = row.get("region")
        need(r is None or r not in of, f"region {r}: holds one coil, not both {of.get(r)} and {name}")
        of[r] = name


class Coil:
    """pieces: dicts with p, q (ends), t, u (unit tangents there), length, and for arcs center, radius, angle (radians).  Metres."""

    def __init__(self, name, row, recipe=None):
        check_row(name, row)
        say = f"coil {name}: "
        num = lambda k, length=True: _coil_number(row[k], say + k, recipe, length)
        self.name, self.region = name, row.get("region")
        self.turns, self.current, self.width, self.height = num("turns", False), num("current_A", False), num("width_mm") * 1e-3, num("height_mm") * 1e-3
        need(self.turns > 0, say + "turns must be positive; the sign belongs to current_A")
        need(min(self.width, self.height) > 0, say + "the section must be positive")
        up = _point(row["up"], say + "up", length=False)
        need(abs(np.linalg.norm(up) - 1) < 1e-9, say + "up must be a unit vector")
        self.up = up / np.linalg.norm(up)
        flat = lambda v: v - (v @ self.up) * self.up
        start = p = _point(row["start_mm"], say + "start_mm", recipe) * 1e-3
        self.pieces = []
        for i, q in enumerate(row["path"], 1):
            say = f"coil {name}, piece {i}: "
            if "to_mm" in q:
                end = _point(q["to_mm"], say + "to_mm", recipe) * 1e-3
                need(abs((end - p) @ self.up) < FIT, say + "leaves the plane square to up")
                along = flat(end - p)
                length = float(np.linalg.norm(along))
                need(length > FIT, say + "has no length")
                t = along / length
                self.pieces.append({"p": p, "q": end, "t": t, "u": t, "length": length})
            else:
                c, angle = _point(q["center_mm"], say + "center_mm", recipe) * 1e-3, radians(_coil_number(q["angle_deg"], say + "angle_deg", length=False))
                need(0 < abs(angle) <= 2 * np.pi + 1e-12, say + "the angle must not be zero or beyond a full turn")
                angle = float(np.clip(angle, -2 * np.pi, 2 * np.pi))
                need(abs((p - c) @ self.up) < FIT, say + "leaves the plane square to up")
                c = c + ((p - c) @ self.up) * self.up
                r = p - c
                radius = float(np.linalg.norm(r))
                need(radius > self.width / 2, say + "the section reaches the centre of the arc")
                end = c + self._turn(r, angle)
                t = np.cross(self.up, r) / radius * np.sign(angle)
                self.pieces.append({"p": p, "q": end, "t": t, "u": self._turn(t, angle), "length": radius * abs(angle), "center": c, "radius": radius, "angle": angle})
            p = end
        need(np.linalg.norm(p - start) < FIT, f"coil {name}: the path ends {np.linalg.norm(p - start) * 1e3:.3g} mm from its start")
        for i, a in enumerate(self.pieces):
            b = self.pieces[(i + 1) % len(self.pieces)]
            slack = max(1e-7, FIT / min(a["length"], b["length"]))  # what rounded coordinates do to a short straight
            need(np.linalg.norm(a["u"] - b["t"]) < slack, f"coil {name}: a kink of {degrees(np.arccos(np.clip(a['u'] @ b['t'], -1, 1))):.3g} degrees after piece {i + 1}; round it with an arc")
        need(len(self.pieces) == 1 or all(abs(q.get("angle", 0)) < 2 * np.pi for q in self.pieces), f"coil {name}: a full turn is a coil of its own")
        turns = sum(q.get("angle", 0) for q in self.pieces) / (2 * np.pi)  # a flat loop that never meets itself turns once
        need(abs(abs(turns) - 1) < 1e-3 or not any("center" in q for q in self.pieces), f"coil {name}: the path turns {turns:+.3g} times round, so it runs over itself; turns belong in turns")

    def _turn(self, v, angle):
        """v, square to up, turned about up"""
        return v * np.cos(angle) + np.cross(self.up, v) * np.sin(angle)

    @property
    def ampere_turns(self):
        return self.turns * self.current

    @property
    def volume_m3(self):
        return self.width * self.height * sum(q["length"] for q in self.pieces)

    def _local(self, points_m):
        """for every piece: (how far a point is before or after it, across the path, along up); across is positive on the side t x up"""
        P = np.atleast_2d(np.asarray(points_m, float))
        for q in self.pieces:
            d = P - q.get("center", q["p"])
            h = d @ self.up
            if "center" in q:
                plane = d - h[:, None] * self.up
                r, side = np.linalg.norm(plane, axis=1), np.sign(q["angle"])
                e = (q["p"] - q["center"]) / q["radius"]
                a = np.arctan2(plane @ np.cross(self.up, e) * side, plane @ e)
                low = abs(q["angle"]) / 2 - np.pi  # the turn whose middle is the arc's middle
                a = np.mod(a - low, 2 * np.pi) + low
                yield np.maximum(-a, a - abs(q["angle"])) * r, (r - q["radius"]) * side, h
            else:
                along = d @ q["t"]
                yield np.maximum(-along, along - q["length"]), d @ np.cross(q["t"], self.up), h

    def beyond(self, points_m):
        """positive outside the coil, zero or less inside or on it.  Only the sign and small values are exact: it is the largest
        single excess along, across or up, not the distance"""
        return np.min([np.max([out, abs(a) - self.width / 2, abs(h) - self.height / 2], axis=0) for out, a, h in self._local(points_m)], axis=0)

    def sides(self, points_m, tol):
        """(n, 4) flags: the point lies on the outer, inner, upper, lower side of the winding (outer: the side t x up)"""
        w, k = self.width / 2, self.height / 2
        return np.any([((out <= tol) & (abs(a) <= w + tol) & (abs(h) <= k + tol))[:, None] & (abs(np.c_[a - w, a + w, h - k, h + k]) <= tol) for out, a, h in self._local(points_m)], axis=0)

    def skin(self):
        """points on the coil's surface: corners and middles of the section at stations along every piece"""
        out = []
        for q in self.pieces:
            for s in np.arange(8) / 8:
                if "center" in q:
                    p, t = q["center"] + self._turn(q["p"] - q["center"], s * q["angle"]), self._turn(q["t"], s * q["angle"])
                else:
                    p, t = q["p"] + s * (q["q"] - q["p"]), q["t"]
                out += [p + a * self.width / 2 * np.cross(t, self.up) + h * self.height / 2 * self.up for a in (-1, 0, 1) for h in (-1, 0, 1) if a or h]
        return np.array(out)

    def tolerance(self, given=None):
        """how far (m) a surface may be off: by the coil's length, and never much of its thin side"""
        return min(1e-5 * max(self.width, self.height, *(q["length"] for q in self.pieces)), 1e-3 * min(self.width, self.height)) if given is None else given

    def _same(self, points_m, volume_m3, exact, tol):
        far = float(self.beyond(points_m).max())
        need(far <= tol, f"coil {self.name}: {self.region} reaches {far * 1e3:.3g} mm beyond the coil's path and section")
        rel = volume_m3 / self.volume_m3 - 1
        need(abs(rel) <= exact, f"coil {self.name}: the volume of {self.region} differs by {rel:+.2g} from path times section")

    def compare_faces(self, faces, volume_m3, exact, tolerance_m=None):
        """ModelError unless CAD faces with this volume are the coil: they stay in it, and its whole surface lies on them"""
        tol = self.tolerance(tolerance_m)
        self._same(np.vstack([f.samples()[0] for f in faces]), volume_m3, exact, tol)
        bare = [p for p in self.skin() if not any(f.distance(p[None], tol) <= tol for f in faces)]
        need(not bare, f"coil {self.name}: {self.region} does not reach the coil's surface at {np.round(np.array(bare[:1]) * 1e3, 4).tolist()} mm")

    def compare_mesh(self, points_m, facets, volume_m3, curved, tolerance_m=None):
        """The same for a mesh.  facets: tables of the corner nodes of the region's boundary (middle nodes may lie on chords).
        Flat facets cut corners off arcs, so depth says little; but each facet of the coil has all its corners on one side of the
        winding, and a cut or a thinner section has not.  On the upper and lower side its middle lies over the winding too.
        Not seen: sides that swell between the nodes, and sections of one coil that run into each other."""
        tol = self.tolerance(tolerance_m)
        facets = list(facets)
        self._same(points_m[np.unique(np.concatenate([q.ravel() for q in facets]))], volume_m3, curved, tol)
        for corners in facets:
            on = self.sides(points_m[corners.ravel()], tol).reshape(*corners.shape, 4).all(axis=1)
            on = np.where(on[:, 2:].any(axis=1), self.beyond(points_m[corners].mean(axis=1)) <= tol, on[:, :2].any(axis=1))
            if not on.all():
                raise ModelError(f"coil {self.name}: a facet of {self.region} at {np.round(points_m[corners[~on][0]].mean(axis=0) * 1e3, 4).tolist()} mm is not on the coil's surface")

    def to_modelir(self, have=None):
        """keywords for radia_mcp.modelir.Source: name, kind, domain, n_turns, current (A per turn, positive along the path).
        have: values that ModelIR already holds; one that differs is an error, neither side is chosen.  ModelIR's own geometry,
        direction and densities would describe the winding a second time, so they are refused.  The path and the section are not
        handed over: ModelIR's coil geometries (filaments, circular loop, solenoid) are not this one."""
        need(self.region, f"coil {self.name}: ModelIR needs the region that the coil fills")
        mine, out = {"name": self.name, "kind": "coil", "domain": self.region, "n_turns": self.turns, "current": self.current}, {}
        for k, v in (have or {}).items():
            if v is None or k not in mine and (isinstance(v, (dict, list, tuple, str)) and not len(v) or type(v) in (int, float) and v == 0):
                continue
            if k in ("n_turns", "current"):
                if usable_number(v) and v == 0:
                    continue
                need(isinstance(v, (int, float, np.integer, np.floating)) and not isinstance(v, bool) and abs(v - mine[k]) <= 1e-12 * abs(mine[k]), f"coil {self.name}: {k} is {mine[k]} here and {v} in ModelIR")
            elif k in mine:
                need(isinstance(v, str) and v == mine[k], f"coil {self.name}: {k} is {mine[k]} here and {v} in ModelIR")
            else:
                need(k in ("phase_rad", "time_multiplier", "amplitude_envelope"), f"coil {self.name}: {k} in ModelIR would say something else about the winding")
                out[k] = v
        return {**out, **mine}

    def to_source(self, existing=None):
        """Return a ModelIR Source, checking the winding against an existing record."""
        from radia_mcp.modelir import Source

        need(existing is None or isinstance(existing, Source), "existing must be a ModelIR Source")
        return Source(**self.to_modelir(vars(existing) if existing is not None else None))

    def to_radia(self):
        """Radia objects with the exact straight and arc blocks, metres; needs the radia package"""
        from radia.coil_builder import CoilBuilder

        out = []
        for q in self.pieces:
            # CoilBuilder's arcs always turn left: a right turn is the same arc followed backwards with the current reversed
            back = q.get("angle", 1) < 0
            p, t, sign = (q["q"], -q["u"], -1) if back else (q["p"], q["t"], 1)
            b = CoilBuilder(sign * self.ampere_turns).SetStart(p, [np.cross(t, self.up), t, self.up]).SetCrossSection(self.width, self.height)
            b = b.AddArc(q["radius"], min(degrees(abs(q["angle"])), 360.0)) if "center" in q else b.AddStraight(q["length"])
            end = q["p"] if back else q["q"]
            need(np.linalg.norm(b.segments[0].end_pos - end) < 1e-9, f"coil {self.name}: Radia's piece ends elsewhere")
            out += b.ToRadia(Perturb=False)
        return out


def coils(m, recipe=None):
    """{name: Coil} of a loaded model; the recipe is needed when lengths are expressions"""
    return {n: Coil(n, row, recipe) for n, row in m["coils"].items()}
