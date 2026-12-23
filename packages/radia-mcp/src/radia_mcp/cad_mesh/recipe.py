"""Find a face from the recipe (a radia-mcp build_plan): by the feature that made it, never by a number.

Selectors (lengths may be plan expressions, in mm):
    {"feature": "low", "side": "start" | "end" | "side"}      an extrude, or a revolve ("side" only)
        optional "shape": k      only the k-th shape of the sketch
        optional "edge": k       only the k-th edge of that polygon or path ("side" only)
        optional "copy": k       with patterns: 0 is the original, 1.. the copies; without it all of them match
        optional "all": true     the faces may belong to several bodies; without it that is an error (or give "region").  Sheets of
                                 other bodies that lie there the other way round are then meant too
    {"plane": "Top" | "Front" | "Right", "offset": length}    everything on a plane
    {"outer": true}                                           mesh only: faces with nothing on the other side
With any of them, "region": name keeps the faces of one region.

A feature means the faces that it made: its material lies behind them (for a cut, in front of them).  The ceiling of a pocket that is
level with the end of another feature belongs to the pocket.  A face that is only in part on the feature is an error.
Where a mesh has regions on both sides of a face (air, or a touching body), the recipe tells on which side the feature's own body is
left: its later cuts and additions are followed, without roundings and chamfers.  "region" says it outright, and is needed where
only a body that a later feature made (operation NEW) lies there.
"""
import math

try:

    import numpy as np

except ModuleNotFoundError as exc:

    raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

TOL = 1e-4  # mm
FLAT = 1 - 1e-6   # cosine between two normals that are the same
MARGIN = 2e-3     # mm: an overlap narrower than this is not seen
COARSE = 0.766    # 40 degrees: how far a facet may lean on a curved side
FRAMES = {"Top": ((1, 0, 0), (0, 1, 0), (0, 0, 1)), "Front": ((1, 0, 0), (0, 0, 1), (0, -1, 0)), "Right": ((0, 1, 0), (0, 0, 1), (1, 0, 0))}
OFFSET = {"Top": (0, 0, 1), "Front": (0, 1, 0), "Right": (1, 0, 0)}
AXES = {"X": (1.0, 0, 0), "Y": (0, 1.0, 0), "Z": (0, 0, 1.0)}


class RecipeError(ValueError):
    """The selector does not fit the recipe."""


class Recipe:
    def __init__(self, plan_module, plan, values=None):
        self.evaluate = plan_module.evaluate
        self._values = {}  # each expression is worked out once
        try:
            checked, self.variables = plan_module.check_plan(plan_module.with_values(plan, values))
        except (ValueError, KeyError, TypeError, AttributeError) as e:
            raise RecipeError(f"the recipe is wrong: {e}") from e
        self.rows = {r["id"]: r for r in checked["features"]}

    def value(self, expression):
        key = (type(expression), str(expression))
        if key not in self._values:
            try:
                self._values[key] = self.evaluate(expression, self.variables)
            except (ValueError, TypeError) as e:
                raise RecipeError(str(e)) from e
        return self._values[key]

    def point_mm(self, region):
        """the point that marks a region; with feature and copy it is moved like that pattern copy"""
        if not isinstance(region["point"], (list, tuple)) or len(region["point"]) != 3:
            raise RecipeError("a point has three coordinates")
        p = np.array([self.value(e) for e in region["point"]], float)
        if "copy" in region:
            maps = self.copies(region["feature"])
            if not (type(region["copy"]) is int and 0 <= region["copy"] < len(maps)):
                raise RecipeError(f"{region['feature']}: no copy {region['copy']}")
            R, d = maps[region["copy"]]
            p = R @ p + d
        return p

    def near(self, s, points):
        """could a face with these edge points (mm) be meant?  Position only"""
        return bool(self.on_surface(s, points).all())

    def check_selector(self, s):
        keys = set(s) - {"by", "region", "_region"} if isinstance(s, dict) else set()
        if keys == {"outer"} and s["outer"] is True:
            return
        if "plane" in keys and keys <= {"plane", "offset"} and isinstance(s["plane"], str) and s["plane"] in FRAMES:
            self.value(s.get("offset", 0))
            return
        if not {"feature", "side"} <= keys or not keys <= {"feature", "side", "shape", "edge", "copy", "all"} or not isinstance(s["feature"], str):
            raise RecipeError(f"unknown selector {s}")
        if not isinstance(s.get("all", True), bool):
            raise RecipeError(f"{s['feature']}: all is true or false")
        row = self.rows.get(s["feature"])
        if not row or row["type"] not in ("extrude", "revolve"):
            raise RecipeError(f"{s['feature']!r} is not an extrude or revolve; name such faces by shape")
        if s["side"] not in (("start", "end", "side") if row["type"] == "extrude" else ("side",)):
            raise RecipeError(f"{s['feature']}: a {row['type']} has no {s['side']!r}")
        if s["side"] == "end" and row["depth"] == "through":
            raise RecipeError(f"{s['feature']}: a through cut has no end face")
        shapes = self.rows[row["sketch"]]["shapes"]
        if "shape" in s and not (type(s["shape"]) is int and 0 <= s["shape"] < len(shapes)):
            raise RecipeError(f"{s['feature']}: no shape {s['shape']}")
        if "edge" in s:
            if s["side"] != "side" or "shape" not in s or shapes[s["shape"]]["kind"] == "circle" or type(s["edge"]) is not int or not 0 <= s["edge"] < len(shapes[s["shape"]]["points"]):
                raise RecipeError(f"{s['feature']}: edge needs side, and a shape with that edge")
        if "copy" in s and not (type(s["copy"]) is int and 0 <= s["copy"] < len(self.copies(s["feature"]))):
            raise RecipeError(f"{s['feature']}: no copy {s['copy']}")

    def copies(self, feature):
        """rigid maps (matrix, shift) of the original and every pattern copy, in the recipe's order"""
        out = [(np.eye(3), np.zeros(3))]
        for row in self.rows.values():
            if row["type"] == "mirror" and feature in row["features"]:
                n = np.array(OFFSET[row["plane"]], float)
                out.append((np.eye(3) - 2 * np.outer(n, n), np.zeros(3)))
            elif row["type"] == "circular_pattern" and feature in row["features"]:
                a = np.array(AXES[row["axis"]])
                K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
                for i in range(1, row["count"]):
                    t = 2 * math.pi * i / row["count"]
                    out.append((np.eye(3) + math.sin(t) * K + (1 - math.cos(t)) * K @ K, np.zeros(3)))
            elif row["type"] == "linear_pattern" and feature in row["features"]:
                step = np.array(AXES[row["direction"]]) * self.value(row["spacing"]) * (-1 if row.get("opposite") else 1)
                out += [(np.eye(3), step * i) for i in range(1, row["count"])]
        return out

    def match_facets(self, s, corners, normals):
        """[mask over flat mesh facets, one per copy]; corners (n, c, 3) in mm, normals (n, 3)"""
        P = np.concatenate([corners, corners.mean(1, keepdims=True)], 1)
        n, c = P.shape[:2]
        return [self._one(s, p, q, (n, c)) for p, q in self._moved(s, P.reshape(-1, 3), np.repeat(normals, c, 0))]

    def material_behind(self, s, corners, normals):
        """[per copy: +1 if the feature's material lies behind the facet's normal, -1 if in front]; only for facets that match"""
        P = np.concatenate([corners, corners.mean(1, keepdims=True)], 1)
        n, c = P.shape[:2]
        cut = -1 if self.rows[s["feature"]]["operation"] == "REMOVE" else 1
        return [cut * self._one(s, p, q, (n, c), way=True) for p, q in self._moved(s, P.reshape(-1, 3), np.repeat(normals, c, 0))]

    def has_material(self, s, corners, inward):
        """[per copy, for facets that match: 1 if the feature's own body is left just behind the facet (inward: unit vectors to that
        side), 2 if only the body of a later NEW is there, 0 if nothing is, -1 if that cannot be told]"""
        order = [(row["id"], q) for row, q in self._made()]
        maps = self.copies(s["feature"])
        size = np.maximum(np.linalg.norm(np.ptp(corners, axis=1), axis=1), 20 * TOL)  # a point given twice is on the exact surface
        out = []
        for q in [s["copy"]] if "copy" in s else range(len(maps)):
            me, cut = order.index((s["feature"], q)), self.rows[s["feature"]]["operation"] == "REMOVE"
            answer, open_ = np.full(len(corners), -1), np.ones(len(corners), bool)
            # the middle of a chord lies off a round surface: go in until the feature's own surface is crossed
            step = 10 * TOL
            while open_.any() and step < size.max():
                P = corners.mean(1) + step * inward
                here = open_ & (self._holds(s["feature"], maps[q], P) != cut) & (step < size)
                if here.any():
                    answer[here] = self._left(me, order, P[here])
                    open_ &= ~here
                step *= 2
            out.append(answer)
        return out

    def _made(self):
        """(feature row, number of its copy) of every body that the recipe adds or cuts, in the order it does so"""
        out, count = [], {}
        for row in self.rows.values():
            again = {"mirror": 1, "linear_pattern": row.get("count", 1) - 1, "circular_pattern": row.get("count", 1) - 1}.get(row["type"], 0)
            for f in [row["id"]] if row["type"] in ("extrude", "revolve") else row["features"] * bool(again) if again else []:
                for _ in range(again or 1):
                    out.append((self.rows[f], count.get(f, 0)))
                    count[f] = count.get(f, 0) + 1
        return out

    def _left(self, me, order, P):
        """at the end, points are in the body of step `me` (1), only in one that a later NEW made (2), or in none (0)"""
        alive, other, maps = np.zeros(len(P), bool), np.zeros(len(P), bool), {}
        for k, (f, q) in enumerate(order):
            op = self.rows[f]["operation"]
            if f not in maps:
                maps[f] = self.copies(f)
            inside = self._holds(f, maps[f][q], P)
            if op == "REMOVE":
                alive, other = alive & ~inside, other & ~inside
            elif op == "NEW" and k > me:
                other = other | inside
            else:
                alive = alive | inside
        return np.where(alive, 1, np.where(other, 2, 0))

    def _holds(self, feature, copy, P):
        """which points lie in the volume that a feature adds or cuts"""
        row, x, y, z, o, sketch, shapes = self._base({"feature": feature})
        P = (P - copy[1]) @ copy[0]
        uv, h = np.c_[(P - o) @ x, (P - o) @ y], (P - o) @ z
        if row["type"] == "revolve":
            a, t, n = self._axis(row, sketch)
            q = uv - a
            r = np.hypot(q @ n, h)
            return np.any([self._profile(shapes, a + (q @ t)[:, None] * t + sign * r[:, None] * n)[0] for sign in (1, -1)], axis=0)
        h = -h if row.get("opposite") else h
        return (h >= 0) & (h <= (math.inf if row["depth"] == "through" else self.value(row["depth"]))) & self._profile(shapes, uv)[0]

    def match_face(self, s, points, normals):
        """[bool, one per copy]: an exact face, given by points on its edges and inside it (mm) and the normals there"""
        return [bool(self._one(s, p, q, None)) for p, q in self._moved(s, points, normals)]

    def ways(self, s, points, normals):
        """[per copy: the feature's material lies behind an exact face (+1) or in front of it (-1)]; only where match_face is true"""
        return [int(np.sign(w.sum())) for w in self.material_behind(s, np.repeat(np.asarray(points)[:, None], 2, 1), normals)]

    def overlaps(self, s, face, edge_mm):
        """[bool, one per copy] for a face (shapes.Face) that is not meant as a whole: part of it is, by more than MARGIN.
        Where two areas on one surface overlap, the border of one runs inside the other, so the borders are what is looked at."""
        if "plane" in s:
            return [False]
        maps = self.copies(s["feature"])
        maps = [maps[s["copy"]]] if "copy" in s else maps
        # most faces end here: they do not lie on the same plane, cylinder, ... (a rounding touches the wall, but leaves it)
        on = [self._carried(s, (edge_mm - d) @ R) for R, d in maps]
        out = [False] * len(maps)
        if not any(k.any() for k in on):
            return out
        P, N = face.samples()
        P = P * 1e3
        for q, (R, d) in enumerate(maps):
            use = on[q] & self._carried(s, (P - d) @ R) if on[q].any() else on[q]
            if not use.any():
                continue
            inner = self._strictly(s, (P - d) @ R, N @ R, use)
            if inner.any() and (self.material_behind(s, np.repeat(P[inner][:, None], 2, 1), N[inner])[q] > 0).any():
                out[q] = True
                continue
            X, M = self._border(s, (edge_mm - d) @ R, use)
            for x, m in zip(X @ R.T + d, M @ R.T):
                a = np.cross(m, np.eye(3)[abs(m).argmin()])
                a /= np.linalg.norm(a)
                b = np.cross(m, a)
                t = np.arange(8)[:, None] * np.pi / 4 + 0.3  # eight ways: four could all run along the sides of a square hole's corner
                around = (x + MARGIN * (np.cos(t) * a + np.sin(t) * b)) * 1e-3
                if face.distance(around, TOL * 1e-3) <= TOL * 1e-3 and face.outward(x[None] * 1e-3)[0] @ m > 0.9999:
                    out[q] = True
                    break
        return out

    def _carried(self, s, P):
        """[bool, one per outline edge; one for a start or end]: all points lie on that plane, cylinder, ... taken without its borders"""
        row, x, y, z, o, sketch, shapes = self._base(s)
        uv, h = np.c_[(P - o) @ x, (P - o) @ y], (P - o) @ z
        if row["type"] == "extrude" and s["side"] != "side":
            level = 0.0 if s["side"] == "start" else self.value(row["depth"]) * (-1 if row.get("opposite") else 1)
            return np.array([(abs(h - level) <= TOL).all()])
        if row["type"] == "revolve":
            a, t, n = self._axis(row, sketch)
            q = uv - a
            r = np.hypot(q @ n, h)
            tries = [a + (q @ t)[:, None] * t + sign * r[:, None] * n for sign in (1, -1)]
        else:
            tries = [uv]
        out = []
        for k, (Q, _) in enumerate(self._outline(shapes)):
            a, b, c = Q[0], Q[8], Q[16]
            u, v = b - a, c - a
            cross = u[0] * v[1] - u[1] * v[0]
            if abs(cross) <= 1e-9 * np.hypot(*u) * np.hypot(*v):
                way = v / np.hypot(*v)
                far = [abs((p - a) @ np.array([-way[1], way[0]])) for p in tries]
            else:
                centre = a + np.array([v[1] * (u @ u) - u[1] * (v @ v), u[0] * (v @ v) - v[0] * (u @ u)]) / (2 * cross)
                far = [abs(np.hypot(*(p - centre).T) - np.hypot(*(a - centre))) for p in tries]
            out.append(s.get("edge", k) == k and any((d <= TOL).all() for d in far))
        return np.array(out)

    def _base(self, s):
        """feature, its frame (x, y, z, origin), the sketch and the shapes that are meant"""
        row = self.rows[s["feature"]]
        sketch = self.rows[row["sketch"]]
        x, y, z = (np.array(q, float) for q in FRAMES[sketch["plane"]])
        o = np.array(OFFSET[sketch["plane"]], float) * (self.value(sketch["offset"]) if "offset" in sketch else 0.0)
        return row, x, y, z, o, sketch, [sketch["shapes"][s["shape"]]] if "shape" in s else sketch["shapes"]

    def _outline(self, shapes):
        """[(points along one outline edge, it is closed)], in the order of _profile"""
        pair, out, f = lambda p: np.array([self.value(e) for e in p], float), [], np.linspace(0, 1, 33)
        for shape in shapes:
            if shape["kind"] == "circle":
                out.append((pair(shape["center"]) + self.value(shape["diameter"]) / 2 * np.c_[np.cos(2 * np.pi * f), np.sin(2 * np.pi * f)], True))
                continue
            P, arcs = [pair(p) for p in shape["points"]], {a["edge"]: a for a in shape.get("arcs", [])}
            for k, a in enumerate(P):
                b = P[(k + 1) % len(P)]
                if k not in arcs:
                    out.append((a + f[:, None] * (b - a), False))
                    continue
                c, turn = pair(arcs[k]["center"]), -1 if arcs[k]["clockwise"] else 1
                t0 = math.atan2(*(a - c)[::-1])
                t = t0 + turn * f * ((turn * (math.atan2(*(b - c)[::-1]) - t0)) % (2 * math.pi))
                out.append((c + math.dist(a, c) * np.c_[np.cos(t), np.sin(t)], False))
        return out

    def _border(self, s, face_points, use):
        """points on the border of the selected surface before any copying (use: which outline edges), and the way out of the
        feature's body there; into it for a cut"""
        row, x, y, z, o, sketch, shapes = self._base(s)
        X, M = [np.zeros((0, 3))], [np.zeros((0, 3))]  # a closed ring has no border
        up = -z if row.get("opposite") else z
        depth = math.inf if row.get("depth") == "through" else self.value(row["depth"]) if row["type"] == "extrude" else None
        cut = -1 if row["operation"] == "REMOVE" else 1
        reach = np.clip([((face_points - o) @ up).min(), ((face_points - o) @ up).max()], 0, depth) if depth else None

        def add(points, normals):
            X.append(points)
            M.append(np.broadcast_to(normals, points.shape) * cut)
        for k, (P, closed) in enumerate(self._outline(shapes)):
            if len(use) > 1 and not use[k] or s.get("edge", k) != k:
                continue
            _, _, normal, _, out = self._profile(shapes, P)
            m = normal[:, k] * out[k]
            at = lambda uv, h: o + uv[:, :1] * x + uv[:, 1:] * y + np.reshape(h, (-1, 1)) * up
            if row["type"] == "revolve":
                a, t, n = self._axis(row, sketch)
                t3, n3 = t[0] * x + t[1] * y, n[0] * x + n[1] * y
                ring = np.linspace(0, 2 * np.pi, 73)[:-1, None]
                for e in () if closed else (0, -1):
                    r = (P[e] - a) @ n
                    if abs(r) > TOL:
                        way = np.cos(ring) * n3 + np.sin(ring) * z
                        add(o + a[0] * x + a[1] * y + ((P[e] - a) @ t) * t3 + r * way, (m[e] @ t) * t3 + (m[e] @ n) * way)
            elif s["side"] == "side":
                wall = m[:, :1] * x + m[:, 1:] * y
                for h in (0.0, depth) if depth < math.inf else (0.0,):
                    add(at(P, h), wall)
                for e in () if closed else (0, -1):
                    hs = np.linspace(*reach, 33)
                    add(at(np.repeat(P[[e]], len(hs), 0), hs), wall[e])
            else:
                add(at(P, 0.0 if s["side"] == "start" else depth), -up if s["side"] == "start" else up)
        return np.vstack(X), np.vstack(M)

    def _strictly(self, s, P, N, use):
        """which points (already moved back to the original) lie inside the selected surface, more than MARGIN from its border"""
        row, x, y, z, o, sketch, shapes = self._base(s)
        uv, h, nuv, along = np.c_[(P - o) @ x, (P - o) @ y], (P - o) @ z, np.c_[N @ x, N @ y], N @ z

        def within(uv, normals):
            _, on, normal, _, _ = self._profile(shapes, uv)
            on = on & (abs(np.einsum("nd,nkd->nk", normals, normal)) > FLAT)
            for k, (Q, closed) in enumerate(self._outline(shapes)):
                on[:, k] &= use[k] and (closed | (np.minimum(*(np.hypot(*(uv - Q[e]).T) for e in (0, -1))) > MARGIN))
            return on.any(1)
        if row["type"] == "revolve":
            a, t, n = self._axis(row, sketch)
            q = uv - a
            side = q @ n
            r = np.hypot(side, h)
            nr = ((nuv @ n) * side + along * h) / np.maximum(r, TOL)
            return (r > MARGIN) & np.any([within(a + (q @ t)[:, None] * t + sign * r[:, None] * n, (nuv @ t)[:, None] * t + sign * nr[:, None] * n) for sign in (1, -1)], axis=0)
        h = -h if row.get("opposite") else h
        depth = math.inf if row["depth"] == "through" else self.value(row["depth"])
        if s["side"] == "side":
            return (h > MARGIN) & (h < depth - MARGIN) & within(uv, nuv)
        inside, near = self._profile(shapes, uv, MARGIN)[:2]
        return (abs(h - (0.0 if s["side"] == "start" else depth)) <= TOL) & (abs(along) > FLAT) & inside & ~near.any(1)

    def on_surface(self, s, points):
        """which points lie on the selected surfaces, whatever the normal"""
        out = np.zeros(len(points), bool)
        for R, d in [(np.eye(3), np.zeros(3))] if "plane" in s else self.copies(s["feature"]):
            P = (points - d) @ R
            if "plane" in s:
                out |= abs(P @ np.array(OFFSET[s["plane"]], float) - self.value(s.get("offset", 0))) <= TOL
                continue
            out |= self._one(s, P, None, None)
        return out

    def _moved(self, s, P, N):
        self.check_selector(s)
        if "outer" in s:
            raise RecipeError("outer faces exist only in a mesh")
        maps = [(np.eye(3), np.zeros(3))] if "plane" in s else self.copies(s["feature"])
        maps = [maps[s["copy"]]] if "copy" in s else maps
        return [((P - d) @ R, N @ R) for R, d in maps]

    def _one(self, s, P, N, facets, way=False):
        every = (lambda q: q.all()) if facets is None else (lambda q: q.reshape(facets).all(1))
        if "plane" in s:
            z = np.array(OFFSET[s["plane"]], float)
            return every((abs(P @ z - self.value(s.get("offset", 0))) <= TOL) & (abs(N @ z) > FLAT))
        row, x, y, z, o, sketch, shapes = self._base(s)
        uv, h = np.c_[(P - o) @ x, (P - o) @ y], (P - o) @ z
        nuv, along = (None, None) if N is None else (np.c_[N @ x, N @ y], N @ z)
        if row["type"] == "revolve":
            return self._revolved(s, row, sketch, shapes, uv, h, nuv, along, facets, way)
        if row.get("opposite"):
            h, along = -h, None if along is None else -along
        depth = math.inf if row["depth"] == "through" else self.value(row["depth"])
        inside, on, normal, flat, out = self._profile(shapes, uv)
        if s["side"] == "side":
            on &= ((h >= -TOL) & (h <= depth + TOL))[:, None]
            if N is None:
                return on.any(1)
            turn = np.einsum("nd,nkd->nk", nuv, normal)
            return self._way(on, turn * out, s.get("edge"), facets) if way else self._lies(on, turn, flat, s.get("edge"), facets)
        if way:
            return np.sign(along.reshape(facets)[:, 0]) * (1 if s["side"] == "end" else -1)
        if N is None:
            return (abs(h - (0.0 if s["side"] == "start" else depth)) <= TOL) & inside
        level = (abs(h - (0.0 if s["side"] == "start" else depth)) <= TOL) & (abs(along) > FLAT)
        if facets is None:
            return every(level & inside)
        # next to a hollow round edge the centre of a chord facet may leave the profile by the height of the chord
        inside = inside.reshape(facets)
        return every(level) & inside[:, :-1].all(1) & (inside[:, -1] | self._bulges(on, normal, flat, uv, facets))

    @staticmethod
    def _bulges(on, normal, straight, uv, facets):
        """the facet's centre lies beyond a round edge by no more than the chord between its corners on that edge explains"""
        n, c = facets
        on, normal, uv = on.reshape(n, c, -1), normal.reshape(n, c, -1, 2), uv.reshape(n, c, 2)
        out = np.zeros(n, bool)
        for k in np.flatnonzero(~straight):
            for a in range(c - 1):
                for b in range(a):
                    chord = np.linalg.norm(uv[:, a] - uv[:, b], axis=1)
                    half = np.sqrt(np.clip((1 - np.einsum("nd,nd->n", normal[:, a, k], normal[:, b, k])) / 2, 0, 1))  # sin of half the angle
                    # corners all on that edge: the facet lies on its other side, in the hole
                    ok = ~on[:, :-1, k].all(1) & on[:, a, k] & on[:, b, k] & (half > 0) & (half < 0.643)  # up to 80 degrees
                    middle = (uv[:, a] + uv[:, b]) / 2
                    n_mid = normal[:, a, k] + normal[:, b, k]
                    n_mid /= np.maximum(np.linalg.norm(n_mid, axis=1), 1e-12)[:, None]
                    # between the chord and the arc, or on the far side of the chord
                    beyond = abs(np.einsum("nd,nd->n", uv[:, -1] - middle, n_mid))
                    out |= ok & (beyond <= chord / 2 * np.tan(np.arcsin(half) / 2) + TOL)
        return out

    @staticmethod
    def _way(on, turn, only, facets):
        """+1 where the facet's normal points out of the profile, -1 where it points into it"""
        w = np.where(on & (abs(turn) > COARSE), turn, 0)
        w = w if only is None else w[:, [only]]
        return np.sign(w.reshape(*facets, -1)[:, :-1].sum(1)[np.arange(facets[0]), abs(w.reshape(*facets, -1)[:, :-1].sum(1)).argmax(1)])

    @staticmethod
    def _lies(on, turn, flat, only, facets, near=True, cone=True):
        """on (points, outline edges): the point is on that edge; turn: cosine between the face's normal and the edge's"""
        use = np.ones(len(flat), bool) if only is None else np.arange(len(flat)) == only
        if facets is None:
            return (on & (abs(turn) > FLAT))[:, use].any(1).all()
        exact, loose = on & (abs(turn) > FLAT), on & (abs(turn) > COARSE)
        # flat edges: corners and centre are exact.  Facets on curved sides are chords: only the corners lie on the edge, and
        # the normal leans.  What lies on a flat edge is never a chord of a curved one.  near: the centre is not across a
        # hole (flat rings); cone (facets, edges): the facet may belong to that curved side.
        whole = lambda q: q.reshape(*facets, -1).all(1)
        one = lambda pick: exact.reshape(*facets, -1)[:, :-1].all(1)[:, pick].any(1) & near
        level = whole((exact & flat).any(1)[:, None])[:, 0] | one(flat)
        asked = whole((exact & flat & use).any(1)[:, None])[:, 0] | one(flat & use)
        chord = (cone & loose.reshape(*facets, -1)[:, :-1].all(1))[:, ~flat & use].any(1)
        return asked | (chord & ~level)

    def _axis(self, row, sketch):
        """a point on the axis of a revolve, its direction and the direction square to it, in the sketch"""
        if "axis" in row:
            a, b = np.zeros(2), np.array([1.0, 0]) if {"Top": "XY", "Front": "XZ", "Right": "YZ"}[sketch["plane"]].index(row["axis"]) == 0 else np.array([0, 1.0])
        else:
            pts = sketch["shapes"][0]["points"]
            a, b = (np.array([self.value(e) for e in pts[(row["axis_edge"] + k) % len(pts)]]) for k in (0, 1))
        t = (b - a) / np.linalg.norm(b - a)
        return a, t, np.array([-t[1], t[0]])

    def _revolved(self, s, row, sketch, shapes, uv, h, nuv, nh, facets, way=False):
        a, t, n = self._axis(row, sketch)
        q = uv - a
        along, side = q @ t, q @ n
        r = np.hypot(side, h)
        axis = r <= TOL
        if nuv is None:
            return np.any([self._profile(shapes, a + along[:, None] * t + sign * r[:, None] * n)[1].any(1) for sign in (1, -1)], axis=0)
        nr = ((nuv @ n) * side + nh * h) / np.where(axis, 1, r)
        hit, near, square = 0.0 if way else False, True, None
        if facets is not None:
            R, A = r.reshape(facets), along.reshape(facets)
            # a ring's facet has a corner further out than the hole; one with all corners on the rim of the hole fills the hole
            near = (R[:, -1] >= COARSE * R[:, :-1].min(1)) & (np.ptp(R[:, :-1], axis=1) > TOL)
            square = np.ptp(A[:, :-1], axis=1) <= TOL
        for sign in (1, -1):  # the profile lies on one side of the axis
            _, on, normal, straight, out = self._profile(shapes, a + along[:, None] * t + sign * r[:, None] * n)
            turn = np.einsum("nd,nkd->nk", (nuv @ t)[:, None] * t + sign * nr[:, None] * n, normal)
            first = normal[0]
            flat = straight & (abs(first @ t) > 1 - 1e-12)  # an edge square to the axis sweeps a flat ring
            turn[axis] = np.where(flat, (nuv @ t)[axis][:, None], 1.0)
            if way:
                w = self._way(on, turn * out, s.get("edge"), facets)
                hit = np.where(hit == 0, w, hit)
                continue
            # a facet square to the axis is a disc or ring, never part of a cone or cylinder; round outlines do have such rows
            cone = True if square is None else ~(square[:, None] & straight[None])
            hit = hit | self._lies(on, turn, flat, s.get("edge"), facets, near, cone)
        return hit

    def _profile(self, shapes, uv, tol=TOL):
        """inside or on the outline (n); on each outline edge (n, k); that edge's normal (n, k, 2); edge is straight (k);
        +1 where that normal points out of the outline, else -1 (k)"""
        n = len(uv)
        inside, on, normal, straight, out = np.zeros(n, bool), [], [], [], []
        pair = lambda p: np.array([self.value(e) for e in p], float)

        def add(near, direction, is_line):
            on.append(near)
            normal.append(np.broadcast_to(direction, (n, 2)))
            straight.append(is_line)

        for shape in shapes:
            if shape["kind"] == "circle":
                w = uv - pair(shape["center"])
                length = np.hypot(*w.T)
                d = length - self.value(shape["diameter"]) / 2
                inside |= d <= tol
                add(abs(d) <= tol, w / np.maximum(length, 1e-12)[:, None], False)
                out.append(1)
                continue
            P, arcs, line, edge = [pair(p) for p in shape["points"]], {a["edge"]: a for a in shape.get("arcs", [])}, [], np.zeros(n, bool)
            for k, a in enumerate(P):
                b = P[(k + 1) % len(P)]
                if k not in arcs:
                    t = np.clip((uv - a) @ (b - a) / ((b - a) @ (b - a)), 0, 1)
                    near = np.hypot(*(uv - a - t[:, None] * (b - a)).T) <= tol
                    add(near, np.array([a[1] - b[1], b[0] - a[0]]) / math.dist(a, b), True)
                    line.append(a[None])
                else:
                    c, turn = pair(arcs[k]["center"]), -1 if arcs[k]["clockwise"] else 1
                    r, t0 = math.dist(a, c), math.atan2(*(a - c)[::-1])
                    span = (turn * (math.atan2(*(b - c)[::-1]) - t0)) % (2 * math.pi)
                    w, e = uv - c, 2 * tol / r
                    t = (turn * (np.arctan2(w[:, 1], w[:, 0]) - t0) + e) % (2 * math.pi)
                    length = np.hypot(*w.T)
                    near = (abs(length - r) <= tol) & (t <= span + 2 * e)
                    add(near, w / np.maximum(length, 1e-12)[:, None], False)
                    q = t0 + turn * np.linspace(0, span, 400, endpoint=False)
                    line.append(c + r * np.c_[np.cos(q), np.sin(q)])
                edge |= near
            L = np.vstack(line)
            M = np.roll(L, -1, 0)
            ccw = 1 if (L[:, 0] * M[:, 1] - L[:, 1] * M[:, 0]).sum() > 0 else -1
            out += [-ccw if k not in arcs else ccw * (-1 if arcs[k]["clockwise"] else 1) for k in range(len(P))]
            hit = np.zeros(n, bool)
            for a, b in zip(L, np.roll(L, -1, 0)):
                if a[1] != b[1]:
                    hit ^= ((a[1] > uv[:, 1]) != (b[1] > uv[:, 1])) & (uv[:, 0] < a[0] + (uv[:, 1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1]))
            inside |= hit | edge
        return inside, np.stack(on, 1), np.stack(normal, 1), np.array(straight), np.array(out)
