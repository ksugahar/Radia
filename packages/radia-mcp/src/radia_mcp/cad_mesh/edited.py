"""Carry names over a shape that somebody edited by hand.  The code never picks a replacement: it asks.

Place alone does not tell which face is which: in a row of equal parts that moved by one pitch, the neighbour stands where the
named part was.  So the faces are also compared with the same shape moved or turned; where that explains more of them, the names
are asked for.  When both explain equally much (one end of a row deleted, or the row moved and the other end deleted), the names stay."""
try:
    import numpy as np
except ModuleNotFoundError as exc:
    raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

from .model import need

KEPT, CHANGED, ASK = "kept", "changed", "ask"


def _common(f, g):
    """area (mm2) shared by two build123d faces on the same surface"""
    a, b = f.bounding_box(), g.bounding_box()
    if f.geom_type != g.geom_type or any(getattr(a.min, k) > getattr(b.max, k) + 1e-4 or getattr(b.min, k) > getattr(a.max, k) + 1e-4 for k in "XYZ"):
        return 0.0
    r = f.intersect(g)
    if r is None:
        return 0.0
    # the material has to be on the same side: touching bodies share the place, not the face
    same = lambda p: f.normal_at(p).dot(g.normal_at(p)) > 0
    return sum(q.area for s in (r if isinstance(r, (list, tuple)) else [r]) for q in s.faces() if same(q.position_at(0.5, 0.5)))


def _alike(f, g):
    """could f have been moved or resized into g?  Used only to show candidates."""
    if f.geom_type != g.geom_type:
        return False
    kind = f.geom_type.name
    if kind == "PLANE":
        return f.normal_at().dot(g.normal_at()) > 1 - 1e-6 and 0.5 < g.area / f.area < 2
    if kind == "CYLINDER":
        return abs(abs(f.axis_of_rotation.direction.dot(g.axis_of_rotation.direction)) - 1) < 1e-6 and 0.5 < g.radius / f.radius < 2
    return 0.5 < g.area / f.area < 2


class Names(dict):
    """the answer of inherit and inherit_bodies; count: faces or bodies of the new shape, shared: names that had a face in common"""
    count, shared = None, frozenset()


class _Marks:
    """what a face looks like wherever it stands, and where it stands (mm)"""

    def __init__(self, shape):
        try:
            import build123d as b
        except ModuleNotFoundError as exc:
            raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
        try:
            from scipy.spatial import cKDTree
        except ModuleNotFoundError as exc:
            raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
        F = [f.native for f in shape.faces]
        self.faces = F
        self.kind = np.array([f.geom_type.name for f in F])
        self.area = np.array([f.area for f in F])
        self.centre = np.array([tuple(f.center(b.CenterOf.MASS)) for f in F])
        self.normal = np.array([tuple(f.normal_at()) if f.geom_type == b.GeomType.PLANE else (0, 0, 0) for f in F], float)  # 0: not flat
        self.spread = np.array([self._spread(i) for i in range(len(F))])
        self.tree = cKDTree(self.centre)

    def _spread(self, i):
        """how the edges of a flat face lie round its middle: faces of one area with a hole elsewhere differ here"""
        try:
            import build123d as b
        except ModuleNotFoundError as exc:
            raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
        out = np.zeros((3, 3))
        for e in self.faces[i].edges() if self.normal[i].any() else ():
            v = np.array(tuple(e.center(b.CenterOf.MASS))) - self.centre[i]
            out += e.length * np.outer(v, v)
        return out

    def arms(self, i):
        """[(edge length, distance, direction)] from the middle of a flat face to the middles of its edges"""
        try:
            import build123d as b
        except ModuleNotFoundError as exc:
            raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
        out = []
        for e in self.faces[i].edges():
            v = np.array(tuple(e.center(b.CenterOf.MASS))) - self.centre[i]
            if np.linalg.norm(v) > 1e-3:
                out.append((e.length, np.linalg.norm(v), v / np.linalg.norm(v)))
        return out


class _Motion:
    def __init__(self, old, new, turn, shift):
        """image: per old face the new face that it lands on, or -1"""
        self.turn, self.shift = turn, shift
        n = min(8, len(new.area))
        far, at = new.tree.query(old.centre @ turn.T + shift, k=n)
        far, at = far.reshape(-1, n), at.reshape(-1, n)
        fits = (far < 1e-4) & (new.kind[at] == old.kind[:, None]) & (abs(new.area[at] / old.area[:, None] - 1) < 1e-6)
        fits &= np.einsum("ij,ikj->ik", old.normal @ turn.T, new.normal[at]) > np.where(old.normal.any(1), 1 - 1e-6, -1)[:, None]
        spread = np.einsum("ab,nbc,dc->nad", turn, old.spread, turn)
        fits &= abs(new.spread[at] - spread[:, None]).max((2, 3)) <= 1e-5 * np.maximum(abs(spread).max((1, 2)), 1e-9)[:, None]
        self.image = np.where(fits.any(1), at[np.arange(len(at)), fits.argmax(1)], -1)

    def __str__(self):
        if np.linalg.det(self.turn) < 0:
            return "mirrored"
        angle = np.degrees(np.arccos(np.clip((np.trace(self.turn) - 1) / 2, -1, 1)))
        return f"turned by {angle:.4g} degrees" if angle > 1e-4 else f"moved by {(np.round(self.shift, 4) + 0.0).tolist()} mm"


def _motions(old, new):
    """(the motion of the whole model or None, {old face: motion of its kind of face}) where one explains more faces than standing still"""
    I, n = np.eye(3), len(old.area)
    stay = _Motion(old, new, I, np.zeros(3))
    if (stay.image >= 0).all():
        return None, {}
    alike = (old.kind[:, None] == new.kind[None]) & (abs(new.area[None] / old.area[:, None] - 1) < 1e-6)
    level = alike & (old.normal @ new.normal.T > np.where(old.normal.any(1), 1 - 1e-6, -1)[:, None])
    same = (old.kind[:, None] == old.kind[None]) & (abs(old.area[None] / old.area[:, None] - 1) < 1e-6) & (old.normal @ old.normal.T > np.where(old.normal.any(1), 1 - 1e-6, -1)[:, None])
    group, shifts, turns, flips = same.argmax(1), {}, [], []
    for g in np.unique(group):
        i, j = np.nonzero(level & (group == g)[:, None])
        if len(i):
            D, count = np.unique(np.round(new.centre[j] - old.centre[i], 3), axis=0, return_counts=True)
            for k in np.argsort(-count, kind="stable")[:5]:
                pick = np.flatnonzero((np.round(new.centre[j] - old.centre[i], 3) == D[k]).all(1))[0]
                shifts[tuple(D[k])] = new.centre[j[pick]] - old.centre[i[pick]]
    rare = [i for i in np.argsort(np.where(alike.any(1), alike.sum(1), n + len(new.area)), kind="stable") if alike[i].any() and old.normal[i].any()]
    for i in rare[:4]:
        for length, far, t in old.arms(i)[:1]:
            A = np.array([t, np.cross(old.normal[i], t), old.normal[i]])
            for j in np.flatnonzero(alike[i])[:100]:
                for l2, f2, t2 in new.arms(j):
                    if abs(l2 / length - 1) < 1e-6 and abs(f2 - far) < 1e-4:
                        R = np.array([t2, np.cross(new.normal[j], t2), new.normal[j]]).T @ A
                        if np.trace(R) < 3 - 1e-9:
                            turns.append((R, new.centre[j] - R @ old.centre[i]))
                        R = np.array([t2, -np.cross(new.normal[j], t2), new.normal[j]]).T @ A
                        flips.append((R, new.centre[j] - R @ old.centre[i]))
    moves = [_Motion(old, new, I, d) for d in shifts.values() if np.linalg.norm(d) > 1e-4]
    turned = [_Motion(old, new, R, d) for R, d in turns[:400]]
    count = lambda m, pick: int((m.image[pick] >= 0).sum())
    best, whole = None, np.arange(n)
    for m in moves + turned:
        c = count(m, whole)
        if c > count(best or stay, whole) and (c >= 3 or c == n):
            best = m
    if count(best or stay, whole) < n:  # only a part that is mirrored and otherwise unchanged is recognised
        best = next((m for m in (_Motion(old, new, R, d) for R, d in flips[:400]) if (m.image >= 0).all()), best)
    kinds = {}
    for g in np.unique(group):
        pick = np.flatnonzero(group == g)
        c, m = max(((count(m, pick), k) for k, m in enumerate(moves)), default=(0, None))
        if c > count(stay, pick):
            kinds.update({int(i): moves[m] for i in pick})
        elif not old.normal[g].any() and turned:  # holes that turned round an axis by one pitch
            c, m = max((count(m, pick), k) for k, m in enumerate(turned))
            if c > max(count(stay, pick), 1):
                kinds.update({int(i): turned[m] for i in pick})
    return best, kinds


def inherit(old, named, new):
    """old, new: Shape read from STEP; named: {name: [face numbers in old]}.

    ({name: {"status", "faces", "candidates", "why"}}, [faces of new without a name]).  kept: the same face(s).  changed: the
    same surface, trimmed, split or grown; the name goes along and is reported.  ask: gone or moved; a person decides.
    A part that was mirrored is noticed only if nothing else changed; after a mirroring and an edit at once, look at every name.
    """
    for name, ids in named.items():
        need(len(ids) and len(set(ids)) == len(ids) and all(0 <= i < len(old.faces) for i in ids), f"{name}: needs face numbers of the old shape, each once")
    out, holds = Names(), {}
    whole, kinds = _motions(_Marks(old), _Marks(new))
    comes = {}  # new face -> [(old face, motion)]
    for i in range(len(old.faces)):
        for m in {id(m): m for m in (whole, kinds.get(i)) if m is not None}.values():
            if m.image[i] >= 0:
                comes.setdefault(int(m.image[i]), []).append((i, m))
    for name, ids in named.items():
        olds = [old.faces[i].native for i in ids]
        part = np.array([[_common(f, g.native) for g in new.faces] for f in olds])
        areas, now = np.array([f.area for f in olds]), np.array([g.native.area for g in new.faces])
        touch = part > 1e-4 * np.minimum(areas[:, None], now[None])
        hit, gone = [new.faces[k].number for k in np.flatnonzero(touch.any(0))], [ids[k] for k in np.flatnonzero(~touch.any(1))]
        area, cover = areas.sum(), part[touch].sum()
        out[name] = {"status": ASK, "faces": [], "candidates": []}
        seen = [(g, m) for g, rows in comes.items() for i, m in rows if i in ids] + [(g, m) for g in hit for i, m in comes.get(g, []) if i not in ids]
        if seen:
            goes = sorted({g for g, rows in comes.items() for i, _ in rows if i in ids})
            m = seen[0][1]
            what = "the whole model" if m is whole and (m.image >= 0).all() else "the model" if m is whole else "a face like this"
            out[name].update(why=f"{what} {m}" + ("" if what.startswith("the whole") else ", as it seems; what stands there now may be another one"),
                             candidates=goes or [g.number for g in new.faces if any(_alike(f, g.native) for f in olds)])
            continue
        if gone:
            lost = [f for f, t in zip(olds, touch) if not t.any()]
            out[name].update(why=f"old face(s) {gone} are gone or moved" + (f"; {hit} remain" if hit else ""),
                             candidates=[g.number for g in new.faces if g.number in hit or any(_alike(f, g.native) for f in lost)])
            continue
        if (part.sum(1) > areas * (1 + 1e-5)).any():
            out[name].update(why="several new faces lie on the same place", candidates=hit)
            continue
        total = sum(new.faces[i].native.area for i in hit)
        same = (abs(part.sum(1) / areas - 1) < 1e-5).all() and abs(total / area - 1) < 1e-5
        out[name].update(status=KEPT if same else CHANGED, faces=hit,
                         why="" if same else f"{len(ids)} face(s) of {area:.6g} mm2 are now {len(hit)} of {total:.6g} mm2, {cover / area:.0%} of the old area remains")
        for i in hit:
            holds.setdefault(i, set()).add(name)
    shared = {frozenset((a, b)) for a in named for b in named if a != b and set(named[a]) & set(named[b])}
    for names in holds.values():
        for a in names:
            clash = sorted(b for b in names if b != a and frozenset((a, b)) not in shared)
            if clash:
                out[a].update(status=ASK, why=f"now shares a face with {', '.join(clash)}")
    for r in out.values():
        r["candidates"] = [i for i in r["candidates"] if i not in holds] if r["status"] == ASK else []
    out.count, out.shared = len(new.faces), frozenset(shared)
    return out, [g.number for g in new.faces if g.number not in holds]


def inherit_bodies(old, named, new):
    """The same for bodies.  named: {region name: body in old}; a body keeps its name while more than half of the old body is still
    there and makes up more than half of the new one."""
    for name, i in named.items():
        need(i in old.volumes_m3, f"{name}: the old shape has no body {i}")
    out, taken = Names(), {}
    out.count = len(new.native)
    whole, _ = _motions(_Marks(old), _Marks(new))
    was, now_of = np.array([f.body for f in old.faces]), np.array([f.body for f in new.faces])
    goes, comes = {}, {}  # body -> bodies that the motion takes it to, or brings to its place
    if whole is not None:
        for i, j in {(int(was[k]), int(now_of[g])) for k, g in enumerate(whole.image) if g >= 0}:
            n = ((was == i) & (whole.image >= 0) & (now_of[whole.image] == j)).sum()
            if 2 * n > min((was == i).sum(), (now_of == j).sum()):
                goes.setdefault(i, []).append(j)
                comes.setdefault(j, []).append(i)
    for name, i in named.items():
        s = old.native[i]
        share = {}
        for j, t in enumerate(new.native):
            r = s.intersect(t)
            share[j] = 0.0 if r is None else sum(q.volume for part in (r if isinstance(r, (list, tuple)) else [r]) for q in part.solids())
        hit = [j for j, v in share.items() if v > 0.5 * max(s.volume, new.native[j].volume)]
        if i in goes or any(comes.get(j, [i]) != [i] for j in hit):
            out[name] = {"status": ASK, "body": None, "candidates": sorted(goes.get(i, [])) or [j for j, t in enumerate(new.native) if 0.5 < t.volume / s.volume < 2],
                         "why": f"the model {whole}, as it seems; what stands there now may be another body"}
            continue
        if len(hit) != 1:
            some = [j for j, v in share.items() if v > 1e-6 * s.volume]
            out[name] = {"status": ASK, "body": None, "candidates": some or [j for j, t in enumerate(new.native) if 0.5 < t.volume / s.volume < 2],
                         "why": f"less than half of it is left, or it is less than half of what stands there now ({len(some)} bodies)" if some else "the body is gone or moved"}
            continue
        now = new.native[hit[0]].volume
        same = abs(share[hit[0]] / s.volume - 1) < 1e-6 and abs(now / s.volume - 1) < 1e-6
        out[name] = {"status": KEPT if same else CHANGED, "body": hit[0], "candidates": [], "why": "" if same else f"volume {s.volume:.6g} mm3 is now {now:.6g} mm3"}
        taken.setdefault(hit[0], []).append(name)
    for names in taken.values():
        for n in names if len(names) > 1 else ():
            out[n].update(status=ASK, body=None, why=f"one body now holds {', '.join(names)}")
    return out


def settle(result, answers=None):
    """{name: faces or body} after a person answered the open questions; answers: {name: faces or body, or None to drop the name}"""
    answers = answers or {}
    key = "body" if all("body" in r for r in result.values()) else "faces"
    open_ = [n for n, r in result.items() if r["status"] == ASK and n not in answers]
    need(not open_, f"a person has to decide first: {open_}")
    need(set(answers) <= set(result), f"unknown names {sorted(set(answers) - set(result))}")
    out = {n: answers[n] if n in answers else r[key] for n, r in result.items()}
    out = {n: v for n, v in out.items() if v is not None}
    count, shared = getattr(result, "count", None), getattr(result, "shared", frozenset())
    numbers = {n: [v] if key == "body" else list(v) for n, v in out.items()}
    for n in set(answers) & set(out):
        v = numbers[n]
        need(v and len(set(v)) == len(v) and all(isinstance(i, (int, np.integer)) and i >= 0 and (count is None or i < count) for i in v), f"{n}: {out[n]} is not in the new shape")
        for q, w in numbers.items():
            need(q == n or frozenset((n, q)) in shared or set(v).isdisjoint(w), f"{n} and {q} would share {sorted(set(v) & set(w))}")
    return out
