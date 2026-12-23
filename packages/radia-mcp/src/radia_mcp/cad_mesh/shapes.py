"""Shape files as faces and bodies.  STEP is read with build123d; other kinds come from readers registered by the user.

A reader is a function path -> Shape.  Everything it returns is in metres.
"""
import functools
import os

try:

    import numpy as np

except ModuleNotFoundError as exc:

    raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc

READERS = {}


class ShapeError(ValueError):
    pass


class Face:
    """distance(points, tol) and outward(points): metres; outward normals point out of the body.

    number (inside this file), body, kind ("plane", "cylinder", ...), area_m2, straight (flat with straight edges)
    each(points, tol): distances one by one, inf beyond tol.  rings: a function -> outlines, each a list of Edge; None: not known"""

    def __init__(self, number, body, kind, area_m2, straight, samples, distance, outward, native=None, edge_points=None, each=None, rings=None):
        self.number, self.body, self.kind, self.area_m2, self.straight, self.native = number, body, kind, area_m2, straight, native
        self._samples, self.distance, self.outward, self._cache = samples, distance, outward, None
        self._edge_points, self._rings = edge_points, rings
        self.each = each or (lambda points, tol: np.array([d if (d := distance(p[None], tol)) <= tol else np.inf for p in points]))

    def rings(self):
        """the outline and each hole as a list of Edge, without seams; None when the reader does not tell"""
        if callable(self._rings):
            self._rings = self._rings()
        return self._rings

    def edge_points(self):
        """points in m on the edges only: enough to tell that a face is not meant"""
        P = self._edge_points() if self._edge_points and self._cache is None else self.samples()[0]
        return np.asarray(P, float).reshape(-1, 3)

    def samples(self):
        """(points in m, unit normals) along every edge and at least one point inside the face"""
        if self._cache is None:
            self._cache = self._samples()
        return self._cache


class Edge:
    """an edge of a face: distance(points) and cut(a, b), in metres"""

    def __init__(self, native):
        self.native, self.kind = native, native.geom_type.name.lower()
        self.a, self.b = (np.array(tuple(native @ t)) * 1e-3 for t in (0, 1))
        self.length = native.length * 1e-3
        if self.kind == "circle":
            self.r, self.c, m = native.radius * 1e-3, np.array(tuple(native.arc_center)) * 1e-3, np.array(tuple(native @ 0.5)) * 1e-3
            self.u, w = (m - self.c) / self.r, np.array(tuple(native % 0.5))
            self.v, self.half = w / np.linalg.norm(w), self.length / self.r / 2
        elif self.kind != "line":
            self.kind, P = "other", np.array([tuple(native @ t) for t in np.linspace(0, 1, 401)]) * 1e-3
            self.P, self.off = P[::2], 2 * _to_line(P[1::2], P[:-1:2], P[2::2]).max()

    def distance(self, X, tol=np.inf):
        """exact up to tol, beyond it perhaps only nearly"""
        if self.kind == "line":
            return _to_line(X, self.a, self.b)
        if self.kind == "circle":
            q = X - self.c
            x, y = q @ self.u, q @ self.v
            on = abs(np.arctan2(y, x)) <= self.half + 1e-12
            ends = np.minimum(np.linalg.norm(X - self.a, axis=1), np.linalg.norm(X - self.b, axis=1))
            high = q - np.outer(x, self.u) - np.outer(y, self.v)
            return np.where(on, np.hypot(np.linalg.norm(high, axis=1), np.hypot(x, y) - self.r), ends)
        d = np.array([_to_line(x[None], self.P[:-1], self.P[1:]).min() for x in X])
        near = np.flatnonzero(d <= tol + self.off)
        d[near] = [_kernel(x, self.native.wrapped) for x in X[near]]
        return d

    def cut(self, a, b):
        """area between the edge and the chords a -> b, whose ends lie on it"""
        long = np.linalg.norm(b - a, axis=1)
        if self.kind == "line":
            return np.zeros(len(a))
        if self.kind == "circle":
            t = 2 * np.arcsin(np.minimum(long / 2 / self.r, 1))
            return self.r**2 / 2 * (t - np.sin(t))
        return long * self.distance((a + b) / 2)


def _to_line(X, a, b):
    d = b - a
    t = np.clip(((X - a) * d).sum(-1) / np.maximum((d * d).sum(-1), 1e-300), 0, 1)
    return np.linalg.norm(X - a - t[..., None] * d, axis=-1)


def _kernel(x, shape):
    """distance in metres of one point in metres, by the CAD kernel: exact and slow"""
    try:
        import build123d as b
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
    from nanocct.BRepExtrema import BRepExtrema_DistShapeShape

    q = BRepExtrema_DistShapeShape(b.Vertex(*(x * 1e3)).wrapped, shape)
    return q.Value() * 1e-3 if q.IsDone() else np.inf


def _outlines(face):
    """(rings of Edge, tips): edges that a face meets twice, as the seam of a cylinder, bound nothing; a tip is an edge without length"""
    try:
        import build123d as b
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
    from nanocct import TopoDS
    from nanocct.BRep import BRep_Tool
    from nanocct.TopAbs import TopAbs_EDGE
    from nanocct.TopExp import TopExp_Explorer

    seen, tips, go = {}, [], TopExp_Explorer(face.wrapped, TopAbs_EDGE)
    while go.More():
        e = TopoDS.Edge(go.Current())
        if BRep_Tool.Degenerated_s(e):
            tips += [np.array(tuple(v)) * 1e-3 for v in b.Edge(e).vertices()]
        else:
            same = seen.setdefault(e.TShape(), [])  # the object itself: its hash holds only while it is alive
            twin = next((q for q in same if q[0].IsSame(e)), None)
            if twin:
                twin[1] += 1
            else:
                same.append([e, 1])
        go.Next()
    rings = []  # [ends, edges]
    for e in (b.Edge(e) for same in seen.values() for e, n in same if n == 1):
        ends, edges = {v.wrapped.TShape() for v in e.vertices()}, [Edge(e)]
        for r in [r for r in rings if r[0] & ends]:
            rings.remove(r)
            ends, edges = ends | r[0], r[1] + edges
        rings.append((ends, edges))
    return [r[1] for r in rings], tips


class _Surface:
    """a plane, cylinder, cone, sphere or torus of the kernel: distance, normals and parameters of many points at once (mm)"""

    KINDS = {"plane": "Plane", "cylinder": "Cylinder", "cone": "Cone", "sphere": "Sphere", "torus": "Torus"}

    def __init__(self, face, kind):
        from nanocct.BRepAdaptor import BRepAdaptor_Surface

        s = getattr(BRepAdaptor_Surface(face.wrapped), self.KINDS[kind])()
        at = s.Position()
        self.kind, self.o = kind, np.array([getattr(at.Location(), k)() for k in "XYZ"])
        self.x, self.y, self.z = (np.array([getattr(d, k)() for k in "XYZ"]) for d in (at.XDirection(), at.YDirection(), at.Direction()))
        self.r = 0.0 if kind == "plane" else s.RefRadius() if kind == "cone" else s.MajorRadius() if kind == "torus" else s.Radius()
        self.t = s.SemiAngle() if kind == "cone" else s.MinorRadius() if kind == "torus" else 0.0

    def __call__(self, P):
        """(signed distance, normal, u, v) of points; the normal is nan where the surface has none"""
        q = P - self.o
        x, y, z = q @ self.x, q @ self.y, q @ self.z
        if self.kind == "plane":
            return z, np.tile(self.z, (len(P), 1)), x, y
        rho, u = np.hypot(x, y), np.arctan2(y, x) % (2 * np.pi)
        with np.errstate(invalid="ignore", divide="ignore"):
            out = (np.outer(x, self.x) + np.outer(y, self.y)) / np.where(rho > 1e-9 * (1 + abs(z)), rho, np.nan)[:, None]
            if self.kind == "cylinder":
                return rho - self.r, out, u, z
            if self.kind == "cone":  # the half on the other side of the tip counts too: this is never more than the true distance
                s, c = np.sin(self.t), np.cos(self.t)
                near, far = (rho - self.r) * c - z * s, (-rho - self.r) * c - z * s
                v, w = (rho - self.r) * s + z * c, (-rho - self.r) * s + z * c
                turned = self.r + v * s < 0  # the foot lies beyond the tip
                other = abs(far) < abs(near)
                n = out * c - s * self.z
                bad = turned | (other & (self.r + w * s < 0))
                return np.where(other, far, near), np.where(bad[:, None], np.nan, n), np.where(other, (u + np.pi) % (2 * np.pi), u), np.where(other, w, v)
            if self.kind == "sphere":
                d = np.linalg.norm(q, axis=1)
                return d - self.r, q / np.where(d > 1e-9 * self.r, d, np.nan)[:, None], u, np.arctan2(z, rho)
            e = np.hypot(rho - self.r, z)
            return e - self.t, ((rho - self.r)[:, None] * out + np.outer(z, self.z)) / np.where(e > 1e-9 * self.r, e, np.nan)[:, None], u, np.arctan2(z, rho - self.r) % (2 * np.pi)


class Shape:
    def __init__(self, faces, volumes_m3, native=None, body_at=None, overlap=None):
        self.faces, self.volumes_m3, self.native, self._body_at, self._overlap = faces, volumes_m3, native, body_at, overlap

    def body_at(self, point_m):
        """the body that holds a point, None outside; the smallest one where bodies overlap"""
        if self._body_at is None:
            raise ShapeError("this reader cannot tell which body holds a point")
        hit = self._body_at(point_m)
        return min(hit, key=self.volumes_m3.get) if hit else None

    def overlap_m3(self, one, two):
        """volume that two bodies share"""
        if self._overlap is None:
            raise ShapeError("this reader cannot tell whether bodies overlap")
        return self._overlap(one, two)


def register(kind, reader):
    READERS[kind.lower()] = reader


def read(path, unit="mm"):
    path = os.fspath(path)
    if not os.path.isfile(path):
        raise ShapeError(f"{path}: no such file")
    kind = path.rsplit(".", 1)[-1].lower()
    if kind not in READERS:
        raise ShapeError(f"no reader for .{kind} files")
    return READERS[kind](path)


def _step(path):
    try:
        import build123d as b
    except ModuleNotFoundError as exc:
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
    from nanocct.gp import gp_Pnt2d
    from nanocct.IntTools import IntTools_FClass2d
    from nanocct.TopAbs import TopAbs_OUT

    solids = list(b.import_step(path).solids())  # millimetres, whatever the file's unit
    if not solids:
        raise ShapeError(f"{path}: no solid body")
    faces = []
    for i, solid in enumerate(solids):
        for f in solid.faces():
            box = f.bounding_box()
            lo, hi = np.array(tuple(box.min)), np.array(tuple(box.max))

            def samples(f=f):
                P, N = [], []

                def add(p):
                    try:
                        n = tuple(f.normal_at(p))
                    except Exception:  # OCC has no normal at the tip of a cone
                        return
                    P.append(tuple(p))
                    N.append(n)

                for q in edge_points(f):
                    add(b.Vector(*q))
                grid = (np.arange(5) + 0.5) / 5
                inner = [p for u in grid for v in grid for p in [f.position_at(u, v)] if f.is_inside(p)]
                if not inner:  # a narrow or hollow face: the largest triangle's centre, brought back onto the face
                    V, T = f.tessellate(0.1)
                    a, c, d = max(((V[i], V[j], V[k]) for i, j, k in T), key=lambda t: (t[1] - t[0]).cross(t[2] - t[0]).length)
                    inner = [f.closest_points(b.Vertex(*((a + c + d) / 3)))[0]]
                for p in inner[:: max(1, len(inner) // 5)]:
                    add(p)
                if not P:
                    raise ShapeError("no normal was found on a face")
                return np.array(P) * 1e-3, np.array(N)

            def edge_points(f=f):
                return [tuple(e @ t) for e in f.edges() for t in np.linspace(0, 1, 9)]

            kind = f.geom_type.name.lower()
            surface = _Surface(f, kind) if kind in _Surface.KINDS else None
            outlines = functools.cache(lambda f=f: _outlines(f))
            trim = functools.cache(lambda f=f: IntTools_FClass2d(f.wrapped, 1e-9))

            def rim(points, tol, outlines=outlines):
                rings, tips = outlines()
                return np.min([e.distance(points, tol) for r in rings for e in r] + [np.linalg.norm(points - x, axis=1) for x in tips] + [np.full(len(points), np.inf)], axis=0)

            def each(points, tol, stop=False, f=f, lo=lo, hi=hi, surface=surface, rim=rim, trim=trim):
                """distances (m) of points to the trimmed face, inf beyond tol; stop: at the first point farther than tol"""
                points = np.asarray(points, float).reshape(-1, 3)
                P, t, out = points * 1e3, tol * 1e3, np.full(len(points), np.inf)
                left = np.flatnonzero(((P >= lo - t) & (P <= hi + t)).all(1))
                if stop and len(left) < len(P):
                    return out
                if surface and len(left):
                    d, _, u, v = surface(P[left])
                    d, near = abs(d), abs(d) <= t  # no point of the face is nearer than its whole surface
                    if stop and not near.all():
                        return out
                    left, d, u, v = left[near], d[near], u[near], v[near]
                    small = t < 1e-3 * np.linalg.norm(hi - lo)
                    if stop and small:  # what lies on the outline needs no slow look at which side of it it is
                        e = rim(points[left], tol)
                        out[left[e <= tol]] = e[e <= tol]
                        left, d, u, v = (q[e > tol] for q in (left, d, u, v))
                    inside = np.array([trim().Perform(gp_Pnt2d(a, c), True) != TopAbs_OUT for a, c in zip(u.tolist(), v.tolist())], bool)
                    out[left[inside]] = d[inside] * 1e-3
                    left = left[~inside]
                    if len(left) and (surface.kind == "plane" or small):  # then the outline is nearest
                        d = rim(points[left], tol)
                        out[left] = np.where(d <= tol, d, np.inf)
                        return out
                for i in left:
                    d = _kernel(points[i], f.wrapped)
                    if d <= tol:
                        out[i] = d
                    elif stop:
                        break
                return out

            distance = lambda points, tol, each=each: float(each(points, tol, True).max(initial=0.0))

            @functools.cache
            def facing(f=f, surface=surface):
                """1 or -1: does the face look the way its surface does?  None: ask the kernel at every point"""
                p = np.array(tuple(f.position_at(0.5, 0.5)))
                side = surface(p[None])[1][0] @ np.array(tuple(f.normal_at(b.Vector(*p)))) if surface else np.nan
                return None if np.isnan(side) else np.sign(side)

            def outward(points, f=f, surface=surface, facing=facing):
                P = np.asarray(points, float).reshape(-1, 3) * 1e3
                N = np.full(P.shape, np.nan) if facing() is None else surface(P)[1] * facing()
                for i in np.flatnonzero(np.isnan(N).any(1)):
                    N[i] = tuple(f.normal_at(b.Vector(*P[i])))
                return N

            straight = kind == "plane" and all(e.geom_type == b.GeomType.LINE for e in f.edges())
            faces.append(Face(len(faces), i, kind, f.area * 1e-6, straight, samples, distance, outward, f, lambda f=f, g=edge_points: np.array(g(f)) * 1e-3, each, lambda o=outlines: o()[0]))
    def overlap(i, j):
        both = solids[i] & solids[j]
        return 0.0 if both is None else sum(s.volume for s in both.solids()) * 1e-9

    return Shape(faces, {i: s.volume * 1e-9 for i, s in enumerate(solids)}, solids, lambda p: [i for i, s in enumerate(solids) if s.is_inside(tuple(np.asarray(p) * 1e3))], overlap)


register("step", _step)
register("stp", _step)
