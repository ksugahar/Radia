"""Sampled FDM printability check of a solid built along +Z (lengths in mm)."""

import math

import numpy as np

DEFAULT_LIMITS = {"wall": 1.2, "gap": 0.4, "hole": 2.0, "overhang_deg": 45.0,
                  "bridge": 10.0, "size": 200.0}
OPTIONAL_LIMITS = {"layer_deg"}  # measured always, judged only when given
MAX_TRIANGLES = 20000
_TOL = 1e-2
_FACING = -math.cos(math.radians(20))  # opposite faces within 20 degrees of parallel
_ANGLE_TOL_DEG = 0.6
_HOLE_SPAN = math.radians(200)  # a concave fillet spans less than this


def merge_limits(limits: dict | None) -> dict:
    known = set(DEFAULT_LIMITS) | OPTIONAL_LIMITS
    unknown = set(limits or {}) - known
    if unknown:
        raise ValueError(f"unknown limits {sorted(unknown)}; use {sorted(known)}")
    merged = {**DEFAULT_LIMITS, **(limits or {})}
    for name, value in merged.items():
        if type(value) not in (int, float) or not math.isfinite(value) or value <= 0:
            raise ValueError(f"limit {name!r} must be a positive finite number")
    for name in ("overhang_deg", "layer_deg"):
        if merged.get(name, 0) >= 90:
            raise ValueError(f"limit {name!r} must be below 90")
    return merged


def _triangles(shape):
    vertices, triangles = shape.tessellate(0.02, 0.1)
    return np.array([list(p) for p in vertices])[np.array(triangles)]


def _exactly_steep(points, solids, steep, limit=2000):
    """Keep the points whose true surface normal is steep.

    Facet normals tilt by up to about sag/height: on a 0.5 chamfer that is a
    degree, enough to fail an exact 45 degree face. The true normal decides.
    """
    from build123d import Vector

    if not len(points) or len(points) > limit:
        return points
    faces = [f for s in solids for f in s.faces()]
    boxes = [f.bounding_box() for f in faces]
    lo = np.array([[b.min.X, b.min.Y, b.min.Z] for b in boxes]) - 0.05
    hi = np.array([[b.max.X, b.max.Y, b.max.Z] for b in boxes]) + 0.05
    keep = []
    for p in points:
        v = Vector(*p)
        near = np.where(((p >= lo) & (p <= hi)).all(1))[0]
        face = min((faces[i] for i in near) if len(near) else faces, key=lambda f: f.distance_to(v))
        keep.append(face.normal_at(v).Z < steep)
    return points[np.array(keep, bool)]


def _cast(origins, directions, tri):
    """Distance to the nearest triangle along each ray, and its index."""
    center = tri.reshape(-1, 3).mean(0)
    a, e1, e2 = tri[:, 0] - center, tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]
    origins = origins - center
    n = np.cross(e1, e2)
    an, e2a, e1a = (a * n).sum(1), np.cross(e2, a), np.cross(e1, a)
    dist, index = np.full(len(origins), np.inf), np.full(len(origins), -1)
    chunk = max(1, 2_000_000 // len(tri))
    for s in range(0, len(origins), chunk):
        # Moller-Trumbore written as matrix products
        o, r = origins[s:s + chunk], directions[s:s + chunk]
        moment = np.cross(o, r)
        det = -(r @ n.T)
        with np.errstate(all="ignore"):
            u = (moment @ e2.T - r @ e2a.T) / det
            w = (r @ e1a.T - moment @ e1.T) / det
            t = (o @ n.T - an) / det
            ok = ((abs(det) > 1e-12) & (u >= -1e-9) & (w >= -1e-9)
                  & (u + w <= 1 + 1e-9) & (t > 1e-5))
        t = np.where(ok, t, np.inf)
        j = t.argmin(1)
        dist[s:s + chunk], index[s:s + chunk] = t[np.arange(len(j)), j], j
    return dist, index


def _small_holes(solids, diameter):
    from build123d import GeomType
    from nanocct.BRepAdaptor import BRepAdaptor_Surface

    spans = {}
    for solid in solids:
        for face in solid.faces():
            if face.geom_type != GeomType.CYLINDER or face.radius >= diameter / 2 - 1e-4:
                continue
            point, axis = face.position_at(0.5, 0.5), face.axis_of_rotation
            if face.normal_at(point).dot(point - axis.position) >= 0:
                continue  # convex: a pin or a rounded edge
            d, p = np.array(list(axis.direction)), np.array(list(axis.position))
            d = d * np.sign(d[np.abs(d).argmax()])
            foot = p - d * p.dot(d)
            # +0.0 so that -0.0 and 0.0 give one key
            key = tuple(np.round([*d, *foot, face.radius], 3) + 0.0)
            surface = BRepAdaptor_Surface(face.wrapped)
            spans[key] = (spans.get(key, 0.0)
                          + surface.LastUParameter() - surface.FirstUParameter())
    return [(2 * k[-1], list(k[3:6])) for k, span in spans.items() if span > _HOLE_SPAN]


def check_print(shape, limits: dict | None = None, samples: int = 6000) -> dict:
    """Problems found by rule name; an empty dict means none were found."""
    return check_print_layers(shape, limits, samples)[0]


def check_print_layers(shape, limits: dict | None = None, samples: int = 6000):
    """Problems by rule name, and the measured layer overhang."""
    from .print_layers import layer_overhang

    lim = merge_limits(limits)
    solids = list(shape.solids())
    if not solids:
        raise ValueError("the shape has no solid")
    if not all(s.is_valid for s in solids):
        raise ValueError("the shape has an invalid solid")
    parts = [_triangles(s) for s in solids]
    tri = np.concatenate(parts)
    normal = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
    area = np.linalg.norm(normal, axis=1)
    keep = area > 1e-9
    tri, normal, area = tri[keep], normal[keep], area[keep]
    if len(tri) > MAX_TRIANGLES:
        raise ValueError(f"{len(tri)} triangles exceed the limit of {MAX_TRIANGLES}; "
                         "check simpler pieces separately")
    normal = normal / area[:, None]
    rng = np.random.default_rng(0)
    # area weighted samples plus one for every triangle
    pick = np.concatenate([rng.choice(len(tri), samples, p=area / area.sum()),
                           np.arange(len(tri))])
    r1, r2 = np.sqrt(rng.random(len(pick)))[:, None], rng.random(len(pick))[:, None]
    points = tri[pick, 0] * (1 - r1) + tri[pick, 1] * (r1 * (1 - r2)) + tri[pick, 2] * (r1 * r2)
    m = normal[pick]
    bad = {}

    for name, sign in (("wall", -1), ("gap", 1)):
        d, j = _cast(points, sign * m, tri)
        hit = np.where((d < lim[name] - _TOL) & ((m * normal[j]).sum(1) < _FACING))[0]
        if len(hit):
            worst = hit[d[hit].argmin()]
            bad[name] = {"min_mm": round(float(d[worst]), 3),
                         "at": points[worst].round(2).tolist(), "samples": len(hit)}

    holes = _small_holes(solids, lim["hole"])
    if holes:
        bad["hole"] = [{"diameter_mm": round(float(d), 3), "axis_point": [float(x) for x in p]}
                       for d, p in holes]

    z0 = tri[..., 2].min()
    steep = -math.sin(math.radians(lim["overhang_deg"] + _ANGLE_TOL_DEG))
    q = points[(m[:, 2] < steep) & (points[:, 2] > z0 + 0.02)]
    q = _exactly_steep(q, solids, steep)
    if len(q):
        base, span = q - np.array([0, 0, 0.05]), np.full(len(q), np.inf)
        for angle in np.radians(np.arange(0, 180, 15)):
            v = np.tile([math.cos(angle), math.sin(angle), 0.0], (len(q), 1))
            span = np.minimum(span, _cast(base, v, tri)[0] + _cast(base, -v, tri)[0])
        hit = np.where(span > lim["bridge"] + _TOL)[0]
        if len(hit):
            bad["overhang"] = {"samples": len(hit), "at": q[hit[0]].round(2).tolist()}

    floating = [i for i, s in enumerate(solids) if s.bounding_box().min.Z > z0 + 0.01]
    if floating:
        bad["floating"] = {"solids": floating}
    cavities = [i for i, s in enumerate(solids) if len(s.shells()) > 1]
    if cavities:
        bad["cavity"] = {"solids": cavities}
    size = np.ptp(tri.reshape(-1, 3), axis=0)
    if (size > lim["size"] + _TOL).any():
        bad["size"] = {"size_mm": size.round(2).tolist()}
    layers = layer_overhang(parts, lim["bridge"])
    if layers["max_deg"] > lim.get("layer_deg", 90.0):
        bad["layer"] = {"max_deg": layers["max_deg"], "at": layers["at"]}
    return bad, layers
