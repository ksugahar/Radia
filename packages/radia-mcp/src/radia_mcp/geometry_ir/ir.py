"""Read, check and expand a geometry IR (see the package docstring for the format)."""

import copy
import json

import numpy as np

CURVE_KINDS = ("field_line", "trajectory")
FORMS = ("open", "closed", "periodic")


class IRError(ValueError):
    """The IR is not one this module can write exactly; nothing was written."""


def load(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def _knots(name, knots, degree, n):
    k = np.asarray(knots, float)
    if k.ndim != 1 or len(k) != n + degree + 1:
        raise IRError(f"{name}: {len(k)} knots for {n} poles of degree {degree}; expected {n + degree + 1}.")
    if np.any(np.diff(k) < 0):
        raise IRError(f"{name}: knots must not decrease.")
    return k


def _periodic(name, P, k, degree, axis):
    """scipy periodic convention: the last `degree` poles repeat the first, knot spans wrap with the period."""
    n = P.shape[axis]
    if n < 2 * degree + 1:
        raise IRError(f"{name}: periodic form needs at least {2 * degree + 1} poles, got {n}.")
    head = np.take(P, range(degree), axis=axis)
    tail = np.take(P, range(n - degree, n), axis=axis)
    if not np.allclose(head, tail, rtol=0, atol=1e-15 * max(1.0, float(np.abs(P).max()))):
        raise IRError(f"{name}: periodic form, but the last {degree} poles do not repeat the first {degree}.")
    period = k[n] - k[degree]
    if not np.allclose(np.diff(k)[:2 * degree], np.diff(k)[n - degree:n + degree], rtol=0, atol=1e-12 * period):
        raise IRError(f"{name}: periodic form, but the knot spans do not repeat with the period.")


def _check_curve(oid, c):
    if c.get("rational"):
        raise IRError(f"{oid}: rational curves are not supported.")
    p = int(c["degree"])
    P = np.asarray(c["control_points_m"], float)
    if P.ndim != 2 or P.shape[1] != 3 or len(P) <= p:
        raise IRError(f"{oid}: curve control_points_m must be (n > degree, 3), got {P.shape}.")
    _knots(f"{oid} curve", c["knots"], p, len(P))


def _check_surface(oid, s):
    if s.get("rational"):
        raise IRError(f"{oid}: rational surfaces are not supported.")
    P = np.asarray(s["control_points_m"], float)
    if P.ndim != 3 or P.shape[2] != 3:
        raise IRError(f"{oid}: surface control_points_m must be (nu, nv, 3), got {P.shape}.")
    for d, axis in (("u", 0), ("v", 1)):
        p = int(s[f"degree_{d}"])
        form = s.get(f"form_{d}", "open")
        if form not in FORMS:
            raise IRError(f"{oid}: form_{d} {form!r} is not one of {FORMS}.")
        k = _knots(f"{oid} surface {d}", s[f"knots_{d}"], p, P.shape[axis])
        if form == "periodic":
            _periodic(f"{oid} surface {d}", P, k, p, axis)


def _check_coordinates(oid, s, coords):
    if coords.get("type") != "straight_field_line":
        raise IRError(f"{oid}: coordinates type {coords.get('type')!r} is not 'straight_field_line'.")
    iota = coords.get("rotational_transform_per_turn")
    if not isinstance(iota, (int, float)) or not np.isfinite(iota):
        raise IRError(f"{oid}: coordinates need a finite rotational_transform_per_turn, got {iota!r}.")
    for d in "uv":
        p = int(s[f"degree_{d}"])
        a, b = domain(s[f"knots_{d}"], p)
        if s.get(f"form_{d}") != "periodic" or abs(b - a - 1.0) > 1e-12:
            raise IRError(f"{oid}: straight-field-line coordinates need form_{d} 'periodic' with period 1, "
                          f"got {s.get(f'form_{d}')!r} over [{a}, {b}].")


def line_surface(o, by):
    """The on_surface tag of a line, a mirrored line resolved to the mirror of its base line's surface; or None."""
    if "on_surface" in o:
        return o["on_surface"]
    if "mirror_of" not in o:
        return None
    tag = by[o["mirror_of"]].get("on_surface")
    if tag is None:
        return None
    M = np.asarray(o["linear_map"], float)
    hits = [m["id"] for m in by.values() if m.get("mirror_of") == tag["id"]
            and np.array_equal(np.asarray(m["linear_map"], float), M)]
    if len(hits) != 1:
        raise IRError(f"{o['id']}: its base line lies on {tag['id']!r}, but {len(hits)} mirrors of that surface "
                      "use the same linear_map; give the line its own on_surface.")
    return dict(tag, id=hits[0])


def _check_on_surface(oid, tag, by):
    s = by.get(tag.get("id"))
    if s is None or s.get("kind") != "flux_surface":
        raise IRError(f"{oid}: on_surface names {tag.get('id')!r}, which is not a flux_surface.")
    base = by[s["mirror_of"]] if "mirror_of" in s else s
    if "coordinates" not in base:
        raise IRError(f"{oid}: on_surface names {s['id']!r}, which has no coordinates.")
    theta0 = tag.get("theta0")
    if not isinstance(theta0, (int, float)) or not np.isfinite(theta0):
        raise IRError(f"{oid}: on_surface needs a finite theta0, got {theta0!r}.")


def _check_map(oid, M):
    M = np.asarray(M, float)
    if M.shape != (3, 3):
        raise IRError(f"{oid}: linear_map must be 3 x 3, got {M.shape}.")
    if not np.allclose(M.T @ M, np.eye(3), atol=1e-12):
        raise IRError(f"{oid}: linear_map must be orthogonal (a rotation or reflection about the origin).")


def validate(ir):
    """Check the whole IR before anything is written; raise IRError naming the first problem."""
    if not isinstance(ir, dict) or not isinstance(ir.get("objects"), list):
        raise IRError("An IR is a JSON object with an 'objects' list.")
    length = ir.get("units", {}).get("length", "m")
    if length != "m":
        raise IRError(f"IR lengths must be in metres, got {length!r}.")
    ids = [o.get("id") for o in ir["objects"]]
    if None in ids or len(set(ids)) != len(ids):
        raise IRError("Every object needs a unique 'id'.")
    by = dict(zip(ids, ir["objects"]))
    for o in ir["objects"]:
        oid, kind = o["id"], o.get("kind")
        if "mirror_of" in o:
            base = by.get(o["mirror_of"])
            if base is None or "mirror_of" in base:
                raise IRError(f"{oid}: mirror_of must name an object that is not itself a mirror.")
            if base.get("kind") != kind:
                raise IRError(f"{oid}: kind {kind!r} differs from its base {base.get('kind')!r}.")
            _check_map(oid, o["linear_map"])
        elif kind in CURVE_KINDS:
            _check_curve(oid, o["curve"])
        elif kind == "flux_surface":
            _check_surface(oid, o["surface"])
            if "coordinates" in o:
                _check_coordinates(oid, o["surface"], o["coordinates"])
        elif kind == "solid":
            if "recipe" not in o:
                raise IRError(f"{oid}: a solid needs a 'recipe'.")
        else:
            raise IRError(f"{oid}: unknown kind {kind!r}.")
    for o in ir["objects"]:
        if "coordinates" in o and (o.get("kind") != "flux_surface" or "mirror_of" in o):
            raise IRError(f"{o['id']}: coordinates belong on a base flux_surface; mirrors inherit them.")
        if "on_surface" in o and o.get("kind") not in CURVE_KINDS:
            raise IRError(f"{o['id']}: on_surface belongs on a field_line or trajectory.")
        if o.get("kind") in CURVE_KINDS:
            tag = line_surface(o, by)
            if tag is not None:
                _check_on_surface(o["id"], tag, by)
    return ir


def expand_mirrors(ir):
    """The IR with every mirror written out as an explicit copy (points @ M^T); base objects unchanged."""
    validate(ir)
    by = {o["id"]: o for o in ir["objects"]}
    out = []
    for o in ir["objects"]:
        if "mirror_of" not in o:
            out.append(o)
            continue
        b = by[o["mirror_of"]]
        M = np.asarray(o["linear_map"], float)
        if b["kind"] == "solid":
            raise IRError(f"{o['id']}: mirrored solids are not supported; write the recipe.")
        r = copy.deepcopy(b)
        r.update({k: v for k, v in o.items() if k != "mirror_of"})
        for key in ("curve", "surface"):
            if key in b:
                g = dict(b[key], control_points_m=(np.asarray(b[key]["control_points_m"]) @ M.T).tolist())
                if "B_at_breakpoints_T" in g:
                    g["B_at_breakpoints_T"] = (np.asarray(g["B_at_breakpoints_T"]) @ M.T).tolist()
                r[key] = g
        tag = line_surface(o, by)
        if tag is not None:
            r["on_surface"] = tag
        r["expanded_from"] = o["mirror_of"]
        out.append(r)
    return dict(ir, objects=out)


def surface_spline(s, scale=1.0):
    """scipy NdBSpline of an IR surface (control points times `scale`)."""
    from scipy.interpolate import NdBSpline

    return NdBSpline((np.asarray(s["knots_u"], float), np.asarray(s["knots_v"], float)),
                     np.asarray(s["control_points_m"], float) * scale, (int(s["degree_u"]), int(s["degree_v"])))


def curve_spline(c, scale=1.0):
    from scipy.interpolate import BSpline

    return BSpline(np.asarray(c["knots"], float), np.asarray(c["control_points_m"], float) * scale, int(c["degree"]))


def domain(knots, degree):
    k = np.asarray(knots, float)
    return float(k[degree]), float(k[len(k) - degree - 1])
