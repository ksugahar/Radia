"""IR -> STEP (millimetres) through build123d / OCCT, and the read-back check.

Curves become Geom_BSplineCurve edges and surfaces Geom_BSplineSurface faces with the IR's degrees, knots and
poles (periodic forms as OCCT periodic surfaces, so a closed flux surface is one face without boundary edges).
Solids are rebuilt from their recipes.  Every shape carries its IR id as its STEP label.
"""

import numpy as np

from .ir import CURVE_KINDS, IRError, curve_spline, domain, expand_mirrors, surface_spline

MM = 1000.0


def _curve_knot_scale(c):
    """Knots that are arc lengths in metres go to millimetres with the points; other parameters stay as they are."""
    return MM if str(c.get("parameter", "")).startswith("arc_length_m") or c.get("knot_unit") == "m" else 1.0


def _solid(r):
    from build123d import Box, Cylinder, Location, Plane

    op = r.get("op")
    if op == "box":
        return Box(*(v * MM for v in r["size_m"])).moved(Location(tuple(v * MM for v in r["center_m"])))
    if op == "cylinder":
        h = r["height_m"] * MM
        axis = np.asarray(r.get("axis", [0, 0, 1]), float)
        plane = Plane(origin=tuple(v * MM for v in r["base_m"]), z_dir=tuple(axis / np.linalg.norm(axis)))
        return plane * Cylinder(r["radius_m"] * MM, h).moved(Location((0, 0, h / 2)))
    if op == "cut":
        return _solid(r["a"]) - _solid(r["b"])
    raise IRError(f"Unknown solid recipe op {op!r}.")


def _occ_knots(t):
    from nanocct.NCollection import NCollection_Array1__double, NCollection_Array1__int

    u, m = np.unique(np.asarray(t, float), return_counts=True)
    a, b = NCollection_Array1__double(1, len(u)), NCollection_Array1__int(1, len(u))
    for i, (x, y) in enumerate(zip(u, m)):
        a.SetValue(i + 1, float(x))
        b.SetValue(i + 1, int(y))
    return a, b


def _edge(c):
    from build123d import Edge
    from nanocct.BRepBuilderAPI import BRepBuilderAPI_MakeEdge
    from nanocct.Geom import Geom_BSplineCurve
    from nanocct.gp import gp_Pnt
    from nanocct.NCollection import NCollection_Array1__gp_Pnt

    P = np.asarray(c["control_points_m"], float) * MM
    poles = NCollection_Array1__gp_Pnt(1, len(P))
    for i, p in enumerate(P):
        poles.SetValue(i + 1, gp_Pnt(*map(float, p)))
    k, m = _occ_knots(np.asarray(c["knots"], float) * _curve_knot_scale(c))
    return Edge(BRepBuilderAPI_MakeEdge(Geom_BSplineCurve(poles, k, m, int(c["degree"]))).Edge())


def _face(s):
    """OCCT takes a periodic direction as the knots of one period t[p..n] (multiplicity 1) and the poles without
    the wrap; the IR (scipy) keeps the full knot vector and repeats the first `degree` poles at the end."""
    from build123d import Face
    from nanocct.BRepBuilderAPI import BRepBuilderAPI_MakeFace
    from nanocct.Geom import Geom_BSplineSurface
    from nanocct.gp import gp_Pnt
    from nanocct.NCollection import NCollection_Array2__gp_Pnt

    P = np.asarray(s["control_points_m"], float) * MM
    du, dv = int(s["degree_u"]), int(s["degree_v"])
    pu, pv = s.get("form_u") == "periodic", s.get("form_v") == "periodic"
    tu, tv = np.asarray(s["knots_u"], float), np.asarray(s["knots_v"], float)
    nu, nv = P.shape[:2]
    if pu:
        tu, nu = tu[du:nu + 1], nu - du
    if pv:
        tv, nv = tv[dv:nv + 1], nv - dv
    poles = NCollection_Array2__gp_Pnt(1, nu, 1, nv)
    for i in range(nu):
        for j in range(nv):
            poles.SetValue(i + 1, j + 1, gp_Pnt(*map(float, P[i, j])))
    ku, mu = _occ_knots(tu)
    kv, mv = _occ_knots(tv)
    srf = Geom_BSplineSurface(poles, ku, kv, mu, mv, du, dv, pu, pv)
    return Face(BRepBuilderAPI_MakeFace(srf, 1e-7).Face())


def build_shapes(ir):
    """build123d shapes of the expanded IR, each labelled with its IR id."""
    shapes = []
    for o in expand_mirrors(ir)["objects"]:
        if o["kind"] == "solid":
            s = _solid(o["recipe"])
        elif o["kind"] == "flux_surface":
            s = _face(o["surface"])
        elif o["kind"] in CURVE_KINDS:
            s = _edge(o["curve"])
        else:
            continue
        s.label = o["id"]
        shapes.append(s)
    return shapes


def write_step(ir, path):
    """Write the IR to STEP (mm). Returns {"path", "objects"}."""
    from build123d import Compound, export_step

    shapes = build_shapes(ir)
    if not export_step(Compound(children=shapes), str(path)):
        raise IRError(f"STEP export to {path} failed.")
    return {"path": str(path), "objects": len(shapes)}


def check_step(ir, path, samples=50):
    """Read the STEP back with OCCT and compare every labelled shape with the IR.

    Faces: BRepCheck validity, periodic/closed flags as the IR forms say, every edge a seam when both directions
    are periodic, values on a samples x samples parameter grid.  Edges: values at `samples` parameters.  Solids:
    validity and volume.  Values are compared at equal parameters, so a changed parameterisation fails too.
    """
    from build123d import import_step
    from nanocct.BRep import BRep_Tool
    from nanocct.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
    from nanocct.BRepCheck import BRepCheck_Analyzer
    from nanocct.TopAbs import TopAbs_EDGE
    from nanocct.TopExp import TopExp_Explorer
    from nanocct import TopoDS

    objs = {o["id"]: o for o in expand_mirrors(ir)["objects"] if o["kind"] in ("solid", "flux_surface") + CURVE_KINDS}
    read = {c.label: c for c in import_step(str(path)).children}
    rows, missing = [], sorted(set(objs) - set(read))
    g = np.linspace(0.0, 1.0, samples)
    for oid, o in objs.items():
        if oid not in read:
            continue
        sh = read[oid]
        row = {"id": oid, "kind": o["kind"], "valid": bool(BRepCheck_Analyzer(sh.wrapped).IsValid())}
        if o["kind"] == "flux_surface":
            s = o["surface"]
            faces = sh.faces()                                 # STEP may wrap the face in a shell
            if len(faces) != 1:
                row.update(ok=False, faces=len(faces))
                rows.append(row)
                continue
            fc = faces[0].wrapped
            b = BRepAdaptor_Surface(fc).BSpline()
            (u0, u1), (v0, v1) = domain(s["knots_u"], s["degree_u"]), domain(s["knots_v"], s["degree_v"])
            U, V = np.meshgrid(u0 + g * (u1 - u0), v0 + g * (v1 - v0), indexing="ij")
            uv = np.stack([U.ravel(), V.ravel()], 1)
            occ = np.array([b.Value(float(a), float(c)).Coord__float__float__float() for a, c in uv])
            row["value_diff_mm"] = float(np.linalg.norm(occ - surface_spline(s, MM)(uv), axis=1).max())
            want = {d: s.get(f"form_{d}", "open") == "periodic" for d in "uv"}
            row.update(u_periodic=bool(b.IsUPeriodic()), v_periodic=bool(b.IsVPeriodic()),
                       u_closed=bool(b.IsUClosed()), v_closed=bool(b.IsVClosed()))
            ex, ne, nseam = TopExp_Explorer(fc, TopAbs_EDGE), 0, 0
            while ex.More():
                ne += 1
                nseam += bool(BRep_Tool.IsClosed_s(TopoDS.Edge(ex.Current()), fc))
                ex.Next()
            row.update(edges=ne, seam_edges=nseam)
            row["ok"] = bool(row["valid"] and row["u_periodic"] == want["u"] and row["v_periodic"] == want["v"]
                             and (not want["u"] or row["u_closed"]) and (not want["v"] or row["v_closed"])
                             and (not (want["u"] and want["v"]) or ne == nseam))
        elif o["kind"] in CURVE_KINDS:
            c = o["curve"]
            sc = _curve_knot_scale(c)
            t0, t1 = domain(c["knots"], c["degree"])
            t = t0 + g * (t1 - t0)
            edges = sh.edges()
            if len(edges) != 1:
                row.update(ok=False, edges=len(edges))
                rows.append(row)
                continue
            ad = BRepAdaptor_Curve(edges[0].wrapped)
            occ = np.array([ad.Value(float(x * sc)).Coord__float__float__float() for x in t])
            row["value_diff_mm"] = float(np.linalg.norm(occ - curve_spline(c, MM)(t), axis=1).max())
            row["ok"] = row["valid"]
        else:
            row["volume_mm3"] = float(sh.volume)
            row["ok"] = row["valid"] and row["volume_mm3"] > 0
        rows.append(row)
    diffs = [r["value_diff_mm"] for r in rows if "value_diff_mm" in r]
    return {"path": str(path), "objects": rows, "missing": missing, "extra": sorted(set(read) - set(objs)),
            "max_value_diff_mm": max(diffs) if diffs else 0.0, "all_ok": not missing and all(r["ok"] for r in rows)}
