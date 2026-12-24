"""IR -> OpenUSD text layer (.usda, metres), and the read-back check (needs ``pxr``, e.g. Blender's Python).

Each object is an Xform ``/World/<Group>/<id>`` holding one geometry prim ``geom``:
UsdGeomNurbsCurves for field lines, UsdGeomNurbsPatch for flux surfaces (uForm/vForm from the IR; USD's periodic
convention equals the IR's: full knots, the first ``order - 1`` points repeated at the end), or a display Mesh for
solids (the exact recipe stays in the IR).  ``points`` are float32 as USD requires; ``radia:points_m`` keeps the
exact doubles.  A flux surface also gets a ``display`` Mesh because renderers do not tessellate NurbsPatch alike.
A mirror is an Xform that references its base prim with the exact linear map as its transform.
Straight-field-line coordinates travel as attributes on both the Xform and ``geom``: a flux surface carries
``radia:coordinates`` and ``radia:rotational_transform_per_turn`` (mirrors repeat their base's), a line on it
``radia:on_surface`` (resolved to the mirror surface for a mirrored line) and ``radia:theta0``.
On such a surface the display Mesh is striped by the field-line label theta - iota v: per face (uniform) the label
in [0, 1) at the face's parameter centre (``primvars:fieldLineLabel``) and two alternating colours, ``stripes`` bands
per revolution of theta (``primvars:displayColor``), shown through one UsdPreviewSurface material that reads
displayColor.  Every field line on the surface runs along one band (label = theta0).
"""

import hashlib
import json
import re

import numpy as np

from .ir import CURVE_KINDS, IRError, domain, line_surface, surface_spline, validate

GROUPS = {"solid": "Solids", "flux_surface": "FluxSurfaces", "field_line": "FieldLines", "trajectory": "Trajectories"}


def _f(x):
    return "%.17g" % x


def _vec(v):
    return "(" + ", ".join(_f(a) for a in v) + ")"


def _arr(vs):
    return "[" + ", ".join(_vec(v) for v in vs) + "]"


def _name(oid):
    n = re.sub(r"[^A-Za-z0-9_]", "_", oid)
    return n if re.match(r"[A-Za-z_]", n) else "_" + n


def semantics(ir):
    """Per object id: the coordinate attributes its prims carry ({} when none)."""
    by = {o["id"]: o for o in ir["objects"]}
    out = {}
    for o in ir["objects"]:
        base = by[o["mirror_of"]] if "mirror_of" in o else o
        a = {}
        if o["kind"] == "flux_surface" and "coordinates" in base:
            c = base["coordinates"]
            a = {"radia:coordinates": c["type"],
                 "radia:rotational_transform_per_turn": float(c["rotational_transform_per_turn"])}
        elif o["kind"] in CURVE_KINDS:
            tag = line_surface(o, by)
            if tag is not None:
                a = {"radia:on_surface": tag["id"], "radia:theta0": float(tag["theta0"])}
        out[o["id"]] = a
    return out


def _tag(o, ind, sem=None):
    s = [f'{ind}custom string radia:ir_id = "{o["id"]}"', f'{ind}custom string radia:kind = "{o["kind"]}"']
    if "role" in o:
        s.append(f'{ind}custom string radia:role = "{o["role"]}"')
    for k, v in (sem or {}).items():
        s.append(f'{ind}custom double {k} = {_f(v)}' if isinstance(v, float) else f'{ind}custom string {k} = "{v}"')
    return s


def _colour(bmag):
    u = np.clip((np.log10(np.maximum(bmag, 1e-12)) + 3) / 3, 0, 1)        # 1 mT .. 1 T, colour only
    return np.column_stack([u, 0.25 + 0.5 * (1 - abs(2 * u - 1)), 1 - u])


def _curve(o, width, sem=None):
    c = o["curve"]
    P = np.asarray(c["control_points_m"], float)
    k = np.asarray(c["knots"], float)
    p = int(c["degree"])
    t0, t1 = domain(k, p)
    L = ['def NurbsCurves "geom"', "{", f"    int[] curveVertexCounts = [{len(P)}]",
         f"    point3f[] points = {_arr(P)}", f"    custom double3[] radia:points_m = {_arr(P)}",
         f"    int[] order = [{p + 1}]", f'    double[] knots = [{", ".join(_f(x) for x in k)}]',
         f"    double2[] ranges = [({_f(t0)}, {_f(t1)})]",
         f"    float[] widths = [{width}] (", '        interpolation = "constant"', "    )"]
    if "B_at_breakpoints_T" in c and "breakpoints_m" in c:
        greville = np.array([k[i + 1:i + p + 1].mean() for i in range(len(P))])
        bm = np.interp(greville, c["breakpoints_m"], np.linalg.norm(np.asarray(c["B_at_breakpoints_T"]), axis=1))
        L += [f'    float[] primvars:Bmag = [{", ".join("%.6g" % b for b in bm)}] (',
              '        interpolation = "vertex"', "    )",
              f"    color3f[] primvars:displayColor = {_arr(_colour(bm))} (", '        interpolation = "vertex"', "    )"]
    return L + _tag(o, "    ", sem) + ["}"]


def _patch(o, display, sem=None, stripes=0):
    s = o["surface"]
    C = np.asarray(s["control_points_m"], float)
    nu, nv = C.shape[:2]
    du, dv = int(s["degree_u"]), int(s["degree_v"])
    pts = C.transpose(1, 0, 2).reshape(-1, 3)            # USD: u index varies fastest
    (u0, u1), (v0, v1) = domain(s["knots_u"], du), domain(s["knots_v"], dv)
    L = ['def NurbsPatch "geom"', "{", f"    int uVertexCount = {nu}", f"    int vVertexCount = {nv}",
         f"    int uOrder = {du + 1}", f"    int vOrder = {dv + 1}",
         f'    double[] uKnots = [{", ".join(_f(x) for x in s["knots_u"])}]',
         f'    double[] vKnots = [{", ".join(_f(x) for x in s["knots_v"])}]',
         f"    double2 uRange = ({_f(u0)}, {_f(u1)})", f"    double2 vRange = ({_f(v0)}, {_f(v1)})",
         f'    uniform token uForm = "{s.get("form_u", "open")}"', f'    uniform token vForm = "{s.get("form_v", "open")}"',
         f"    point3f[] points = {_arr(pts)}", f"    custom double3[] radia:points_m = {_arr(pts)}"]
    L += _tag(o, "    ", sem) + ["}"]
    if display:
        mu, mv = display
        wu, wv = s.get("form_u", "open") != "open", s.get("form_v", "open") != "open"
        uu = u0 + (u1 - u0) * (np.arange(mu) / mu if wu else np.linspace(0, 1, mu))
        vv = v0 + (v1 - v0) * (np.arange(mv) / mv if wv else np.linspace(0, 1, mv))
        V = surface_spline(s)(np.stack(np.meshgrid(uu, vv, indexing="ij"), -1).reshape(-1, 2))
        iu = range(mu if wu else mu - 1)
        jv = range(mv if wv else mv - 1)
        q = [(i * mv + j, ((i + 1) % mu) * mv + j, ((i + 1) % mu) * mv + (j + 1) % mv, i * mv + (j + 1) % mv)
             for i in iu for j in jv]
        iota = (sem or {}).get("radia:rotational_transform_per_turn")
        striped = bool(stripes) and iota is not None
        L += ['def Mesh "display"' + (' (\n    prepend apiSchemas = ["MaterialBindingAPI"]\n)' if striped else ""), "{",
              f"    point3f[] points = {_arr(V)}",
              f'    int[] faceVertexCounts = [{", ".join("4" for _ in q)}]',
              f'    int[] faceVertexIndices = [{", ".join(str(a) for t in q for a in t)}]',
              '    uniform token subdivisionScheme = "none"', "    uniform bool doubleSided = true",
              f'    custom string radia:display_of = "{o["id"]}"']
        if striped:
            lab = stripe_labels(uu, vv, iu, jv, mu, mv, (u1 - u0), (v1 - v0), u0, v0, iota)
            col = np.where((np.floor(lab * stripes).astype(int) % 2)[:, None] == 0, STRIPE_COLOURS[0], STRIPE_COLOURS[1])
            L += [f'    float[] primvars:fieldLineLabel = [{", ".join("%.9g" % x for x in lab)}] (',
                  '        interpolation = "uniform"', "    )",
                  f"    color3f[] primvars:displayColor = {_arr(col)} (", '        interpolation = "uniform"', "    )",
                  f"    custom int radia:stripes = {int(stripes)}",
                  f"    rel material:binding = <{STRIPE_MATERIAL}>"]
        L += ["}"]
    return L


STRIPE_MATERIAL = "/World/Looks/FluxSurfaceStripes"
STRIPE_COLOURS = ((0.93, 0.62, 0.18), (0.22, 0.42, 0.78))


def stripe_labels(uu, vv, iu, jv, mu, mv, du_span, dv_span, u0, v0, iota):
    """Label theta - iota v (mod 1) at each display face's parameter centre, faces in the Mesh's order.

    theta and v count revolutions from the knot-domain start; one display step is span / count."""
    hu, hv = du_span / mu, dv_span / mv
    U = np.array([(uu[i] - u0 + 0.5 * hu) / du_span for i in iu for _ in jv])
    W = np.array([(vv[j] - v0 + 0.5 * hv) / dv_span for _ in iu for j in jv])
    return (U - iota * W) % 1.0


def _looks():
    m = STRIPE_MATERIAL.rsplit("/", 1)[1]
    return ['    def Scope "Looks"', "    {", f'        def Material "{m}"', "        {",
            f"            token outputs:surface.connect = <{STRIPE_MATERIAL}/Surface.outputs:surface>",
            '            def Shader "Surface"', "            {", '                uniform token info:id = "UsdPreviewSurface"',
            f"                color3f inputs:diffuseColor.connect = <{STRIPE_MATERIAL}/Colour.outputs:result>",
            "                float inputs:roughness = 0.6", "                token outputs:surface", "            }",
            '            def Shader "Colour"', "            {", '                uniform token info:id = "UsdPrimvarReader_float3"',
            '                string inputs:varname = "displayColor"', "                float3 outputs:result", "            }",
            "        }", "    }"]


def _solid_mesh(o, tolerance_mm):
    from .step import MM, _solid

    v, t = _solid(o["recipe"]).tessellate(tolerance_mm)
    V = np.array([[p.X, p.Y, p.Z] for p in v]) / MM
    L = ['def Mesh "geom"', "{", f"    point3f[] points = {_arr(V)}",
         f'    int[] faceVertexCounts = [{", ".join("3" for _ in t)}]',
         f'    int[] faceVertexIndices = [{", ".join(str(int(i)) for tri in t for i in tri)}]',
         '    uniform token subdivisionScheme = "none"',
         '    custom string radia:geometry = "display tessellation; the exact recipe is in the IR"']
    return L + _tag(o, "    ") + ["}"]


def _matrix(M):
    """USD row-vector convention p' = p X: the 3 x 3 block is M^T."""
    X = np.eye(4)
    X[:3, :3] = np.asarray(M, float).T
    return "(" + ", ".join("(" + ", ".join(_f(a) for a in r) + ")" for r in X) + ")"


def ir_sha256(ir):
    return hashlib.sha256(json.dumps(ir, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def write_usd(ir, path, display=(128, 512), curve_width_m=3e-4, solid_tolerance_mm=0.01, stripes=16):
    """Write the IR as a .usda layer. ``display`` = (nu, nv) samples of each flux surface's display mesh or None;
    ``stripes`` = label bands per revolution on surfaces with coordinates (0: no stripes)."""
    validate(ir)
    by = {o["id"]: o for o in ir["objects"]}
    names = {}
    for o in ir["objects"]:
        n = _name(o["id"])
        if n in names.values():
            raise IRError(f"{o['id']}: its USD prim name {n!r} collides with another object's.")
        names[o["id"]] = n
    h = ir_sha256(ir)
    sem = semantics(ir)
    out = ["#usda 1.0", "(", '    defaultPrim = "World"', "    metersPerUnit = 1", '    upAxis = "Z"',
           "    customLayerData = {", f'        string radia_ir = "{ir.get("ir", "")} {ir.get("version", "")}"',
           f'        string radia_ir_sha256 = "{h}"', "    }", ")", "", 'def Xform "World"', "{"]

    def body(o):
        if o["kind"] in CURVE_KINDS:
            return _curve(o, curve_width_m, sem[o["id"]])
        if o["kind"] == "flux_surface":
            return _patch(o, display, sem[o["id"]], stripes)
        return _solid_mesh(o, solid_tolerance_mm)

    for kind, group in GROUPS.items():
        members = [o for o in ir["objects"] if o["kind"] == kind]
        if not members:
            continue
        out += [f'    def Scope "{group}"', "    {"]
        for o in members:
            n = names[o["id"]]
            if "mirror_of" not in o:
                out += [f'        def Xform "{n}"', "        {"]
                out += _tag(o, "            ", sem[o["id"]]) + ["            " + x for x in body(o)] + ["        }"]
            else:
                b = by[o["mirror_of"]]
                if b["kind"] == "solid":
                    raise IRError(f"{o['id']}: mirrored solids are not supported; write the recipe.")
                out += [f'        def Xform "{n}" (', f"            prepend references = </World/{group}/{names[b['id']]}>",
                        "        )", "        {", f"            matrix4d xformOp:transform = {_matrix(o['linear_map'])}",
                        '            uniform token[] xformOpOrder = ["xformOp:transform"]']
                out += _tag(o, "            ", sem[o["id"]]) + [f'            custom string radia:mirror_of = "{b["id"]}"',
                                                  '            over "geom"', "            {"]
                out += _tag(o, "                ", sem[o["id"]]) + ["            }", "        }"]
        out += ["    }"]
    if stripes and display and any("radia:rotational_transform_per_turn" in a for a in sem.values()):
        out += _looks()
    out += ["}", ""]
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(out))
    return {"path": str(path), "objects": len(ir["objects"]), "ir_sha256": h}


def check_usd(ir, path):
    """Open the layer with pxr and compare it with the IR: exact doubles in world space (E1, up to the rounding of
    the mirror transform, 4 eps |x|), float32 points
    within 2^-24 relative of them (E2), knots, orders and forms exact, mirror transforms exact."""
    from pxr import Usd, UsdGeom

    from .._usd import _open_stage
    from .ir import expand_mirrors

    full = {o["id"]: o for o in expand_mirrors(ir)["objects"]}
    sem = semantics(ir)
    maps = {o["id"]: np.asarray(o["linear_map"], float) for o in ir["objects"] if "mirror_of" in o}

    st = _open_stage(path)
    t = Usd.TimeCode.Default()

    def world(prim):
        X = np.array(UsdGeom.Xformable(prim).ComputeLocalToWorldTransform(t))
        return X[:3, :3], X[3, :3]

    rep = {"E1_max_diff_m": 0.0, "E2_float_over_2^-24": 0.0, "knot_diff": 0.0, "mirror_map_diff": 0.0,
           "form_mismatch": [], "order_mismatch": [], "semantics_mismatch": [], "seen": set(),
           "layer_ir_sha256_ok": st.GetRootLayer().customLayerData.get("radia_ir_sha256") == ir_sha256(ir)}
    for prim in st.Traverse():
        a = prim.GetAttribute("radia:ir_id")
        oid = a.Get() if a else None
        if prim.GetName() != "geom" or oid not in full:
            if prim.GetTypeName() == "Xform" and oid in maps:
                R, d = world(prim)
                rep["mirror_map_diff"] = max(rep["mirror_map_diff"], float(np.abs(R - maps[oid].T).max()),
                                             float(np.abs(d).max()))
            continue
        o = full[oid]
        exact = prim.GetAttribute("radia:points_m")
        if not exact or exact.Get() is None:
            continue
        rep["seen"].add(oid)
        for k, want in sem[oid].items():
            got = prim.GetAttribute(k).Get() if prim.GetAttribute(k) else None
            if got != want:
                rep["semantics_mismatch"].append(f"{oid}:{k}")
        Pd = np.array(exact.Get(), float)
        Pf = np.array(prim.GetAttribute("points").Get(), float)
        R, d = world(prim)
        W = Pd @ R + d
        if prim.IsA(UsdGeom.NurbsCurves):
            c = o["curve"]
            ref = np.asarray(c["control_points_m"], float)
            rep["knot_diff"] = max(rep["knot_diff"], float(np.abs(np.array(prim.GetAttribute("knots").Get())
                                                                   - np.asarray(c["knots"])).max()))
            if list(prim.GetAttribute("order").Get()) != [int(c["degree"]) + 1]:
                rep["order_mismatch"].append(oid)
        else:
            s = o["surface"]
            C = np.asarray(s["control_points_m"], float)
            ref = C.transpose(1, 0, 2).reshape(-1, 3)
            for d_ in "uv":
                kd = np.array(prim.GetAttribute(f"{d_}Knots").Get()) - np.asarray(s[f"knots_{d_}"])
                rep["knot_diff"] = max(rep["knot_diff"], float(np.abs(kd).max()))
                if prim.GetAttribute(f"{d_}Form").Get() != s.get(f"form_{d_}", "open"):
                    rep["form_mismatch"].append(f"{oid}:{d_}")
                if prim.GetAttribute(f"{d_}Order").Get() != int(s[f"degree_{d_}"]) + 1:
                    rep["order_mismatch"].append(f"{oid}:{d_}")
        rep["E1_max_diff_m"] = max(rep["E1_max_diff_m"], float(np.abs(W - ref).max()))
        rep["E1_limit_m"] = max(rep.get("E1_limit_m", 0.0), 4 * np.finfo(float).eps * float(np.abs(ref).max()))
        rep["E2_float_over_2^-24"] = max(rep["E2_float_over_2^-24"],
                                         float((np.abs(Pf - Pd) / np.maximum(np.abs(Pd), 1e-300)).max()) * 2 ** 24)
    want = {k for k, o in full.items() if o["kind"] != "solid"}
    rep["missing"] = sorted(want - rep["seen"])
    rep["seen"] = len(rep["seen"])
    rep["all_ok"] = bool(rep["E1_max_diff_m"] <= rep.get("E1_limit_m", 0.0) and rep["E2_float_over_2^-24"] <= 1.0 and rep["knot_diff"] == 0.0
                         and rep["mirror_map_diff"] <= 1e-15 and not rep["form_mismatch"] and not rep["order_mismatch"]
                         and not rep["semantics_mismatch"]
                         and not rep["missing"] and rep["layer_ir_sha256_ok"])
    return rep
