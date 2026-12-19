"""Guards: geometry IR checks, mirror expansion, STEP write/read-back (periodic closed faces, open patches, B-spline
edges, recipe solids) and the USD layer (point order, forms, knots, mirror references).

Also guards the straight-field-line coordinates: the schema checks, a mirrored line resolved to the mirrored
surface, check_on_surface finding a line u = theta0 + iota v on the torus (and a line shifted off it), and the USD
stripe label theta - iota v on the display mesh against projected face centres.

Assumes: an analytic torus (major 20 mm, minor 5 mm) interpolated by doubly periodic cubic splines stands in for a
flux surface; the checks compare files with the IR, not with the torus.  The pxr read-back runs where pxr imports;
the Blender read-back only with RADIA_BLENDER_EXE configured.
"""
import copy
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest
from scipy.interpolate import make_interp_spline

from radia_mcp.geometry_ir import (IRError, check_on_surface, check_step, expand_mirrors, line_points, validate,
                                   write_step, write_usd)

R0, A0 = 0.02, 0.005
MIRROR = [[1, 0, 0], [0, -1, 0], [0, 0, 1]]
ROT90 = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
IOTA, THETA0 = 0.3, 0.125


def _periodic_surface(nu=16, nv=24):
    """Doubly periodic cubic interpolation of the torus (u round the tube, v round the axis), IR convention."""
    u = np.arange(nu + 1) / nu
    v = np.arange(nv + 1) / nv
    U, V = np.meshgrid(2 * np.pi * u, 2 * np.pi * v, indexing="ij")
    X = np.stack([(R0 + A0 * np.cos(U)) * np.cos(V), (R0 + A0 * np.cos(U)) * np.sin(V), A0 * np.sin(U)], -1)
    su = make_interp_spline(u, X.reshape(nu + 1, -1), k=3, bc_type="periodic")
    cu = su.c.reshape(-1, nv + 1, 3)
    sv = make_interp_spline(v, cu.transpose(1, 0, 2).reshape(nv + 1, -1), k=3, bc_type="periodic")
    C = sv.c.reshape(-1, cu.shape[0], 3).transpose(1, 0, 2)
    return {"type": "bspline_surface", "degree_u": 3, "degree_v": 3, "form_u": "periodic", "form_v": "periodic",
            "knots_u": su.t.tolist(), "knots_v": sv.t.tolist(), "control_points_m": C.tolist()}


def _open_patch():
    """A quarter of a cylinder, clamped in both directions."""
    a = np.linspace(0, np.pi / 2, 7)
    z = np.linspace(0, 0.01, 5)
    A, Z = np.meshgrid(a, z, indexing="ij")
    X = np.stack([0.03 * np.cos(A), 0.03 * np.sin(A), Z], -1)
    s1 = make_interp_spline(a, X.reshape(7, -1), k=3)
    c1 = s1.c.reshape(7, 5, 3)
    s2 = make_interp_spline(z, c1.transpose(1, 0, 2).reshape(5, -1), k=3)
    C = s2.c.reshape(5, 7, 3).transpose(1, 0, 2)
    return {"type": "bspline_surface", "degree_u": 3, "degree_v": 3, "form_u": "open", "form_v": "open",
            "knots_u": s1.t.tolist(), "knots_v": s2.t.tolist(), "control_points_m": C.tolist()}


def _helix_curve():
    """Closed (2, 3) torus knot, clamped cubic, parameter in metres of arc length (approximately)."""
    t = np.linspace(0, 2 * np.pi, 61)
    P = np.stack([(R0 + A0 * np.cos(3 * t)) * np.cos(2 * t), (R0 + A0 * np.cos(3 * t)) * np.sin(2 * t),
                  A0 * np.sin(3 * t)], -1)
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(P, axis=0), axis=1))]
    b = make_interp_spline(s, P, k=3)
    return {"type": "bspline", "degree": 3, "parameter": "arc_length_m", "knots": b.t.tolist(),
            "control_points_m": b.c.tolist(), "breakpoints_m": s.tolist(),
            "B_at_breakpoints_T": (0.1 * np.gradient(P, axis=0)).tolist()}


def _ir():
    surface = _periodic_surface()
    box = {"op": "box", "center_m": [0, 0, -0.03], "size_m": [0.01, 0.02, 0.004]}
    return {"ir": "radia-scene-ir", "version": "0.1", "units": {"length": "m"}, "objects": [
        {"id": "magnet", "kind": "solid", "recipe": box},
        {"id": "pipe", "kind": "solid", "recipe": {"op": "cut", "a": {"op": "cylinder", "base_m": [0.04, 0, 0],
                                                                         "axis": [1, 0, 0], "radius_m": 0.003,
                                                                         "height_m": 0.02},
                                                    "b": {"op": "cylinder", "base_m": [0.04, 0, 0], "axis": [1, 0, 0],
                                                          "radius_m": 0.002, "height_m": 0.02}}},
        {"id": "surface-a", "kind": "flux_surface", "surface": surface,
         "coordinates": {"type": "straight_field_line", "rotational_transform_per_turn": IOTA}},
        {"id": "surface-a_m1", "kind": "flux_surface", "mirror_of": "surface-a", "linear_map": MIRROR},
        {"id": "patch", "kind": "flux_surface", "surface": _open_patch()},
        {"id": "line0", "kind": "field_line", "closed": True, "curve": _helix_curve()},
        {"id": "line0_r", "kind": "field_line", "mirror_of": "line0", "linear_map": ROT90},
        {"id": "line1", "kind": "field_line", "curve": _surface_line(), "on_surface": {"id": "surface-a",
                                                                                     "theta0": THETA0}},
        {"id": "line1_m1", "kind": "field_line", "mirror_of": "line1", "linear_map": MIRROR},
    ]}


def _surface_line(shift_m=0.0, turns=2.0, n=161):
    """The line u = THETA0 + IOTA v on the torus spline, clamped cubic through n points; shift_m moves it along z."""
    S = _periodic_surface()
    v = np.linspace(0, turns, n)
    P = line_points(S, IOTA, THETA0, v) + [0, 0, shift_m]
    b = make_interp_spline(v, P, k=3)
    return {"type": "bspline", "degree": 3, "parameter": "v_turns", "knots": b.t.tolist(),
            "control_points_m": b.c.tolist()}


@pytest.fixture(scope="module")
def ir():
    return validate(_ir())


@pytest.mark.parametrize("edit, message", [
    (lambda o: o[2]["surface"]["knots_u"].pop(), "knots for"),
    (lambda o: o[2]["surface"]["control_points_m"][-1].__setitem__(0, [9, 9, 9]), "do not repeat"),
    (lambda o: o[5]["curve"].__setitem__("rational", True), "rational"),
    (lambda o: o[3].__setitem__("linear_map", [[2, 0, 0], [0, 1, 0], [0, 0, 1]]), "orthogonal"),
    (lambda o: o[3].__setitem__("mirror_of", "line0_r"), "not itself a mirror"),
    (lambda o: o[0].__setitem__("kind", "blob"), "unknown kind"),
    (lambda o: o[1].__setitem__("id", "magnet"), "unique"),
    (lambda o: o[4]["surface"].__setitem__("form_v", "wrapped"), "form_v"),
    (lambda o: o[4].__setitem__("coordinates", o[2]["coordinates"]), "form_u 'periodic' with period 1"),
    (lambda o: o[2]["coordinates"].__setitem__("type", "boozer"), "straight_field_line"),
    (lambda o: o[2]["coordinates"].__setitem__("rotational_transform_per_turn", float("nan")), "finite"),
    (lambda o: o[3].__setitem__("coordinates", o[2]["coordinates"]), "mirrors inherit"),
    (lambda o: o[7]["on_surface"].__setitem__("id", "patch"), "has no coordinates"),
    (lambda o: o[7]["on_surface"].__setitem__("id", "line0"), "not a flux_surface"),
    (lambda o: o[7]["on_surface"].__setitem__("theta0", None), "finite theta0"),
    (lambda o: o[8].__setitem__("linear_map", ROT90), "0 mirrors of that surface"),
    (lambda o: o[0].__setitem__("on_surface", {"id": "surface-a", "theta0": 0.0}), "field_line or trajectory"),
])
def test_validate_rejects(edit, message):
    bad = copy.deepcopy(_ir())
    edit(bad["objects"])
    with pytest.raises(IRError, match=message):
        validate(bad)


def test_expand_mirrors(ir):
    full = {o["id"]: o for o in expand_mirrors(ir)["objects"]}
    base = np.array(full["surface-a"]["surface"]["control_points_m"])
    got = np.array(full["surface-a_m1"]["surface"]["control_points_m"])
    assert np.array_equal(got, base @ np.array(MIRROR).T), "mirror poles are base @ M^T"
    assert full["line0_r"]["expanded_from"] == "line0"
    assert "mirror_of" not in full["line0_r"]
    assert full["line1_m1"]["on_surface"] == {"id": "surface-a_m1", "theta0": THETA0}, full["line1_m1"]["on_surface"]
    assert full["surface-a_m1"]["coordinates"] == full["surface-a"]["coordinates"]


def test_check_on_surface(ir):
    """Both lines (base and mirror) lie on their surfaces with zero phase; a 0.1 mm shift shows as distance."""
    rep = check_on_surface(ir)
    assert set(rep["lines"]) == {"line1", "line1_m1"}, rep["lines"]
    for oid, r in rep["lines"].items():
        assert r["turns"] == pytest.approx(2.0, abs=1e-9), (oid, r)
    assert rep["max_distance_m"] <= 2e-6 and rep["max_phase_m"] <= 2e-6, rep   # cubic fit of the line itself
    bad = copy.deepcopy(_ir())
    bad["objects"][7]["curve"] = _surface_line(shift_m=1e-4)
    off = check_on_surface(validate(bad))["lines"]["line1"]
    assert off["max_distance_m"] > 5e-5, off
    wrong = copy.deepcopy(_ir())
    wrong["objects"][7]["on_surface"]["theta0"] = THETA0 + 0.05
    assert check_on_surface(validate(wrong))["lines"]["line1"]["max_phase_m"] > 1e-3, "theta0 error shows as phase"


def test_step_round_trip(ir, tmp_path):
    pytest.importorskip("build123d")
    write_step(ir, tmp_path / "scene.step")
    rep = check_step(ir, tmp_path / "scene.step")
    rows = {r["id"]: r for r in rep["objects"]}
    assert rep["missing"] == [] and rep["extra"] == [], (rep["missing"], rep["extra"])
    assert rep["all_ok"], [r for r in rep["objects"] if not r["ok"]]
    assert rep["max_value_diff_mm"] <= 1e-9, rep["max_value_diff_mm"]
    for oid in ("surface-a", "surface-a_m1"):
        r = rows[oid]
        assert (r["u_periodic"], r["v_periodic"], r["u_closed"], r["v_closed"]) == (True,) * 4, r
        assert r["edges"] == r["seam_edges"] > 0, r          # a closed face: seams only, no boundary
    assert (rows["patch"]["u_periodic"], rows["patch"]["v_periodic"]) == (False, False), rows["patch"]
    assert rows["patch"]["seam_edges"] == 0, rows["patch"]
    from build123d import import_step
    from nanocct.BRepAdaptor import BRepAdaptor_Curve, BRepAdaptor_Surface
    from radia_mcp.geometry_ir.step import build_shapes

    made = {s.label: s for s in build_shapes(ir)}
    srf = BRepAdaptor_Surface(made["surface-a"].wrapped).BSpline()   # the STEP reader re-detects periodicity,
    assert (srf.IsUPeriodic(), srf.IsVPeriodic()) == (True, True)     # so check the face as written, too
    assert (srf.NbUPoles(), srf.NbVPoles()) == (16, 24), (srf.NbUPoles(), srf.NbVPoles())
    edge = [c for c in import_step(str(tmp_path / "scene.step")).children if c.label == "line0"][0].edges()[0]
    k = ir["objects"][5]["curve"]["knots"]
    ad = BRepAdaptor_Curve(edge.wrapped)
    assert (ad.FirstParameter(), ad.LastParameter()) == pytest.approx((k[3] * 1e3, k[-4] * 1e3), abs=1e-12), \
        "arc-length knots in metres are written in millimetres"
    box = 10 * 20 * 4
    pipe = np.pi * (3 ** 2 - 2 ** 2) * 20
    assert rows["magnet"]["volume_mm3"] == pytest.approx(box, rel=1e-9), rows["magnet"]
    assert rows["pipe"]["volume_mm3"] == pytest.approx(pipe, rel=1e-6), rows["pipe"]


def _usda_doubles(text, prim_path):
    """radia:points_m of the geom under the Xform named by prim_path (Scope/Xform), parsed from the text."""
    scope, name = prim_path.split("/")
    block = text.split(f'def Scope "{scope}"', 1)[1].split(f'def Xform "{name}"', 1)[1]
    m = re.search(r"custom double3\[\] radia:points_m = \[(.*?)\]\n", block)
    return np.array([[float(x) for x in t.split(",")] for t in re.findall(r"\(([^()]*)\)", m.group(1))])


def test_usd_layer_text(ir, tmp_path):
    pytest.importorskip("build123d")                            # solids are tessellated through OCCT
    rep = write_usd(ir, tmp_path / "scene.usda", display=(8, 16))
    text = (tmp_path / "scene.usda").read_text(encoding="utf-8")
    assert rep["ir_sha256"] in text
    C = np.array(ir["objects"][2]["surface"]["control_points_m"])
    got = _usda_doubles(text, "FluxSurfaces/surface_a")
    assert np.array_equal(got, C.transpose(1, 0, 2).reshape(-1, 3)), "NurbsPatch points: u index varies fastest"
    assert text.count('uniform token uForm = "periodic"') == 1 and text.count('uniform token vForm = "open"') == 1
    assert "prepend references = </World/FluxSurfaces/surface_a>" in text
    assert "prepend references = </World/FieldLines/line0>" in text
    assert "matrix4d xformOp:transform = ((0, 1, 0, 0), (-1, 0, 0, 0)" in text, "row-vector convention: M^T"
    assert text.count('def NurbsPatch "geom"') == 2 and text.count('def NurbsCurves "geom"') == 2
    assert text.count('custom string radia:coordinates = "straight_field_line"') == 4    # Xform + geom, base + mirror
    assert 'custom string radia:on_surface = "surface-a_m1"' in text, "mirrored line names the mirrored surface"
    assert f"custom double radia:theta0 = {THETA0!r}" in text
    assert text.count('def Mesh "geom"') == 2 and text.count('def Mesh "display"') == 2


def _usda_list(block, decl):
    m = re.search(re.escape(decl) + r" = \[(.*?)\]", block, re.S)
    return m.group(1)


def test_usd_stripes_follow_label(ir, tmp_path):
    """The stripe label of each display face equals theta - iota v at its centre (within a tenth of a face), found
    independently by projecting
    the face's vertex mean onto the IR surface; colours alternate with floor(label * stripes)."""
    pytest.importorskip("build123d")
    from radia_mcp.geometry_ir.coordinates import SurfaceMap
    from radia_mcp.geometry_ir.usd import STRIPE_COLOURS, STRIPE_MATERIAL

    write_usd(ir, tmp_path / "scene.usda", display=(64, 192), stripes=4)
    text = (tmp_path / "scene.usda").read_text(encoding="utf-8")
    block = text.split('def Xform "surface_a"', 1)[1].split('def Mesh "display"', 1)[1].split("radia:stripes", 1)[0]
    V = np.array([[float(x) for x in s.split(",")] for s in
                  re.findall(r"\(([^()]*)\)", _usda_list(block, "point3f[] points"))])
    idx = np.array([int(x) for x in _usda_list(block, "int[] faceVertexIndices").split(",")]).reshape(-1, 4)
    lab = np.array([float(x) for x in _usda_list(block, "float[] primvars:fieldLineLabel").split(",")])
    col = np.array([[float(x) for x in s.split(",")] for s in
                    re.findall(r"\(([^()]*)\)", _usda_list(block, "color3f[] primvars:displayColor"))])
    assert len(lab) == len(idx) == len(col) == 64 * 192
    uv = SurfaceMap(ir["objects"][2]["surface"]).project(V[idx].mean(axis=1))
    want = (uv[:, 0] - IOTA * uv[:, 1]) % 1.0
    err = np.abs((lab - want + 0.5) % 1.0 - 0.5)
    assert err.max() < 0.1 / 64, f"label vs projected theta - iota v: max {err.max():.3g}"
    even = np.floor(lab * 4).astype(int) % 2 == 0
    assert np.allclose(col[even], STRIPE_COLOURS[0], atol=1e-6) and np.allclose(col[~even], STRIPE_COLOURS[1], atol=1e-6)
    assert text.count("rel material:binding") == 1 and f'def Material "{STRIPE_MATERIAL.rsplit("/", 1)[1]}"' in text
    assert "primvars:fieldLineLabel" not in text.split('def Xform "patch"', 1)[1].split('def Xform', 1)[0],         "a surface without coordinates gets no stripes"
    write_usd(ir, tmp_path / "plain.usda", display=(16, 48), stripes=0)
    assert "fieldLineLabel" not in (tmp_path / "plain.usda").read_text(encoding="utf-8")


def test_usd_read_back_pxr(ir, tmp_path):
    pytest.importorskip("build123d")
    pytest.importorskip("pxr")
    from radia_mcp.geometry_ir import check_usd

    write_usd(ir, tmp_path / "scene.usda", display=(8, 16))
    rep = check_usd(ir, tmp_path / "scene.usda")
    assert rep["all_ok"], rep


@pytest.mark.skipif(not os.environ.get("RADIA_BLENDER_EXE"), reason="optional Blender not configured")
def test_usd_read_back_blender(ir, tmp_path):
    """Blender's bundled pxr opens the layer; check_usd runs there on the same IR."""
    pytest.importorskip("build123d")
    write_usd(ir, tmp_path / "scene.usda", display=(8, 16))
    (tmp_path / "ir.json").write_text(json.dumps(ir), encoding="utf-8")
    pkg = Path(__file__).resolve().parents[1] / "src" / "radia_mcp" / "geometry_ir"
    script = tmp_path / "run.py"
    script.write_text(
        "import importlib.util, json, sys, types\n"
        f"pkg = {str(pkg)!r}\n"
        "sys.modules['geometry_ir'] = types.ModuleType('geometry_ir'); sys.modules['geometry_ir'].__path__ = [pkg]\n"
        "from geometry_ir import usd\n"
        f"ir = json.load(open({str(tmp_path / 'ir.json')!r}))\n"
        f"rep = usd.check_usd(ir, {str(tmp_path / 'scene.usda')!r})\n"
        "print('REPORT ' + json.dumps(rep))\n", encoding="utf-8")
    p = subprocess.run([os.environ["RADIA_BLENDER_EXE"], "-b", "--factory-startup", "-t", "2", "--python",
                        str(script)], capture_output=True, text=True, timeout=300)
    line = [x for x in p.stdout.splitlines() if x.startswith("REPORT ")]
    assert line, p.stdout[-2000:] + p.stderr[-2000:]
    rep = json.loads(line[0][7:])
    assert rep["all_ok"], rep
