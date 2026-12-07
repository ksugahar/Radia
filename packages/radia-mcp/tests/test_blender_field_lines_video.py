"""Guards: blender_field_lines_video manifest and dataset checks, fixed colour scales, frame and edit readback.

Assumes: circles B = (-y, x, 0) / r^2 are exact lines and a surface value is a closed form, so
expected colours are known without the tracer.  The live clip runs only with RADIA_BLENDER_EXE.
"""
import copy
import json
import os
from pathlib import Path

import numpy as np
import pytest

from radia_mcp.blender import field_lines as fl
from radia_mcp.blender import field_lines_video as fv

h5py = pytest.importorskip("h5py")
live = pytest.mark.skipif(not os.environ.get("RADIA_BLENDER_EXE"), reason="optional Blender not configured")
SPEC = {"samples": 1, "threads": 2, "resolution": [160, 90]}


def _frame(path, k=0, field="points/B_T", values=None, rgb=(0.9, 0.1, 0.1)):
    """One closed circle (24 points) turned by k * 10 degrees, a coloured body and a surface map."""
    a = np.arange(24) * 2 * np.pi / 24 + np.deg2rad(10 * k)
    xyz = np.column_stack([0.1 * np.cos(a), 0.1 * np.sin(a), np.full(24, 0.001)])
    b = np.column_stack([-xyz[:, 1], xyz[:, 0], 0 * a]) / 0.01
    sv = np.array([[-.2, -.2, -.05], [.2, -.2, -.05], [.2, .2, -.05], [-.2, .2, -.05]])
    with h5py.File(path, "w") as f:
        f.attrs["schema"] = fl.SCHEMA
        f["lines/offset"], f["lines/closed"], f["lines/seed_index"] = [0, 24], [1], [0]
        f["lines/end"] = np.array(["closed"], dtype=h5py.string_dtype())
        f["points/xyz_m"], f[field] = xyz, b
        g = f.create_group("bodies/magnet")
        g["vertices_m"], g["triangles"] = [[0, 0, 0], [.02, 0, 0], [0, .02, 0]], [[0, 1, 2]]
        g.attrs["rgb"] = rgb
        s = f.create_group("surfaces/plate")
        s["vertices_m"], s["triangles"] = sv, [[0, 1, 2], [0, 2, 3]]
        s["values"] = np.array([0.0, 1.0, 2.0, 4.0]) * (k + 1) if values is None else values
        s.attrs["unit"], s.attrs["quantity"] = "A/m^2", "abs J"
    return path


VIEW = {"location_m": [0.3, -0.5, 0.4], "target_m": [0, 0, 0], "up": [0, 0, 1], "lens_mm": 35}
PATH = [{"frame": 0, **VIEW}, {"frame": 2, "location_m": [0.0, -0.2, 0.05], "target_m": [0, 0, 0.01],
                               "up": [0, 0, 1], "lens_mm": 50}]


def _manifest(tmp, n=3, text=None, camera=VIEW, **frame_kw):
    frames = [_frame(tmp / f"f{k}.h5", k, **frame_kw).name for k in range(n)]
    m = {"schema": fv.MANIFEST_SCHEMA, "fps": 30, "frames": frames, "camera": camera,
         "text": text if text is not None else [{"name": "title", "body": "Circles", "x": 0.05, "y": 0.9, "size": 0.05}]}
    p = tmp / "clip.json"
    p.write_text(json.dumps(m), encoding="utf-8")
    return p


@pytest.mark.parametrize("make,message", [
    (lambda t: _manifest(t).unlink() or t / "clip.json", "No such file"),
    (lambda t: (_manifest(t), (t / "f1.h5").unlink(), t / "clip.json")[2], "missing frame"),
    (lambda t: _manifest(t, field="points/E_V_per_m") and _two_fields(t), "exactly one"),
    (lambda t: _manifest(t, values=np.array([0.0, -1.0, 2.0, 4.0])), "values"),
    (lambda t: _manifest(t, rgb=(1.5, 0, 0)), "rgb"),
    (lambda t: _manifest(t, text=[{"name": "a", "body": "x", "x": .1, "y": .1, "size": .05, "end": 3}]), "outside"),
    (lambda t: _manifest(t, camera=PATH[:1]), "at least two"),
    (lambda t: _manifest(t, camera=[PATH[0], {**PATH[1], "frame": 1}]), "from 0 to 2"),
    (lambda t: _manifest(t, camera=[PATH[0], {**PATH[0], "frame": 0}, PATH[1]]), "increasing"),
    (lambda t: _manifest(t, camera=[PATH[0], {**PATH[1], "lens_mm": 0}]), "keyframe 2 lens_mm"),
    (lambda t: _manifest(t, camera={**VIEW, "frame": 0}), "exactly"),
])
def test_bad_input_fails_before_blender_starts(tmp_path, monkeypatch, make, message):
    monkeypatch.setattr(fv, "resolve_worker", lambda: pytest.fail("worker was started"))
    with pytest.raises((ValueError, OSError), match=message):
        fv.field_lines_video(make(tmp_path), tmp_path / "out", SPEC)


def _two_fields(t):
    with h5py.File(t / "f0.h5", "a") as f:
        f["points/B_T"] = f["points/E_V_per_m"][()]
    return t / "clip.json"


@pytest.mark.parametrize("spec", [{"nonsense": 1}, {"workers": 7}, {"threads": 16}, {"color_scale": "sqrt"},
                                  {"field_scale": [2.0, 1.0]}, {"surface_colormap": "jet"}])
def test_bad_spec_fails_before_blender_starts(tmp_path, monkeypatch, spec):
    monkeypatch.setattr(fv, "resolve_worker", lambda: pytest.fail("worker was started"))
    with pytest.raises(ValueError):
        fv.field_lines_video(_manifest(tmp_path), tmp_path / "out", {**SPEC, **spec})


def test_fixed_scales_and_colour_positions_follow_the_closed_form(tmp_path):
    datas = [fl.load_dataset(tmp_path / f"f{k}.h5") for k in range(3) if _frame(tmp_path / f"f{k}.h5", k)]
    s = fv._spec({**SPEC, "log_decades": 2.0})
    (lo, hi), surf = fv.scales(datas, s)
    assert (lo, hi) == pytest.approx((0.1, 10.0), rel=1e-12)          # abs B = 1 / r = 10 everywhere
    assert surf["plate"] == (0.0, 12.0)                               # 4 * (k + 1), k = 2
    v = np.array([0.1, 1.0, 10.0, 100.0, 0.01])
    assert np.allclose(fl.color_fraction(v, "log", 0.1, 10.0), [0.0, 0.5, 1.0, 1.0, 0.0], atol=1e-15)
    assert np.allclose(fl.color_fraction(v, "linear", 0.0, 10.0), [0.01, 0.1, 1.0, 1.0, 0.001], atol=1e-15)
    for t in (0.0, 0.37, 0.5, 1.0):
        assert np.array_equal(fl.table_colors([t], "inferno")[0],
                              np.asarray(fl.COLORMAPS["inferno"][min(int(t * 256), 255)]))


def _faithful(d, s, scale, t_line, t_surf):
    n = len(d["xyz"])
    return {"schema": fl.SCHEMA, "colormap": s["colormap"], "scale_max": scale, "hidden": [],
            "view_transform": "Standard", "color_attribute": "line_color", "ring_row": list(range(n)),
            "ring_centre": d["xyz"].tolist(), "ring_rmin": [s["tube_radius_m"]] * n,
            "ring_rmax": [s["tube_radius_m"]] * n,
            "ring_color": [[c, c] for c in fl.table_colors(t_line, s["colormap"]).tolist()],
            "links": [[a, b, s["tube_sides"]] for a, b in sorted([*[(i, i + 1) for i in range(23)], (0, 23)])],
            "B": d["B"].ravel().tolist(), "closed": [True], "offset": [0, 24],
            "bodies": {"magnet": {"vertices": d["bodies"]["magnet"][0].tolist(), "triangles": [[0, 1, 2]],
                                  "rgb": [0.9, 0.1, 0.1], "alpha": 1.0}},
            "surfaces": {"plate": {"vertices": d["surfaces"]["plate"]["vertices"].tolist(),
                                   "triangles": [[0, 1, 2], [0, 2, 3]],
                                   "color": fl.table_colors(t_surf, s["surface_colormap"]).tolist()}}}


def test_frame_compare_accepts_faithful_and_rejects_altered_readback(tmp_path):
    d = fl.load_dataset(_frame(tmp_path / "f.h5"))
    s = {**fv._spec(SPEC), "tube_radius_m": 1e-3}
    t_line = fl.color_fraction(np.linalg.norm(d["B"], axis=1), "log", 0.01, 10.0)
    t_surf = fl.color_fraction(d["surfaces"]["plate"]["values"], "linear", 0.0, 4.0)
    good = _faithful(d, s, 10.0, t_line, t_surf)
    kw = dict(color_t=t_line, surface_t={"plate": t_surf})
    res = fl.compare(d, good, s, 10.0, **kw)
    assert res["passed"], res["failures"]
    for mutate, needle in (
            (lambda b: b["surfaces"]["plate"]["color"][2].__setitem__(0, 0.0), "surface 'plate' color"),
            (lambda b: b["surfaces"]["plate"]["vertices"][1].__setitem__(2, 0.3), "surface 'plate' geometry"),
            (lambda b: b["surfaces"].pop("plate"), "surface names"),
            (lambda b: b["bodies"]["magnet"].__setitem__("rgb", [0.1, 0.1, 0.9]), "body 'magnet' rgb"),
            (lambda b: b["ring_color"][5][0].__setitem__(1, 0.0), "tube color")):
        bad = copy.deepcopy(good)
        mutate(bad)
        res = fl.compare(d, bad, s, 10.0, **kw)
        assert not res["passed"] and any(needle in f for f in res["failures"]), (needle, res["failures"])


def test_edit_compare_accepts_faithful_and_rejects_altered_edit(tmp_path):
    man = fv.load_manifest(_manifest(tmp_path))
    t = man["text"][0]
    good = {"fps": 30, "frame_start": 1, "frame_end": 3, "images": [["0000.png", "0001.png", "0002.png"]],
            "texts": [{"name": "title", "body": "Circles", "start": 0, "end": 2, "x": t["x"], "y": t["y"],
                       "size": t["size"], "rgba": [1.0, 1.0, 1.0, 1.0]}], "mp4_frames": 3}
    assert fv.compare_edit(man, good, 3) == []
    for mutate, needle in ((lambda b: b["texts"][0].__setitem__("body", "Squares"), "text strip 'title'"),
                           (lambda b: b["texts"].clear(), "text strips"),
                           (lambda b: b["images"][0].pop(), "image strip"),
                           (lambda b: b.__setitem__("mp4_frames", 2), "MP4"),
                           (lambda b: b.__setitem__("fps", 24), "timing")):
        bad = copy.deepcopy(good)
        mutate(bad)
        fails = fv.compare_edit(man, bad, 3)
        assert any(needle in f for f in fails), (needle, fails)


def test_camera_path_orbits_the_target_and_readback_is_compared():
    a = {"frame": 0, "location_m": [1.0, 0, 0], "target_m": [0, 0, 0], "up": [0, 0, 1], "lens_mm": 20}
    b = {"frame": 4, "location_m": [0, 4.0, 0], "target_m": [0, 0, 0], "up": [0, 0, 1], "lens_mm": 60}
    v = fv.camera_views([a, b], 5)
    assert len(v) == 5 and v[0]["location_m"] == [1.0, 0, 0] and v[4]["location_m"] == [0, 4.0, 0]
    assert np.allclose(v[2]["location_m"], [np.sqrt(2), np.sqrt(2), 0], atol=1e-12), v[2]   # 45 deg, distance 2
    assert v[2]["lens_mm"] == pytest.approx(40) and v[1]["lens_mm"] == pytest.approx(20 + 40 * 0.15625)
    assert fv.camera_views(VIEW, 3) == [VIEW] * 3
    want = v[1]
    loc, tgt = np.array(want["location_m"]), np.array(want["target_m"])
    good = {"location_m": loc.tolist(), "forward": (tgt - loc).tolist(), "lens_mm": want["lens_mm"]}
    assert fv.camera_fails(good, want) == []
    for k, val, needle in (("location_m", (loc + [0, 0, 0.01]).tolist(), "camera at"),
                           ("forward", [0, 0, 1], "looks along"), ("lens_mm", want["lens_mm"] + 1, "lens")):
        assert any(needle in f for f in fv.camera_fails({**good, k: val}, want)), needle
    assert fv.camera_fails(None, want) == ["no camera in the saved frame"]


@live
def test_live_clip_renders_without_text_and_reopens(tmp_path):
    res = fv.field_lines_video(_manifest(tmp_path, camera=PATH), tmp_path / "out", SPEC)
    assert res["status"] == "ok", json.dumps({k: res[k] for k in ("frame_checks", "edit_check")}, indent=1, default=str)
    assert res["edit_check"]["readback"]["texts"][0]["body"] == "Circles"
    assert len(res["frames_sha256"]) == 3 and Path(res["artifacts"]["mp4"]).stat().st_size > 0
