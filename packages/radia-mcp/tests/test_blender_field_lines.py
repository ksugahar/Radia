"""Guards: blender_field_lines input checks, tube geometry and reopened-file comparison.

Assumes: circles B = (-y, x, 0) / r^2 are exact lines, so points and B are known
without the tracer.  Live tests run only with RADIA_BLENDER_EXE configured.
"""
import asyncio
import copy
import importlib.util
import json
import os
import sys
import types
from pathlib import Path

import numpy as np
import pytest

from radia_mcp.blender import field_animation as fa
from radia_mcp.blender import field_lines as fl

h5py = pytest.importorskip("h5py")
live = pytest.mark.skipif(not os.environ.get("RADIA_BLENDER_EXE"),
                          reason="optional Blender not configured")
SPEC = {**fl.DEFAULT_SPEC, "tube_radius_m": 1e-3, "resolution": [160, 90], "samples": 1,
        "threads": 2, "render": False}


def _dataset(path, **change):
    """One closed circle (24 points) and one open three-quarter arc (19 points)."""
    xyz = []
    for radius, count, span in ((0.1, 24, 2 * np.pi), (0.2, 19, 1.5 * np.pi)):
        a = np.arange(count) * span / (count if span == 2 * np.pi else count - 1)
        xyz.append(np.column_stack([radius * np.cos(a), radius * np.sin(a), 0.01 * radius + 0 * a]))
    xyz = np.concatenate(xyz)
    r2 = (xyz[:, :2] ** 2).sum(1)[:, None]
    data = {"lines/offset": [0, 24, 43], "lines/closed": [1, 0], "lines/seed_index": [5, 2],
            "lines/end": np.array(["closed", "open"], dtype=h5py.string_dtype()),
            "points/xyz_m": xyz, "points/B_T": np.column_stack([-xyz[:, 1], xyz[:, 0], 0 * xyz[:, 0]]) / r2,
            "bodies/plate/vertices_m": [[0, 0, -.05], [.1, 0, -.05], [0, .1, -.05]],
            "bodies/plate/triangles": [[0, 1, 2]], **change}
    with h5py.File(path, "w") as f:
        f.attrs["schema"] = fl.SCHEMA
        for key, value in data.items():
            f[key] = value
    return path


@pytest.mark.parametrize("change,message", [
    ({"lines/offset": [0, 24, 42]}, "offsets"),
    ({"lines/seed_index": [5]}, "disagree"),
    ({"points/B_T": np.full((43, 3), np.nan)}, "non-finite"),
    ({"points/xyz_m": np.zeros((43, 3))}, "repeated"),
    ({"bodies/plate/triangles": [[0, 1, 3]]}, "body")])
def test_invalid_dataset_is_rejected(tmp_path, change, message):
    with pytest.raises(ValueError, match=message):
        fl.load_dataset(_dataset(tmp_path / "d.h5", **change))


@pytest.mark.parametrize("spec", [{"cameras": ["Top"]}, {"cameras": []}, {"colormap": "jet"},
                                  {"up_axis": "x"}, {"tube_sides": 2}, {"field_scale": -1},
                                  {"nonsense": 1}])
def test_invalid_spec_fails_before_blender_starts(tmp_path, monkeypatch, spec):
    monkeypatch.setattr(fl, "resolve_worker", lambda: pytest.fail("worker was started"))
    with pytest.raises(ValueError):
        fl.field_lines(_dataset(tmp_path / "d.h5"), tmp_path / "out", spec)


def _back(data, spec, scale):
    """Readback of a faithful file, built from closed-form values (not the worker)."""
    n = len(data["xyz"])
    colour = [list(fa.expected_color(v / scale, spec["colormap"]))
              for v in np.linalg.norm(data["B"], axis=1)]
    links = sorted([*[(i, i + 1) for i in range(23)], (0, 23), *[(i, i + 1) for i in range(24, 42)]])
    return {"schema": fl.SCHEMA, "colormap": spec["colormap"], "scale_max": scale, "hidden": [],
            "view_transform": "Standard",
            "color_attribute": "line_color", "ring_row": list(range(n)),
            "ring_centre": data["xyz"].tolist(), "ring_rmin": [spec["tube_radius_m"]] * n,
            "ring_rmax": [spec["tube_radius_m"]] * n, "ring_color": [[c, c] for c in colour],
            "links": [[a, b, spec["tube_sides"]] for a, b in links], "B": data["B"].ravel().tolist(),
            "closed": [True, False], "offset": [0, 24, 43],
            "bodies": {"plate": {"vertices": data["bodies"]["plate"][0].tolist(),
                                 "triangles": [[0, 1, 2]]}}}


def test_compare_accepts_faithful_and_rejects_altered_readback(tmp_path):
    data = fl.load_dataset(_dataset(tmp_path / "d.h5"))
    good = _back(data, SPEC, 10.0)
    res = fl.compare(data, good, SPEC, 10.0)
    assert res["passed"], res["failures"]
    for mutate, needle in (
            (lambda b: b["ring_centre"][3].__setitem__(0, 0.5), "position"),
            (lambda b: b["ring_rmax"].__setitem__(7, 2e-3), "radius"),
            (lambda b: b["ring_color"][9][1].__setitem__(0, 1.5), "tube color"),
            (lambda b: b["links"].pop(), "links"),
            (lambda b: b["links"][4].__setitem__(2, 7), "links"),
            (lambda b: b["ring_row"].pop(), "one to one"),
            (lambda b: b.__setitem__("B", [-v for v in b["B"]]), "stored B"),
            (lambda b: b["hidden"].append("FieldLines"), "hidden"),
            (lambda b: b.__setitem__("color_attribute", []), "color source"),
            (lambda b: b.__setitem__("view_transform", "AgX"), "view transform"),
            (lambda b: b.__setitem__("closed", [False, False]), "closed"),
            (lambda b: b.__setitem__("scale_max", 9.0), "scale"),
            (lambda b: b["bodies"]["plate"]["vertices"][0].__setitem__(2, 0.0), "body")):
        bad = copy.deepcopy(good)
        mutate(bad)
        res = fl.compare(data, bad, SPEC, 10.0)
        assert not res["passed"] and any(needle in f for f in res["failures"]), (needle, res["failures"])


def _worker(monkeypatch):
    for mod in ("bpy", "bmesh", "mathutils"):
        stub = types.ModuleType(mod)
        stub.Matrix = stub.Vector = object
        if mod not in sys.modules:
            monkeypatch.setitem(sys.modules, mod, stub)
    path = Path(__file__).resolve().parents[1] / "tools" / "blender" / fa.WORKER_NAME
    spec = importlib.util.spec_from_file_location("field_lines_worker_test", path)
    worker = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(worker)
    return worker


@pytest.mark.parametrize("closed", [True, False])
def test_tube_rings_are_centred_round_and_untwisted(monkeypatch, closed):
    """A closed, out-of-plane line: its frame does not return to itself unaided."""
    worker = _worker(monkeypatch)
    a = np.arange(80) * 2 * np.pi / 80
    p = np.column_stack([np.cos(a), np.sin(a), 0.4 * np.sin(2 * a + 0.3)])
    rings = worker._tube_rings(p, closed, 0.01, 8)
    assert np.abs(rings.mean(1) - p).max() < 1e-14
    assert np.abs(np.linalg.norm(rings - p[:, None], axis=2) - 0.01).max() < 1e-14
    nxt = np.roll(rings, -1, axis=0) if closed else rings[1:]
    cur = rings if closed else rings[:-1]
    arms = ((nxt - nxt.mean(1, keepdims=True)) * (cur - cur.mean(1, keepdims=True))).sum(2) / 1e-4
    assert arms.min() > 0.98, f"neighbouring rings twist: min cosine {arms.min()}"


def test_stdio_tool_call_imports_numpy_without_stalling(tmp_path):
    """A first tool call over real pipes must answer; Blender itself is not needed."""
    pytest.importorskip("mcp")
    from mcp import ClientSession, StdioServerParameters
    from mcp.client.stdio import stdio_client
    src = str(Path(fl.__file__).resolve().parents[2])
    env = {k: v for k, v in os.environ.items() if k != "RADIA_BLENDER_EXE"}
    env["PYTHONPATH"] = os.pathsep.join(filter(None, [src, env.get("PYTHONPATH")]))
    params = StdioServerParameters(command=sys.executable, args=["-m", "radia_mcp.blender.server"],
                                   env=env, cwd=str(tmp_path))

    async def call():
        async with stdio_client(params) as (read, write), ClientSession(read, write) as session:
            await session.initialize()
            result = await session.call_tool("blender_field_lines", {
                "dataset_path": str(_dataset(tmp_path / "d.h5")), "out_dir": str(tmp_path / "out")})
            return json.loads(result.content[0].text)

    res = asyncio.run(asyncio.wait_for(call(), 90))
    assert res["status"] == "error" and "RADIA_BLENDER_EXE" in res["message"], res


@live
def test_live_write_reopen_matches_the_dataset(tmp_path):
    p = _dataset(tmp_path / "d.h5")
    res = fl.field_lines(p, tmp_path / "out", SPEC)
    assert res["status"] == "ok", json.dumps(res["readback"], indent=1)
    assert Path(res["artifacts"]["blend"]).is_file()


_EDITS = {
    "position": "me.vertices[0].co.x += 0.02",
    "links": "import bmesh; b = bmesh.new(); b.from_mesh(me); b.faces.ensure_lookup_table(); "
             "bmesh.ops.delete(b, geom=[b.faces[5]], context='FACES_ONLY'); b.to_mesh(me)",
    "tube color": "me.color_attributes['line_color'].data[3].color = (1, 0, 0, 1)",
    "hidden": "ob.hide_render = True",
    "stored B": "d = bpy.data.objects['FieldLineData'].data.attributes['B_T'].data\n"
                "for v in d: v.vector = -v.vector",
}


@live
@pytest.mark.parametrize("needle", list(_EDITS))
def test_live_edit_of_the_blend_is_rejected(tmp_path, needle):
    p = _dataset(tmp_path / "d.h5")
    res = fl.field_lines(p, tmp_path / "out", SPEC)
    assert res["status"] == "ok", json.dumps(res["readback"], indent=1)
    exe, worker, _ = fa.resolve_worker()
    blend = res["artifacts"]["blend"]
    script = tmp_path / "edit.py"
    script.write_text("import sys, bpy\nbpy.ops.wm.open_mainfile(filepath=sys.argv[-1])\n"
                      "ob = bpy.data.objects['FieldLines']; me = ob.data\n" + _EDITS[needle] +
                      "\nbpy.ops.wm.save_mainfile(filepath=sys.argv[-1])\n", encoding="utf-8")
    fa.run_blender(exe, script, [blend], cwd=tmp_path, timeout=300).check_returncode()
    back = fa._run(exe, worker, "inspect_lines", {"blend_path": blend}, tmp_path, 300)
    check = fl.compare(fl.load_dataset(p), back, res["spec"], res["field_scale_T"][1])
    assert not check["passed"] and any(needle in f for f in check["failures"]), check["failures"]
