import asyncio
import json
import subprocess
import sys

import pytest

b3d = pytest.importorskip("build123d")
from build123d import (  # noqa: E402
    Box, Compound, Cylinder, Plane, Pos, Rectangle, Rot, export_step, fillet, loft,
)

from radia_mcp.build123d import server  # noqa: E402
from radia_mcp.build123d.print_check import check_print, merge_limits  # noqa: E402


def box(x0, x1, y0, y1, z0, z1):
    return Pos((x0 + x1) / 2, (y0 + y1) / 2, (z0 + z1) / 2) * Box(x1 - x0, y1 - y0, z1 - z0)


def flare(height):
    return loft([Plane.XY * Rectangle(20, 20), Plane.XY.offset(height) * Rectangle(60, 60)])


def bored(diameter):
    return box(0, 40, 0, 20, 0, 20) - Pos(20, 10, 10) * Rot(90, 0, 0) * Cylinder(diameter / 2, 20)


BASE = box(0, 60, 0, 30, 0, 5)


def notch_fillet():
    part = box(0, 20, 0, 20, 0, 10) - box(5, 20, 5, 20, 0, 10)
    edge = [e for e in part.edges() if abs(e.center().X - 5) < 1e-6 and abs(e.center().Y - 5) < 1e-6]
    return fillet(edge, 0.5)


CASES = {
    "plain": (lambda: BASE, []),
    "wall1.3": (lambda: BASE + box(0, 1.3, 0, 30, 5, 20), []),
    "wall1.1": (lambda: BASE + box(0, 1.1, 0, 30, 5, 20), ["wall"]),
    "slot0.5": (lambda: BASE - box(20, 20.5, 0, 30, 2, 5), []),
    "slot0.3": (lambda: BASE - box(20, 20.3, 0, 30, 2, 5), ["gap"]),
    "hole2": (lambda: BASE - Pos(30, 15, 2.5) * Cylinder(1, 5), []),
    "hole1.8": (lambda: BASE - Pos(30, 15, 2.5) * Cylinder(0.9, 5), ["hole"]),
    "pin1.8": (lambda: BASE + Pos(30, 15, 7) * Cylinder(0.9, 4), []),
    "concave fillet is not a hole": (notch_fillet, []),
    "flare45": (lambda: flare(20), []),
    "flare48": (lambda: flare(18), ["overhang"]),
    "tee": (lambda: box(20, 40, 10, 20, 0, 20) + box(0, 60, 0, 30, 20, 25), ["overhang"]),
    "bridge10": (lambda: box(0, 60, 0, 30, 0, 20) - box(25, 35, 0, 30, 5, 15), []),
    "bridge11": (lambda: box(0, 60, 0, 30, 0, 20) - box(25, 36, 0, 30, 5, 15), ["overhang"]),
    "bore9": (lambda: bored(9), []),
    "bore16": (lambda: bored(16), ["overhang"]),
    "cavity": (lambda: box(0, 20, 0, 20, 0, 20) - box(6, 14, 6, 14, 6, 14), ["cavity"]),
    "big": (lambda: box(0, 201, 0, 10, 0, 5), ["size"]),
    "floating": (lambda: Compound(children=[box(0, 10, 0, 10, 0, 5), box(20, 30, 0, 10, 5.5, 9)]),
                 ["floating", "overhang"]),
    "two bodies 0.3 apart": (lambda: Compound(children=[box(0, 10, 0, 10, 0, 5),
                                                        box(10.3, 20, 0, 10, 0, 5)]), ["gap"]),
}


@pytest.mark.parametrize("name", CASES)
def test_each_rule_finds_its_own_defect(name):
    make, expected = CASES[name]
    assert sorted(check_print(make())) == expected


def test_limits_are_checked_and_applied():
    assert sorted(check_print(BASE, {"wall": 6})) == ["wall"]
    for wrong in ({"wal": 1}, {"wall": 0}, {"gap": float("nan")}, {"overhang_deg": 90}):
        with pytest.raises(ValueError):
            merge_limits(wrong)


def test_the_tool_reads_a_step(tmp_path):
    good, bad = tmp_path / "good.step", tmp_path / "bad.step"
    export_step(BASE, str(good))
    export_step(CASES["wall1.1"][0](), str(bad))

    def call(path, **more):
        return json.loads(asyncio.run(server.build123d_print_check(str(path), **more)))

    assert call(good)["printable"] is True
    result = call(bad)
    assert result["printable"] is False and result["problems"]["wall"]["min_mm"] == pytest.approx(1.1, abs=1e-3)
    assert call(good, limits={"nope": 1})["status"] == "error"
    assert call(tmp_path / "none.step")["status"] == "error"


def test_report_returns_measurements():
    script = "report = {}\nb = Box(1, 2, 3)\nreport['v'] = b.volume\n"
    assert json.loads(server._inspect_build123d_in_process(script))["report"]["v"] == pytest.approx(6)
    assert "report_error" in json.loads(server._inspect_build123d_in_process("report = {'b': Box(1,1,1)}\nb = Box(1,1,1)"))


def test_try_does_not_wait_on_an_open_stdin_pipe():
    code = ("from radia_mcp.build123d import server as s\n"
            "import threading, sys\n"
            "threading.Thread(target=sys.stdin.buffer.read, daemon=True).start()\n"
            "import time; time.sleep(1)\n"
            "r = s._build123d_try_sync('print(Box(1, 2, 3).volume)', 60)\n"
            "sys.stdout.write(r); sys.stdout.flush()\n"
            "import os; os._exit(0)\n")
    with subprocess.Popen([sys.executable, "-c", code], stdin=subprocess.PIPE,
                          stdout=subprocess.PIPE, text=True, encoding="utf-8") as child:
        out = child.stdout.read()  # stdin stays open, as under an MCP client
    assert json.loads(out)["status"] == "ok", out


def hanging_tip():
    from build123d import Cone
    return (box(-20, 20, -20, 20, 20, 22) + box(14, 20, -20, 20, 0, 20) + box(-20, -14, -20, 20, 0, 20)
            + Pos(0, 0, 16) * Cone(0.01, 8, 8.2))


def measured(shape):
    from radia_mcp.build123d.print_check import _triangles
    from radia_mcp.build123d.print_layers import layer_overhang
    return layer_overhang([_triangles(s) for s in shape.solids()], 10.0)["max_deg"]


# corner of a 45 degree pyramid: atan(sqrt 2) = 54.7; the grid reads up to 4 degrees low
@pytest.mark.parametrize("make,low,high", [
    (lambda: BASE, 0, 0), (lambda: flare(20), 50, 55), (lambda: flare(12), 64, 71),
    (hanging_tip, 80, 90), (lambda: bored(9), 0, 0), (CASES["tee"][0], 80, 90),
    (CASES["bridge10"][0], 0, 0), (CASES["bridge11"][0], 80, 90)])
def test_layers_see_edges_and_hanging_points(make, low, high):
    assert low <= measured(make()) <= high


def test_the_layer_limit_is_judged_only_when_given():
    tip = hanging_tip()
    assert "layer" not in check_print(tip)
    assert "layer" in check_print(tip, {"layer_deg": 60})
    assert "layer" not in check_print(flare(20), {"layer_deg": 60})
    with pytest.raises(ValueError):
        merge_limits({"layer_deg": 90})


def test_lost_solid_labels_warn():
    """Guards: Compound([a, b]) drops labels before STEP export, and the tool says so."""
    from radia_mcp.build123d import server
    base = "a = Box(1,1,1); a.label = 'a'\nb = Pos(3,0,0) * Box(1,1,1); b.label = 'b'\n"
    lost = json.loads(server._inspect_build123d_in_process(base + "r = Compound([a, b])"))
    kept = json.loads(server._inspect_build123d_in_process(base + "r = Compound(children=[a, b])"))
    assert any("labels are lost" in w for w in lost.get("cae_warnings", [])), lost.get("cae_warnings")
    assert not any("labels are lost" in w for w in kept.get("cae_warnings", [])), kept.get("cae_warnings")


def test_common_api_slips_get_specific_hints():
    """Guards: slips agents repeat (to_tuple, is_valid()) name the fix."""
    from radia_mcp.build123d import server
    cases = {"Vector(1,2,3).to_tuple()": "tuple(v)", "Box(1,1,1).is_valid()": "properties"}
    for script, word in cases.items():
        reply = json.loads(server._inspect_build123d_in_process(script))
        assert word in reply.get("hint", ""), (script, reply.get("hint"))


def test_bridged_overhang_is_reported():
    """Guards: a bridged hole roof shows as bridged_z, not as a silent 0 deg."""
    from build123d import Box, Cylinder, Pos, Rot
    from radia_mcp.build123d.print_check import check_print_layers
    part = Pos(0, 0, 5) * (Box(30, 10, 10) - Rot(90, 0, 0) * Cylinder(3, 10))
    layers = check_print_layers(part)[1]
    assert layers["max_deg"] == 0 and layers.get("bridged_layers", 0) > 0, layers


def test_small_chamfer_overhang_uses_true_normal():
    """Guards: a 0.5 x 45 deg bottom chamfer passes although its facets tilt past 45 deg;
    a 0.5 x 0.6 chamfer (50 deg from vertical) still fails."""
    from build123d import Axis, Cylinder, Pos, chamfer
    from radia_mcp.build123d.print_check import check_print
    c = Pos(0, 0, 10) * Cylinder(6.1, 20)
    bottom = c.edges().group_by(Axis.Z)[0]
    assert "overhang" not in check_print(chamfer(bottom, 0.5))
    assert "overhang" in check_print(chamfer(bottom, 0.6, 0.5, reference=c.faces().sort_by(Axis.Z)[0]))


def test_none_from_solid_intersection_gets_hint():
    """Guards: Solid & Solid with no overlap returns None; the error names that."""
    from radia_mcp.build123d import server
    script = "a = Box(1,1,1).solids()[0]\nb = (Pos(5,0,0) * Box(1,1,1)).solids()[0]\nv = (a & b).volume"
    assert "is None" in json.loads(server._inspect_build123d_in_process(script)).get("hint", "")


def test_result_variable_is_exported_even_if_not_last():
    """Guards: a shape named result wins over shapes assigned after it."""
    from radia_mcp.build123d import server
    reply = json.loads(server._inspect_build123d_in_process(
        "result = Box(2,2,2)\nprobe = Box(1,1,1)\nreport = {'v': probe.volume}"))
    assert reply["variable"] == "result" and abs(reply["volume"] - 8) < 1e-9, reply


def test_motion_check_finds_captive_and_free_moves(tmp_path):
    """Guards: a pin in a closed hole touches when pushed sideways or up, turns
    freely about its axis, and a pin over an open slot pulls out upward."""
    from build123d import Box, Compound, Cylinder, Pos, export_step
    from radia_mcp.build123d import server
    block = Pos(0, 0, 5) * Box(20, 20, 10) - Pos(0, 0, 5) * Cylinder(3, 10)
    lid = Pos(0, 0, 11) * Box(20, 20, 2)
    pin = Pos(0, 0, 5) * Cylinder(2.5, 9)
    path = tmp_path / "pin.step"
    export_step(Compound(children=[block, lid, pin]), str(path))
    moves = [{"translate": [1, 0, 0]}, {"translate": [0, 0, 3]},
             {"rotate": {"axis_point": [0, 0, 0], "axis_dir": [0, 0, 1], "angle_deg": 90}}]
    r = json.loads(server._motion_check_step(str(path), [2], moves, 20))
    free = [m["free"] for m in r["moves"]]
    assert r["status"] == "ok" and free == [False, False, True], r
    assert abs(r["moves"][0]["touches_at"] - 0.5) <= 0.05 + 1e-9, r["moves"][0]
    export_step(Compound(children=[block, pin]), str(path))
    r = json.loads(server._motion_check_step(str(path), [1], [{"translate": [0, 0, 20]}], 40))
    assert r["moves"][0]["free"], r
    bad = json.loads(server._motion_check_step(str(path), [1], [{"spin": 1}], 4))
    assert bad["status"] == "error", bad


def test_run_folders_are_numbered_and_report_comes_first(tmp_path):
    script = "from build123d import Box\nreport = {'w': 2}\ndef build(p):\n    return Box(1, 2, 3)\n"
    first = json.loads(server._build123d_run_sync(script, {}, str(tmp_path)))
    second = json.loads(server._build123d_run_sync(script, {}, str(tmp_path)))
    assert first["run_dir"].endswith("run-001") and second["run_dir"].endswith("run-002")
    assert list(first)[:2] == ["status", "report"] and first["report"] == {"w": 2}
    assert "readback" in first


def test_inspect_step_hides_generic_compound_label(tmp_path):
    from build123d import Box, Compound, Pos, export_step
    path = tmp_path / "two.step"
    export_step(Compound(children=[Box(1, 1, 1), Pos(3, 0, 0) * Box(1, 1, 1)]), str(path))
    shapes = json.loads(server.build123d_inspect_step(str(path)))["shapes"]
    assert all(s["label"] != "COMPOUND" for s in shapes)
