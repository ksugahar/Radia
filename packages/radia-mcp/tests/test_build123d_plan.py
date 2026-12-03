"""Guards: JSON plan checks and the build123d geometry they make, against closed forms. Assumes: build123d."""
import asyncio
import copy
import json
import math

import pytest

pytest.importorskip("build123d")

from radia_mcp.build123d import plan as P  # noqa: E402
from radia_mcp.build123d import server  # noqa: E402

pi = math.pi


def sketch(name, plane, *shapes):
    return {"type": "sketch", "id": name, "plane": plane, "shapes": list(shapes)}


def extrude(name, source, operation, depth, **more):
    return {"type": "extrude", "id": name, "sketch": source, "operation": operation, "depth": depth, **more}


def rect(size, center=(0, 0)):
    return {"kind": "rectangle", "center": list(center), "size": list(size)}


def circle(diameter, center=(0, 0)):
    return {"kind": "circle", "center": list(center), "diameter": diameter}


BOX = [sketch("b", "Top", rect((40, 30))), extrude("e", "b", "NEW", 20)]
PLATE = {"variables": {"w": 100, "t": 10, "hole": 8}, "features": [
    sketch("base", "Top", rect(("#w", 60))), extrude("body", "base", "NEW", "#t"),
    sketch("holes", "Top", *(circle("#hole", (x, y)) for x in (-40, 40) for y in (-20, 20))),
    extrude("cut", "holes", "REMOVE", "through")]}
SWEEP = {"features": [
    sketch("line", "Top", {"kind": "open_path", "points": [[0, 0], [0, 30], [20, 50]],
                           "arcs": [{"edge": 1, "center": [20, 30], "clockwise": True}]}),
    sketch("sec", "Front", circle(6)),
    {"type": "sweep", "id": "w", "profile": "sec", "path": "line", "operation": "NEW"}]}


def volume(plan, values=None):
    return P.measure(P.build(plan, values)[0])["volume_mm3"]


def test_the_variables_drive_the_plate():
    assert volume(PLATE) == pytest.approx(60000 - 4 * 16 * pi * 10, rel=1e-9)
    assert volume(PLATE, {"t": 20, "hole": 4}) == pytest.approx(120000 - 4 * 4 * pi * 20, rel=1e-9)


@pytest.mark.parametrize("more,want", [
    ([{"type": "chamfer", "id": "c", "of": "e", "width": 5, "parallel_to": "Z"}], 23000),
    ([{"type": "fillet", "id": "c", "of": "e", "radius": 5, "parallel_to": "Z"}], 24000 - 20 * 25 * (4 - pi)),
    ([{"type": "shell", "id": "c", "of": "e", "thickness": 2, "open": "end"}], 7152),
    ([{"type": "shell", "id": "c", "of": "e", "thickness": 2, "open": "both"}], 5280),
    ([{"type": "mirror", "id": "c", "features": ["e"], "plane": "Top"}], 48000)])
def test_edges_shell_and_mirror(more, want):
    assert volume({"features": BOX + more}) == pytest.approx(want, rel=1e-9)


@pytest.mark.parametrize("direction,opposite,low,high", [
    ("X", False, [-20, -15, 0], [120, 15, 20]), ("Y", False, [-20, -15, 0], [20, 115, 20]),
    ("Y", True, [-20, -115, 0], [20, 15, 20]), ("Z", True, [-20, -15, -100], [20, 15, 20])])
def test_a_pattern_goes_to_the_named_side(direction, opposite, low, high):
    row = {"type": "linear_pattern", "id": "p", "features": ["e"], "direction": direction, "spacing": 50, "count": 3,
           "opposite": opposite}
    found = P.measure(P.build({"features": BOX + [row]})[0])
    assert found["bodies"] == 3 and found["box_mm"] == pytest.approx(low + high, abs=1e-5)


def test_a_through_cut_goes_one_way_only():
    plan = {"features": BOX + [sketch("h", {"plane": "Top", "offset": 10}, circle(10)),
                               extrude("cut", "h", "REMOVE", "through")]}
    assert volume(plan) == pytest.approx(24000 - 250 * pi, rel=1e-9)
    plan["features"][-1]["opposite"] = True
    assert volume(plan) == pytest.approx(24000 - 250 * pi, rel=1e-9)
    assert P.build(plan)[0][0].center().Z > 10  # the cut is at the bottom


def test_new_bodies_stay_apart_and_add_joins_them():
    both = [sketch("b2", "Top", rect((10, 30), (25, 0))), extrude("e2", "b2", "NEW", 20)]
    assert P.measure(P.build({"features": BOX + both})[0])["bodies"] == 2
    both[1] = {**both[1], "operation": "ADD"}
    assert P.measure(P.build({"features": BOX + both})[0])["bodies"] == 1


def test_a_fillet_takes_only_edges_of_the_named_feature():
    post = [sketch("p", {"plane": "Top", "offset": 20}, rect((10, 10))), extrude("post", "p", "ADD", 10)]
    row = {"type": "chamfer", "id": "c", "of": "post", "width": 1, "parallel_to": "Z"}
    assert volume({"features": BOX + post + [row]}) == pytest.approx(25000 - 4 * 0.5 * 10, rel=1e-9)


def test_ring_stator_and_sweep():
    ring = {"features": [sketch("s", "Front", circle(10, (30, 0))),
                         {"type": "revolve", "id": "r", "sketch": "s", "operation": "NEW", "axis": "Z"}]}
    assert volume(ring) == pytest.approx(2 * pi * 30 * 25 * pi, rel=1e-9)
    holes = {"features": [sketch("o", "Top", circle(100)), extrude("e", "o", "NEW", 5), sketch("h", "Top", circle(10, (30, 0))),
                          extrude("cut", "h", "REMOVE", "through"),
                          {"type": "circular_pattern", "id": "p", "features": ["cut"], "axis": "Z", "count": 6}]}
    assert volume(holes) == pytest.approx(5 * pi * (2500 - 6 * 25), rel=1e-9)
    assert volume(SWEEP) == pytest.approx(9 * pi * (30 + 10 * pi), rel=1e-6)


@pytest.mark.parametrize("expression,value", [(10, 10), ("12 mm", 12), ("#w/2", 50), ("#w - 10 mm", 90),
                                              ("-(#w + 5 mm)*2", -210), ("#w/(2+3)", 20)])
def test_expressions(expression, value):
    assert P.evaluate(expression, {"w": 100.0}) == pytest.approx(value)


@pytest.mark.parametrize("expression", ["#w - 10", "#w*#w", "#w/#w", "2 mm * 3 mm", "1e999", "#w**2", "600000", "(1", "",
                                        "__import__('os')", True, None, "#no"])
def test_wrong_expressions(expression):
    with pytest.raises(P.PlanError):
        P.evaluate(expression, {"w": 100.0})


@pytest.mark.parametrize("plan,path,value", [
    (PLATE, ["features", 0, "plane"], "Left"), (PLATE, ["features", 0, "shapes"], []),
    (PLATE, ["features", 1, "depth"], 0), (PLATE, ["features", 1, "depth"], "through"),
    (PLATE, ["features", 1, "operation"], "ADD"), (PLATE, ["features", 3, "id"], "body"),
    (PLATE, ["features", 3, "sketch"], "none"), (PLATE, ["features", 2, "shapes", 0, "diameter"], "#none"),
    (PLATE, ["features"], []), (PLATE, ["variables"], []), (SWEEP, ["features", 2, "profile"], "line"),
    (SWEEP, ["features", 2, "path"], "sec2"), (SWEEP, ["features", 2, "operation"], "REMOVE"),
    (SWEEP, ["features", 0, "shapes", 0, "arcs", 0, "center"], [21, 30])])
def test_a_bad_plan_builds_nothing(plan, path, value, tmp_path):
    plan = copy.deepcopy(plan)
    at = plan
    for key in path[:-1]:
        at = at[key]
    at[path[-1]] = value
    folder = tmp_path / "out"
    result = json.loads(asyncio.run(server.build123d_build_plan(plan, export_dir=str(folder))))
    assert (result["status"], result["stage"]) == ("error", "input") and not folder.exists()


@pytest.mark.parametrize("values", [{"none": 1}, {"t": "2"}, {"t": float("inf")}, {"t": 10**400}, {"t": -1}])
def test_bad_values_build_nothing(values):
    result = json.loads(server._build123d_build_plan_sync(PLATE, values, None, 1e-6, "", False))
    assert (result["status"], result["stage"]) == ("error", "input")


def test_a_cut_that_misses_is_an_error():
    plan = {"features": BOX + [sketch("h", "Top", circle(2, (100, 0))), extrude("cut", "h", "REMOVE", "through")]}
    with pytest.raises(P.BuildError, match="cut .*changed nothing"):
        P.build(plan)


def test_tool_checks_exports_and_reports(tmp_path):
    want = 60000 - 4 * 16 * pi * 10
    good = json.loads(asyncio.run(server.build123d_build_plan(
        PLATE, expected={"volume_mm3": want, "bodies": 1, "box_mm": [-50, -30, 0, 50, 30, 10]}, export_dir=str(tmp_path))))
    assert good["status"] == "ok" and good["passed"] and good["readback"]["status"] == "ok"
    bad = json.loads(asyncio.run(server.build123d_build_plan(PLATE, expected={"volume_mm3": want * 1.001})))
    assert bad["status"] == "ok" and bad["passed"] is False
    found = json.loads(server.build123d_find_circular_edges(good["exported"], 4))
    assert len(found["edges"]) == 8 and all(e["full_circle"] for e in found["edges"])
    assert {tuple(round(abs(c), 6) for c in e["center_mm"][:2]) for e in found["edges"]} == {(40, 20)}
    assert json.loads(server.build123d_find_circular_edges(good["exported"], 5))["edges"] == []


def test_dry_run_only_checks():
    result = json.loads(asyncio.run(server.build123d_build_plan(PLATE, values={"t": 5}, dry_run=True)))
    assert result["dry_run"] and result["variables_mm"]["t"] == 5


TWO = {"variables": {"d": 10}, "features": [
    sketch("a", "Top", rect((10, 10)), rect((10, 10), (30, 0))), extrude("boxes", "a", "NEW", "#d")]}


def test_labels_reach_the_step(tmp_path):
    plan = {**TWO, "label": {"left": [0, 0, "#d/2"], "right": [30, 0, 5]}}
    result = json.loads(asyncio.run(server.build123d_build_plan(plan, export_dir=str(tmp_path))))
    solids = result["readback"]["solids"]
    assert {s["label"]: round(s["centroid_mm"][0]) for s in solids} == {"left": 0, "right": 30}
    assert result["readback"]["labels_unique_and_present"]


@pytest.mark.parametrize("label", ["one", {"left": [0, 0, 5]}, {"left": [0, 0, 5], "right": [1, 0, 5]},
                                   {"left": [0, 0, 5], "right": [15, 0, 5]}])
def test_labels_that_do_not_fit_are_errors(label):
    result = json.loads(asyncio.run(server.build123d_build_plan({**TWO, "label": label})))
    assert (result["status"], result["stage"]) == ("error", "build")


@pytest.mark.parametrize("label", ["bad name", {}, [], {"a": [0, 0]}, {"a": [0, 0, 1], "A": [30, 0, 1]}])
def test_bad_labels_build_nothing(label):
    result = json.loads(asyncio.run(server.build123d_build_plan({**TWO, "label": label})))
    assert (result["status"], result["stage"]) == ("error", "input")


def test_faces_tell_their_surface(tmp_path):
    from build123d import Cylinder, Pos, Rot, export_step
    step = str(tmp_path / "pin.step")
    export_step(Pos(3, 0, 5) * Rot(90, 0, 0) * Cylinder(4, 20), step)
    for faces in (json.loads(server.build123d_probe(step, "entities"))["faces"],
                  json.loads(server.inspect_geometry(path=step))["faces"],
                  json.loads(server.inspect_geometry(file_path=step))["faces"]):
        assert sorted(f["surface"] for f in faces) == ["cylinder", "plane", "plane"]
        side = next(f for f in faces if f["surface"] == "cylinder")
        assert side["radius"] == 4 and abs(side["axis"][1]) == 1
        assert (side["axis_point"][0], side["axis_point"][2]) == (3, 5)
        assert sorted(f["normal"][1] for f in faces if f["surface"] == "plane") == [-1, 1]


def test_sections_lie_on_a_curved_path(tmp_path):
    from build123d import Circle, Helix, Plane, export_step, sweep
    path = Helix(pitch=6, height=30, radius=10)
    step = str(tmp_path / "spring.step")
    export_step(sweep(Plane(origin=path @ 0, z_dir=path % 0) * Circle(1.5), path=path, is_frenet=True), step)
    points = [list(path @ (i / 200)) for i in range(201)]
    rows = json.loads(server.section_along_path(step, json.dumps(points), 20))["segments"]
    assert len(rows) == 20 and all(r["center_offset"] < 0.02 for r in rows)
    assert all(abs(r["equivalent_diameter"] - 3) < 0.01 for r in rows)


def test_a_script_without_build_is_told_so(tmp_path):
    result = json.loads(asyncio.run(server.build123d_run("part = Box(1, 1, 1)", export_dir=str(tmp_path))))
    assert result["status"] == "error" and "def build(params)" in result["hint"]
    good = json.loads(asyncio.run(server.build123d_run("def build(params): return Box(1, 1, 1)", export_dir=str(tmp_path))))
    assert good["status"] == "ok"
