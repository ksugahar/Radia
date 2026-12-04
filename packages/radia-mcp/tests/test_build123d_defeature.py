import asyncio
import json
from math import pi

import pytest

pytest.importorskip("build123d")
from build123d import Axis, Box, Cylinder, GeomType, Pos, chamfer, export_step, fillet  # noqa: E402

from radia_mcp.build123d import server  # noqa: E402
from radia_mcp.build123d.defeature import find_small_features  # noqa: E402


def part():
    """40 x 30 x 10 block: holes 1.6 through, 1.5 blind 4 deep, 3 through; rounds r 0.5 and 2."""
    block = Box(40, 30, 10)
    vertical = block.edges().filter_by(Axis.Z)
    block = fillet(vertical.sort_by(Axis.X)[:2], 0.5)  # two edges at x = -20
    block = fillet(block.edges().filter_by(Axis.Z).sort_by(Axis.X)[-2:], 2)
    block -= Pos(-10, 0, 0) * Cylinder(0.8, 10)
    block -= Pos(0, 0, 3) * Cylinder(0.75, 4)
    block -= Pos(10, 0, 0) * Cylinder(1.5, 10)
    return block


def test_small_holes_and_rounds_are_found():
    found = find_small_features(part(), 2.0, 1.0)
    kinds = sorted((f["kind"], f.get("diameter_mm", f.get("radius_mm"))) for f in found)
    assert kinds == [("blend", 0.5), ("blend", 0.5), ("hole", 1.5), ("hole", 1.6)]
    blind = next(f for f in found if f.get("diameter_mm") == 1.5)
    assert len(blind["faces"]) == 2  # wall and bottom


def call(path, **more):
    return json.loads(asyncio.run(server.build123d_defeature(str(path), **more)))


def test_the_tool_lists_then_removes(tmp_path):
    src = tmp_path / "part.step"
    export_step(part(), str(src))
    listed = call(src)
    assert len(listed["features"]) == 4 and "exported" not in listed
    done = call(src, export_dir=str(tmp_path / "out"))
    assert done["status"] == "ok" and done["is_valid"] and done["still_found"] == []
    filled = pi * 0.8**2 * 10 + pi * 0.75**2 * 4 + 2 * 0.5**2 * (4 - pi) / 4 * 10
    assert done["volume_change_mm3"] == pytest.approx(filled, rel=1e-6)
    holes = [f["id"] for f in listed["features"] if f["kind"] == "hole"]
    some = call(src, export_dir=str(tmp_path / "some"), remove=holes)
    assert sorted(f["kind"] for f in some["still_found"]) == ["blend", "blend"]
    assert call(src, export_dir=str(tmp_path / "x"), remove=[9])["status"] == "error"


def test_a_chamfered_hole_goes_with_its_chamfer(tmp_path):
    block = Box(40, 30, 10) - Cylinder(0.9, 10)
    block = chamfer(block.edges().group_by(Axis.Z)[-1].filter_by(GeomType.CIRCLE), 0.3)
    (hole,) = find_small_features(block, 2.0, 1.0)
    assert len(hole["faces"]) == 2  # wall and chamfer
    src = tmp_path / "c.step"
    export_step(block, str(src))
    done = call(src, export_dir=str(tmp_path / "out"))
    assert done["status"] == "ok" and done["still_found"] == []
    assert done["volume_after_mm3"] == pytest.approx(40 * 30 * 10, rel=1e-9)


def test_a_round_on_a_circular_edge_is_found():
    from build123d import Cylinder as Cyl
    disc = fillet(Cyl(10, 5).edges().group_by(Axis.Z)[-1], 0.5)  # a torus face
    (blend,) = find_small_features(disc, 2.0, 1.0)
    assert blend["kind"] == "blend" and blend["radius_mm"] == 0.5


def tray():
    """open box: rounds r 0.8 inside the floor corner (concave), r 0.5 on the top rim (convex)"""
    from build123d import Box as B
    s = B(40, 30, 10) - Pos(0, 0, 1) * B(36, 26, 8)
    inner = [e for e in s.edges() if abs(e.center().Z + 3) < 1e-6]
    s = fillet(inner, 0.8)
    rim = [e for e in s.edges() if abs(e.center().Z - 5) < 1e-6 and abs(abs(e.center().X) - 20) < 1e-6]
    return fillet(rim, 0.5)


def test_inside_rounds_are_kept_unless_asked():
    kept = find_small_features(tray(), 2.0, 1.0)
    assert [(f["radius_mm"], f["concave"]) for f in kept] == [(0.5, False), (0.5, False)]
    every = find_small_features(tray(), 2.0, 1.0, concave_blends=True)
    assert sorted((f["radius_mm"], f["concave"]) for f in every) == [(0.5, False), (0.5, False), (0.8, True)]


def test_a_hole_wall_is_not_taken_for_a_round():
    assert [f["kind"] for f in find_small_features(Box(10, 10, 5) - Cylinder(0.6, 5), 2.0, 1.0)] == ["hole"]
