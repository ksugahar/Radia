"""Guards: STEP comparison cost: one intersection per solid pair, no repeated pair, bounded timeout.

Assumes: build123d Booleans (`a - b`) are the independent reference volumes.
"""

import asyncio
import json
import math

import pytest

pytest.importorskip("build123d")

from build123d import Box, Compound, Cylinder, Pos, export_step  # noqa: E402

from radia_mcp.build123d import server, step_diff  # noqa: E402


@pytest.mark.parametrize("value", [0, -1, True, math.inf, math.nan, 3601, "60"])
def test_invalid_timeout_is_an_input_error(value, monkeypatch):
    monkeypatch.setattr(server, "_run_isolated", lambda *a, **k: pytest.fail("child started"))
    result = json.loads(asyncio.run(server.build123d_diff_shapes("a.step", "b.step", value)))
    assert (result["status"], result["stage"], result["kind"]) == ("error", "input", "input")
    assert "timeout_s" in result["error"]


def test_timeout_reaches_the_isolated_child(monkeypatch):
    seen = {}

    def fake(func_name, kwargs, *, timeout_s, stage):
        seen.update(func=func_name, timeout_s=timeout_s, stage=stage)
        return "{}"

    monkeypatch.setattr(server, "_run_isolated", fake)
    asyncio.run(server.build123d_diff_shapes("a.step", "b.step", 1800))
    assert seen == {"func": "_diff_step_files", "timeout_s": 1800, "stage": "step_diff"}


def _counting(monkeypatch):
    calls = []
    original = step_diff._symmetric_difference

    def counted(a, b):
        calls.append((a, b))
        return original(a, b)

    monkeypatch.setattr(step_diff, "_symmetric_difference", counted)
    return calls


def _reference(a, b):
    return (a - b).volume + (b - a).volume


def _diff_files(tmp_path, before_parts, after_parts):
    paths = []
    for name, parts in (("before", before_parts), ("after", after_parts)):
        children = []
        for label, shape in parts:
            shape.label = label
            children.append(shape)
        path = tmp_path / f"{name}.step"
        export_step(Compound(label="sample", children=children), str(path))
        paths.append(str(path))
    return json.loads(server._diff_step_files(*paths))


def test_one_solid_file_computes_its_pair_once(monkeypatch, tmp_path):
    before = (Box(10, 4, 3) - Cylinder(1, 3)).solid()
    after = (Pos(0.5, 0, 0) * (Box(10, 4, 3) - Cylinder(1, 3))).solid()
    expected = _reference(before, after)
    calls = _counting(monkeypatch)
    result = _diff_files(tmp_path, [("part", before)], [("part", after)])
    assert result["status"] == "ok", result
    assert len(calls) == 1, f"expected 1 intersection, got {len(calls)}"
    part = result["matched_parts"][0]["comparison"]["symmetric_difference_volume_mm3"]
    assembly = result["assembly"]["symmetric_difference_volume_mm3"]
    assert (part, assembly) == (pytest.approx(expected), pytest.approx(expected))


def test_two_solid_file_still_compares_the_union(monkeypatch, tmp_path):
    right, moved = Pos(12, 0, 0) * Box(6, 4, 3), Pos(13.5, 0, 0) * Box(6, 4, 3)
    expected_right = _reference(right, moved)
    calls = _counting(monkeypatch)
    result = _diff_files(tmp_path, [("left", Box(10, 4, 3)), ("right", right)],
                         [("left", Box(10, 4, 3)), ("right", moved)])
    assert result["status"] == "ok", result
    assert len(calls) == 3, f"expected 2 parts + 1 union, got {len(calls)}"
    parts = {p["before"]["label"]: p["comparison"]["symmetric_difference_volume_mm3"]
             for p in result["matched_parts"]}
    assert parts == {"left": pytest.approx(0), "right": pytest.approx(expected_right)}
    assert result["assembly"]["symmetric_difference_volume_mm3"] == pytest.approx(expected_right)
