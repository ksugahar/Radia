"""build123d_render_png: build123d -> STEP -> the Gmsh renderer of gmsh_render."""

import json
from pathlib import Path

import pytest

from radia_mcp.build123d import server
from radia_mcp.gmsh import render


def _fake_render(calls):
    def fake(step, out, **kwargs):
        calls.append({"step": Path(step), "out": Path(out), **kwargs})
        Path(out).write_bytes(b"\x89PNG fake")
        return {"ok": True, "ran": True, "input": str(step), "png_size": [8, 6],
                "runtime": {"gmsh": "x"}}
    return fake


def _run(**kwargs):
    defaults = {"script": "", "plan": None, "values": None, "step_path": "",
                "camera_preset": "iso", "width": 1000, "height": 800, "show_edges": True}
    defaults.update(kwargs)
    return json.loads(server._build123d_render_png_sync(**defaults))


@pytest.mark.parametrize("sources", [{}, {"script": "x", "step_path": "a.step"},
                                     {"script": "x", "plan": {"features": []}}])
def test_exactly_one_source(tmp_path, sources):
    result = _run(png_out=str(tmp_path / "a.png"), **sources)
    assert result["status"] == "error"
    assert "exactly one" in result["error"]


def test_png_out_must_be_png(tmp_path):
    result = _run(png_out=str(tmp_path / "a.jpg"), step_path=str(tmp_path / "a.step"))
    assert result["status"] == "error" and ".png" in result["error"]


def test_missing_step_is_refused(tmp_path):
    result = _run(png_out=str(tmp_path / "a.png"), step_path=str(tmp_path / "none.step"))
    assert result["status"] == "error" and "No STEP" in result["error"]


def test_step_path_goes_to_gmsh_with_shaded_faces(tmp_path, monkeypatch):
    step = tmp_path / "part.step"
    step.write_text("ISO-10303-21;", encoding="utf-8")
    calls = []
    monkeypatch.setattr(render, "render_png", _fake_render(calls))
    result = _run(png_out=str(tmp_path / "part.png"), step_path=str(step),
                  camera_preset="+z", show_edges=False)
    assert result["status"] == "ok"
    assert result["png"] == str((tmp_path / "part.png").resolve())
    assert result["png_size"] == [8, 6]
    call = calls[0]
    assert call["step"] == step.resolve()
    assert call["geometry_display"] is True
    assert call["camera_preset"] == "+z"
    assert call["options"] == {"Geometry.Curves": 0.0}
    assert "build123d" not in result


def test_render_failure_is_reported(tmp_path, monkeypatch):
    step = tmp_path / "part.step"
    step.write_text("ISO-10303-21;", encoding="utf-8")
    monkeypatch.setattr(render, "render_png",
                        lambda *a, **k: {"ok": False, "ran": False, "error": "Gmsh 5 package missing"})
    result = _run(png_out=str(tmp_path / "part.png"), step_path=str(step))
    assert result["status"] == "error" and result["stage"] == "gmsh_render"
    assert result["png"] is None
    assert "Gmsh 5" in result["error"]


def test_build_failure_stops_before_gmsh(tmp_path, monkeypatch):
    monkeypatch.setattr(server, "_execute_build123d_sync",
                        lambda **k: json.dumps({"status": "error", "error": "NameError: Boxx"}))
    monkeypatch.setattr(render, "render_png",
                        lambda *a, **k: pytest.fail("gmsh must not run after a failed build"))
    result = _run(png_out=str(tmp_path / "a.png"), script="result = Boxx(1, 1, 1)")
    assert result["status"] == "error" and result["stage"] == "build123d"
    assert "Boxx" in result["error"]


def test_script_is_built_to_a_kept_step(tmp_path, monkeypatch):
    pytest.importorskip("build123d")
    calls = []
    monkeypatch.setattr(render, "render_png", _fake_render(calls))
    result = _run(png_out=str(tmp_path / "plate.png"),
                  script="from build123d import *\nresult = Box(40, 30, 10) - Cylinder(8, 10)")
    assert result["status"] == "ok", result
    step = Path(result["step"])
    assert step.is_file() and step.suffix == ".step"
    assert step.parent.parent == tmp_path.resolve()
    assert step.parent.name.startswith("plate-step-")
    assert calls[0]["step"] == step


def test_plan_is_built_to_a_kept_step(tmp_path, monkeypatch):
    pytest.importorskip("build123d")
    calls = []
    monkeypatch.setattr(render, "render_png", _fake_render(calls))
    plan = {"variables": {"t": 10}, "features": [
        {"type": "sketch", "id": "s", "plane": "Top",
         "shapes": [{"kind": "rectangle", "center": [0, 0], "size": [40, 20]}]},
        {"type": "extrude", "id": "body", "sketch": "s", "operation": "NEW", "depth": "#t"}]}
    result = _run(png_out=str(tmp_path / "plate.png"), plan=plan, values={"t": 5})
    assert result["status"] == "ok", result
    assert Path(result["step"]).is_file()
    assert result["build123d"]["measured"]["volume_mm3"] == pytest.approx(40 * 20 * 5)


def test_gmsh_renderer_hides_the_menu_tree_for_exact_width():
    # The FLTK menu tree (200 px by default) would make the PNG narrower than asked.
    assert 'gmsh.option.setNumber("General.MenuWidth", 0)' in render._RENDER_SCRIPT
