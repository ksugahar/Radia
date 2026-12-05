"""The lab CAD stance names three tools with one job each and only real tools."""

import re
from pathlib import Path

from radia_mcp.build123d import server
from radia_mcp.build123d.build123d_knowledge import get_build123d_documentation

PACKAGE = Path(__file__).resolve().parents[1]
REMOVED_TOOLS = ("freecad_to_cubit_hex", "any_step_to_cubit_hex", "list_cad_mcp_interop",
                 "freecad_exec_safely", "build123d_try")


def _texts():
    return {"lab_policy": get_build123d_documentation("lab_policy"),
            "README.md": (PACKAGE / "README.md").read_text(encoding="utf-8"),
            "CONTRIBUTING.md": (PACKAGE / "CONTRIBUTING.md").read_text(encoding="utf-8")}


def test_lab_policy_gives_onshape_build123d_and_cubit_their_roles():
    policy = get_build123d_documentation("lab_policy")
    for tool in ("**Onshape**", "**build123d**", "**Cubit**"):
        assert tool in policy
    assert "FreeCAD と OpenSCAD は研究室では使わない" in policy
    assert "friendly" not in policy


def test_cad_stance_does_not_name_removed_tools():
    for name, text in _texts().items():
        for tool in REMOVED_TOOLS:
            assert not re.search(rf"\b{tool}\b", text), (name, tool)


def test_lab_name_is_spelled_sugahara():
    for name, text in _texts().items():
        assert "Sugawara" not in text, name


def test_tools_named_in_the_stance_exist():
    from radia_mcp.cubit import server as cubit_server

    for tool in ("build123d_build_plan", "build123d_render_png", "build123d_to_cubit_hex",
                 "cadquery_to_cubit_hex"):
        assert callable(getattr(server, tool)), tool
    assert callable(cubit_server.cubit_mesh_auto)
