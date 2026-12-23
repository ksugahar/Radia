"""Exercise the build123d server's CAD mesh tools."""
import json

import pytest

pytest.importorskip("numpy")
pytest.importorskip("scipy")

from radia_mcp import cad_mesh as cm
from radia_mcp.build123d import server
from test_cad_mesh_core import step  # noqa: F401
from test_cad_mesh_persistence_and_selectors import plate


def test_cad_mesh_tools_carry_names_from_shortened_row(tmp_path, step):
    b, write = step
    old_path = write("old", plate(b, 10, 30, 50))
    edited_path = write("edited", plate(b, 10, 30))
    old = cm.read(old_path)

    def hole(x):
        return [face.number for face in old.faces
                if face.kind == "cylinder" and abs(face.native.axis_of_rotation.position.X - x) < 1e-4]

    names = {
        name: {"origin": "person", "find": {"by": "shape", "shape": "old.step", "faces": hole(x)}}
        for name, x in (("bolt", 30), ("gone", 50))
    }
    source = tmp_path / "source"
    output = tmp_path / "output"
    cm.save(source, {"faces": names}, shapes=[(old_path, "old.step", "mm")])
    assert json.loads(server.inspect_cad_mesh_folder(str(source)))["status"] == "ok"
    assert json.loads(server.inspect_cad_mesh_names(str(source)))["names"]["faces"] == ["bolt", "gone"]

    args = (str(source), "old.step", str(edited_path), str(output))
    result = json.loads(server.carry_cad_mesh_names(*args))
    limitation = "The end of a row removed cannot be told from the row moved."
    assert limitation in server.carry_cad_mesh_names.__doc__
    assert result["limit"] == limitation
    assert result["names"]["faces"]["bolt"]["status"] == cm.KEPT
    assert result["questions"]["faces"]["gone"]["status"] == cm.ASK
    assert sorted(cm.load(output)[0]["faces"]) == ["bolt"]
    assert json.loads(server.carry_cad_mesh_names(*args))["status"] == "error"
    assert json.loads(server.carry_cad_mesh_names(*args, overwrite=True))["status"] == "ok"
