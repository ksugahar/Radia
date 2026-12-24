"""Verify the published CAD mesh format against the reader."""
import json
from pathlib import Path
import re
import shutil

import pytest

pytest.importorskip("numpy")

from radia_mcp import cad_mesh
from radia_mcp.cad_mesh import model
from radia_mcp.cad_mesh._coils import NEEDED, check_row

DOCS = Path(__file__).resolve().parents[1] / "docs" / "cad-mesh"
EXAMPLE = DOCS / "conformance" / "tetrahedron"


def test_specification_field_sets():
    section = (DOCS / "spec-v1.md").read_text(encoding="utf-8").split("## JSON field sets", 1)[1]
    documented = {
        name: frozenset(re.findall(r"`([^`]+)`", fields))
        for name, fields in re.findall(r"^\| `([^`]+)` \| (.+) \|$", section, re.MULTILINE)
    }
    assert documented == {
        **model._JSON_FIELDS,
        "coil": NEEDED | {"region"},
        "segment": {"to_mm"},
        "arc": {"center_mm", "angle_deg"},
    }
    for record, keys in model._JSON_FIELDS.items():
        model._json_fields(dict.fromkeys(keys), record)
        with pytest.raises(cad_mesh.ModelError, match="unknown keys"):
            model._json_fields({"unrecognized": None}, record)
    row = dict.fromkeys(NEEDED)
    row["path"] = [{"to_mm": [1, 0, 0]}, {"center_mm": [0, 0, 0], "angle_deg": 180}]
    check_row("winding", row)
    with pytest.raises(cad_mesh.ModelError):
        check_row("winding", {**row, "unrecognized": None})


@pytest.mark.parametrize("change, reason", [
    ({"format": "cad-mesh/draft-4"}, "format"),
    ({"unrecognized": True}, "unknown keys"),
])
def test_conformance_and_reader_rejection(tmp_path, change, reason):
    folder = tmp_path / "example"
    shutil.copytree(EXAMPLE, folder)
    data, mesh = cad_mesh.load(folder)
    assert data["format"] == "cad-mesh/1.0.0"
    assert mesh.numbers("regions") == {1}
    path = folder / "model.json"
    path.write_text(json.dumps({**data, **change}), encoding="utf-8")
    with pytest.raises(cad_mesh.ModelError, match=reason):
        cad_mesh.load(folder)


def test_specification_selector_table():
    text = (DOCS / "spec-v1.md").read_text(encoding="utf-8")
    rows = re.findall(r"^\| (region|face), `by: (\w+)`(?:, (\w+)[\w ]*)? \| (.*?) ?\| ?(yes)? ?\|$", text, re.MULTILINE)
    documented = {(f"{group}s", f"{by} {variant}".strip()): set(re.findall(r"`(\w+)`", keys)) for group, by, variant, keys, _ in rows}
    assert documented == {key: set(tests) for key, tests in model._FIND.items()}
    assert all((yes == "yes") == (group == "face") for group, *_, yes in rows)


SHAPE = {"by": "shape", "shape": "a.step"}
FEATURE = {"by": "recipe", "feature": "f", "side": "side"}


@pytest.mark.parametrize("group, row, reason", [
    ("faces", {"find": {**SHAPE, "faces": [0], "region": "body"}}, None),
    ("faces", {"find": {"by": "outer", "region": "body"}}, None),
    ("faces", {"find": {"by": "recipe", "outer": True}}, None),
    ("faces", {"find": {"by": "recipe", "plane": "Top", "offset": "#h"}}, None),
    ("faces", {"find": {**FEATURE, "shape": 0, "edge": 1, "copy": 0, "all": False}}, None),
    ("regions", {"find": {**SHAPE, "bodies": [0]}, "cad_volume_m3": 1.0}, None),
    ("regions", {"point": [0, "#a", 1], "feature": "f", "copy": 1}, None),
    ("faces", {"find": {**SHAPE, "faces": [0], "plane": "Top", "offset": 77}}, "find by shape has no"),
    ("faces", {"find": {**SHAPE, "faces": [0], "side": "start"}}, "find by shape has no"),
    ("faces", {"find": {"by": "outer", "outer": True}}, "find by outer has no"),
    ("faces", {"find": {"by": "recipe", "plane": "Top", "feature": "f"}}, "has no"),
    ("faces", {"find": {"by": "recipe"}}, "needs outer, plane or feature"),
    ("faces", {"find": {**FEATURE, "all": 1}}, "wrong value for .'all'"),
    ("faces", {"find": {**FEATURE, "copy": True}}, "wrong value for .'copy'"),
    ("faces", {"find": {"by": "recipe", "outer": 1}}, "wrong value for .'outer'"),
    ("faces", {"find": None}, None),
    ("faces", {"find": SHAPE}, "needs .'faces'"),
    ("faces", {"find": {"by": "shape", "faces": [0]}}, "needs .'shape'"),
    ("faces", {"find": {**SHAPE, "faces": []}}, "wrong value for .'faces'"),
    ("faces", {"find": {**SHAPE, "faces": [-1]}}, "wrong value for .'faces'"),
    ("faces", {"find": {"by": "recipe", "feature": "f"}}, "needs .'side'"),
    ("regions", {"find": SHAPE}, "needs .'bodies'"),
    ("faces", {"find": {}}, "find by recipe, shape or outer"),
    ("regions", {"find": {**SHAPE, "bodies": [0], "faces": [1]}}, "find by shape has no"),
    ("regions", {"find": {**SHAPE, "bodies": [0], "region": "body"}}, "find by shape has no"),
    ("faces", {"cad_volume_m3": 1.0}, "unknown keys"),
    ("edges", {"mesh_volume_m3": 1.0}, "unknown keys"),
    ("nodes", {"cad_volume_m3": 1.0}, "unknown keys"),
    ("regions", {"copy": "x", "feature": "f1"}, "go together"),
    ("regions", {"point": [0, 0, 0], "copy": "x", "feature": "f1"}, "go together"),
    ("regions", {"point": [0, 0, 0], "feature": "f1"}, "go together"),
    ("regions", {"point": [0, True, 0]}, "three coordinates"),
    ("shapes", {"kind": "sat"}, "not its suffix"),
])
def test_reader_refuses_what_it_would_not_use(tmp_path, group, row, reason):
    """Guards: keys of another selector and values of a wrong type are refused when a folder is read."""
    source = tmp_path / "a.step"
    source.write_text("shape", encoding="utf-8")
    folder = tmp_path / "folder"
    cad_mesh.save(folder, {"recipe": {"plan": {}}, "regions": {"body": {"origin": "person"}}}, shapes=[(source, "a.step", "mm")])
    path = folder / "model.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    if group == "shapes":
        data["shapes"][0].update(row)
    else:
        data[group]["named"] = {"origin": "person", **row}
    path.write_text(json.dumps(data), encoding="utf-8")
    if reason is None:
        cad_mesh.load(folder)
    else:
        with pytest.raises(cad_mesh.ModelError, match=reason):
            cad_mesh.load(folder)
