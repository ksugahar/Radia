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
