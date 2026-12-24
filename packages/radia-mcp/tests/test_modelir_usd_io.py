import tempfile
import unittest
from pathlib import Path

import pytest

pytest.importorskip("pxr")

from pxr import Usd

from radia_mcp.modelir.usd_io import read_model, read_observations, write_model, write_observations


class ObservationRoundTrip(unittest.TestCase):
    def test_stable_bytes_and_small_exact_weight(self):
        observations = {
            "geometry.boxes": [{"name": "plate", "material": "copper", "origin": [0, 0, 0.001],
                                "size": [0.05, 0.025, 0.0005]}],
            "physics": ["electrostatic", "solid_mechanics"],
            "geometry.spatial_formulation": "planar",
            "boundary['hot'].electric_potential.time_multiplier[6]": {
                "time_s": 0.0000125, "weight": 2.56805e-17,
            },
            "material['copper'].density": 8960.0,
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            write_observations(path / "first.usda", observations)
            self.assertTrue(Usd.SchemaRegistry().FindAppliedAPIPrimDefinition("PhysicalQuantityAPI"))
            readback = read_observations(path / "first.usda")
            self.assertEqual(readback, observations)
            write_observations(path / "second.usda", readback)
            self.assertEqual((path / "first.usda").read_bytes(), (path / "second.usda").read_bytes())


@pytest.mark.parametrize("version", ["0.8", "1.0.0", "1.1.0"])
@pytest.mark.parametrize("declaration", ['int model:record:materials = 1',
                                        'string model:record:materials = "broken"',
                                        'string model:record:materials = "null"'])
def test_bad_record_is_diagnosed(tmp_path, version, declaration):
    """Guards: Public reads report malformed record attributes consistently."""
    path = tmp_path / "model.usda"
    path.write_text(f"""#usda 1.0
(defaultPrim = "Model")
def Scope "Model" (prepend apiSchemas = ["ModelNameAPI"])
{{
    string model:name = "example"
    string model:irVersion = "{version}"
    {declaration}
}}
""", encoding="utf8", newline="\n")
    with pytest.raises(ValueError, match="/Model: model:record:materials"):
        read_model(path)



@pytest.mark.parametrize("version", ["0.8", "1.0.0", "1.1.0"])
def test_absent_optional_record_fields_round_trip(tmp_path, version):
    """Guards: Published JSON null encodings still represent absent optional fields."""
    from radia_mcp.modelir import ModelIR

    expected = ModelIR(name="optional fields")
    path = tmp_path / "model.usda"
    write_model(path, expected)
    text = path.read_text(encoding="utf8")
    for name in ("motor", "design_problem", "axisymmetric_circuit"):
        assert f'string model:record:{name} = "null"' in text
    stage = Usd.Stage.Open(str(path))
    stage.GetDefaultPrim().GetAttribute("model:record:study").Set("null")
    text = stage.GetRootLayer().ExportToString()
    path.write_text(text.replace('model:irVersion = "1.1.0"', f'model:irVersion = "{version}"'),
                    encoding="utf8", newline="\n")
    assert read_model(path) == expected



def test_nested_malformed_record_reports_value_error(tmp_path):
    """Guards: A malformed source table cannot leak a TypeError from read_model."""
    import json

    from radia_mcp.modelir import ModelIR

    path = tmp_path / "malformed.usda"
    write_model(path, ModelIR(name="malformed"))
    stage = Usd.Stage.Open(str(path))
    prim = stage.GetDefaultPrim()
    prim.GetAttribute("model:record:study").Set(json.dumps({"kind": "transient"}))
    prim.GetAttribute("model:record:sources").Set(json.dumps([{
        "name": "drive", "kind": "coil", "domain": "winding",
        "time_multiplier": {
            "independent_quantity": "time", "dependent_quantity": "multiplier", "samples": 1,
        },
    }]))
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError, match="/Model: invalid model:record data"):
        read_model(path)
