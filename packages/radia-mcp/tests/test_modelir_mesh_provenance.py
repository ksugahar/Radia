import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import ModelIR, SettingObservation
from radia_mcp.modelir.usd_io import read_observations, write_observations


def test_mesh_boolean_round_trip(tmp_path):
    path = tmp_path / "mesh.usda"
    write_observations(path, {"mesh.fluid_middle_nodes": False})
    assert read_observations(path) == {"mesh.fluid_middle_nodes": False}


def test_typed_setting_round_trip():
    setting = SettingObservation("boundary", "in", "boundary_pressure", 1.0,
                                 "stage_export", "inlet_pressure")
    model = ModelIR("test", settings=[setting])
    assert ModelIR.from_dict(model.to_dict()).settings == [setting]
