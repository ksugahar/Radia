"""Guards: scalar surface-radiation record constraints and outward heat flux.
Assumes: unit view factor to a black ambient and the stated Stefan-Boltzmann constant.
"""

from dataclasses import replace

import pytest

pytest.importorskip("pxr")
from radia_mcp.modelir import BoundaryCondition, ModelIR, PropertyTable
from radia_mcp.modelir.thermal_laws import surface_radiation_flux
from radia_mcp.modelir.usd_io import read_model, write_model


RADIATION = BoundaryCondition("wall", "surface_radiation", surface_emissivity=.4,
                              radiation_ambient_temperature=293.15)


def test_radiation_flux():
    assert surface_radiation_flux(1000, 293.15, .4) == pytest.approx(22513.991307997, abs=1e-8)
    assert surface_radiation_flux(293.15, 293.15, .4) == 0
    assert surface_radiation_flux(293.15, 1000, .4) < 0


def test_radiation_roundtrip(tmp_path):
    convection = BoundaryCondition("wall", "convection", value=293.15, convection_coefficient=2)
    model = ModelIR("wall", boundary_conditions=[convection, RADIATION])
    record = model.to_dict()
    assert set(record["boundary_conditions"][0]) == {
        "boundary", "kind", "value", "time_multiplier", "convection_coefficient", "spatial_samples",
    }
    path = tmp_path / "wall.usda"
    write_model(path, model)
    assert read_model(path) == ModelIR.from_dict(record) == model


@pytest.mark.parametrize("changes,match", [
    ({"kind": "convection"}, "require surface_radiation"),
    ({"surface_emissivity": None}, "emissivity"),
    ({"surface_emissivity": -1}, "emissivity"),
    ({"surface_emissivity": 1.01}, "emissivity"),
    ({"surface_emissivity": float("nan")}, "emissivity"),
    ({"radiation_ambient_temperature": None}, "ambient_temperature"),
    ({"radiation_ambient_temperature": 0}, "ambient_temperature"),
    ({"radiation_ambient_temperature": float("inf")}, "ambient_temperature"),
    ({"value": 0}, "forbids"),
    ({"convection_coefficient": 0}, "forbids"),
    ({"spatial_samples": [[0, 0, 0, 1]]}, "forbids"),
    ({"time_multiplier": PropertyTable("time", "multiplier", [[0, 1]])}, "forbids"),
])
def test_radiation_rejections(tmp_path, changes, match):
    model = ModelIR("wall", boundary_conditions=[replace(RADIATION, **changes)])
    with pytest.raises(ValueError, match=match):
        write_model(tmp_path / "wall.usda", model)


def test_solve_refuses_study_radiation_override(tmp_path):
    from pxr import Usd
    from radia_mcp.modelir.solve import SolveModelIR

    path = tmp_path / "wall.usda"
    write_model(path, ModelIR("wall", boundary_conditions=[RADIATION]))
    stage = Usd.Stage.Open(str(path))
    root = stage.GetDefaultPrim()
    root.GetAttribute("model:irVersion").Set("1.2.0")
    study = stage.DefinePrim(root.GetPath().AppendChild("RadiationStudy"))
    study.ApplyAPI("StudyAPI")
    study.GetAttribute("study:stefanBoltzmannConstant").Set(6e-8)
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError, match="does not support ModelIR features: .*surface_radiation"):
        SolveModelIR(path)
