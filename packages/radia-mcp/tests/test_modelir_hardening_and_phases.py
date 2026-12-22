"""Guards: hardening interpolation and first-phase contact angles.
Assumes: linear interpolation in strain at each tabulated temperature.
"""
from math import pi

import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir.flow_laws import contact_angle_for_phase
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.names import require_known_names
from radia_mcp.modelir.plastic_laws import multilinear_yield_stress


def test_hardening_reference():
    curves = [([0, .1], [100e6, 150e6], None, None),
              ([0, .1], [80e6, 110e6], None, None)]
    mode = dict(temperatures=[300, 400], interpolation="linear_at_equal_plastic_strain")
    assert multilinear_yield_stress(.05, 350, curves, **mode) == pytest.approx(110e6)
    assert multilinear_yield_stress(.05, 325, curves, **mode) == pytest.approx(117.5e6)
    with pytest.raises(ValueError, match="outside"):
        multilinear_yield_stress(.2, 350, curves, **mode)
    with pytest.raises(ValueError, match="temperature"):
        multilinear_yield_stress(.05, 350, curves, temperatures=[300, 400])


def test_contact_angle_phase_side():
    assert contact_angle_for_phase(pi / 3, 0) == pi / 3
    assert contact_angle_for_phase(pi / 3, 1) == pytest.approx(2 * pi / 3)


@pytest.mark.parametrize("error,single_row", [
    (None, True),
    *((error, False) for error in (
        None, "hardeningTemperatures", "table:inputs", "table:values",
        "initialYieldStress", "field:phases", "surfaceTension",
        "contactAngle", "inflowPhase", "initial:phase",
    )),
])
def test_hardening_and_phase_records(error, single_row):
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")

    def make(name, api, **values):
        prim = stage.DefinePrim("/Model/" + name)
        prim.AddAppliedSchema(api + "API")
        for key, value in values.items():
            prim.GetAttribute(key.replace("_", ":", 1)).Set(value)
        return prim

    first = make("First", "Material")
    second = make("Second", "Material")
    plastic = make("Plastic", "PlasticMaterial", plastic_law="multilinear_isotropic",
                   plastic_hardeningTemperatures=[300, 400] if error != "hardeningTemperatures" else [400, 300])
    tables = [make("Table" + str(i), "PropertyTable", table_independentQuantity="equivalent_plastic_strain",
                   table_independentUnit="1", table_dependentUnit="Pa",
                   table_inputs=[0, .1] if error != "table:inputs" else [.01, .1],
                   table_values=[100e6, 150e6] if error != "table:values" else [100e6, 50e6])
              for i in range(2)]
    plastic.GetRelationship("plastic:hardeningTables").SetTargets([table.GetPath() for table in tables])
    if single_row:
        plastic.GetAttribute("plastic:hardeningTemperatures").Set([300])
        plastic.GetRelationship("plastic:hardeningTables").SetTargets([tables[0].GetPath()])
        stage.RemovePrim(tables[1].GetPath())
        tables[0].GetAttribute("table:inputs").Set([0])
        tables[0].GetAttribute("table:values").Set([100e6])
    if error == "initialYieldStress":
        plastic.GetAttribute("plastic:initialYieldStress").Set(100e6)
    flow = make("Flow", "Field", field_formulation="fluid", field_multiphaseModel="volume_of_fluid")
    if error != "surfaceTension":
        flow.GetAttribute("field:surfaceTension").Set(0. if error == "contactAngle" else .07)
    flow.GetRelationship("field:phases").SetTargets(
        [first.GetPath()] if error == "field:phases" else [first.GetPath(), second.GetPath()])
    boundary = make("Boundary", "BoundaryCondition", boundary_contactAngle=pi / 3)
    boundary.GetRelationship("boundary:field").SetTargets([flow.GetPath()])
    boundary.GetRelationship("boundary:inflowPhase").SetTargets(
        [plastic.GetPath() if error == "inflowPhase" else second.GetPath()])
    initial = make("Initial", "InitialCondition")
    initial.GetRelationship("initial:field").SetTargets([flow.GetPath()])
    initial.GetRelationship("initial:phase").SetTargets([first.GetPath()])
    if error != "initial:phase":
        initial.GetRelationship("initial:regions").SetTargets([make("Region", "Region").GetPath()])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_laws(stage)
        return
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    validate_laws(reopened)
