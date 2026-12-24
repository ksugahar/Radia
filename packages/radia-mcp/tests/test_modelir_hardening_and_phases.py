"""Guards: hardening interpolation and first-phase contact angles.
Assumes: linear interpolation in strain at each tabulated temperature.
"""
from math import pi

import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.flow_laws import contact_angle_for_phase
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.names import require_known_names
from radia_mcp.modelir.plastic_laws import (
    multilinear_hardening_tangent, multilinear_yield_stress, uniaxial_back_stress,
)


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


@pytest.mark.parametrize("error,single_row,law_case", [
    (None, True, "isotropic"),
    ("hardeningTables", False, "empty_tables"),
    ("hardeningTemperatures", False, "short_table_list"),
    *((error, False, "isotropic") for error in (
        None, "hardeningTemperatures", "table:inputs", "table:values",
        "initialYieldStress", "field:phases", "surfaceTension",
        "contactAngle", "inflowPhase", "initial:phase",
    )),
    *((None, False, case) for case in ("kinematic", "missing_model", "wrong_model",
                                      "foreign_model", "extrapolation", "too_few", "no_grid", "legacy")),
])
def test_hardening_and_phase_records(error, single_row, law_case):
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
              for i in range(9 if law_case == "short_table_list" else 2)]
    plastic.GetRelationship("plastic:hardeningTables").SetTargets([table.GetPath() for table in tables])
    if law_case == "empty_tables":
        plastic.GetRelationship("plastic:hardeningTables").SetTargets([])
    if law_case == "short_table_list":
        plastic.GetAttribute("plastic:hardeningTemperatures").Set(list(range(300, 400, 10)))
    if single_row:
        plastic.GetAttribute("plastic:hardeningTemperatures").Set([300])
        plastic.GetRelationship("plastic:hardeningTables").SetTargets([tables[0].GetPath()])
        stage.RemovePrim(tables[1].GetPath())
        tables[0].GetAttribute("table:inputs").Set([0])
        tables[0].GetAttribute("table:values").Set([100e6])
    if error == "initialYieldStress":
        plastic.GetAttribute("plastic:initialYieldStress").Set(100e6)
    if law_case in ("kinematic", "missing_model", "wrong_model"):
        plastic.GetAttribute("plastic:law").Set("multilinear_kinematic")
    if law_case in ("kinematic", "wrong_model", "foreign_model"):
        plastic.GetAttribute("plastic:kinematicModel").Set(
            "unknown" if law_case == "wrong_model" else "accumulated_strain_modulus"
        )
    if law_case in ("extrapolation", "too_few", "no_grid"):
        plastic.GetAttribute("plastic:hardeningTemperatureExtrapolation").Set("linear_nearest_two_tables")
    if law_case == "too_few":
        plastic.GetAttribute("plastic:hardeningTemperatures").Set([300])
        plastic.GetRelationship("plastic:hardeningTables").SetTargets([tables[0].GetPath()])
    if law_case == "no_grid":
        plastic.GetAttribute("plastic:hardeningTemperatures").Clear()
    if law_case == "legacy":
        root.GetAttribute("model:irVersion").Set("1.0.0")
        plastic.GetAttribute("plastic:law").Set("bilinear_isotropic")
        plastic.GetAttribute("plastic:initialYieldStress").Set(100e6)
        plastic.GetAttribute("plastic:isotropicHardeningModulus").Set(1e9)
        plastic.GetAttribute("plastic:yieldFunction").Set("von_mises")
        plastic.GetAttribute("plastic:stressStrainMeasure").Set("true")
        plastic.AddAppliedSchema("ElasticMaterialAPI")
        plastic.GetAttribute("elastic:youngModulus").Set(200e9)
        plastic.GetAttribute("elastic:poissonRatio").Set(.3)
        plastic.GetAttribute("plastic:hardeningTemperatures").Clear()
        plastic.GetRelationship("plastic:hardeningTables").ClearTargets(True)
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
    law_error = {"wrong_model": "kinematicModel", "foreign_model": "kinematicModel",
                 "too_few": "at least two tables", "no_grid": "hardeningTemperatures"}.get(law_case)
    if law_error:
        with pytest.raises(ValueError, match=law_error):
            require_known_names(reopened)
            validate_laws(reopened)
    else:
        require_known_names(reopened)
        validate_laws(reopened)


def test_kinematic_reference():
    curves = [([0, .002, .01], [200, 300, 380], None, "linear_last_two_rows")]
    radius = multilinear_yield_stress(0, 25, curves)
    stress = multilinear_yield_stress(.004, 25, curves)
    back = uniaxial_back_stress(0, 0, .004, 1, 25, curves)
    assert (stress, back) == pytest.approx((320, 120))
    assert (-stress, back - radius) == pytest.approx((-320, -80))
    assert (-multilinear_yield_stress(.006, 25, curves),
            uniaxial_back_stress(back, .004, .006, -1, 25, curves) - radius) == pytest.approx((-340, -100))
    assert multilinear_hardening_tangent(.002, 25, curves) == pytest.approx(10000)
    assert multilinear_hardening_tangent(.01, 25, curves) == pytest.approx(10000)
    inputs, stresses, lower, _ = curves[0]
    assert multilinear_hardening_tangent(.01, 25, [(inputs, stresses, lower, "constant")]) == 0
    with pytest.raises(ValueError, match="no hardening tangent"):
        multilinear_hardening_tangent(.01, 25, [(inputs, stresses, lower, None)])


def test_temperature_extrapolation_and_back_stress():
    curves = [([0, .002, .01], [s * factor for s in (200, 300, 380)], None, "constant")
              for factor in (1, .9, .5)]
    options = {"temperatures": [25, 75, 100], "interpolation": "linear_at_equal_plastic_strain"}
    for rule, factors in [("constant", (.5, 1)), ("linear_nearest_two_tables", (.18, 1.05))]:
        for temperature, factor in zip((120, 0), factors):
            assert multilinear_yield_stress(.004, temperature, curves, extrapolation=rule,
                                            **options) == pytest.approx(320 * factor)
    assert uniaxial_back_stress(120, .004, .004, 1, 100, curves, **options) == 120
    with pytest.raises(ValueError, match="extrapolation"):
        multilinear_yield_stress(.004, 120, curves, **options)
    with pytest.raises(ValueError, match="initial yield stress"):
        multilinear_yield_stress(.004, 150, curves, extrapolation="linear_nearest_two_tables", **options)
    curves[-1] = ([0, .002, .01], [100, 100, 100], None, "constant")
    with pytest.raises(ValueError, match="slope"):
        multilinear_yield_stress(.004, 120, curves, extrapolation="linear_nearest_two_tables", **options)


@pytest.mark.parametrize("temperature, expected", [(20, 193.0), (90, 361.0)])
def test_temperature_extrapolation_on_common_strain_range(temperature, expected):
    """Guards: extrapolation checks only the common strain domain.
    Assumes: temperature and strain interpolation are piecewise linear.
    """
    from radia_mcp.modelir.plastic_laws import multilinear_yield_stress

    curves = (((0, .002, .01), (200, 210, 250), None, None),
              ((0, .002), (320, 330), None, None))
    options = dict(temperatures=(25, 75), extrapolation="linear_nearest_two_tables")
    assert multilinear_yield_stress(.001, temperature, curves, **options) == pytest.approx(expected)
    softening = (curves[0], ((0, .002), (320, 320), None, None))
    with pytest.raises(ValueError, match="slope must be nonnegative"):
        multilinear_yield_stress(.001, 90, softening, **options)
