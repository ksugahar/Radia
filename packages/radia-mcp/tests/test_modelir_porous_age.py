"""Guards: porous sink magnitude and validation of porous and age data.
Assumes: synthetic SI inputs and an implicit unit source for age.
"""
import pytest

from radia_mcp.modelir.flow_laws import porous_pressure_gradient, validate_scalar_laws
from test_modelir_acoustic_laws import api, record, round_trip


def test_porous_reference():
    assert porous_pressure_gradient(1000, 200, (3, 4, 0)) == (-6000, -8000, 0)


@pytest.mark.parametrize("linear,quadratic,porosity,error", [
    (1000, 200, .5, None), (None, 1, None, "linearResistance"),
    (1, None, None, "quadraticResistance"), (-1, 1, None, "linearResistance"),
    (1, -1, None, "quadraticResistance"), (0, 0, None, "positive"),
    (1, 0, 0, "porosity"), (1, 0, 1.1, "porosity"),
])
def test_porous_region(linear, quadratic, porosity, error):
    stage = record()
    material = api(stage, "Solid", "MaterialAPI")
    api(stage, "Region", "RegionAPI", [
        ("porous:" + key, value) for key, value in
        (("linearResistance", linear), ("quadraticResistance", quadratic), ("porosity", porosity))
        if value is not None
    ], [("porous:solidMaterial", [material.GetPath()])])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_scalar_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_scalar_laws(round_trip(stage))


@pytest.mark.parametrize("problem,error", [
    (None, None), ("source", "implicit unit source"),
    ("negative", "nonnegative"), ("transient", "steady"),
    ("schmidt", None), ("invalid schmidt", "turbulentSchmidtNumber"),
])
def test_age(problem, error):
    stage = record()
    flow = api(stage, "Flow", "FieldAPI", [
        ("field:formulation", "fluid"), ("field:flowRegime", "turbulent"),
    ])
    age = api(stage, "Age", "FieldAPI", [
        ("field:formulation", "passive_scalar"), ("field:scalarQuantity", "age"),
        ("field:turbulentSchmidtNumber", .7),
    ], [("field:advectingField", [flow.GetPath()])])
    api(stage, "Study", "StudyAPI", [
        ("study:kind", "transient" if problem == "transient" else "stationary"),
    ])
    if problem == "source":
        api(stage, "Source", "DistributedSourceAPI", [("distributedSource:scalarSource", 1)],
            [("source:field", [age.GetPath()])])
    elif problem == "negative":
        age.GetAttribute("field:ambientScalarValue").Set(-1)
    elif problem == "schmidt":
        age.GetAttribute("field:turbulentSchmidtNumber").Clear()
    elif problem == "invalid schmidt":
        age.GetAttribute("field:turbulentSchmidtNumber").Set(0)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_scalar_laws(stage)
    else:
        validate_scalar_laws(round_trip(stage))


def test_porous_solid_requires_material():
    stage = record()
    api(stage, "Region", "RegionAPI", [
        ("porous:linearResistance", 1), ("porous:quadraticResistance", 0),
    ], [("porous:solidMaterial", ["/Model/Missing"])])
    with pytest.raises(ValueError, match="one material target"):
        validate_scalar_laws(round_trip(stage))
