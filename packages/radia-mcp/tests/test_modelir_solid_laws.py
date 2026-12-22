"""Guards: joint load direction and support pairing, thermoelastic sign and coupling.
Assumes: synthetic isotropic properties and model-axis centroids.
"""
import pytest

from radia_mcp.modelir.materials import material_completeness
from radia_mcp.modelir.solid_laws import (
    joint_load_forces, thermoelastic_heat_source, validate_solid_laws,
)
from test_modelir_acoustic_laws import api, record, round_trip


def test_joint_force():
    assert joint_load_forces((0, 0, 0), (0, 0, 2), 10) == ((0, 0, 10), (0, 0, -10))
    with pytest.raises(ValueError, match="coincide"):
        joint_load_forces((0, 0, 0), (0, 0, 0), 10)


def test_thermoelastic_heat():
    assert thermoelastic_heat_source(300, 1e-5, 1e10, 2e10, 1e-3) == pytest.approx(-2.1e5)


@pytest.mark.parametrize("problem,error", [
    (None, None), ("overlap", "disjoint"), ("empty", "nonempty"),
    ("flag", "jointLateralConstraint"), ("force", "jointForce"),
])
def test_joint_record(problem, error):
    stage = record()
    field = api(stage, "Elastic", "FieldAPI", [("field:formulation", "elastic")])
    for path in ("/Model/A", "/Model/B"):
        stage.DefinePrim(path)
    secondary = {"overlap": ["/Model/A"], "empty": []}.get(problem, ["/Model/B"])
    joint = api(stage, "Joint", "BoundaryConditionAPI", [
        ("boundary:kind", "joint_load"), ("boundary:jointForce", 10),
        ("boundary:jointLateralConstraint", False),
    ], [("boundary:field", [field.GetPath()]), ("boundary:supports", ["/Model/A"]),
        ("boundary:pairedSupport", secondary)])
    if problem == "flag":
        joint.GetAttribute("boundary:jointLateralConstraint").Clear()
    if problem == "force":
        joint.GetAttribute("boundary:jointForce").Clear()
    if error:
        with pytest.raises(ValueError, match=error):
            validate_solid_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_solid_laws(round_trip(stage))


@pytest.mark.parametrize("kind,quantity,temperature,problem,error", [
    ("frequency", "thermoelastic_damping", 300, None, None),
    ("eigenfrequency", "thermoelastic_damping", 300, None, None),
    ("stationary", "thermoelastic_damping", 300, None, "frequency"),
    ("frequency", "thermoelastic_damping", None, None, "referenceTemperature"),
    ("frequency", "thermoelastic_damping", 0, None, "referenceTemperature"),
    ("frequency", "thermoelastic_damping", 300, "two elastic", "one elastic"),
    ("frequency", "thermoelastic_damping", 300, "anisotropic", "isotropic"),
    ("stationary", "temperature", None, None, None),
])
def test_coupling_record(kind, quantity, temperature, problem, error):
    stage = record()
    thermal = api(stage, "Fields/Thermal", "FieldAPI", [
        ("field:formulation", "elastic" if problem == "two elastic" else "thermal"),
    ])
    elastic = api(stage, "Fields/Elastic", "FieldAPI", [("field:formulation", "elastic")])
    api(stage, "Study", "StudyAPI", [("study:kind", kind)])
    material = api(stage, "Material", "MaterialAPI")
    api(stage, "Regions/Region", "RegionAPI", targets=[("region:material", [material.GetPath()])])
    if problem == "anisotropic":
        material.AddAppliedSchema("ElasticMaterialAPI")
        assert material.GetAttribute("elastic:stiffnessTensor").Set([1.] * 36)
    coupling = api(stage, "Coupling", "CouplingAPI", [("coupling:quantity", quantity)], [
        ("coupling:sourceField", [thermal.GetPath()]), ("coupling:targetField", [elastic.GetPath()]),
    ])
    if temperature is not None:
        coupling.GetAttribute("coupling:referenceTemperature").Set(temperature)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_solid_laws(stage)
    else:
        stage = round_trip(stage)
        validate_solid_laws(stage)
        assert ("thermalExpansionCoefficient" in str(material_completeness(stage))) == (quantity == "temperature")



@pytest.mark.parametrize("name,attr,value,kind", [
    ("BoundaryConditionAPI", "boundary:jointForce", 0, ("boundary:kind", "fixed_displacement")),
    ("BoundaryConditionAPI", "boundary:jointLateralConstraint", False,
     ("boundary:kind", "fixed_displacement")),
    ("CouplingAPI", "coupling:referenceTemperature", 300, ("coupling:quantity", "temperature")),
])
def test_reject_ignored_solid_words(name, attr, value, kind):
    stage = record()
    api(stage, "Description", name, [kind, (attr, value)])
    stage = round_trip(stage)
    with pytest.raises(ValueError, match=attr):
        validate_solid_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_solid_laws(stage)
