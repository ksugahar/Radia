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


@pytest.mark.parametrize("kind, formulation, options, error", [
    ("transient", "elastic", {"massMatrix": "consistent"}, None),
    ("frequency", "piezoelectric", {"massMatrix": "consistent"}, None),
    ("eigenfrequency", "elastic", {"massMatrix": "consistent"}, None),
    ("stationary", "elastic", {"massMatrix": "consistent"}, "massMatrix"),
    ("transient", "acoustic", {"massMatrix": "consistent"}, "massMatrix"),
    ("transient", "elastic", {"massMatrix": "bad"}, "massMatrix"),
    ("stationary", "elastic", {"freeMotionBalance": "equal_nodal_force"}, None),
    ("stationary", "elastic", {"freeMotionBalance": "equal_nodal_force", "inertiaRelief": True}, "inertiaRelief"),
    ("frequency", "elastic", {"freeMotionBalance": "equal_nodal_force"}, "stationary elastic"),
    ("stationary", "acoustic", {"freeMotionBalance": "equal_nodal_force"}, "stationary elastic"),
    ("stationary", "elastic", {"rigidModeRestraints": ["old"]}, None),
    ("stationary", "elastic", {"rigidModeRestraints": ["nodal_mean_zero"]}, "suppressRigidBodyMotion"),
    ("stationary", "elastic", {"rigidModeRestraints": ["nodal_mean_zero"], "suppressRigidBodyMotion": True}, None),
    ("stationary", "elastic", {"weakSpringStabilization": True}, None),
    ("stationary", "elastic", {"weakSpringLaw": "equal_nodal_stiffness"}, "weakSpringStabilization"),
    ("stationary", "elastic", {"weakSpringRelativeStiffness": .01}, "requires weakSpringLaw"),
    ("stationary", "elastic", {"weakSpringStabilization": True, "weakSpringLaw": "equal_nodal_stiffness"}, "weakSpringRelativeStiffness"),
    ("stationary", "elastic", {"weakSpringStabilization": True, "weakSpringLaw": "equal_nodal_stiffness", "weakSpringRelativeStiffness": 0}, "weakSpringRelativeStiffness"),
    ("stationary", "elastic", {"weakSpringStabilization": True, "weakSpringLaw": "equal_nodal_stiffness", "weakSpringRelativeStiffness": .01}, None),
    ("stationary", "elastic", {"weakSpringStabilization": True, "suppressRigidBodyMotion": True}, "incompatible"),
    ("stationary", "elastic", {"weakSpringStabilization": True, "inertiaRelief": True}, "incompatible"),
    ("stationary", "elastic", {"weakSpringStabilization": True, "freeMotionBalance": "equal_nodal_force"}, "incompatible"),
    ("transient", "elastic", {"weakSpringStabilization": False}, "stationary elastic"),
])
def test_structural_study_options(kind, formulation, options, error):
    """Guards: structural study vocabulary, compatibility, and legacy acceptance.

    Assumes: each study has a single explicit field target.
    """
    stage = record()
    field = api(stage, "Field", "FieldAPI", [("field:formulation", formulation)])
    api(stage, "Study", "StudyAPI", [("study:kind", kind),
        *((f"study:{name}", value) for name, value in options.items())],
        [("study:fields", [field.GetPath()])])
    stage = round_trip(stage, check_names=not error)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_solid_laws(stage)
    else:
        validate_solid_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_solid_laws(stage)


@pytest.mark.parametrize("kind, formulation, law, error", [
    ("transient", "elastic", "zero", None),
    ("transient", "piezoelectric", "equilibrium", None),
    ("frequency", "elastic", "equilibrium", "transient study"),
    ("transient", "acoustic", "equilibrium", "initial:field"),
    ("transient", "elastic", "bad", "initial:accelerationLaw"),
])
def test_initial_acceleration_law(kind, formulation, law, error):
    """Guards: the initial acceleration law applies to transient structural fields.

    Assumes: the condition targets the one field of the study.
    """
    stage = record()
    field = api(stage, "Field", "FieldAPI", [("field:formulation", formulation)])
    api(stage, "Study", "StudyAPI", [("study:kind", kind)], [("study:fields", [field.GetPath()])])
    api(stage, "Initial", "InitialConditionAPI", [("initial:accelerationLaw", law)],
        [("initial:field", [field.GetPath()])])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_solid_laws(round_trip(stage))
    else:
        validate_solid_laws(round_trip(stage))


@pytest.mark.parametrize("issue,error", [
    (None, None), ("planar", "jointForceDistribution.*three-dimensional"),
    ("axisymmetric", "jointForceDistribution.*three-dimensional"),
    ("kind", "jointForceDistribution.*joint_load"),
    ("nonlinear", "geometricNonlinearity"), ("version", "jointForceDistribution.*1.2.0"),
])
def test_uniform_joint_distribution(issue, error):
    """Guards: uniform joint distribution scope and its version gate.

    Assumes: elastic supports on an undeformed mesh.
    """
    stage = record()
    model = stage.GetDefaultPrim()
    model.GetAttribute("model:irVersion").Set("1.1.0" if issue == "version" else "1.2.0")
    model.ApplyAPI("ModelSpaceAPI")
    model.GetAttribute("space:kind").Set(issue if issue in ("planar", "axisymmetric") else "three_dimensional")
    field = api(stage, "Elastic", "FieldAPI", [("field:formulation", "elastic")])
    for path in ("/Model/A", "/Model/B"):
        stage.DefinePrim(path)
    values = [("boundary:jointForceDistribution", "uniform_over_area")]
    if issue != "kind":
        values += [("boundary:jointForce", 10), ("boundary:jointLateralConstraint", True)]
    values.append(("boundary:kind", "fixed_displacement" if issue == "kind" else "joint_load"))
    api(stage, "Joint", "BoundaryConditionAPI", values, [
        ("boundary:field", [field.GetPath()]), ("boundary:supports", ["/Model/A"]),
        ("boundary:pairedSupport", ["/Model/B"]),
    ])
    if issue == "nonlinear":
        api(stage, "Study", "StudyAPI", [("study:geometricNonlinearity", True)],
            [("study:fields", [field.GetPath()])])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_solid_laws(round_trip(stage))
    else:
        validate_solid_laws(round_trip(stage))


def test_uniform_joint_nodal_resultants():
    """Guards: consistent tri6 forces and normalization by each side's mesh area.

    Assumes: a rectangle of area two and a triangle of area one half.
    """
    import numpy as np

    from radia_mcp.modelir.solid_laws import uniform_joint_nodal_forces

    def face(corners):
        corners = np.asarray(corners, dtype=float)
        return np.vstack((corners, (corners + corners[[1, 2, 0]]) / 2))

    primary = [face([(0, 0, 0), (2, 0, 0), (2, 1, 0)]),
               face([(0, 0, 0), (2, 1, 0), (0, 1, 0)])]
    secondary = [face([(2/3, 1/6, 3), (5/3, 1/6, 3), (2/3, 7/6, 3)])]
    first, second = uniform_joint_nodal_forces(primary, secondary, 12)
    assert first.sum(axis=(0, 1)) == pytest.approx([0, 0, 12])
    assert second.sum(axis=(0, 1)) == pytest.approx([0, 0, -12])
    assert first[:, :3] == pytest.approx(np.zeros((2, 3, 3)))
    assert first[:, 3:, 2] == pytest.approx(np.full((2, 3), 2))
    assert second[0, :3] == pytest.approx(np.zeros((3, 3)))
    assert second[0, 3:, 2] == pytest.approx([-4, -4, -4])
