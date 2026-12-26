"""Reference calculations and USD validation for elastic study options."""

from math import exp

import numpy as np
import pytest
from numpy.polynomial.legendre import leggauss

from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.names import scan_names
from radia_mcp.modelir.prony_laws import hereditary_increment, relaxation_modulus
from test_modelir_acoustic_laws import api, round_trip
from test_modelir_finite_strain import set_space, strain_record


HEREDITARY = "study:hereditaryIntegration"


def solid_record():
    stage, field, study = strain_record()
    region = api(stage, "Region", "RegionAPI", targets=[("region:material", ["/Model/Material"])])
    material = api(stage, "Material", "MaterialAPI", [("material:density", 2.)])
    api(stage, "Material", "ElasticMaterialAPI", [
        ("elastic:youngModulus", 10.), ("elastic:poissonRatio", .25),
    ])
    field.GetRelationship("field:regions").SetTargets([region.GetPath()])
    study.GetRelationship("study:fields").SetTargets([field.GetPath()])
    return stage, field, study, material


def add_prony(material):
    material.GetAttribute("prony:deviatoricRatios").Set([.2, .35])
    material.GetAttribute("prony:deviatoricTimes").Set([.5, 2.])


def test_plane_stress_refuses_prony():
    stage, _, study, material = solid_record()
    study.GetAttribute("study:kind").Set("transient")
    set_space(stage, "planar", "plane_stress")
    validate_laws(round_trip(stage))
    add_prony(material)
    with pytest.raises(ValueError, match="prony:deviatoricRatios.*plane stress"):
        validate_laws(round_trip(stage))


def assert_version_gate(stage, name):
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.1.0")
    assert any(name in message and "requires ModelIR 1.2.0" in message
               for _, message in scan_names(stage)["rejected"])
    version.Set("1.2.0")


def test_hereditary_record():
    stage, field, study, material = solid_record()
    word = study.GetAttribute(HEREDITARY)
    word.Set("exponential_constant_rate")
    study.GetAttribute("study:kind").Set("transient")
    with pytest.raises(ValueError, match=HEREDITARY):
        validate_laws(round_trip(stage))
    add_prony(material)
    validate_laws(round_trip(stage))
    assert_version_gate(stage, HEREDITARY)
    word.Set("other")
    with pytest.raises(ValueError, match=HEREDITARY):
        validate_laws(stage)
    word.Set("exponential_constant_rate")
    study.GetAttribute("study:kind").Set("frequency")
    with pytest.raises(ValueError, match=HEREDITARY):
        validate_laws(stage)
    study.GetAttribute("study:kind").Set("stationary")
    study.GetAttribute("study:loadStepCount").Set(2)
    study.GetAttribute("study:loadStepTimes").Set([1., 3.])
    validate_laws(round_trip(stage))
    field.GetRelationship("field:regions").ClearTargets(True)
    validate_laws(round_trip(stage))


def test_shift_temperature_rejects_nonzero_expansion():
    stage, _, study, material = solid_record()
    add_prony(material)
    material.GetAttribute("prony:shiftLaw").Set("arrhenius")
    material.GetAttribute("prony:referenceTemperature").Set(300.)
    material.GetAttribute("prony:activationEnergy").Set(5000.)
    study.GetAttribute("study:mechanicalConstantTemperature").Set(True)
    study.GetAttribute("study:mechanicalTemperature").Set(320.)
    validate_laws(round_trip(stage))
    material.GetAttribute("material:thermalExpansionCoefficient").Set(1e-5)
    with pytest.raises(ValueError, match="study:mechanicalConstantTemperature"):
        validate_laws(round_trip(stage))


def test_timed_temperature_stages_with_finite_strain():
    """A stationary study with timed stages may use temperature for the shift alone."""
    stage, _, study, material = solid_record()
    add_prony(material)
    material.GetAttribute("prony:shiftLaw").Set("arrhenius")
    material.GetAttribute("prony:referenceTemperature").Set(300.)
    material.GetAttribute("prony:activationEnergy").Set(5000.)
    material.GetAttribute("material:thermalExpansionCoefficient").Set(0.)
    for name, value in {
        HEREDITARY: "exponential_constant_rate", "study:kind": "stationary",
        "study:geometricNonlinearity": True, "study:loadSequence": "temperature_stages",
        "study:loadStepTemperatureMode": "uniform_absolute", "study:loadStepState": "continue_previous",
        "study:loadStepCount": 2, "study:loadStepDivisions": [5, 5],
        "study:loadStepTemperatures": [300., 340.], "study:stressFreeTemperature": 300.,
    }.items():
        study.GetAttribute(name).Set(value)
    with pytest.raises(ValueError, match="timed stationary load steps"):
        validate_laws(round_trip(stage))
    study.GetAttribute("study:loadStepTimes").Set([10., 50.])
    validate_laws(round_trip(stage))
    material.GetAttribute("prony:shiftLaw").Set("none")
    for name in ("prony:referenceTemperature", "prony:activationEnergy"):
        material.RemoveProperty(name)
    with pytest.raises(ValueError, match="study:loadStepTemperatures"):
        validate_laws(round_trip(stage))


def test_history_matches_convolution_and_relaxation():
    times = [0., .2, .9, 1.6, 3.1]
    stresses = [0., 2., 4., 3., 3.]
    nodes, weights = leggauss(24)
    for ratio, tau in [(.2, .5), (.35, 2.)]:
        history = 0.
        for end in range(1, len(times)):
            expected = 0.
            for start in range(end):
                left, right = times[start:start + 2]
                samples = left + (right - left) * (nodes + 1) / 2
                increment = stresses[start + 1] - stresses[start]
                expected += ratio * increment * np.dot(weights, np.exp((samples - times[end]) / tau)) / 2
            history = hereditary_increment(history, ratio, tau, times[end] - times[end - 1],
                                            stresses[end] - stresses[end - 1])
            assert history == pytest.approx(expected, rel=3e-15, abs=3e-16)
    ratio, tau, ramp, hold = .2, .5, .1, .8
    history = hereditary_increment(0, ratio, tau, ramp, 1)
    result = 1 - ratio + hereditary_increment(history, ratio, tau, hold, 0)
    kernels = [relaxation_modulus(1, [ratio], [tau], hold + ramp * (1 - node) / 2)
               for node in nodes]
    assert result == pytest.approx(np.dot(weights, kernels) / 2, abs=2e-16)


def test_short_time_limit():
    gradient = np.diag([.2, -.1, .05])
    deformation = np.eye(3) + gradient
    strain = (deformation.T @ deformation - np.eye(3)) / 2
    trace = np.trace(strain) * np.eye(3) / 3
    deviator = 8 * (strain - trace)
    elastic_trace = 20 * trace
    for step in (0., 1e-18):
        updated = .75 * deviator + hereditary_increment(0, .25, .5, step, deviator)
        np.testing.assert_allclose(updated + elastic_trace, deviator + elastic_trace, rtol=1e-15)
    assert hereditary_increment(2, .25, .5, .5, 0) == 2 * exp(-1)


DENSITY = "study:inertiaDensityMeasure"


def test_plane_stress_uses_reference_inertia_density():
    stage, _, study, _ = solid_record()
    set_space(stage, "planar", "plane_stress")
    study.GetAttribute("study:kind").Set("transient")
    measure = study.GetAttribute(DENSITY)
    measure.Set("reference")
    validate_laws(round_trip(stage))
    measure.Set("reference_over_volume_ratio")
    with pytest.raises(ValueError, match=DENSITY + ".*requires reference"):
        validate_laws(round_trip(stage))


def test_inertia_density_record():
    from radia_mcp.modelir.solid_laws import validate_solid_laws

    stage, field, study, _ = solid_record()
    attr = study.GetAttribute(DENSITY)
    for measure in ("reference", "reference_over_volume_ratio"):
        attr.Set(measure)
        study.GetAttribute("study:kind").Set("stationary")
        with pytest.raises(ValueError, match=DENSITY):
            validate_laws(round_trip(stage))
        study.GetAttribute("study:kind").Set("transient")
        validate_laws(round_trip(stage))
    assert_version_gate(stage, DENSITY)
    attr.Set("current")
    with pytest.raises(ValueError, match=DENSITY):
        validate_laws(stage)
    attr.Set("reference")
    geometry = study.GetAttribute("study:geometricNonlinearity")
    geometry.Set(False)
    with pytest.raises(ValueError, match=DENSITY):
        validate_solid_laws(round_trip(stage))
    geometry.Clear()
    validate_solid_laws(round_trip(stage))
    geometry.Set(True)
    law = field.GetAttribute("field:finiteStrainLaw")
    law.Clear()
    with pytest.raises(ValueError, match=DENSITY):
        validate_laws(round_trip(stage))
    law.Set("green_lagrange_linear")
    inertia = field.GetAttribute("field:inertia")
    inertia.Set("neglected")
    with pytest.raises(ValueError, match=DENSITY):
        validate_laws(round_trip(stage))


PRESCRIBED_INERTIA = "study:prescribedNodeInertia"


def test_prescribed_node_inertia_record():
    stage, _, study, _ = solid_record()
    study.GetAttribute("study:kind").Set("transient")
    word = study.GetAttribute(PRESCRIBED_INERTIA)
    for token in ("consistent", "omitted"):
        word.Set(token)
        validate_laws(round_trip(stage))
    assert_version_gate(round_trip(stage), PRESCRIBED_INERTIA)
    study.GetAttribute("study:kind").Clear()
    validate_laws(round_trip(stage))


@pytest.mark.parametrize(("attribute", "value", "message"), [
    (PRESCRIBED_INERTIA, "other", PRESCRIBED_INERTIA),
    ("study:kind", "stationary", "requires a transient study"),
    ("study:kind", "frequency", "requires a transient study"),
    ("study:kind", "eigenfrequency", "requires a transient study"),
    ("field:inertia", "neglected", "requires inertia"),
    ("field:formulation", "thermal", "requires an elastic field"),
])
def test_prescribed_node_inertia_refuses(attribute, value, message):
    from radia_mcp.modelir.solid_laws import validate_solid_laws

    stage, field, study, _ = solid_record()
    study.GetAttribute("study:kind").Set("transient")
    study.GetAttribute(PRESCRIBED_INERTIA).Set("consistent")
    prim = field if attribute.startswith("field:") else study
    prim.GetAttribute(attribute).Set(value)
    with pytest.raises(ValueError, match=message):
        validate_solid_laws(round_trip(stage))


def test_uniform_volume_change():
    deformation = np.diag([1.2, 1.1, .8])
    volume_ratio = np.linalg.det(deformation)
    volume, density = 3., 2.
    acceleration = np.array([1., -3., 5.])
    virtual_displacement = np.array([4., 3., -2.])
    reference = volume * density * acceleration @ virtual_displacement
    scaled = volume * (density / volume_ratio) * acceleration @ virtual_displacement
    assert scaled / reference == pytest.approx(1 / volume_ratio)


def test_full_relief_with_nodal_restraint():
    stage, field, study, _ = solid_record()
    field.RemoveProperty("field:finiteStrainLaw")
    study.GetAttribute("study:inertiaRelief").Set(True)
    study.GetAttribute("study:suppressRigidBodyMotion").Set(True)
    with pytest.raises(ValueError, match="incompatible with inertia relief"):
        validate_laws(round_trip(stage))
    study.GetAttribute("study:rigidModeRestraints").Set(["nodal_mean_zero"])
    validate_laws(round_trip(stage))
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match="incompatible with inertia relief"):
        validate_laws(round_trip(stage))


def test_equal_nodal_reactions():
    rng = np.random.default_rng(419)
    points = rng.normal(size=(9, 3))
    offsets = points - points.mean(axis=0)
    translations = np.broadcast_to(np.eye(3), (len(points), 3, 3))
    rotations = np.cross(np.eye(3), offsets[:, None, :])
    modes = np.concatenate((translations, rotations.transpose(0, 2, 1)), axis=2).reshape(-1, 6)
    orthogonal, _ = np.linalg.qr(modes, mode="complete")
    rigid, free = orthogonal[:, :6], orthogonal[:, 6:]
    sample = rng.normal(size=(free.shape[1], free.shape[1]))
    stiffness = free @ (sample.T @ sample + np.eye(len(sample))) @ free.T
    force = rng.normal(size=stiffness.shape[0])

    saddle = np.block([[stiffness, modes], [modes.T, np.zeros((6, 6))]])
    displacement = np.linalg.solve(saddle, np.r_[force, np.zeros(6)])[:-6]
    projected = force - rigid @ (rigid.T @ force)
    np.testing.assert_allclose(displacement, np.linalg.pinv(stiffness) @ projected, atol=3e-14)

    forces = force.reshape(-1, 3)
    resultant = forces.sum(axis=0)
    moment = np.cross(offsets, forces).sum(axis=0)
    assert np.linalg.norm(moment) > 1
    inertia = np.sum(offsets**2) * np.eye(3) - offsets.T @ offsets
    reactions = -resultant / len(points) + np.cross(np.linalg.solve(inertia, -moment), offsets)
    np.testing.assert_allclose(stiffness @ displacement - force, reactions.ravel(), atol=3e-14)

    weighted_modes = np.repeat(np.arange(1, len(points) + 1), 3)[:, None] * modes
    weighted_saddle = np.block([[stiffness, weighted_modes], [weighted_modes.T, np.zeros((6, 6))]])
    weighted = np.linalg.solve(weighted_saddle, np.r_[force, np.zeros(6)])[:-6]
    assert not np.allclose(stiffness @ weighted, projected)
