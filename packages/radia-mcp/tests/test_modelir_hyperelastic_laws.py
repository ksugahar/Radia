"""Guards: hyperelastic response, material ownership and nonlinear studies.
Assumes: synthetic deformation gradients and SI moduli.
"""

import numpy as np
import pytest
from pxr import Sdf

from radia_mcp.modelir.hyperelastic_laws import (
    neo_hookean_cauchy_stress, neo_hookean_energy_density,
)
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir import usd_io  # Register the typed APIs before creating a stage.
from test_modelir_acoustic_laws import api, record, round_trip


WORDS = {
    "hyperelastic:law": "neo_hookean_isochoric",
    "hyperelastic:volumetricLaw": "quadratic_volume_ratio",
    "hyperelastic:initialShearModulus": 392000.,
    "hyperelastic:initialBulkModulus": 195869333.333,
}


def rubber_record():
    stage = record()
    material = api(stage, "Rubber", "MaterialAPI")
    api(stage, "Rubber", "HyperelasticMaterialAPI", WORDS.items())
    api(stage, "Solid", "RegionAPI", targets=[("region:material", ["/Model/Rubber"])])
    api(stage, "Displacement", "FieldAPI", [("field:formulation", "elastic")],
        [("field:regions", ["/Model/Solid"])])
    study = api(stage, "Static", "StudyAPI", [
        ("study:kind", "stationary"), ("study:geometricNonlinearity", True),
    ])
    return stage, material, study


def test_uniaxial_reference():
    shear, nu = .392e6, .499
    bulk = 2 * shear * (1 + nu) / (3 * (1 - 2 * nu))
    assert bulk == pytest.approx(1.95869333e8)
    gradient = np.diag([2, .7079283499292, .7079283499292])
    assert np.linalg.det(gradient) - 1 == pytest.approx(2.3250973e-3)
    stress = neo_hookean_cauchy_stress(gradient, shear, bulk)
    assert stress[0, 0] == pytest.approx(1.3662458e6)
    assert np.abs(stress.diagonal()[1:]).max() < 100


@pytest.mark.parametrize("gradient", [
    [[1.2, .1, 0], [.2, .9, -.1], [0, .2, 1.1]],
    [[.8, 0, -.1], [.1, 1.1, .2], [.2, -.1, .9]],
    [[1, .3, 0], [0, 1, 0], [0, 0, 1]],
])
def test_stress_matches_energy_gradient(gradient):
    gradient = np.array(gradient)
    step = 1e-6
    derivative = np.empty((3, 3))
    for index in np.ndindex(3, 3):
        perturbation = np.zeros((3, 3))
        perturbation[index] = step
        derivative[index] = (
            neo_hookean_energy_density(gradient + perturbation, 4, 23)
            - neo_hookean_energy_density(gradient - perturbation, 4, 23)
        ) / (2 * step)
    expected = derivative @ gradient.T / np.linalg.det(gradient)
    np.testing.assert_allclose(neo_hookean_cauchy_stress(gradient, 4, 23),
                               expected, rtol=1e-7, atol=1e-8)


@pytest.mark.parametrize("response", [neo_hookean_energy_density, neo_hookean_cauchy_stress])
@pytest.mark.parametrize("jacobian", [0, -1])
def test_nonpositive_determinant(response, jacobian):
    with pytest.raises(ValueError, match="determinant"):
        response(np.diag([jacobian, 1, 1]), 4, 23)


def test_round_trip_and_legacy():
    stage, _, study = rubber_record()
    validate_laws(round_trip(stage))
    study.GetAttribute("study:geometricNonlinearity").Set(False)
    with pytest.raises(ValueError, match="geometricNonlinearity"):
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)


@pytest.mark.parametrize("name,value", [
    *((name, None) for name in WORDS),
    ("hyperelastic:law", "other"),
    ("hyperelastic:volumetricLaw", "other"),
    ("hyperelastic:initialShearModulus", 0.),
    ("hyperelastic:initialBulkModulus", -1.),
    ("hyperelastic:initialBulkModulus", float("inf")),
])
def test_required_material_words(name, value):
    stage, material, _ = rubber_record()
    attr = material.GetAttribute(name)
    attr.Clear() if value is None else attr.Set(value)
    with pytest.raises(ValueError, match=name):
        validate_laws(stage)


@pytest.mark.parametrize("name", [
    "elastic:youngModulus", "elastic:poissonRatio", "elastic:stiffnessTensor",
    "elastic:stiffnessTemperatures", "elastic:stiffnessTemperatureValues",
    "elastic:stiffnessTemperatureInterpolation", "prony:shiftTable", "creep:a0",
])
def test_incompatible_words(name):
    stage, material, _ = rubber_record()
    material.CreateAttribute(name, Sdf.ValueTypeNames.Double).Set(1.)
    with pytest.raises(ValueError, match=name):
        validate_laws(stage)


def test_creep_coefficient_table():
    stage, _, _ = rubber_record()
    api(stage, "Table", "PropertyTableAPI", targets=[
        ("table:dependentProperty", ["/Model/Rubber.creep:a0"]),
    ])
    with pytest.raises(ValueError, match="table:dependentProperty"):
        validate_laws(stage)


def test_wrong_context_without_version():
    stage = record()
    stage.GetDefaultPrim().RemoveProperty("model:irVersion")
    api(stage, "Other", "HyperelasticMaterialAPI", WORDS.items())
    with pytest.raises(ValueError, match="requires MaterialAPI"):
        validate_laws(stage)
