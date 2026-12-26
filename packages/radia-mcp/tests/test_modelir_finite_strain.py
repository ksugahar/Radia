"""Guards: finite-strain field restrictions and reference energy formulas.
Assumes: synthetic isotropic stiffness and homogeneous gradients.
"""

import numpy as np
import pytest
from pxr import Gf

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.laws import validate_laws
from test_modelir_acoustic_laws import api, record, round_trip
from test_modelir_linearization import eigen_study


LAW = "field:finiteStrainLaw"
GEOMETRY = "study:geometricNonlinearity"
MEASURE = "study:linearizationStrainMeasure"


def strain_record():
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    field = api(stage, "Solid", "FieldAPI", [
        ("field:formulation", "elastic"), (LAW, "green_lagrange_linear"),
    ])
    study = api(stage, "Static", "StudyAPI", [("study:kind", "stationary"), (GEOMETRY, True)])
    return stage, field, study


@pytest.mark.parametrize("name,value", [
    (LAW, "logarithmic"),
    ("field:formulation", "piezoelectric"),
    ("field:formulation", "thermal"),
    (GEOMETRY, None),
    (GEOMETRY, False),
    ("study:loadStepTemperatures", [300.]),
    ("study:mechanicalConstantTemperature", True),
])
def test_field_and_study(name, value):
    stage, field, study = strain_record()
    validate_laws(round_trip(stage))
    attr = (field if name.startswith("field:") else study).GetAttribute(name)
    attr.Block() if value is None else attr.Set(value)
    match = LAW if name == "field:formulation" else name
    with pytest.raises(ValueError, match=match):
        validate_laws(stage)


@pytest.mark.parametrize("name,value,material_api", [
    ("hyperelastic:law", "neo_hookean_isochoric", "HyperelasticMaterialAPI"),
    ("plastic:law", "bilinear_isotropic", "PlasticMaterialAPI"),
    ("creep:a0", 1., "ElasticMaterialAPI"),
    ("prony:deviatoricRatios", [0.1], "ElasticMaterialAPI"),
])
def test_incompatible_material(name, value, material_api):
    stage, _, _ = strain_record()
    api(stage, "SolidRegion", "RegionAPI", targets=[("region:material", ["/Model/Mat"])])
    api(stage, "Mat", "MaterialAPI")
    material = api(stage, "Mat", material_api, [(name, value)])
    if material_api == "HyperelasticMaterialAPI":
        material.GetAttribute("hyperelastic:volumetricLaw").Set("quadratic_volume_ratio")
        material.GetAttribute("hyperelastic:initialShearModulus").Set(1.)
        material.GetAttribute("hyperelastic:initialBulkModulus").Set(2.)
    with pytest.raises(ValueError, match=name):
        validate_laws(stage)


@pytest.mark.parametrize("sheet", ["shell", "membrane"])
def test_sheet(sheet):
    stage, _, _ = strain_record()
    api(stage, "Sheet", "RegionAPI", [("region:sheetModel", sheet), ("region:thickness", 0.1)])
    with pytest.raises(ValueError, match="region:sheetModel"):
        validate_laws(stage)


@pytest.mark.parametrize("name,value", [
    ("initialStrain:value", 1e-3), ("initialStrain:tensor", Gf.Matrix3d(1e-3)),
])
def test_initial_strain(name, value):
    stage, field, _ = strain_record()
    api(stage, "SolidRegion", "RegionAPI", [
        (name, value), ("initialStrain:measure", "nominal"),
        ("initialStrain:loadStepScaling", "proportional"),
    ])
    with pytest.raises(ValueError, match=f"(?s){name}.*{LAW}"):
        validate_laws(stage)
    field.GetAttribute(LAW).Block()
    validate_laws(stage)


@pytest.mark.parametrize("kind,plane", [
    ("three_dimensional", None), ("axisymmetric", None),
    ("planar", "plane_strain"), ("planar", "plane_stress"),
])
def test_space(kind, plane):
    stage, _, _ = strain_record()
    space = stage.GetDefaultPrim()
    space.AddAppliedSchema("ModelSpaceAPI")
    space.GetAttribute("space:kind").Set(kind)
    if plane is not None:
        space.GetAttribute("space:planeFormulation").Set(plane)
    if plane == "plane_stress":
        with pytest.raises(ValueError, match="space:planeFormulation"):
            validate_laws(stage)
    else:
        validate_laws(round_trip(stage))


@pytest.mark.parametrize("imported", [False, True])
def test_temperature_input(imported):
    stage, _, _ = strain_record()
    if imported:
        name = "importedState:quantity"
        api(stage, "Temperature", "ImportedStateAPI", [
            (name, "temperature"), ("importedState:role", "load"),
        ], [("importedState:field", ["/Model/Solid"])])
    else:
        name = "coupling:quantity"
        api(stage, "Temperature", "CouplingAPI", [(name, "temperature")],
            [("coupling:targetField", ["/Model/Solid"])])
    with pytest.raises(ValueError, match=name):
        validate_laws(stage)


@pytest.mark.parametrize("measure", ["green_lagrange", "small_strain_deformed_geometry", None])
def test_eigenfrequency_measure(measure):
    stage, _, _ = strain_record()
    eigen = eigen_study(stage)
    if measure is not None:
        eigen.GetAttribute(MEASURE).Set(measure)
    if measure == "green_lagrange":
        validate_laws(round_trip(stage))
    else:
        with pytest.raises(ValueError, match=MEASURE):
            validate_laws(stage)


def test_unselected_study():
    stage, field, study = strain_record()
    api(stage, "Other", "FieldAPI", [("field:formulation", "elastic")])
    api(stage, "OtherRun", "StudyAPI", [("study:kind", "stationary")],
        [("study:fields", ["/Model/Other"])])
    region = api(stage, "SolidRegion", "RegionAPI")
    field.GetRelationship("field:regions").SetTargets([region.GetPath()])
    study.GetRelationship("study:fields").SetTargets([field.GetPath()])
    validate_laws(round_trip(stage))


def test_blocked_law_keeps_legacy_behavior():
    stage, field, study = strain_record()
    field.GetAttribute(LAW).Block()
    study.GetAttribute(GEOMETRY).Clear()
    validate_laws(round_trip(stage))


def test_reference_energy():
    lam, mu = 4., 3.
    stretch, shear, angle = 1.5, 0.4, 0.3
    rotation = np.array([[np.cos(angle), -np.sin(angle), 0.],
                         [np.sin(angle), np.cos(angle), 0.], [0., 0., 1.]])
    shear_gradient = np.eye(3)
    shear_gradient[0, 1] = shear
    stretch_strain = (stretch**2 - 1) / 2
    uniaxial = (lam / 2 + mu) * stretch_strain**2
    assert uniaxial != pytest.approx((lam / 2 + mu) * np.log(stretch)**2)
    for gradient, expected in (
        (rotation, 0.),
        (np.diag([stretch, 1., 1.]), uniaxial),
        (shear_gradient, lam * shear**4 / 8 + mu * (shear**2 / 2 + shear**4 / 4)),
    ):
        strain = (gradient.T @ gradient - np.eye(3)) / 2
        energy = lam / 2 * np.trace(strain)**2 + mu * np.sum(strain**2)
        assert energy == pytest.approx(expected)
    ring = np.diag([stretch, stretch, 1.])
    strain = (ring.T @ ring - np.eye(3)) / 2
    assert strain[0, 0] == pytest.approx(stretch_strain)
    assert strain[1, 1] == pytest.approx(stretch_strain)
    inflection = 1 / np.sqrt(3)
    step = 1e-5
    s = np.array([inflection - step, inflection + step])
    force = (lam / 2 + mu) * s * (s**2 - 1)
    assert (force[1] - force[0]) / (2 * step) == pytest.approx(0., abs=1e-8)

@pytest.mark.parametrize("rule,space", [
    ("edge_midpoints", "planar"), ("fourteen_point", "three_dimensional"),
])
def test_small_strain_quadrature_is_incompatible(rule, space):
    stage, field, _ = strain_record()
    model = stage.GetDefaultPrim()
    model.ApplyAPI("ModelSpaceAPI")
    model.GetAttribute("space:kind").Set(space)
    if space == "planar":
        model.GetAttribute("space:planeFormulation").Set("plane_strain")
    field.GetAttribute("field:stiffnessQuadrature").Set(rule)
    with pytest.raises(ValueError, match="field:stiffnessQuadrature.*small-strain"):
        validate_laws(round_trip(stage))
