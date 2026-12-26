"""Guards: finite-strain field restrictions and reference energy formulas.
Assumes: synthetic isotropic stiffness and homogeneous gradients.
"""

import numpy as np
import pytest
from pxr import Gf

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.finite_strain import validate_finite_strain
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
    set_space(stage, kind, plane)
    validate_laws(round_trip(stage))


def set_space(stage, kind, plane=None):
    space = stage.GetDefaultPrim()
    space.AddAppliedSchema("ModelSpaceAPI")
    space.GetAttribute("space:kind").Set(kind)
    if plane is not None:
        space.GetAttribute("space:planeFormulation").Set(plane)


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
    validate_finite_strain(round_trip(stage, check_names=not imported))
    set_space(stage, "planar", "plane_stress")
    with pytest.raises(ValueError, match=f"{name}.*plane strain"):
        validate_finite_strain(stage)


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


@pytest.mark.parametrize("kind,plane,rule,element,finite_strain,rejection", [
    ("planar", "plane_stress", "edge_midpoints", "tri6", True, None),
    ("planar", "plane_strain", "edge_midpoints", "tri6", True, None),
    ("planar", "plane_strain", "edge_midpoints", "tri6", False, "expected plane_stress"),
    ("axisymmetric", None, "edge_midpoints", "tri6", True, "expected planar"),
    ("three_dimensional", None, "edge_midpoints", "tri6", True, "expected planar"),
    ("three_dimensional", None, "fourteen_point", "hex20", True, "incompatible"),
    ("planar", "plane_stress", "edge_midpoints", "quad8", True, "expected tri6"),
    ("planar", "plane_stress", "edge_midpoints", "tri6", True, "isotropic elasticity"),
])
def test_finite_strain_stiffness_rule(kind, plane, rule, element, finite_strain, rejection):
    stage, field, _ = strain_record()
    set_space(stage, kind, plane)
    if not finite_strain:
        field.GetAttribute(LAW).Block()
    field.GetAttribute("field:stiffnessQuadrature").Set(rule)
    body = stage.DefinePrim("/Model/Body")
    field.GetRelationship("field:bodies").SetTargets([body.GetPath()])
    api(stage, "Binding", "GeometryBindingAPI", [("geometry:elementKind", element)],
        targets=[("geometry:body", [body.GetPath()])])
    if kind == "planar":
        api(stage, "SolidRegion", "RegionAPI", [("region:thickness", .2)],
            targets=[("region:material", ["/Model/Mat"])] if rejection == "isotropic elasticity" else [])
    if rejection == "isotropic elasticity":
        api(stage, "Mat", "MaterialAPI")
        api(stage, "Mat", "ElasticMaterialAPI",
            [("elastic:stiffnessTensor", np.eye(6).ravel().tolist())])
    stage = round_trip(stage)
    if rejection:
        with pytest.raises(ValueError, match="field:stiffnessQuadrature.*" + rejection):
            validate_laws(stage)
    else:
        validate_laws(stage)


@pytest.mark.parametrize("isotropic", [True, False])
def test_plane_stress_condensation(isotropic):
    # Engineering shear strains, ordered as (11, 22, 12, 33, 13, 23).
    lam, mu = 4., 3.
    trace = np.array([1., 1., 0., 1., 0., 0.])
    stiffness = np.diag([2*mu, 2*mu, mu, 2*mu, mu, mu]) + lam * np.outer(trace, trace)
    if not isotropic:
        coupling = np.array([1., 2., 3., 4., 5., 6.]) / 4
        stiffness += np.outer(coupling, coupling)
    in_plane = np.array([.12, -.045, .08])
    elimination = np.linalg.solve(stiffness[3:, 3:], stiffness[3:, :3])
    condensed = stiffness[:3, :3] - stiffness[:3, 3:] @ elimination
    out_of_plane = -elimination @ in_plane
    if isotropic:
        nu = lam / (2 * (lam + mu))
        expected = -nu / (1 - nu) * sum(in_plane[:2])
        np.testing.assert_allclose(out_of_plane, [expected, 0., 0.], atol=1e-14)
        out_of_plane = [expected, 0., 0.]
    else:
        assert np.all(np.abs(out_of_plane) > 1e-3)
    stress = stiffness @ np.r_[in_plane, out_of_plane]
    np.testing.assert_allclose(stress[:3], condensed @ in_plane, atol=1e-14)
    np.testing.assert_allclose(stress[3:], 0., atol=1e-14)


def test_curved_triangle_edge_midpoint_force_is_energy_gradient():
    nodes = np.array([[0., 0.], [1., 0.], [0., 1.],
                      [.5, -.08], [.56, .56], [-.04, .5]])
    displacement = np.array([[.01, -.03], [.06, .02], [-.03, .04],
                             [.01, -.01], [.04, .02], [-.05, .02]])
    gradients = []
    weights = []
    barycentric_gradients = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    for point in ([.5, .5, 0.], [0., .5, .5], [.5, 0., .5]):
        derivatives = [(4*b - 1) * g for b, g in zip(point, barycentric_gradients)]
        for i, j in ((0, 1), (1, 2), (2, 0)):
            derivatives.append(4 * (point[i] * barycentric_gradients[j]
                                    + point[j] * barycentric_gradients[i]))
        derivatives = np.array(derivatives)
        jacobian = nodes.T @ derivatives
        gradients.append(np.linalg.solve(jacobian.T, derivatives.T).T)
        weights.append(.2 * np.linalg.det(jacobian) / 6)
    assert min(weights) > 0 and np.ptp(weights) > 1e-3

    mu, nu = 3., .25
    lam_ps = 2 * mu * nu / (1 - nu)
    identity = np.eye(2)

    def energy(values):
        total = 0.
        for gradient, weight in zip(gradients, weights):
            deformation = identity + values.T @ gradient
            strain = (deformation.T @ deformation - identity) / 2
            total += weight * (mu * np.sum(strain**2) + lam_ps * np.trace(strain)**2 / 2)
        return total

    force = np.zeros_like(displacement)
    for gradient, weight in zip(gradients, weights):
        deformation = identity + displacement.T @ gradient
        strain = (deformation.T @ deformation - identity) / 2
        stress = 2 * mu * strain + lam_ps * np.trace(strain) * identity
        force += weight * gradient @ (deformation @ stress).T
    numerical = np.empty_like(force)
    step = 1e-6
    for index in np.ndindex(force.shape):
        increment = np.zeros_like(displacement)
        increment[index] = step
        numerical[index] = (energy(displacement + increment) - energy(displacement - increment)) / (2 * step)
    np.testing.assert_allclose(force, numerical, rtol=1e-7, atol=1e-9)


@pytest.mark.parametrize("route,value", [
    ("study:loadStepTemperatures", [300.]),
    ("study:mechanicalConstantTemperature", True),
])
@pytest.mark.parametrize("kind,plane", [
    ("three_dimensional", None), ("axisymmetric", None), ("planar", "plane_strain"),
])
def test_study_temperature(route, value, kind, plane):
    stage, _, study = strain_record()
    set_space(stage, kind, plane)
    study.GetAttribute(route).Set(value)
    validate_finite_strain(round_trip(stage))
    set_space(stage, "planar", "plane_stress")
    with pytest.raises(ValueError, match=f"{route}.*plane strain"):
        validate_finite_strain(stage)


@pytest.mark.parametrize("dependent", [
    "material:thermalExpansionCoefficient", "material:thermalExpansionCoefficientTensor",
    "elastic:youngModulus", "elastic:poissonRatio",
])
def test_temperature_table_refused(dependent):
    stage, _, study = strain_record()
    api(stage, "SolidRegion", "RegionAPI", targets=[("region:material", ["/Model/Mat"])])
    api(stage, "Mat", "MaterialAPI")
    api(stage, "Table", "PropertyTableAPI", [("table:independentQuantity", "temperature")],
        [("table:dependentProperty", [f"/Model/Mat.{dependent}"])])
    validate_finite_strain(stage)
    study.GetAttribute("study:mechanicalConstantTemperature").Set(True)
    with pytest.raises(ValueError, match="constant expansion and elastic coefficients"):
        validate_finite_strain(stage)


@pytest.mark.parametrize("name,value,schema,reason", [
    ("material:thermalExpansionCoefficientTensor", Gf.Matrix3d(1e-5),
     "MaterialAPI", "scalar thermal expansion"),
    ("elastic:stiffnessTensor", [1.] * 21, "ElasticMaterialAPI", "isotropic elastic stiffness"),
    ("elastic:stiffnessTemperatureValues", [1.] * 21,
     "ElasticMaterialAPI", "temperature-independent elastic stiffness"),
    ("prony:deviatoricRatios", [0.2], "PronyViscoelasticAPI", "Prony materials"),
])
def test_temperature_material_refusals(name, value, schema, reason):
    stage, _, study = strain_record()
    api(stage, "SolidRegion", "RegionAPI", targets=[("region:material", ["/Model/Mat"])])
    api(stage, "Mat", "MaterialAPI", [("material:thermalExpansionCoefficient", 1e-5)])
    api(stage, "Mat", schema, [(name, value)])
    validate_finite_strain(stage)
    study.GetAttribute("study:mechanicalConstantTemperature").Set(True)
    with pytest.raises(ValueError, match=reason):
        validate_finite_strain(stage)


def test_temperature_through_shift_factor_keeps_elastic_choices():
    stage, _, study = strain_record()
    api(stage, "SolidRegion", "RegionAPI", targets=[("region:material", ["/Model/Mat"])])
    api(stage, "Mat", "MaterialAPI")
    api(stage, "Mat", "ElasticMaterialAPI", [("elastic:stiffnessTensor", [1.] * 21)])
    material = api(stage, "Mat", "PronyViscoelasticAPI", [("prony:shiftLaw", "wlf")])
    study.GetAttribute("study:mechanicalConstantTemperature").Set(True)
    validate_finite_strain(stage)
    material.GetAttribute("material:thermalExpansionCoefficient").Set(1e-5)
    with pytest.raises(ValueError, match="isotropic elastic stiffness"):
        validate_finite_strain(stage)
    material.GetAttribute("elastic:stiffnessTensor").Clear()
    with pytest.raises(ValueError, match="Prony materials"):
        validate_finite_strain(stage)


def test_thermal_strain_energy_and_stress():
    thermal = 0.001
    lame, shear = 18., 12.
    identity = np.eye(3)

    def stress(strain):
        elastic = strain - thermal * identity
        return lame * np.trace(elastic) * identity + 2 * shear * elastic

    def energy(strain):
        elastic = strain - thermal * identity
        return np.sum(elastic * stress(strain)) / 2

    stretch = np.sqrt(1 + 2 * thermal)
    gradient = stretch * identity
    np.testing.assert_allclose(stress((gradient.T @ gradient - identity) / 2), 0., atol=1e-13)
    radial_displacement = (stretch - 1) * 2.
    hoop_stretch = 1 + radial_displacement / 2.
    axisymmetric_strain = np.diag([(stretch**2 - 1) / 2, (stretch**2 - 1) / 2,
                                   (hoop_stretch**2 - 1) / 2])
    assert stress(axisymmetric_strain)[2, 2] == pytest.approx(0., abs=1e-13)
    strain = np.diag([0.03, -0.01, 0.])
    direction = np.array([[0.4, 0.1, 0.], [0.1, -0.2, 0.], [0., 0., 0.3]])
    step = 1e-6
    derivative = (energy(strain + step * direction) - energy(strain - step * direction)) / (2 * step)
    assert derivative == pytest.approx(np.sum(stress(strain) * direction))
    assert stress(strain)[2, 2] == pytest.approx(lame * (0.02 - 3 * thermal) - 2 * shear * thermal)
