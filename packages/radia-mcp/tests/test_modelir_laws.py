"""Guards: optional ModelIR law records, validation and numerical sign conventions.
Assumes: hand-calculated reference values and model-axis coordinate conventions.
"""

from math import log, pi, sin

import pytest

pytest.importorskip("pxr")
from pxr import Gf, Sdf, Usd

from radia_mcp.modelir.laws import (
    acoustic_impedance_response, acoustic_pressure, contact_areal_resistance, contact_transfer,
    electrode_current_density, evaluate_bspline_table, hardening_modulus,
    remanence_direction, uniaxial_stress, validate_laws,
)
from radia_mcp.modelir.names import require_known_names
from radia_mcp.modelir import usd_io  # Registers the ModelIR USD schemas.


def test_control_points():
    x, y = [0, 1, 3, 4, 7, 9], [1, 4, 2, 5, 3, 6]
    for point, expected in [(0, 1), (2, 3.1323780263), (5, 3.9553255050), (9, 6)]:
        assert evaluate_bspline_table(x, y, point) == pytest.approx(expected, abs=1e-10)
    assert evaluate_bspline_table([0, 2], [1, 5], 1) == 3
    with pytest.raises(ValueError):
        evaluate_bspline_table(x[:3], y[:3], 1)
    with pytest.raises(ValueError):
        evaluate_bspline_table(x, y, -1)


def test_tangential_remanence_sign():
    origin, axis, coefficients = (0, 0, 0), (0, 0, 1), (0, 1, 0)
    assert remanence_direction((1, 0, 0), origin, axis, coefficients) == (0, 1, 0)
    assert remanence_direction((0, 1, 0), origin, axis, coefficients) == (-1, 0, 0)
    with pytest.raises(ValueError, match="on the remanence axis"):
        remanence_direction((0, 0, 2), origin, axis, coefficients)


def test_plastic_loading_and_unloading():
    H = hardening_modulus(100e9, 20e9)
    assert H == pytest.approx(25e9)
    assert uniaxial_stress([0.003, 0.002], 100e9, 200e6, H) == pytest.approx([220e6, 120e6])
    with pytest.raises(ValueError):
        hardening_modulus(100e9, 100e9)


def test_contact_transfer_sign():
    for primary, secondary, resistance, expected in [(2, 0, 0.5, 4), (10, 0, 0.02, 500)]:
        assert contact_transfer(primary, secondary, resistance) == expected
        assert contact_transfer(secondary, primary, resistance) == -expected


def test_acoustic_references():
    assert acoustic_pressure(2, pi / 2, 0.7) == pytest.approx(-2 * sin(0.7))
    assert acoustic_impedance_response(3, 4, 2) == (6 + 8j, 6)


def test_tafel_branch_sign():
    assert electrode_current_density("tafel_anodic", 3, 0.2, 0.2 * log(2)) == pytest.approx(6)
    assert electrode_current_density("tafel_cathodic", 3, 0.2, -0.2 * log(2)) == pytest.approx(-6)


@pytest.fixture
def stage():
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")

    def make(name, apis, **properties):
        prim = stage.DefinePrim("/Model/" + name, "Scope")
        for api in apis.split():
            assert prim.AddAppliedSchema(api + "API")
        for key, value in properties.items():
            assert prim.GetAttribute(key.replace("_", ":", 1)).Set(value)
        return prim

    def link(prim, name, *nodes):
        assert prim.GetRelationship(name).SetTargets([node.GetPath() for node in nodes])

    make("Table", "PropertyTable", table_inputs=[0, 1], table_values=[2, 3],
         table_interpolation="cubic_bspline_control_points", table_lowerExtrapolation="reject")
    make("BH", "BHCurve", bh_fieldStrengths=[0, 1], bh_fluxDensities=[0, 3],
         bh_interpolation="cubic_bspline_control_points")
    make("Magnet", "PermanentMagnet", magnet_directionLaw="cylindrical_components",
         magnet_directionAxisOrigin=Gf.Vec3d(0), magnet_directionAxis=Gf.Vec3d(0, 0, 1),
         magnet_directionCoefficients=Gf.Vec3d(0, 1, 0), magnet_remanentFluxDensityNorm=1.2)
    material = make("Material", "Material ElasticMaterial PlasticMaterial",
                    elastic_youngModulus=100e9, elastic_poissonRatio=0.3, material_density=9000,
                    plastic_law="bilinear_isotropic", plastic_yieldFunction="von_mises",
                    plastic_initialYieldStress=200e6, plastic_isotropicHardeningModulus=25e9,
                    plastic_stressStrainMeasure="true")
    region = make("Region", "Region")
    link(region, "region:material", material)
    elastic = make("Elastic", "Field", field_formulation="elastic")
    link(elastic, "field:regions", region)
    static = make("Static", "Study", study_kind="stationary", study_inertiaRelief=True)
    link(static, "study:fields", elastic)
    make("Support", "SupportDescriptor")
    other = make("Other", "SupportDescriptor")
    support = stage.GetPrimAtPath("/Model/Support")
    contact = make("Contact", "Contact", contact_electricResistanceBasis="areal",
                   contact_electricArealResistance=0.5, contact_thermalResistanceBasis="total_uniform",
                   contact_thermalTotalResistance=0.02)
    link(contact, "contact:primarySupport", support)
    link(contact, "contact:secondarySupport", other)
    acoustic = make("Acoustic", "Field", field_formulation="acoustic")
    frequency = make("Frequency", "Study", study_kind="frequency", study_phasorAmplitude="peak")
    link(frequency, "study:fields", acoustic)
    boundary = make("Pressure", "BoundaryCondition", boundary_kind="prescribed_acoustic_pressure",
                    boundary_acousticPressureAmplitude=2, boundary_acousticPressurePhase=pi/2)
    link(boundary, "boundary:field", acoustic)
    link(boundary, "boundary:supports", support)
    make("Impedance", "BoundaryCondition", boundary_kind="acoustic_impedance",
         boundary_specificAcousticImpedance=3, boundary_specificAcousticImpedanceImaginary=4)
    conduction = make("Conduction", "Field", field_formulation="electric_currents")
    electrode = make("Electrode", "BoundaryCondition", boundary_kind="electrode_kinetics",
                     boundary_electrodeKineticsLaw="tafel_cathodic", boundary_electrodeTafelSlope=0.2,
                     boundary_electrodeExchangeCurrentDensity=3,
                     boundary_electrodeEquilibriumPotential=0, boundary_current=-6)
    link(electrode, "boundary:field", conduction)
    link(electrode, "boundary:supports", support)
    restraint = make("Restraint", "BoundaryCondition", boundary_kind="mechanical_surface_load")
    link(restraint, "boundary:field", elastic)
    return stage


def test_law_records_round_trip(stage):
    reopened = Usd.Stage.Open(Sdf.Layer.CreateAnonymous())
    assert reopened.GetRootLayer().ImportFromString(stage.GetRootLayer().ExportToString())
    require_known_names(reopened)
    validate_laws(reopened)


@pytest.mark.parametrize(("node", "prop", "replacement"), [
    ("Table", "table:lowerExtrapolation", "unsupported"),
    ("Table", "table:inputs", [0, 0]),
    ("BH", "bh:fieldStrengths", [0, 1, 2]),
    ("BH", "bh:fluxDensities", [0, float("nan")]),
    ("Magnet", "magnet:directionAxisOrigin", None),
    ("Magnet", "magnet:directionAxis", Gf.Vec3d(0, 0, 2)),
    ("Magnet", "magnet:directionCoefficients", Gf.Vec3d(0)),
    ("Magnet", "magnet:directionLaw", "uniform"),
    ("Material", "plastic:law", None),
    ("Material", "plastic:yieldFunction", "other"),
    ("Material", "plastic:stressStrainMeasure", None),
    ("Material", "plastic:initialYieldStress", 0),
    ("Material", "plastic:isotropicHardeningModulus", -1),
    ("Material", "elastic:youngModulus", None),
    ("Material", "elastic:poissonRatio", None),
    ("Material", "elastic:stiffnessTensor", [1] * 36),
    ("Material", "elastic:stiffnessTemperatures", [300]),
    ("Static", "study:kind", "frequency"),
    ("Material", "material:density", None),
    ("Restraint", "boundary:kind", "fixed_displacement"),
    ("Contact", "contact:electricResistanceBasis", None),
    ("Contact", "contact:electricTotalResistance", 1),
    ("Contact", "contact:electricArealResistance", 0),
    ("Contact", "contact:thermalTotalResistance", None),
    ("Pressure", "boundary:acousticPressureAmplitude", -1),
    ("Pressure", "boundary:acousticPressurePhase", None),
    ("Frequency", "study:phasorAmplitude", None),
    ("Frequency", "study:kind", "transient"),
    ("Acoustic", "field:formulation", "elastic"),
    ("Impedance", "boundary:specificAcousticImpedance", None),
    ("Impedance", "boundary:kind", "sound_hard"),
    ("Conduction", "field:formulation", "electrostatic"),
    ("Electrode", "boundary:electrodeKineticsLaw", None),
    ("Electrode", "boundary:electrodeExchangeCurrentDensity", 0),
    ("Electrode", "boundary:electrodeTafelSlope", -1),
    ("Electrode", "boundary:electrodeEquilibriumPotential", None),
    ("Electrode", "boundary:current", 0),
    ("Electrode", "boundary:current", 6),
    ("Electrode", "boundary:current", None),
    ("Electrode", "boundary:electricPotential", 0),
])
def test_invalid_law_attribute(stage, node, prop, replacement):
    from re import escape

    attr = stage.GetPrimAtPath("/Model/" + node).GetAttribute(prop)
    assert attr.Clear() if replacement is None else attr.Set(replacement)
    with pytest.raises(ValueError, match=escape(prop) if prop not in {
        "magnet:directionLaw", "study:kind", "field:formulation",
        "boundary:kind", "contact:electricTotalResistance",
    } else "/Model/"):
        validate_laws(stage)


@pytest.mark.parametrize(("node", "prop", "targets"), [
    ("Contact", "contact:primarySupport", []),
    ("Contact", "contact:secondarySupport", ["/Model/Support"]),
    ("Pressure", "boundary:field", []),
    ("Electrode", "boundary:supports", []),
])
def test_invalid_law_relationship(stage, node, prop, targets):
    rel = stage.GetPrimAtPath("/Model/" + node).GetRelationship(prop)
    assert rel.SetTargets(targets)
    with pytest.raises(ValueError, match=prop):
        validate_laws(stage)


def test_magnet_coordinate_systems(stage):
    region = stage.GetPrimAtPath("/Model/Region")
    magnet = stage.GetPrimAtPath("/Model/Magnet")
    magnet.AddAppliedSchema("CoordinateSystemAPI")
    with pytest.raises(ValueError, match="magnet:directionLaw"):
        validate_laws(stage)
    magnet.RemoveAppliedSchema("CoordinateSystemAPI")
    region.GetRelationship("region:material").SetTargets([magnet.GetPath()])
    region.GetRelationship("region:coordinateSystem").SetTargets(["/Model/Other"])
    with pytest.raises(ValueError, match="region:coordinateSystem"):
        validate_laws(stage)



def test_uniform_total_resistance():
    resistance = contact_areal_resistance(4, 0.5)
    assert resistance == 2
    assert contact_transfer(2, 0, resistance) == 1


def test_decadic_tafel_conversion():
    a1, a2 = 0.2, 0.1
    exchange_density = 10 ** (-a1 / a2)
    slope = a2 / log(10)
    assert exchange_density == pytest.approx(0.01)
    assert slope == pytest.approx(0.0434294482, abs=1e-10, rel=0)
    assert electrode_current_density("tafel_anodic", exchange_density, slope, 0.4) == pytest.approx(100)


@pytest.mark.parametrize(("branch", "eta", "current"), [
    ("linear_anodic", 0.2, 50),
    ("linear_cathodic", -0.2, -50),
])
def test_linear_electrode(stage, branch, eta, current):
    assert electrode_current_density(branch, overpotential=eta, offset=0.1,
                                     resistance=0.002) == pytest.approx(current)
    for invalid in (-eta, eta / 4):
        with pytest.raises(ValueError, match="outside the linear branch"):
            electrode_current_density(branch, overpotential=invalid, offset=0.1, resistance=0.002)
    boundary = stage.GetPrimAtPath("/Model/Electrode")
    def attr(name):
        return boundary.GetAttribute("boundary:" + name)

    attr("electrodeKineticsLaw").Set(branch)
    attr("electrodeTafelSlope").Clear()
    attr("electrodeExchangeCurrentDensity").Clear()
    attr("electrodeOverpotentialOffset").Set(0.1)
    attr("electrodeArealResistance").Set(0.002)
    attr("current").Set(current)
    require_known_names(stage)
    validate_laws(stage)
    for name, value in (("electrodeTafelSlope", 0.1), ("electrodeExchangeCurrentDensity", 0.01),
                        ("electrodeOverpotentialOffset", -0.1), ("electrodeArealResistance", 0),
                        ("current", -current)):
        attribute = attr(name)
        original = attribute.Get()
        attribute.Set(value)
        with pytest.raises(ValueError, match="boundary:" + name):
            validate_laws(stage)
        attribute.Clear() if original is None else attribute.Set(original)


@pytest.mark.parametrize("prop", ["electrodeOverpotentialOffset", "electrodeArealResistance"])
def test_tafel_forbids_linear_parameters(stage, prop):
    stage.GetPrimAtPath("/Model/Electrode").GetAttribute("boundary:" + prop).Set(0.1)
    with pytest.raises(ValueError, match="boundary:" + prop):
        validate_laws(stage)


@pytest.mark.parametrize("kind", ["uniform_displacement", "periodic"])
@pytest.mark.parametrize("route", ["direct", "default_token", "default_relationship"])
def test_inertia_relief_rejects_rotational_restraint(stage, kind, route):
    field = stage.GetPrimAtPath("/Model/Elastic")
    boundary = stage.GetPrimAtPath("/Model/Restraint")
    if route != "direct":
        boundary.GetRelationship("boundary:field").ClearTargets(True)
    if route == "default_token":
        field.GetAttribute("field:defaultBoundary").Set(kind)
        prop = "field:defaultBoundary"
    else:
        boundary.GetAttribute("boundary:kind").Set(kind)
        if route == "default_relationship":
            field.GetRelationship("field:defaultBoundaryCondition").SetTargets([boundary.GetPath()])
        prop = "boundary:kind"
    with pytest.raises(ValueError, match=prop):
        validate_laws(stage)


def test_acoustic_default_and_resolved_face(stage):
    field = stage.GetPrimAtPath("/Model/Acoustic")
    pressure = stage.GetPrimAtPath("/Model/Pressure")
    supports = pressure.GetRelationship("boundary:supports")
    supports.SetTargets(["/Model/Missing"])
    with pytest.raises(ValueError, match="boundary:supports"):
        validate_laws(stage)
    supports.ClearTargets(True)
    field.GetRelationship("field:defaultBoundaryCondition").SetTargets([pressure.GetPath()])
    validate_laws(stage)
    supports.SetTargets(["/Model/Support"])
    with pytest.raises(ValueError, match="boundary:supports"):
        validate_laws(stage)


def test_electrode_cannot_be_default(stage):
    field = stage.GetPrimAtPath("/Model/Conduction")
    field.GetRelationship("field:defaultBoundaryCondition").SetTargets(["/Model/Electrode"])
    with pytest.raises(ValueError, match="boundary:kind"):
        validate_laws(stage)


@pytest.mark.parametrize("space_kind, kind, dimension", [
    ("three_dimensional", "face", 2), ("planar", "edge", 1),
    ("axisymmetric", "edge", 1), (None, "face", 2),
])
def test_pressure_support_dimension(stage, space_kind, kind, dimension):
    """Guards: explicit acoustic pressure selects the boundary dimension of its space.
    Assumes: the synthetic frequency study and pressure values are valid.
    """
    model = stage.GetDefaultPrim()
    model.AddAppliedSchema("ModelSpaceAPI")
    if space_kind is not None:
        assert model.GetAttribute("space:kind").Set(space_kind)
    support = stage.GetPrimAtPath("/Model/Other")
    pressure = stage.GetPrimAtPath("/Model/Pressure")
    pressure.GetRelationship("boundary:supports").SetTargets([support.GetPath()])
    kind_attr = support.GetAttribute("support:kind")
    dimension_attr = support.GetAttribute("support:dimension")
    validate_laws(stage)
    assert kind_attr.Set(kind)
    validate_laws(stage)
    assert dimension_attr.Set(dimension)
    validate_laws(stage)

    assert kind_attr.Set("edge" if kind == "face" else "face")
    with pytest.raises(ValueError, match=f"Pressure boundary:supports.*{kind}s"):
        validate_laws(stage)
    assert kind_attr.Clear()
    validate_laws(stage)
    assert dimension_attr.Set(3 - dimension)
    with pytest.raises(ValueError, match=f"Pressure boundary:supports.*{kind}s"):
        validate_laws(stage)


def test_electrode_kinetics_rejects_edge_support(stage):
    """Guards: electrode kinetics keeps face supports in planar space.
    Assumes: pressure has its own valid support with omitted kind and dimension.
    """
    model = stage.GetDefaultPrim()
    model.AddAppliedSchema("ModelSpaceAPI")
    assert model.GetAttribute("space:kind").Set("planar")
    support = stage.GetPrimAtPath("/Model/Other")
    electrode = stage.GetPrimAtPath("/Model/Electrode")
    electrode.GetRelationship("boundary:supports").SetTargets([support.GetPath()])
    assert support.GetAttribute("support:kind").Set("edge")
    assert support.GetAttribute("support:dimension").Set(1)
    with pytest.raises(ValueError, match="Electrode boundary:supports.*faces"):
        validate_laws(stage)


@pytest.mark.parametrize("constant,value", [
    (None, None),
    ("elastic:stiffnessTensor", [1.0] * 36),
    ("elastic:youngModulus", 100e9),
    ("elastic:poissonRatio", 0.3),
])
@pytest.mark.parametrize("version", ["1.0.0", "1.1.0", "1.2.0"])
def test_temperature_stiffness_is_exclusive(stage, constant, value, version):
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(version)
    material = stage.DefinePrim("/Model/TemperatureMaterial", "Scope")
    assert material.AddAppliedSchema("ElasticMaterialAPI")
    assert material.GetAttribute("elastic:stiffnessTemperatures").Set([300.0])
    assert material.GetAttribute("elastic:stiffnessTemperatureValues").Set([1.0] * 36)
    if constant is None:
        validate_laws(stage)
    else:
        assert material.GetAttribute(constant).Set(value)
        with pytest.raises(ValueError, match=f"{constant}.*elastic:stiffnessTemperatureValues"):
            validate_laws(stage)
