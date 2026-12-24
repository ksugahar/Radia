"""Guards: optional charge, applied field and transport records and reference laws.
Assumes: hand-computed vacuum and transport solutions in model axes.
"""

import ast
from math import pi
from pathlib import Path

import pytest

pytest.importorskip("pxr")
from pxr import Gf, Sdf, Usd

from radia_mcp.modelir import flow_laws, laws, usd_io
from radia_mcp.modelir.flow_laws import (
    buoyancy_force_density, ideal_gas_density, rotating_wall_velocity,
    steady_scalar_transport, velocity_from_potential_difference,
)
from radia_mcp.modelir.laws import charged_sphere_potential, point_charge_potential, validate_laws
from radia_mcp.modelir.materials import FORMULATIONS_BY_PHYSICS, material_completeness
from radia_mcp.modelir.names import require_known_names


@pytest.fixture
def record():
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.AddAppliedSchema("ModelSpaceAPI")
    root.GetAttribute("space:kind").Set("three_dimensional")

    def make(name, apis, **values):
        prim = stage.DefinePrim("/Model/" + name, "Scope")
        for api in apis.split():
            assert prim.AddAppliedSchema(api + "API")
        for key, value in values.items():
            attr = key.replace("_", ":", 1)
            if isinstance(value, Usd.Prim):
                assert prim.GetRelationship(attr).SetTargets([value.GetPath()])
            else:
                assert prim.GetAttribute(attr).Set(value)
        return prim

    return stage, make


def round_trip(stage, tmp_path):
    path = tmp_path / "record.usda"
    assert stage.GetRootLayer().Export(str(path))
    restored = Usd.Stage.Open(str(path))
    require_known_names(restored)
    validate_laws(restored)


def test_charged_sphere_and_point_potentials():
    eps0 = 8.8541878128e-12
    assert charged_sphere_potential(3, 2, 0) == pytest.approx(6 / eps0)
    assert charged_sphere_potential(3, 2, 2) == pytest.approx(4 / eps0)
    assert point_charge_potential(32 * pi, 4) == pytest.approx(2 / eps0)
    assert charged_sphere_potential(3, 2, 4) == pytest.approx(2 / eps0)
    with pytest.raises(ValueError):
        point_charge_potential(1, 0)


@pytest.fixture
def electromagnetic(record):
    stage, make = record
    electric = make("Electric", "Field", field_formulation="electrostatic")
    source = make("Charge", "Source DistributedSource", source_field=electric,
                  distributedSource_volumeChargeDensity=0)
    vertex = make("Vertex", "SupportDescriptor", support_kind="vertex",
                  support_dimension=0, support_centroid=Gf.Vec3d(1, 2, 3))
    point = make("Point", "BoundaryCondition", boundary_kind="point_charge",
                 boundary_pointCharge=0, boundary_field=electric, boundary_supports=vertex)
    time = make("Time", "TimeFunction")
    magnetic = make("Magnetic", "Field", field_formulation="magnetostatic_A",
                    field_appliedFieldQuantity="magnetic_flux_density",
                    field_appliedFieldValue=Gf.Vec3d(1), field_appliedFieldTimeFunction=time)
    study = make("Study", "Study", study_kind="frequency", study_phasorAmplitude="peak")
    return stage, dict(electric=electric, source=source, vertex=vertex, point=point,
                       magnetic=magnetic, study=study, root=stage.GetDefaultPrim())


@pytest.mark.parametrize("formulation", [
    "magnetostatic", "magnetodynamic", "magnetostatic_A", "magnetodynamic_A", "magnetic_scalar",
])
def test_electromagnetic_round_trip(electromagnetic, tmp_path, formulation):
    stage, nodes = electromagnetic
    nodes["magnetic"].GetAttribute("field:formulation").Set(formulation)
    round_trip(stage, tmp_path)


@pytest.mark.parametrize("node,attr,value,error", [
    ("source", "distributedSource:volumeChargeDensity", float("inf"), "volumeChargeDensity"),
    ("electric", "field:formulation", "elastic", "source:field"),
    ("vertex", "support:kind", "face", "boundary:supports"),
    ("vertex", "support:dimension", 1, "boundary:supports"),
    ("vertex", "support:centroid", None, "boundary:supports"),
    ("point", "boundary:pointCharge", None, "pointCharge"),
    ("root", "space:kind", "planar", "space:kind"),
    ("root", "space:kind", "axisymmetric", "space:kind"),
    ("magnetic", "field:appliedFieldValue", None, "appliedFieldValue"),
    ("magnetic", "field:appliedFieldQuantity", None, "appliedFieldQuantity"),
    ("magnetic", "field:formulation", "electrostatic", "appliedFieldQuantity"),
    ("study", "study:phasorAmplitude", None, "phasorAmplitude"),
])
def test_electromagnetic_invalid(electromagnetic, node, attr, value, error):
    stage, nodes = electromagnetic
    attribute = nodes[node].GetAttribute(attr)
    attribute.Clear() if value is None else attribute.Set(value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def test_point_charge_default_and_applied_field_target(electromagnetic):
    stage, nodes = electromagnetic
    default = nodes["electric"].GetRelationship("field:defaultBoundaryCondition")
    default.SetTargets([nodes["point"].GetPath()])
    with pytest.raises(ValueError, match="default boundary"):
        validate_laws(stage)
    default.ClearTargets(True)
    relation = nodes["magnetic"].GetRelationship("field:appliedFieldTimeFunction")
    relation.SetTargets([nodes["point"].GetPath()])
    with pytest.raises(ValueError, match="TimeFunctionAPI"):
        validate_laws(stage)


def test_flow_reference_values():
    assert velocity_from_potential_difference(0, 6, 2) == 3
    assert rotating_wall_velocity((3, 0, 0), (0, 0, 0), (0, 0, 1), 2) == (0, 6, 0)
    assert ideal_gas_density(0.028965, 101325, 300) == pytest.approx(1.1766159)


def test_buoyancy_force_sign():
    gravity = (0, 0, -9.8)
    assert buoyancy_force_density(gravity, 1.2, beta=1/300, temperature_difference=30) == pytest.approx(
        (0, 0, 1.176))
    assert buoyancy_force_density(gravity, 1.2, density=1.0) == pytest.approx((0, 0, 1.96))
    assert buoyancy_force_density(gravity, 1.2, density_scalar_slope=0.026,
                                  scalar_difference=10) == pytest.approx((0, 0, -2.548))


@pytest.fixture
def flow_record(record):
    stage, make = record
    thermal = make("Thermal", "Field", field_formulation="thermal")
    material = make("Fluid", "Material", material_volumetricThermalExpansionCoefficient=1/300)
    region = make("Region", "Region", region_material=material)
    flow = make("Flow", "Field", field_formulation="fluid", field_buoyancyModel="boussinesq",
                field_referenceDensity=1.2, field_referenceTemperature=300,
                field_temperatureField=thermal, field_regions=region)
    frame = make("Gravity", "FrameMotion", frame_field=flow, frame_acceleration=Gf.Vec3d(0, 0, -9.8))
    face = make("Face", "SupportDescriptor", support_kind="face", support_dimension=2,
                support_normal=Gf.Vec3d(1, 0, 0), support_centroid=Gf.Vec3d(3, 0, 0))
    moving = make("Moving", "BoundaryCondition", boundary_kind="moving_wall",
                  boundary_field=flow, boundary_supports=face, boundary_wallVelocity=Gf.Vec3d(0, 2, 0))
    rotating = make("Rotating", "BoundaryCondition", boundary_kind="rotating_wall",
                    boundary_field=flow, boundary_supports=face, boundary_wallAngularVelocity=2,
                    boundary_rotationAxis=Gf.Vec3d(0, 0, 1), boundary_rotationOrigin=Gf.Vec3d(0))
    outlet_region = make("OutletRegion", "Region")
    potential = make("Potential", "Field", field_formulation="potential_flow", field_regions=outlet_region)
    outlet = make("Outlet", "BoundaryCondition", boundary_kind="prescribed_velocity_potential",
                  boundary_field=potential, boundary_supports=face, boundary_velocityPotential=6)
    return stage, dict(flow=flow, material=material, frame=frame, face=face, moving=moving,
                       rotating=rotating, potential=potential, outlet=outlet)


def ideal_gas_record(nodes):
    flow, material = nodes["flow"], nodes["material"]
    flow.GetAttribute("field:buoyancyModel").Set("density_difference")
    flow.GetAttribute("field:referencePressure").Set(101325)
    material.GetAttribute("material:densityModel").Set("ideal_gas")
    material.GetAttribute("material:molarMass").Set(0.028965)


def test_flow_round_trip(flow_record, tmp_path):
    stage, nodes = flow_record
    round_trip(stage, tmp_path)
    ideal_gas_record(nodes)
    round_trip(stage, tmp_path)


@pytest.mark.parametrize("node,attr,value,error", [
    ("potential", "field:formulation", "fluid", "potential_flow"),
    ("flow", "field:formulation", "flow", "requires a flow field"),
    ("flow", "field:formulation", "potential_flow", "requires a flow field"),
    ("outlet", "boundary:velocityPotential", None, "velocityPotential"),
    ("face", "support:kind", "edge", "supports"),
    ("moving", "boundary:wallVelocity", Gf.Vec3d(1, 0, 0), "tangential"),
    ("moving", "boundary:wallAngularVelocity", 1, "rotating_wall"),
    ("rotating", "boundary:wallVelocity", Gf.Vec3d(0), "moving_wall"),
    ("rotating", "boundary:wallAngularVelocity", 0, "nonzero"),
    ("rotating", "boundary:rotationAxis", Gf.Vec3d(0, 0, 2), "unit vector"),
    ("rotating", "boundary:rotationOrigin", None, "rotationOrigin"),
    ("face", "support:centroid", Gf.Vec3d(0, 3, 0), "tangential"),
    ("flow", "field:referenceDensity", 0, "referenceDensity"),
    ("flow", "field:referenceTemperature", None, "referenceTemperature"),
    ("frame", "frame:acceleration", Gf.Vec3d(0), "frame:acceleration"),
    ("material", "material:volumetricThermalExpansionCoefficient", None, "volumetricThermalExpansion"),
])
def test_flow_invalid(flow_record, node, attr, value, error):
    stage, nodes = flow_record
    attribute = nodes[node].GetAttribute(attr)
    attribute.Clear() if value is None else attribute.Set(value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


@pytest.mark.parametrize("node,attr,value,error", [
    ("material", "material:density", 1, "incompatible"),
    ("material", "material:molarMass", 0, "molarMass"),
    ("flow", "field:referencePressure", None, "referencePressure"),
    ("flow", "field:buoyancyModel", "boussinesq", "density_difference"),
])
def test_invalid_ideal_gas(flow_record, node, attr, value, error):
    stage, nodes = flow_record
    ideal_gas_record(nodes)
    attribute = nodes[node].GetAttribute(attr)
    attribute.Clear() if value is None else attribute.Set(value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def test_invalid_buoyancy_temperature_targets(flow_record):
    stage, nodes = flow_record
    relationship = nodes["flow"].GetRelationship("field:temperatureField")
    relationship.ClearTargets(True)
    with pytest.raises(ValueError, match="thermal or scalar"):
        validate_laws(stage)
    ideal_gas_record(nodes)
    with pytest.raises(ValueError, match="temperatureField"):
        validate_laws(stage)
    relationship.SetTargets([nodes["potential"].GetPath()])
    with pytest.raises(ValueError, match="heat_transfer"):
        validate_laws(stage)


def test_scalar_only_boussinesq(flow_record, tmp_path):
    stage, nodes = flow_record
    flow = nodes["flow"]
    scalar = stage.DefinePrim("/Model/Scalar", "Scope")
    scalar.AddAppliedSchema("FieldAPI")
    scalar.GetAttribute("field:formulation").Set("passive_scalar")
    scalar.GetAttribute("field:scalarQuantity").Set("molar_concentration")
    nodes["material"].GetAttribute("material:scalarDiffusivity").Set(0)
    scalar.GetRelationship("field:regions").SetTargets(flow.GetRelationship("field:regions").GetTargets())
    flow.GetRelationship("field:temperatureField").ClearTargets(True)
    flow.GetAttribute("field:referenceTemperature").Clear()
    nodes["material"].GetAttribute("material:volumetricThermalExpansionCoefficient").Clear()
    flow.GetRelationship("field:buoyancyScalarField").SetTargets([scalar.GetPath()])
    flow.GetAttribute("field:densityScalarSlope").Set(0.026)
    flow.GetAttribute("field:referenceScalarValue").Set(10)
    round_trip(stage, tmp_path)
    flow.GetAttribute("field:referenceScalarValue").Clear()
    with pytest.raises(ValueError, match="referenceScalarValue"):
        validate_laws(stage)
    flow.GetAttribute("field:buoyancyModel").Set("density_difference")
    with pytest.raises(ValueError, match="requires boussinesq"):
        validate_laws(stage)



def test_steady_scalar_peclet_sign_and_limits():
    assert steady_scalar_transport(1, 2, 0, 1, 1) == pytest.approx(0.3775406688)
    assert steady_scalar_transport(1, 2, 0, 1, -1) == pytest.approx(0.6224593312)
    assert steady_scalar_transport(1, 2, 0, 1, 0) == 0.5
    for pe in (-1e-14, 1e-14):
        assert steady_scalar_transport(1, 2, 0, 1, pe) == pytest.approx(0.5, abs=1e-14)
    assert steady_scalar_transport(1, 2, 0, 1, 700) == pytest.approx(9.9295903963e-153, rel=1e-10, abs=0)
    assert steady_scalar_transport(1, 2, 0, 1, -700) == 1
    for pe in (-700, 700):
        assert steady_scalar_transport(0, 2, 5, 9, pe) == 5
        assert steady_scalar_transport(2, 2, 5, 9, pe) == 9


@pytest.fixture
def scalar_record(record):
    stage, make = record
    flow = make("Flow", "Field", field_formulation="fluid", field_flowRegime="turbulent")
    material = make("Material", "Material", material_scalarDiffusivity=0)
    region = make("Region", "Region", region_material=material)
    scalar = make("Scalar", "Field", field_formulation="passive_scalar",
                  field_scalarQuantity="mass_fraction", field_advectingField=flow,
                  field_turbulentSchmidtNumber=0.7, field_regions=region,
                  field_ambientScalarValue=0.25)
    initial = make("Initial", "InitialCondition", initial_field=scalar, initial_scalarValue=0.5)
    face = make("Face", "SupportDescriptor", support_kind="face")
    boundary = make("Boundary", "BoundaryCondition", boundary_kind="prescribed_scalar",
                    boundary_field=scalar, boundary_supports=face, boundary_scalarValue=1)
    source = make("Source", "Source DistributedSource", source_field=scalar, distributedSource_scalarSource=-1)
    return stage, dict(flow=flow, material=material, scalar=scalar, initial=initial,
                       boundary=boundary, source=source)


def test_scalar_round_trip(scalar_record, tmp_path):
    stage, nodes = scalar_record
    round_trip(stage, tmp_path)
    scalar = nodes["scalar"]
    scalar.GetAttribute("field:turbulentSchmidtNumber").Clear()
    round_trip(stage, tmp_path)
    scalar.GetRelationship("field:advectingField").ClearTargets(True)
    round_trip(stage, tmp_path)


@pytest.mark.parametrize("node,attr,value,error", [
    ("scalar", "field:scalarQuantity", None, "scalarQuantity"),
    ("scalar", "field:formulation", "scalar_transport", "passive_scalar"),
    ("flow", "field:formulation", "flow", "advectingField"),
    ("scalar", "field:scalarQuantity", "percent", "scalarQuantity"),
    ("scalar", "field:ambientScalarValue", -0.01, "fraction"),
    ("initial", "initial:scalarValue", 1.01, "fraction"),
    ("boundary", "boundary:scalarValue", None, "scalarValue"),
    ("boundary", "boundary:scalarValue", 2, "fraction"),
    ("material", "material:scalarDiffusivity", None, "scalarDiffusivity"),
    ("material", "material:scalarDiffusivity", -1, "scalarDiffusivity"),
    ("source", "distributedSource:scalarSource", float("nan"), "scalarSource"),
    ("flow", "field:flowRegime", "laminar", "turbulent advecting"),
    ("flow", "field:formulation", "electrostatic", "advectingField"),
    ("scalar", "field:turbulentSchmidtNumber", 0, "turbulentSchmidtNumber"),
])
def test_scalar_invalid(scalar_record, node, attr, value, error):
    stage, nodes = scalar_record
    attribute = nodes[node].GetAttribute(attr)
    attribute.Clear() if value is None else attribute.Set(value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def test_scalar_requirements_start_with_1_1(scalar_record):
    """Guards: 1.0 records with a passive scalar field stay valid; 1.1 ones need its quantity."""
    stage, nodes = scalar_record
    nodes["scalar"].GetAttribute("field:scalarQuantity").Clear()
    version = stage.GetDefaultPrim().CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String, custom=True)
    version.Set("1.0.0")
    validate_laws(stage)
    version.Set("1.1.0")
    with pytest.raises(ValueError, match="scalarQuantity"):
        validate_laws(stage)


def test_scalar_concentration_and_advection_targets(scalar_record):
    stage, nodes = scalar_record
    scalar = nodes["scalar"]
    scalar.GetAttribute("field:scalarQuantity").Set("molar_concentration")
    ambient = scalar.GetAttribute("field:ambientScalarValue")
    ambient.Set(10)
    validate_laws(stage)
    ambient.Set(-1)
    with pytest.raises(ValueError, match="nonnegative"):
        validate_laws(stage)
    ambient.Set(10)
    advecting = scalar.GetRelationship("field:advectingField")
    advecting.SetTargets([nodes["flow"].GetPath(), scalar.GetPath()])
    with pytest.raises(ValueError, match="at most one"):
        validate_laws(stage)
    advecting.ClearTargets(True)
    with pytest.raises(ValueError, match="turbulent advecting"):
        validate_laws(stage)



def test_ideal_gas_supplies_fluid_and_thermal_density(record):
    stage, make = record
    material = make("Gas", "Material", material_densityModel="ideal_gas", material_molarMass=0.028965,
                    material_dynamicViscosity=1e-5, material_thermalConductivity=0.025,
                    material_heatCapacity=1005)
    make("Regions/Gas", "Region", region_material=material)
    make("Fields/Flow", "Field", field_formulation="fluid")
    make("Fields/Temperature", "Field", field_formulation="thermal")
    make("Study", "Study", study_kind="transient")
    findings = material_completeness(stage)
    assert len(findings) == 2
    assert all(not finding["missing"] and not finding["mismatches"] for finding in findings)
    material.GetAttribute("material:molarMass").Clear()
    assert [finding["missing"] for finding in material_completeness(stage)] == [
        [["density"]], [["density"]],
    ]


@pytest.mark.parametrize("module", [laws, flow_laws])
def test_law_formulation_words_come_from_shared_vocabulary(module):
    words = {word for group in FORMULATIONS_BY_PHYSICS.values() for word in group}
    words.update(("flow", "scalar_transport"))
    tree = ast.parse(Path(module.__file__).read_text(encoding="utf-8"))
    # Contact resistance uses a thermal channel independently of field formulation.
    contact_channels = [node.iter for node in ast.walk(tree)
                        if isinstance(node, ast.For) and isinstance(node.target, ast.Name)
                        and node.target.id == "channel" and isinstance(node.iter, ast.Tuple)]
    channel_nodes = {node for channels in contact_channels for node in channels.elts}
    assert not {node.value for node in ast.walk(tree)
                if isinstance(node, ast.Constant) and isinstance(node.value, str)
                and node not in channel_nodes}.intersection(words)
    assert any(isinstance(node, ast.Subscript) and isinstance(node.value, ast.Name)
               and node.value.id == "FORMULATIONS_BY_PHYSICS" for node in ast.walk(tree))


def test_missing_point_charge_error(electromagnetic):
    stage, nodes = electromagnetic
    nodes["point"].GetAttribute("boundary:pointCharge").Clear()
    with pytest.raises(ValueError, match="requires an authored finite value"):
        validate_laws(stage)


def test_inflow_scalar_default_and_supported_boundary(scalar_record, tmp_path):
    stage, nodes = scalar_record
    boundary, scalar = nodes["boundary"], nodes["scalar"]
    boundary.GetAttribute("boundary:kind").Set("inflow_scalar")
    round_trip(stage, tmp_path)
    boundary.GetRelationship("boundary:supports").ClearTargets(True)
    scalar.GetRelationship("field:defaultBoundaryCondition").SetTargets([boundary.GetPath()])
    round_trip(stage, tmp_path)


@pytest.mark.parametrize("case,error", [
    ("missing_flow", "advectingField"), ("missing_value", "scalarValue"),
    ("range", "fraction"), ("wrong_field", "passive_scalar"),
    ("wrong_kind", "scalarValue"), ("missing_support", "boundary:supports"),
])
def test_inflow_scalar_invalid(scalar_record, case, error):
    stage, nodes = scalar_record
    boundary, scalar = nodes["boundary"], nodes["scalar"]
    boundary.GetAttribute("boundary:kind").Set("inflow_scalar")
    if case == "missing_flow":
        scalar.GetAttribute("field:turbulentSchmidtNumber").Clear()
        scalar.GetRelationship("field:advectingField").ClearTargets(True)
    elif case == "missing_value":
        boundary.GetAttribute("boundary:scalarValue").Clear()
    elif case == "range":
        boundary.GetAttribute("boundary:scalarValue").Set(1.01)
    elif case == "wrong_field":
        boundary.GetRelationship("boundary:field").SetTargets([nodes["flow"].GetPath()])
    elif case == "wrong_kind":
        boundary.GetAttribute("boundary:kind").Set("no_flux")
    else:
        boundary.GetRelationship("boundary:supports").ClearTargets(True)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def test_inflow_scalar_flux():
    from math import exp

    from radia_mcp.modelir.flow_laws import inflow_scalar_flux

    assert [inflow_scalar_flux(v, 5, 3) for v in (-2, 2, 0)] == [-6, 10, 0]
    velocity, diffusion, length, entering, outlet = 1, 0.5, 1, 2, 1
    for x in (0, 0.25, 0.5, length):
        delta = (outlet - entering) * exp(velocity * (x - length) / diffusion)
        scalar = entering + delta
        derivative = velocity * delta / diffusion
        flux = velocity * scalar - diffusion * derivative
        assert flux == pytest.approx(velocity * entering)
        if x == 0:
            assert scalar == pytest.approx(1.8646647168)
            assert -flux == pytest.approx(inflow_scalar_flux(-velocity, scalar, entering))


@pytest.mark.parametrize("space,kind,version,valid", [
    ("planar", "edge", "1.1.0", True),
    ("axisymmetric", "edge", "1.1.0", True),
    ("three_dimensional", "face", "1.1.0", True),
    ("three_dimensional", "edge", "1.1.0", False),
    ("planar", "face", "1.0.0", True),
    ("axisymmetric", "face", "1.0.0", True),
])
@pytest.mark.parametrize("kind_name,formulation,values", [
    ("moving_wall", "fluid", {"boundary_wallVelocity": Gf.Vec3d(0, 1, 0)}),
    ("rotating_wall", "fluid", {"boundary_wallAngularVelocity": 2,
                               "boundary_rotationAxis": Gf.Vec3d(0, 0, 1),
                               "boundary_rotationOrigin": Gf.Vec3d(0)}),
    ("prescribed_velocity_potential", "potential_flow", {"boundary_velocityPotential": 2}),
    ("floating_temperature", "thermal", {"boundary_totalHeatFlow": 2}),
    ("prescribed_acoustic_pressure", "acoustic", {"boundary_acousticPressureAmplitude": 2,
                                                "boundary_acousticPressurePhase": 0}),
])
def test_boundary_support_dimension(record, tmp_path, space, kind, version, valid,
                                    kind_name, formulation, values):
    if kind_name == "prescribed_acoustic_pressure" and version == "1.0.0":
        kind, valid = "edge", True
    stage, make = record
    root = stage.GetDefaultPrim()
    root.GetAttribute("space:kind").Set(space)
    root.GetAttribute("space:thickness").Set(1)
    root.GetAttribute("space:axisDirection").Set(Gf.Vec3d(0, 0, 1))
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    field = make("Field", "Field", field_formulation=formulation)
    if formulation == "acoustic":
        make("Study", "Study", study_kind="frequency", study_phasorAmplitude="peak")
    support = make("Support", "SupportDescriptor", support_kind=kind,
                   support_dimension={"edge": 1, "face": 2}[kind])
    make("Boundary", "BoundaryCondition", boundary_kind=kind_name, boundary_field=field,
         boundary_supports=support, **values)
    if valid:
        round_trip(stage, tmp_path)
    else:
        with pytest.raises(ValueError, match="requires existing support faces"):
            round_trip(stage, tmp_path)


@pytest.mark.parametrize("space,kind,valid", [
    ("planar", "edge", True),
    ("axisymmetric", "edge", True),
    ("three_dimensional", "face", True),
    ("three_dimensional", "edge", False),
])
@pytest.mark.parametrize("boundary_kind", ["prescribed_scalar", "inflow_scalar"])
def test_scalar_boundary_support_dimension(scalar_record, tmp_path, space, kind, valid, boundary_kind):
    stage, nodes = scalar_record
    stage.GetDefaultPrim().GetAttribute("space:kind").Set(space)
    stage.GetPrimAtPath("/Model/Face").GetAttribute("support:kind").Set(kind)
    nodes["boundary"].GetAttribute("boundary:kind").Set(boundary_kind)
    if valid:
        round_trip(stage, tmp_path)
    else:
        with pytest.raises(ValueError, match="requires existing support faces"):
            round_trip(stage, tmp_path)


@pytest.mark.parametrize("kind, default, formulation, opening_scope, rejected", [
    ("no_diffusion", True, "thermal", "shared", False),
    ("insulation", True, "thermal", "shared", True),
    ("insulation", True, "thermal", "claimed", False),
    ("insulation", True, "thermal", "unknown", False),
    ("insulation", False, "thermal", "shared", True),
    ("no_diffusion", False, "elastic", "shared", True),
])
def test_heat_flux_at_flow_openings(record, kind, default, formulation, opening_scope, rejected):
    stage, make = record
    stage.GetDefaultPrim().CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    flow = make("Flow", "Field", field_formulation="fluid")
    heat = make("Heat", "Field", field_formulation=formulation)
    if formulation == "thermal":
        heat.GetRelationship("field:advectingField").SetTargets([flow.GetPath()])
    opening = make("Opening", "SupportDescriptor", support_kind="face")
    wall = make("Wall", "SupportDescriptor", support_kind="face")
    make("Outlet", "BoundaryCondition", boundary_kind="outlet",
         boundary_field=flow, boundary_supports=opening)
    make("WallFlow", "BoundaryCondition", boundary_kind="solid_wall",
         boundary_field=flow, boundary_supports=wall)
    if opening_scope == "claimed":
        make("OpeningHeat", "BoundaryCondition", boundary_kind="no_diffusion",
             boundary_field=heat, boundary_supports=opening)
    elif opening_scope == "unknown":
        region = make("ThermalRegion", "Region")
        heat.GetRelationship("field:regions").SetTargets([region.GetPath()])
    if default and kind == "insulation":
        heat.GetAttribute("field:defaultBoundary").Set(kind)
    else:
        boundary = make("HeatFlux", "BoundaryCondition", boundary_kind=kind, boundary_field=heat)
        if default:
            heat.GetRelationship("field:defaultBoundaryCondition").SetTargets([boundary.GetPath()])
        else:
            boundary.GetRelationship("boundary:supports").SetTargets([opening.GetPath()])
    if rejected:
        with pytest.raises(ValueError, match="no_diffusion"):
            flow_laws.validate_scalar_laws(stage)
    else:
        flow_laws.validate_scalar_laws(stage)


@pytest.mark.parametrize("heat_support, heat_default, rejected", [
    (None, "insulation", True), ("wall", "insulation", True), ("other", "insulation", False),
    (None, "no_diffusion", False),
])
def test_default_flow_opening_needs_a_heat_condition(record, heat_support, heat_default, rejected):
    """Guards: insulation left on faces whose flow condition is a default opening."""
    stage, make = record
    stage.GetDefaultPrim().CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    flow = make("Flow", "Field", field_formulation="fluid")
    heat = make("Heat", "Field", field_formulation="thermal")
    heat.GetRelationship("field:advectingField").SetTargets([flow.GetPath()])
    supports = {name: make(name, "SupportDescriptor", support_kind="face") for name in ("wall", "other")}
    make("WallFlow", "BoundaryCondition", boundary_kind="solid_wall",
         boundary_field=flow, boundary_supports=supports["wall"])
    opening = make("Opening", "BoundaryCondition", boundary_kind="inlet_outlet", boundary_field=flow)
    flow.GetRelationship("field:defaultBoundaryCondition").SetTargets([opening.GetPath()])
    if heat_support:
        make("HeatWall", "BoundaryCondition", boundary_kind="prescribed_temperature",
             boundary_field=heat, boundary_supports=supports[heat_support])
    if heat_default == "insulation":
        heat.GetAttribute("field:defaultBoundary").Set(heat_default)
    else:
        condition = make("HeatRest", "BoundaryCondition", boundary_kind=heat_default, boundary_field=heat)
        heat.GetRelationship("field:defaultBoundaryCondition").SetTargets([condition.GetPath()])
    if rejected:
        with pytest.raises(ValueError, match="same support prim"):
            flow_laws.validate_scalar_laws(stage)
    else:
        flow_laws.validate_scalar_laws(stage)


@pytest.mark.parametrize("heat_regions, flow_regions, flow_kind, rejected", [
    (["fluid"], ["fluid"], None, True), (["fluid"], ["fluid", "porous"], None, True),
    (["fluid"], ["fluid"], "solid_wall", False), (["fluid", "solid"], ["fluid"], None, False),
    ([], ["fluid"], None, False), (["fluid"], [], None, False),
])
def test_insulated_face_left_to_a_default_flow_opening(record, heat_regions, flow_regions, flow_kind, rejected):
    """Guards: explicit insulation on a fluid face whose flow condition is a default opening."""
    stage, make = record
    stage.GetDefaultPrim().CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    flow = make("Flow", "Field", field_formulation="fluid")
    heat = make("Heat", "Field", field_formulation="thermal")
    heat.GetRelationship("field:advectingField").SetTargets([flow.GetPath()])
    regions = {name: make(name, "Region") for name in ("fluid", "porous", "solid")}
    for field, names in ((heat, heat_regions), (flow, flow_regions)):
        field.GetRelationship("field:regions").SetTargets([regions[name].GetPath() for name in names])
    face = make("Face", "SupportDescriptor", support_kind="face")
    opening = make("Opening", "BoundaryCondition", boundary_kind="inlet_outlet", boundary_field=flow)
    flow.GetRelationship("field:defaultBoundaryCondition").SetTargets([opening.GetPath()])
    if flow_kind:
        make("FaceFlow", "BoundaryCondition", boundary_kind=flow_kind, boundary_field=flow, boundary_supports=face)
    make("FaceHeat", "BoundaryCondition", boundary_kind="insulation", boundary_field=heat, boundary_supports=face)
    if rejected:
        with pytest.raises(ValueError, match="no_diffusion"):
            flow_laws.validate_scalar_laws(stage)
    else:
        flow_laws.validate_scalar_laws(stage)


@pytest.mark.parametrize("heat_studies, opening_studies, rejected", [
    (["A", "B"], [], False), (["A"], [], True), (["A"], ["A"], False), (["B"], ["A"], True),
    ([], [], False), (["A"], ["FlowOnly"], True), (["A"], ["A", "FlowOnly"], False), (["A", "B"], ["FlowOnly"], False),
])
def test_heat_condition_of_an_opening_by_study(record, heat_studies, opening_studies, rejected):
    """Guards: a heat condition limited to studies covers an opening in the studies that solve for heat."""
    stage, make = record
    stage.GetDefaultPrim().CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    flow = make("Flow", "Field", field_formulation="fluid")
    heat = make("Heat", "Field", field_formulation="thermal", field_defaultBoundary="insulation")
    heat.GetRelationship("field:advectingField").SetTargets([flow.GetPath()])
    studies = {name: make(name, "Study", study_kind="stationary") for name in ("A", "B", "FlowOnly")}
    studies["FlowOnly"].GetRelationship("study:fields").SetTargets([flow.GetPath()])
    face = make("Face", "SupportDescriptor", support_kind="face")
    for name, kind, field, scope in (("Opening", "outlet", flow, opening_studies),
                                     ("OpeningHeat", "no_diffusion", heat, heat_studies)):
        condition = make(name, "BoundaryCondition", boundary_kind=kind, boundary_field=field, boundary_supports=face)
        condition.GetRelationship("boundary:studies").SetTargets([studies[s].GetPath() for s in scope])
    if rejected:
        with pytest.raises(ValueError, match="no_diffusion"):
            flow_laws.validate_scalar_laws(stage)
    else:
        flow_laws.validate_scalar_laws(stage)
