"""Contracts for typed ModelIR exterior conditions and generated regions."""

from pathlib import Path

import pytest

from radia_mcp.common.mcp_sdk import ToolInputError
from radia_mcp.modelir.exterior import (
    compute_generated_extent, validate_field_default, validate_region_extent,
)

pytest.importorskip("pxr")
from pxr import Gf, Sdf, Usd
from radia_mcp.modelir import usd_io  # Registers the typed APIs.


BOUNDS = ((10, 2, -1), (30, 4, 3))
CUBE = dict(scale=2, center_rule="bounds_midpoint")
DIRECTIONAL = CUBE | dict(axis=(1, 0, 0), back_scale=0.5)


def test_centred_cube():
    assert compute_generated_extent(BOUNDS, "centred_cube", **CUBE) == (
        (0, -17, -19), (40, 23, 21),
    )


def test_centred_sphere():
    bounds = ((-2, -2, -2), (2, 2, 2))
    assert compute_generated_extent(bounds, "centred_sphere", scale=3,
                                    center_rule="bounds_midpoint", farthest_distance=2) == ((0, 0, 0), 6)
    assert compute_generated_extent(None, "centred_sphere", scale=3,
                                    center_rule="explicit", center=(0, 0, 0),
                                    reference_radius=2) == ((0, 0, 0), 6)
    with pytest.raises(ToolInputError, match="generatedReferenceRadius"):
        compute_generated_extent(bounds, "centred_sphere", scale=3, center_rule="bounds_midpoint")


@pytest.mark.parametrize("sign, x_range", [(1, (0, 50)), (-1, (-10, 40))])
def test_directional_box(sign, x_range):
    inputs = DIRECTIONAL | {"axis": (sign, 0, 0)}
    assert compute_generated_extent(BOUNDS, "directional_box", **inputs) == (
        (x_range[0], -17, -19), (x_range[1], 23, 21),
    )


def test_explicit_centre():
    assert compute_generated_extent(BOUNDS, "centred_cube", scale=2,
                                    center_rule="explicit", center=(0, 0, 0)) == (
        (-20, -20, -20), (20, 20, 20),
    )


def test_planar():
    assert compute_generated_extent(BOUNDS, "centred_cube", geometry="planar", **CUBE) == (
        (0, -17), (40, 23),
    )
    assert compute_generated_extent(BOUNDS, "directional_box", geometry="planar", **DIRECTIONAL) == (
        (0, -17), (50, 23),
    )


def test_axisymmetric():
    bounds = ((1, -1, 0), (3, 3, 0))
    assert compute_generated_extent(bounds, "centred_cube", geometry="axisymmetric", **CUBE) == (
        (0, -5), (6, 7),
    )
    for rule in ("centred_sphere", "directional_box"):
        with pytest.raises(ToolInputError, match="supported for axisymmetric"):
            compute_generated_extent(bounds, rule, geometry="axisymmetric", **CUBE)


@pytest.mark.parametrize("updates, message", [
    ({"axis": (0, 0, 0)}, "unit vector"),
    ({"axis": (2, 0, 0)}, "unit vector"),
    ({"axis": (0.6, 0.8, 0)}, "parallel"),
    ({"axis": (1.000000002, 0, 0)}, "unit vector"),
    ({"axis": (0, 0, 1), "geometry": "planar"}, "active frame axis"),
    ({"axis": (float("inf"), 0, 0)}, "finite"),
    ({"back_scale": 0}, "positive"),
    ({"back_scale": float("nan")}, "finite"),
    ({"back_scale": None}, "positive"),
    ({"center_rule": None}, "generatedCenterRule"),
])
def test_bad_directional_inputs(updates, message):
    with pytest.raises(ToolInputError, match=message):
        compute_generated_extent(BOUNDS, "directional_box", **(DIRECTIONAL | updates))


@pytest.mark.parametrize("value", [0, -1, float("inf"), float("nan")])
def test_bad_centred_scale(value):
    with pytest.raises(ToolInputError, match="finite and positive"):
        compute_generated_extent(BOUNDS, "centred_cube", **(CUBE | {"scale": value}))


def test_centred_rule_rejects_back_scale():
    with pytest.raises(ToolInputError, match="forbid"):
        compute_generated_extent(BOUNDS, "centred_cube", back_scale=1, **CUBE)


def test_zero_reference_size():
    with pytest.raises(ToolInputError, match="positive"):
        compute_generated_extent(((10, 2, -1), (10, 2, -1)), "centred_cube", **CUBE)
    with pytest.raises(ToolInputError, match="positive"):
        compute_generated_extent(BOUNDS, "centred_sphere", reference_radius=0, **CUBE)


@pytest.mark.parametrize("factor", [0.99, 1.01])
@pytest.mark.parametrize("rule, exact, keyword, expected", [
    ("centred_cube", 20, "reference_length", ((0, -17, -19), (40, 23, 21))),
    ("centred_sphere", 2, "reference_radius", ((20, 3, 1), 4)),
])
def test_authored_reference_agreement(rule, exact, keyword, expected, factor):
    value = exact * (1 + factor * 1e-6)
    inputs = {keyword: value}
    if rule == "centred_sphere":
        inputs["farthest_distance"] = exact
    if factor > 1:
        with pytest.raises(ToolInputError, match="disagrees with the exact"):
            compute_generated_extent(BOUNDS, rule, **CUBE, **inputs)
    else:
        result = compute_generated_extent(BOUNDS, rule, **CUBE, **inputs)
        if rule == "centred_sphere":
            assert result == (expected[0], 2 * value)
        else:
            assert result == (tuple(c - value for c in (20, 3, 1)),
                              tuple(c + value for c in (20, 3, 1)))


def _prim(stage, path, api):
    prim = stage.DefinePrim(path)
    assert prim.ApplyAPI(api)
    return prim


def _set(prim, **fields):
    for name, value in fields.items():
        assert prim.GetAttribute("region:" + name).Set(value)


@pytest.fixture
def region():
    stage = Usd.Stage.CreateInMemory()
    region = _prim(stage, "/Exterior", "RegionAPI")
    part = stage.DefinePrim("/Part")
    _set(region, extentMode="automatic", generatedShape="box", generatedScaleRule="centred_cube", generatedCenterRule="bounds_midpoint",
         generatedScale=2.0)
    region.GetRelationship("region:generatedReferenceParts").SetTargets([part.GetPath()])
    return stage, region


def test_rotated_frame(region):
    stage, prim = region
    frame = _prim(stage, "/Frame", "CoordinateSystemAPI")
    frame.GetAttribute("coordinateSystem:xAxis").Set(Gf.Vec3d(0, 1, 0))
    frame.GetAttribute("coordinateSystem:yAxis").Set(Gf.Vec3d(-1, 0, 0))
    prim.GetRelationship("region:coordinateSystem").SetTargets([frame.GetPath()])
    # World (+12,+10,-1)–(+14,+30,+3) becomes local (10,-14,-1)–(30,-12,3).
    local_bounds = ((10, -14, -1), (30, -12, 3))
    assert validate_region_extent(prim, local_bounds) == ((0, -33, -19), (40, 7, 21))


@pytest.mark.parametrize("factor", [0.99, 1.01])
def test_agreement(region, factor):
    _, prim = region
    delta = factor * 1e-6 * 20
    _set(prim, generatedBoundsMin=Gf.Vec3d(delta, -17, -19), generatedBoundsMax=Gf.Vec3d(40, 23, 21))
    if factor < 1:
        assert validate_region_extent(prim, BOUNDS) == ((0, -17, -19), (40, 23, 21))
    else:
        with pytest.raises(ToolInputError, match="disagrees"):
            validate_region_extent(prim, BOUNDS)


@pytest.mark.parametrize("targets", [[], ["/Missing"], ["/Exterior"], ["/Part.foo"]])
def test_bad_references(region, targets):
    _, prim = region
    prim.GetRelationship("region:generatedReferenceParts").SetTargets(targets)
    with pytest.raises(ToolInputError, match="resolved parts"):
        validate_region_extent(prim, BOUNDS)


@pytest.mark.parametrize("changes, match", [
    ({"extentMode": "explicit"}, "forbids"),
    ({"generatedShape": "sphere"}, "must agree"),
    ({"generatedCenter": Gf.Vec3d(0)}, "explicit centre rule"),
    ({"generatedBoundsMin": Gf.Vec3d(0)}, "generatedBoundsMax"),
    ({"generatedScaleRule": "unknown"}, "one of"),
])
def test_bad_region_fields(region, changes, match):
    _, prim = region
    _set(prim, **changes)
    with pytest.raises(ToolInputError, match=match):
        validate_region_extent(prim, BOUNDS)


@pytest.mark.parametrize("factor", [0.99, 1.01])
def test_sphere_agreement(region, factor):
    _, prim = region
    _set(prim, generatedShape="sphere", generatedScaleRule="centred_sphere",
         generatedCenter=Gf.Vec3d(20, 3, 1), generatedRadius=4 + factor * 2e-6)
    if factor < 1:
        assert validate_region_extent(prim, BOUNDS, farthest_distance=2) == ((20, 3, 1), 4)
    else:
        with pytest.raises(ToolInputError, match="disagrees"):
            validate_region_extent(prim, BOUNDS, farthest_distance=2)


def test_cut_targets_and_uncut_result(region):
    stage, prim = region
    _prim(stage, "/Plane", "BoundaryConditionAPI")
    stage.DefinePrim("/Other")
    cuts = prim.GetRelationship("region:generatedCutBoundaries")
    cuts.SetTargets(["/Plane"])
    assert validate_region_extent(prim, BOUNDS) == ((0, -17, -19), (40, 23, 21))
    for target in ("/Missing", "/Other", "/Plane.property"):
        cuts.SetTargets([target])
        with pytest.raises(ToolInputError, match="distinct resolved BoundaryConditionAPI"):
            validate_region_extent(prim, BOUNDS)


def test_explicit_center_on_region(region):
    _, prim = region
    _set(prim, generatedCenterRule="explicit", generatedCenter=Gf.Vec3d(0),
         generatedReferenceLength=20)
    assert validate_region_extent(prim) == ((-20, -20, -20), (20, 20, 20))


def test_computed_only():
    stage = Usd.Stage.CreateInMemory()
    region = _prim(stage, "/Exterior", "RegionAPI")
    assert validate_region_extent(region) is None
    _set(region, extentMode="automatic", generatedShape="sphere")
    with pytest.raises(ToolInputError, match="complete"):
        validate_region_extent(region)
    _set(region, generatedCenter=Gf.Vec3d(1, 2, 3), generatedRadius=4.0)
    assert validate_region_extent(region) == ((1, 2, 3), 4)


def test_boundary_default_round_trip(tmp_path, region):
    stage, prim = region
    field = _prim(stage, "/Field", "FieldAPI")
    boundary = _prim(stage, "/Boundary", "BoundaryConditionAPI")
    boundary.GetAttribute("boundary:kind").Set("convection")
    boundary.GetAttribute("boundary:heatTransferCoefficient").Set(12.0)
    boundary.GetAttribute("boundary:ambientTemperature").Set(280.0)
    token = field.GetAttribute("field:defaultBoundary")
    assert token.Set("slip_wall")
    validate_field_default(field)
    default = field.GetRelationship("field:defaultBoundaryCondition")
    default.SetTargets(["/Boundary"])
    with pytest.raises(ToolInputError, match="only one"):
        validate_field_default(field)
    token.Clear()
    supports = boundary.GetRelationship("boundary:supports")
    supports.SetTargets([])
    with pytest.raises(ToolInputError, match="omit boundary:supports"):
        validate_field_default(field)
    supports.ClearTargets(True)
    _prim(stage, "/OtherBoundary", "BoundaryConditionAPI")
    default.SetTargets(["/Boundary", "/OtherBoundary"])
    with pytest.raises(ToolInputError, match="exactly one"):
        validate_field_default(field)
    default.SetTargets(["/Boundary"])
    path = str(tmp_path / "exterior.usda")
    assert stage.Export(path)
    reopened = Usd.Stage.Open(path)
    validate_field_default(reopened.GetPrimAtPath("/Field"))
    assert validate_region_extent(reopened.GetPrimAtPath(prim.GetPath()), BOUNDS) == (
        (0, -17, -19), (40, 23, 21),
    )
    reopened_boundary = reopened.GetPrimAtPath("/Boundary")
    assert reopened_boundary.GetAttribute("boundary:kind").Get() == "convection"
    assert reopened_boundary.GetAttribute("boundary:heatTransferCoefficient").Get() == 12.0
    assert reopened_boundary.GetAttribute("boundary:ambientTemperature").Get() == 280.0


def test_unknown_default_token():
    stage = Usd.Stage.CreateInMemory()
    field = _prim(stage, "/Field", "FieldAPI")
    field.GetAttribute("field:defaultBoundary").Set("unknown")
    with pytest.raises(ToolInputError, match="field:defaultBoundary"):
        validate_field_default(field)


def test_schema_preserves_released_fields_and_tokens():
    from radia_mcp.modelir import __file__ as modelir_path

    for name in ("schema.usda", "generatedSchema.usda"):
        layer = Sdf.Layer.FindOrOpen(str(Path(modelir_path).with_name(name)))
        for row in RELEASED_SCHEMA.splitlines():
            api, *fields = row.split()
            prim = layer.GetPrimAtPath("/" + api)
            for field in fields:
                prop, _, tokens = field.partition("=")
                assert prop in prim.properties, (name, api, prop)
                if tokens:
                    assert set(tokens.split(",")) <= set(prim.properties[prop].GetInfo("allowedTokens"))



# Field names and allowed tokens from the published 3.0.0 schema.
RELEASED_SCHEMA = """PhysicalQuantityAPI physical:quantity physical:unit physical:scalar physical:time physical:classification physical:classifications physical:enabled
GeometryBindingAPI geometry:sheetThickness geometry:sheetConductionFields geometry:sheetMagneticFields geometry:body geometry:mesh geometry:elementKind geometry:elementIndices geometry:sourceBodyKey
GeometryAssetAPI geometry:sourceAsset geometry:sourceFormat=parasolid_text,step geometry:sourceSha256 geometry:sourceMetersPerUnit geometry:importedBodies
RegionAPI region:thickness region:generatedShape=box,sphere region:generatedCenter region:generatedRadius region:generatedBoundsMin region:generatedBoundsMax region:supports region:material region:coordinateSystem region:pressureFlowInterpolation=linear,spline
MagneticMaterialAPI magnetic:permeabilityState=unknown,unset magnetic:bhCurve magnetic:lossTangent
BHCurveAPI bh:fieldStrengths bh:fluxDensities bh:interpolation bh:extrapolation
PermanentMagnetAPI magnet:remanentFluxDensityNorm magnet:recoilRelativePermeability
DielectricAPI dielectric:lossTangent
ElasticMaterialAPI elastic:stiffnessTemperatures elastic:stiffnessTemperatureValues elastic:stiffnessTemperatureInterpolation=linear elastic:stiffnessTensor elastic:youngModulus elastic:poissonRatio elastic:massProportionalDamping elastic:stiffnessProportionalDamping elastic:lossFactor
PiezoelectricAPI piezoelectric:stressChargeCoupling piezoelectric:stiffnessAtConstantElectricField piezoelectric:permittivityAtConstantStrain
AcousticFluidAPI acoustic:flowResistivity
FieldAPI field:bodies field:defaultBoundary=free,insulation,convection,sound_hard,solid_wall,electrically_insulating_free field:flowRegime=laminar,turbulent field:turbulenceModel=realizable_k_epsilon field:wallTreatment=two_layer_wolfshtein_wall_function field:formulation field:regions
SourceAPI source:kind source:field source:supports source:timeFunction
CoilAPI coil:turnCount coil:excitationKind coil:returnConvention coil:current coil:voltage coil:phase coil:positiveTerminal coil:negativeTerminal coil:azimuthalSense=positive,negative coil:windingDirection
DistributedSourceAPI distributedSource:currentDensity distributedSource:volumetricHeating distributedSource:bodyForceDensity
BoundaryConditionAPI boundary:selectorStatus=unresolved boundary:edgeLoad boundary:rotationAxis boundary:rotationOrigin boundary:rotationAngle boundary:rotationRadiusFixed boundary:fanPressureFlowTable boundary:fanSlipFactor boundary:fanSpeedRPM boundary:normalDisplacement boundary:tangentialConstraint=free,fixed boundary:pairedSpringStiffness boundary:pairedSpringDirection=longitudinal,global_xyz boundary:spatialValueTable boundary:spatialValueAxis boundary:spatialValueMultiplier boundary:convectionModel=natural_plate boundary:plateFactor boundary:characteristicLength boundary:normalParticleVelocityMagnitude boundary:conductorBodies boundary:ownerBodies boundary:portNumber boundary:portType boundary:kind=prescribed_electric_potential,floating_conductor,perfect_electric_conductor,perfect_magnetic_conductor,insulation,symmetry,periodic,antiperiodic,kelvin_open,asymptotic_open,absorbing,pml,fixed_displacement,mechanical_surface_load,convection,port,normal_particle_velocity,acoustic_impedance,prescribed_normal_inlet_speed,outlet,slip_wall,solid_wall,free,edge_load,prescribed_normal_displacement,prescribed_rotation,interface_contact,discontinuity,uniform_displacement,sound_hard,spring_foundation,fan_inlet,paired_spring,prescribed_temperature,surface_radiation,prescribed_current,no_flux,prescribed_flux,no_diffusion,referenced_field_load,inlet_outlet,remote_displacement,rigid_coupling boundary:asymptoticOrder boundary:asymptoticOrigin boundary:passiveScalarFlux boundary:resultAsset boundary:resultSha256 boundary:resultAnalysisKind boundary:resultField boundary:resultMode boundary:resultStep boundary:resultTime boundary:remoteForce boundary:remoteDisplacement boundary:remoteTranslationMask boundary:remoteRotationMask boundary:remotePoint boundary:field boundary:pressureFlowInterpolation=linear,spline boundary:radiationExchange=surface_to_surface boundary:radiationTarget=none,ambient,surface_to_surface,inherit_outer_boundary boundary:radiationTemperatureSource=study_ambient,convection_ambient,prescribed boundary:radiationAmbientTemperature boundary:radiationGroup boundary:supports boundary:pairedSupport boundary:pairTransform boundary:current boundary:potentialTimeTable boundary:electricPotential boundary:displacement boundary:displacementComponentMask boundary:equalDisplacement boundary:traction boundary:surfaceForceResultant boundary:surfaceMomentDensity boundary:temperature boundary:heatTransferCoefficient boundary:ambientTemperature boundary:excitationForm=incident_wave,prescribed_motion boundary:normalParticleVelocity boundary:specificAcousticImpedance boundary:pressure boundary:timeFunction boundary:inletNormalSpeed boundary:inletTurbulentKineticEnergyMode=automatic boundary:inletDissipationRateMode=automatic boundary:inletVelocity boundary:volumeFlowRate boundary:outletPressure boundary:heatFlux boundary:surfaceEmissivity boundary:surfaceChargeDensity boundary:pmlThickness boundary:kelvinRadius
PortAPI port:positiveTerminal port:negativeTerminal port:referenceImpedance port:kind port:modeCount
CouplingAPI coupling:quantity coupling:direction coupling:temporalMode coupling:sourceField coupling:targetField coupling:supports
StudyAPI study:defaultTemperature study:kind study:mechanicalTemperature study:stressFreeTemperature study:mechanicalConstantTemperature study:geometricNonlinearity study:loadSequence=temperature_stages study:loadStepTemperatureMode=uniform_absolute study:mechanicalTemperatureRole=ignored study:loadStepOutput=every_stage study:loadStepState=continue_previous study:loadTableSampling=step_points study:timeIntegrationScheme=newmark study:timeIntegrationParameterMode=automatic,prescribed study:newmarkBeta study:newmarkGamma study:rayleighMassCoefficient study:rayleighStiffnessCoefficient study:timeStepPolicy=prescribed study:loadStepCount study:loadStepDivisions study:loadStepTemperatures study:nonlinearMaxIterations study:nonlinearRelaxation study:automaticRelaxation study:nonlinearRelativeTolerance study:nonlinearAbsoluteTolerance study:predecessorResult study:predecessorResultSha256 study:predecessorResultPath study:restartInputs study:restartInputSha256 study:restartInputPaths study:secondIterationReference study:checkInelasticStrain study:continueOnNonconvergence study:automaticStepAdjustment study:stepRetryLimit study:stepReductionFactor study:suppressRigidBodyMotion study:rigidModeRestraints study:rigidModeTranslations study:rigidModeRotations study:rigidModeCenter study:rigidModePoints study:rigidModeLengthScale study:excludeRigidBodyModes study:fields study:frequencies study:sweepScale=linear,log study:sweepStart study:sweepStop study:sweepStep study:sweepCount study:timeSteps study:outputTimes study:eigenmodeCount study:eigenFrequencyTarget study:phasorAmplitude study:phasorTimeConvention
OutputAPI output:quantity output:torqueMethod output:fields output:supports output:networkRepresentation output:ports
ModelSpaceAPI space:planeFormulation=plane_stress,plane_strain space:kind space:thickness space:planeOrigin space:planeXAxis space:planeNormal space:axisOrigin space:axisDirection
PropertyTableAPI table:independentQuantity table:independentUnit table:dependentUnit table:dependentProperty table:inputs table:values table:interpolation table:extrapolation
InitialConditionAPI initial:field initial:regions initial:temperature initial:displacement initial:velocity initial:electricPotential
TimeFunctionAPI function:times function:multipliers function:interpolation function:extrapolation
ContactAPI contact:primarySupport contact:secondarySupport contact:penetrationTolerance contact:frictionCoefficient
HigherOrderConnectivityAPI connectivity:cellKind connectivity:midEdgePointIndices
ModelNameAPI model:name
MaterialAPI material:viscosityModel=newtonian,power_law material:powerLawFlowBehaviorIndex material:powerLawConsistencyIndex material:powerLawLimitingViscosity material:density material:heatCapacity material:thermalConductivity material:thermalConductivityTensor material:electricConductivity material:electricConductivityTensor material:relativePermittivity material:relativePermittivityTensor material:relativePermeability material:relativePermeabilityTensor material:thermalExpansionCoefficient material:thermalExpansionCoefficientTensor material:dynamicViscosity material:soundSpeed material:lossFactor material:resistivity
LinearizedResistivityAPI linzRes:referenceResistivity linzRes:temperatureCoefficient linzRes:referenceTemperature
MaterialOverrideAPI override:field override:regions override:property override:value override:valueTensor override:unit
CoordinateSystemAPI coordinateSystem:origin coordinateSystem:xAxis coordinateSystem:yAxis
FrameMotionAPI frame:acceleration frame:angularVelocity frame:rotationOrigin frame:regions frame:field
SupportDescriptorAPI support:dimension support:centroid support:normal support:area support:length support:edgeEndpoints support:kind=face,edge,vertex
EdgeMeshSizeAPI mesh:edgeSize mesh:edges
MotorAPI motor:rotatingRegions motor:slidingBoundaries motor:slidingCoupling motor:gapLayerCount motor:gapCutFraction motor:gapNodePitch motor:inertia motor:loadTorque motor:coulombFriction motor:cageEndRingResistance motor:cageEndRingInductance motor:sectorAngle motor:sectorPeriodicity motor:windings motor:phaseCount motor:Ld motor:Lq motor:lambdaPM
CircuitBranchAPI circuit:kind circuit:positiveNode circuit:negativeNode circuit:region circuit:source circuit:resistance circuit:inductance circuit:voltage
WindingAPI winding:phase winding:sources winding:terminals
OpenBoundaryAPI openBoundary:method=kelvin,shell_transform openBoundary:center openBoundary:innerRadius openBoundary:outerRadius openBoundary:airRegion openBoundary:shellRegion openBoundary:outerBoundary"""
