"""Guards: machine record validation and reference laws.
Assumes: analytic trigonometry and piecewise linear interpolation.
"""

from math import pi

import pytest

pytest.importorskip("pxr")
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.machine_laws import evaluate_time_function
from radia_mcp.modelir.names import require_known_names


@pytest.fixture
def machine():
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")

    def make(name, api, **fields):
        prim = stage.DefinePrim("/Model/" + name, "Scope")
        prim.AddAppliedSchema(api + "API")
        for key, value in fields.items():
            attr = key.replace("_", ":", 1)
            assert prim.GetAttribute(attr).Set(value)
        return prim

    return stage, make


def test_periodic_closing_segment():
    record = dict(times=(0, 1, 3), multipliers=(0, 2, -1), period=4)
    assert [evaluate_time_function(t, **record) for t in (5, 3.5, -1)] == [2, -.5, -1]


def test_analytic_time_functions():
    assert evaluate_time_function(.0025, kind="cosine", frequency=50, phase=pi / 3) == pytest.approx(-.2588190451)
    assert evaluate_time_function(.005, kind="sine", frequency=50) == pytest.approx(1)


def test_time_function_roundtrip(machine):
    stage, make = machine
    make("Periodic", "TimeFunction", function_times=[0, 1, 3],
         function_multipliers=[0, 2, -1], function_period=4)
    make("Sine", "TimeFunction", function_kind="sine", function_frequency=50)
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    validate_laws(reopened)


@pytest.mark.parametrize("updates, error", [
    ({"function_times": [0, 2, 1]}, "increasing"),
    ({"function_period": 0}, "positive"),
    ({"function_period": 2}, "span"),
    ({"function_period": 3}, "endpoints"),
    ({"function_extrapolation": "linear"}, "forbidden"),
    ({"function_frequency": 50}, "forbidden"),
    ({"function_kind": "cosine", "function_frequency": 50}, "forbidden"),
])
def test_time_function_rejections(machine, updates, error):
    stage, make = machine
    fields = dict(function_times=[0, 1, 3], function_multipliers=[0, 2, -1],
                  function_period=4)
    make("Invalid", "TimeFunction", **(fields | updates))
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)

def test_winding_resistance_scaling():
    from radia_mcp.modelir.machine_laws import assembled_winding_resistance

    assert assembled_winding_resistance(.2, 4, 2) == pytest.approx(.4)


def test_circuit_winding_and_capacitor(machine):
    stage, make = machine
    winding = make("Winding", "Winding", winding_seriesCount=4, winding_parallelCount=2,
                   winding_resistance=.2, winding_resistanceBasis="drawn_section")
    source = make("Coil", "Coil")
    winding.GetRelationship("winding:sources").SetTargets([source.GetPath()])
    winding.GetAttribute("winding:signs").Set([-1])
    branch = make("Branch", "CircuitBranch", circuit_capacitance=.2, circuit_initialVoltage=-3)
    time = make("Time", "TimeFunction", function_kind="cosine", function_frequency=50)
    supply = make("Supply", "CircuitBranch", circuit_kind="voltage_source", circuit_voltageAmplitude=3)
    supply.GetRelationship("circuit:timeFunction").SetTargets([time.GetPath()])
    branch.GetRelationship("circuit:winding").SetTargets([winding.GetPath()])
    require_known_names(stage)
    validate_laws(stage)
    branch.GetRelationship("circuit:winding").SetTargets([time.GetPath()])
    with pytest.raises(ValueError, match="WindingAPI"):
        validate_laws(stage)


@pytest.mark.parametrize("api, fields, error", [
    ("Winding", {"winding_signs": [0]}, "one"),
    ("Winding", {"winding_seriesCount": 2}, "parallelCount"),
    ("Winding", {"winding_seriesCount": -2, "winding_parallelCount": 1}, "positive"),
    ("Winding", {"winding_resistance": -1}, "nonnegative"),
    ("Winding", {"winding_resistance": 1}, "resistanceBasis"),
    ("CircuitBranch", {"circuit_capacitance": 0}, "positive"),
    ("CircuitBranch", {"circuit_initialVoltage": float("inf")}, "finite"),
])
def test_winding_circuit_rejections(machine, api, fields, error):
    stage, make = machine
    make("Invalid", api, **fields)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)



@pytest.mark.parametrize("series, parallel", [(4, 1), (1, 4), (2, 2), (3, 1)])
def test_sector_winding_counts(machine, series, parallel):
    stage, make = machine
    motor = make("Motor", "Motor", motor_sectorAngle=pi / 2, motor_sectorPeriodicity="periodic")
    winding = make("Winding", "Winding", winding_seriesCount=series, winding_parallelCount=parallel)
    motor.GetRelationship("motor:windings").SetTargets([winding.GetPath()])
    if series == 3:
        with pytest.raises(ValueError, match="times sectors"):
            validate_laws(stage)
    else:
        validate_laws(stage)


@pytest.mark.parametrize("angle", [.1, .1 + 2 * pi, .2])
def test_drawn_rotor_angle(machine, angle):
    from math import cos, sin

    stage, make = machine
    make("Space", "ModelSpace", space_planeNormal=(0, 0, 1))
    make("Motor", "Motor", motor_rotorReferenceAxis=(cos(.1), sin(.1), 0),
         motor_rotorAngleReferenceAxis=(1, 0, 0), motor_initialRotorAngle=angle,
         motor_polePairCount=2, motor_slidingCoupling="matching_nodes", motor_slidingRadii=(1, 1))
    if angle == .2:
        with pytest.raises(ValueError, match="drawn rotor angle"):
            validate_laws(stage)
    else:
        validate_laws(stage)


def test_lamination_reference():
    from radia_mcp.modelir.machine_laws import lamination_response, linear_lamination_response

    tangential, _ = lamination_response(1.5, 1000, 0, .0015, .97)
    assert tangential == pytest.approx(1.455037699)
    _, normal = linear_lamination_response(0, 1, 1000, .95)
    assert normal == pytest.approx(40544.72175266034)


def test_conductor_group(machine):
    stage, make = machine
    space = make("Space", "ModelSpace", space_kind="planar")
    region = make("Bar", "Region", magnetic_solveInducedCurrent=True,
                  region_laminationFactor=.95, region_laminationNormal=(0, 0, 1))
    make("Study", "Study", study_kind="transient", magnetic_initialState="stationary_solution")
    group = make("Group", "ConductorGroup", conductor_netCurrent="zero")
    group.GetRelationship("conductor:regions").SetTargets([region.GetPath()])
    validate_laws(stage)
    require_known_names(stage)
    space.GetAttribute("space:kind").Set("three_dimensional")
    with pytest.raises(ValueError, match="undefined"):
        validate_laws(stage)
    space.GetAttribute("space:kind").Set("planar")
    duplicate = make("Duplicate", "ConductorGroup", conductor_netCurrent="unconstrained")
    duplicate.GetRelationship("conductor:regions").SetTargets([region.GetPath()])
    with pytest.raises(ValueError, match="more than one group"):
        validate_laws(stage)
    stage.RemovePrim(duplicate.GetPath())
    region.GetAttribute("magnetic:solveInducedCurrent").Set(False)
    with pytest.raises(ValueError, match="enable induced current"):
        validate_laws(stage)


@pytest.mark.parametrize("api, fields, error", [
    ("Motor", {"motor_polePairCount": 0}, "positive"),
    ("Motor", {"motor_sectorAngle": 1}, "tile"),
    ("Motor", {"motor_sectorPeriodicity": "open"}, "periodic"),
    ("Motor", {"motor_initialRotorAngle": 0}, "unit vector"),
    ("Motor", {"motor_slidingCoupling": "matching_nodes", "motor_slidingRadii": (1, 2)}, "disagree"),
    ("Motor", {"motor_slidingCoupling": "air_gap_element", "motor_slidingRadii": (1, 1)}, "disagree"),
    ("Region", {"region_laminationFactor": 0}, "positive"),
    ("Region", {"region_laminationFactor": 1.1}, "exceed"),
    ("Region", {"region_laminationFactor": .9}, "unit vector"),
    ("Region", {"region_laminationNormal": (0, 0, 2)}, "unit vector"),
    ("Winding", {"winding_drawnGroupCount": 0}, "positive"),
    ("ConductorGroup", {"conductor_netCurrent": "zero"}, "drawn region"),
])
def test_machine_rejections(machine, api, fields, error):
    stage, make = machine
    make("Invalid", api, **fields)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


@pytest.mark.parametrize("fields, error", [
    ({}, "times"),
    ({"function_kind": "sine"}, "frequency"),
    ({"function_kind": "sine", "function_frequency": 0}, "frequency"),
    ({"function_kind": "cosine", "function_frequency": 50,
      "function_phase": float("inf")}, "phase"),
])
def test_incomplete_time_function(machine, fields, error):
    stage, make = machine
    make("Invalid", "TimeFunction", **fields)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def test_coil_phase_rejects_time_function(machine):
    stage, make = machine
    coil = make("Coil", "Coil", coil_phase=.1)
    coil.AddAppliedSchema("SourceAPI")
    wave = make("Wave", "TimeFunction", function_kind="sine", function_frequency=50)
    coil.GetRelationship("source:timeFunction").SetTargets([wave.GetPath()])
    with pytest.raises(ValueError, match="harmonic phase"):
        validate_laws(stage)


def test_full_period_and_nonzero_origin():
    record = dict(times=(3, 4, 7), multipliers=(0, 2, 0), period=4)
    assert evaluate_time_function(8, **record) == 2
    assert evaluate_time_function(11, **record) == 0


def test_rotor_angle_uses_turning_frame(machine):
    stage, make = machine
    make("Space", "ModelSpace", space_planeNormal=(0, 0, 1))
    region = make("Rotor", "Region")
    frame = make("Frame", "FrameMotion", frame_angularVelocity=(0, 0, -1))
    frame.GetRelationship("frame:regions").SetTargets([region.GetPath()])
    motor = make("Motor", "Motor", motor_rotorReferenceAxis=(0, 1, 0),
                 motor_rotorAngleReferenceAxis=(1, 0, 0), motor_initialRotorAngle=-pi / 2)
    motor.GetRelationship("motor:rotatingRegions").SetTargets([region.GetPath()])
    validate_laws(stage)


@pytest.mark.parametrize("kind, amplitude", [
    ("voltage_source", "voltageAmplitude"), ("current_source", "currentAmplitude"),
    ("custom_source", "voltageAmplitude"),
])
def test_circuit_source_amplitudes(machine, kind, amplitude):
    stage, make = machine
    make("Branch", "CircuitBranch", circuit_kind=kind, **{"circuit_" + amplitude: 12})
    require_known_names(stage)
    validate_laws(stage)


@pytest.mark.parametrize("kind, amplitude", [
    ("voltage_source", "currentAmplitude"), ("current_source", "voltageAmplitude"),
    ("resistor", "voltageAmplitude"), ("inductor", "currentAmplitude"),
    ("capacitor", "voltageAmplitude"), ("winding", "currentAmplitude"),
])
def test_circuit_kind_rejects_amplitude(machine, kind, amplitude):
    stage, make = machine
    make("Branch", "CircuitBranch", circuit_kind=kind, **{"circuit_" + amplitude: 12})
    with pytest.raises(ValueError, match="incompatible"):
        validate_laws(stage)


@pytest.mark.parametrize("conflict", ["voltage", "source", "currentAmplitude"])
def test_circuit_amplitudes_are_exclusive(machine, conflict):
    stage, make = machine
    branch = make("Branch", "CircuitBranch", circuit_voltageAmplitude=12)
    if conflict == "currentAmplitude":
        branch.GetAttribute("circuit:currentAmplitude").Set(2)
    else:
        branch.GetRelationship("circuit:" + conflict).SetTargets([branch.GetPath()])
    with pytest.raises(ValueError, match="exactly one"):
        validate_laws(stage)


def test_circuit_time_function_requires_amplitude(machine):
    stage, make = machine
    branch = make("Branch", "CircuitBranch")
    time = make("Time", "TimeFunction", function_kind="cosine", function_frequency=50)
    branch.GetRelationship("circuit:timeFunction").SetTargets([time.GetPath()])
    with pytest.raises(ValueError, match="requires one source amplitude"):
        validate_laws(stage)


@pytest.fixture
def mesh_cells(machine):
    stage, make = machine
    region = make("Gap", "Region", region_generatedShape="mesh_cells")
    region.AddAppliedSchema("GeometryBindingAPI")
    for name, value in (
        ("meshAsset", Sdf.AssetPath("gap.mesh")), ("meshSha256", "a" * 64),
        ("elementKind", "triangle"), ("elementIndices", [0, 3]), ("meshFormat", "hdf5"),
        ("meshElementDataset", "/mesh/triangles"), ("meshNodeDataset", "/mesh/nodes"),
    ):
        assert region.GetAttribute("geometry:" + name).Set(value)
    return stage, region


def test_mesh_cells_roundtrip(mesh_cells):
    from radia_mcp.modelir.exterior import validate_region_extent

    stage, region = mesh_cells
    for index, name in enumerate(("contactBoundaries", "periodicBoundaries", "outerBoundaries",
                                  "generatedCutBoundaries")):
        boundary = stage.DefinePrim(f"/Model/Boundary{index}", "Scope")
        boundary.AddAppliedSchema("BoundaryConditionAPI")
        region.GetRelationship("region:" + name).SetTargets([boundary.GetPath()])
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    validate_laws(reopened)
    assert validate_region_extent(reopened.GetPrimAtPath(region.GetPath())) is None


@pytest.mark.parametrize("route", ["direct", "supports"])
@pytest.mark.parametrize("name, value, error", [
    ("meshAsset", None, "together"), ("meshSha256", None, "together"),
    ("meshSha256", "A" * 64, "lower-case"), ("meshSha256", "a" * 63, "64"),
    ("elementKind", None, "elementKind"), ("meshFormat", None, "hdf5"), ("meshFormat", "msh", "hdf5"),
    ("meshFormat", "other", "netgen_vol"), ("meshElementDataset", None, "absolute"),
    ("meshElementDataset", "triangles", "absolute"), ("meshNodeDataset", None, "meshNodeDataset"),
    ("meshNodeDataset", "nodes", "absolute"),
    ("elementIndices", [], "non-empty"), ("elementIndices", [2, 2], "distinct"),
    ("elementIndices", [-1], "nonnegative"),
])
def test_invalid_mesh_cell_binding(request, route, name, value, error):
    """Guards: each binding route requires a complete, valid selection.
    Assumes: the fixtures start with valid synthetic HDF5 selections.
    """
    if route == "direct":
        stage, binding = request.getfixturevalue("mesh_cells")
    else:
        stage, _, supports = request.getfixturevalue("mesh_cell_supports")
        binding = supports[0]
    attr = binding.GetAttribute("geometry:" + name)
    assert attr.Clear() if value is None else attr.Set(value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


@pytest.mark.parametrize("name, value", [
    ("Scale", 2), ("ScaleRule", "centred_cube"), ("BackScale", 2),
    ("Radius", 1), ("BoundsMin", (0, 0, 0)), ("BoundsMax", (1, 1, 1)),
    ("Center", (0, 0, 0)), ("CenterRule", "explicit"), ("Axis", (0, 0, 1)),
    ("ReferenceLength", 2), ("ReferenceRadius", 2),
])
def test_mesh_cells_forbid_shape_inputs(mesh_cells, name, value):
    stage, region = mesh_cells
    assert region.GetAttribute("region:generated" + name).Set(value)
    with pytest.raises(ValueError, match="forbids"):
        validate_laws(stage)


def test_mesh_cells_forbid_reference_parts(mesh_cells):
    stage, region = mesh_cells
    region.GetRelationship("region:generatedReferenceParts").SetTargets([region.GetPath()])
    with pytest.raises(ValueError, match="forbids"):
        validate_laws(stage)


def test_mesh_cell_boundary_sets_cannot_share_a_support(mesh_cells):
    stage, region = mesh_cells
    support = stage.DefinePrim("/Model/Support", "Scope")
    for name in ("contactBoundaries", "generatedCutBoundaries"):
        boundary = stage.DefinePrim("/Model/" + name, "Scope")
        boundary.AddAppliedSchema("BoundaryConditionAPI")
        boundary.GetRelationship("boundary:supports").SetTargets([support.GetPath()])
        region.GetRelationship("region:" + name).SetTargets([boundary.GetPath()])
    with pytest.raises(ValueError, match="more than one set"):
        validate_laws(stage)


@pytest.mark.parametrize("mesh_format", ["netgen_vol", "msh"])
def test_mesh_cell_formats_with_file_order(mesh_cells, mesh_format):
    """Guards: the format that fixes the element order is stated for every mesh_cells region."""
    stage, region = mesh_cells
    region.GetAttribute("geometry:meshElementDataset").Clear()
    region.GetAttribute("geometry:meshFormat").Set(mesh_format)
    with pytest.raises(ValueError, match="meshNodeDataset requires"):
        validate_laws(stage)
    region.GetAttribute("geometry:meshNodeDataset").Clear()
    validate_laws(stage)
    region.GetAttribute("geometry:meshFormat").Clear()
    with pytest.raises(ValueError, match="requires geometry:meshFormat"):
        validate_laws(stage)


def test_mesh_cells_require_one_binding_route(machine):
    stage, make = machine
    make("Gap", "Region", region_generatedShape="mesh_cells")
    with pytest.raises(ValueError, match="GeometryBindingAPI"):
        validate_laws(stage)


@pytest.fixture
def mesh_cell_supports(mesh_cells):
    stage, region = mesh_cells
    supports = []
    for kind in ("tet4", "prism6"):
        support = stage.DefinePrim("/Model/" + kind)
        support.AddAppliedSchema("GeometryBindingAPI")
        for attr in region.GetAuthoredAttributes():
            if attr.GetName().startswith("geometry:"):
                support.GetAttribute(attr.GetName()).Set(attr.Get())
        support.GetAttribute("geometry:elementKind").Set(kind)
        support.GetAttribute("geometry:meshElementDataset").Set("/mesh/" + kind)
        supports.append(support)
    for attr in region.GetAuthoredAttributes():
        if attr.GetName().startswith("geometry:"):
            region.RemoveProperty(attr.GetName())
    region.RemoveAppliedSchema("GeometryBindingAPI")
    region.GetRelationship("region:supports").SetTargets([prim.GetPath() for prim in supports])
    return stage, region, supports


@pytest.mark.parametrize("count", [1, 2])
def test_mesh_cells_support_union(mesh_cell_supports, count):
    """Guards: one support or a mixed-element union defines a mesh-cell region.
    Assumes: each support selects synthetic HDF5 cells sharing node coordinates.
    """
    from radia_mcp.modelir.exterior import validate_region_extent

    stage, region, supports = mesh_cell_supports
    region.GetRelationship("region:supports").SetTargets([prim.GetPath() for prim in supports[:count]])
    require_known_names(stage)
    validate_laws(stage)
    assert validate_region_extent(region) is None


@pytest.mark.parametrize("change, error", [
    ("both", "exactly one"), ("unresolved", "does not resolve"),
    ("no_api", "GeometryBindingAPI"), ("meshAsset", "share meshAsset"),
    ("meshSha256", "share meshAsset"), ("meshFormat", "share meshAsset"),
    ("meshNodeDataset", "share meshAsset"), ("elementKind", "distinct.*elementKind"),
])
def test_invalid_mesh_cell_union(mesh_cell_supports, change, error):
    """Guards: support unions require one binding route and disjoint cells in one mesh.
    Assumes: the original pair uses distinct kinds and separate element datasets.
    """
    stage, region, (first, second) = mesh_cell_supports
    if change == "both":
        region.AddAppliedSchema("GeometryBindingAPI")
    elif change == "unresolved":
        stage.RemovePrim(second.GetPath())
    elif change == "no_api":
        second.RemoveAppliedSchema("GeometryBindingAPI")
    else:
        value = {
            "meshAsset": Sdf.AssetPath("other.mesh"), "meshSha256": "b" * 64,
            "meshFormat": "msh", "meshNodeDataset": "/other/nodes",
            "elementKind": first.GetAttribute("geometry:elementKind").Get(),
        }[change]
        second.GetAttribute("geometry:" + change).Set(value)
        if change == "meshFormat":
            for name in ("meshElementDataset", "meshNodeDataset"):
                second.GetAttribute("geometry:" + name).Clear()
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def test_geometry_binding_accepts_optional_artifact_pair(machine):
    stage, make = machine
    binding = make("Binding", "GeometryBinding")
    validate_laws(stage)
    binding.GetAttribute("geometry:meshAsset").Set(Sdf.AssetPath("gap.mesh"))
    with pytest.raises(ValueError, match="together"):
        validate_laws(stage)
    binding.GetAttribute("geometry:meshSha256").Set("a" * 64)
    validate_laws(stage)

def test_motor_sector_acceleration():
    from radia_mcp.modelir.machine_laws import motor_angular_acceleration, motor_load_torque

    load = dict(coulomb_friction=5e-6, viscous_friction=2e-4, quadratic_load=1.1179779403e-4)
    assert motor_load_torque(100, **load) == pytest.approx(1.13798294)
    assert motor_angular_acceleration(
        100, .6, inertia=6.269e-4, load_inertia=.003, sector_angle=pi, **load
    ) == pytest.approx(17.0991921)
    assert motor_load_torque(0, **load) == 0
    assert motor_load_torque(0, driving_torque=2e-6, **load) == 2e-6
    assert motor_angular_acceleration(0, -1e-5, inertia=1, **load) == -5e-6
    with pytest.raises(ValueError, match="negative"):
        motor_load_torque(-1, **load)


def test_motor_motion_roundtrip_and_legacy(machine):
    stage, make = machine
    motor = make("Motor", "Motor", motor_motion="equation_of_motion", motor_inertia=1.,
                 motor_initialAngularVelocity=0., motor_rotationAxis=(0., 0., 1.))
    moving = make("Moving", "Region")
    slider = make("Slider", "Motor", motor_translationVelocity=(1., 0., 0.))
    slider.GetRelationship("motor:movingRegions").SetTargets([moving.GetPath()])
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    require_known_names(reopened)
    validate_laws(reopened)
    motor.GetAttribute("motor:motion").Clear()
    with pytest.raises(ValueError, match="requires motor:motion"):
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)

@pytest.mark.parametrize("name", ["inertia", "loadInertia", "coulombFriction",
                                 "viscousFriction", "quadraticLoad", "initialAngularVelocity"])
@pytest.mark.parametrize("motion", [None, "prescribed"])
def test_motor_dynamic_attributes_require_equation_of_motion(machine, name, motion):
    stage, make = machine
    motor = make("Motor", "Motor", **{"motor_" + name: 1.})
    if motion:
        motor.GetAttribute("motor:motion").Set(motion)
    with pytest.raises(ValueError, match="requires motor:motion"):
        validate_laws(stage)


@pytest.mark.parametrize("name, value", [
    ("inertia", 0.), ("loadInertia", -1.), ("coulombFriction", -1.),
    ("viscousFriction", -1.), ("quadraticLoad", -1.), ("initialAngularVelocity", None),
    ("rotationAxis", (0., 0., 2.)),
])
def test_motor_dynamic_quantity_constraints(machine, name, value):
    stage, make = machine
    motor = make("Motor", "Motor", motor_motion="equation_of_motion", motor_inertia=1.,
                 motor_initialAngularVelocity=0., motor_rotationAxis=(0., 0., 1.))
    attr = motor.GetAttribute("motor:" + name)
    if value is None:
        attr.Clear()
    else:
        attr.Set(value)
    with pytest.raises(ValueError, match="motor:" + name):
        validate_laws(stage)


@pytest.mark.parametrize("conflict", ["no_velocity", "no_regions", "zero_velocity", "rotatingRegions",
                                     "rotationAxis", "motion", "slidingRadii", "loadTorque",
                                     "inertia", "frame"])
def test_translation_conflicts(machine, conflict):
    stage, make = machine
    region = make("Moving", "Region")
    motor = make("Motor", "Motor")
    if conflict != "no_velocity":
        motor.GetAttribute("motor:translationVelocity").Set((0. if conflict == "zero_velocity" else 1., 0., 0.))
    if conflict != "no_regions":
        motor.GetRelationship("motor:movingRegions").SetTargets([region.GetPath()])
    values = {"rotationAxis": (0., 0., 1.), "motion": "prescribed", "slidingRadii": (1., 1.), "inertia": 1.}
    if conflict in values:
        motor.GetAttribute("motor:" + conflict).Set(values[conflict])
    if conflict in ("rotatingRegions", "loadTorque"):
        motor.GetRelationship("motor:" + conflict).SetTargets([region.GetPath()])
    if conflict == "frame":
        frame = make("Frame", "FrameMotion", frame_angularVelocity=(0., 0., 1.))
        frame.GetRelationship("frame:regions").SetTargets([region.GetPath()])
    with pytest.raises(ValueError, match="(motor:|frame:angularVelocity)"):
        validate_laws(stage)


def test_motor_load_table_and_frame(machine):
    stage, make = machine
    region = make("Rotor", "Region")
    motor = make("Motor", "Motor", motor_motion="equation_of_motion", motor_inertia=1.,
                 motor_initialAngularVelocity=0., motor_rotationAxis=(0., 0., 1.))
    table = make("Load", "PropertyTable", table_independentQuantity="angular_speed",
                 table_independentUnit="rad/s", table_dependentUnit="N*m",
                 table_inputs=[0., 1.], table_values=[0., 1.])
    motor.GetRelationship("motor:loadTorque").SetTargets([table.GetPath()])
    motor.GetRelationship("motor:rotatingRegions").SetTargets([region.GetPath()])
    validate_laws(stage)
    table.GetAttribute("table:dependentUnit").Set("Pa")
    with pytest.raises(ValueError, match="motor:loadTorque"):
        validate_laws(stage)
    table.GetAttribute("table:dependentUnit").Set("N*m")
    frame = make("Frame", "FrameMotion", frame_angularVelocity=(0., 0., 1.))
    frame.GetRelationship("frame:regions").SetTargets([region.GetPath()])
    with pytest.raises(ValueError, match="frame:angularVelocity"):
        validate_laws(stage)


@pytest.mark.parametrize("rule", ["step_midpoint", "step_end", "step_mean"])
def test_circuit_source_time_rules(machine, rule):
    stage, make = machine
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.2.0")
    make("Voltage", "CircuitBranch", circuit_kind="voltage_source", circuit_sourceTimeEvaluation=rule)
    make("Current", "CircuitBranch", circuit_kind="current_source", circuit_sourceTimeEvaluation=rule)
    other = "step_end" if rule == "step_midpoint" else "step_midpoint"
    make("Custom", "CircuitBranch", circuit_kind="custom_source", circuit_sourceTimeEvaluation=other)
    require_known_names(stage)
    validate_laws(stage)
    version.Set("1.1.0")
    with pytest.raises(ValueError, match=r"circuit:sourceTimeEvaluation.*1\.2\.0"):
        require_known_names(stage)


@pytest.mark.parametrize("kind,rule,error", [
    *((kind, "step_end", "independent source") for kind in
      ("winding", "resistor", "inductor", "capacitor", "diode", "switch")),
    ("voltage_source", "unknown", "expected one of"),
    (None, "step_end", "CircuitBranchAPI"),
])
def test_circuit_source_time_rejections(machine, kind, rule, error):
    stage, make = machine
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    if kind is None:
        prim = stage.DefinePrim("/Model/Branch")
        prim.CreateAttribute("circuit:sourceTimeEvaluation", Sdf.ValueTypeNames.Token).Set(rule)
    else:
        make("Branch", "CircuitBranch", circuit_kind=kind, circuit_sourceTimeEvaluation=rule)
    with pytest.raises(ValueError, match=f"circuit:sourceTimeEvaluation.*{error}"):
        validate_laws(stage)


@pytest.mark.parametrize("motion,rule,error", [
    ("equation_of_motion", "start_torque_mean_speed", None),
    ("prescribed", "start_torque_mean_speed", "equation_of_motion"),
    (None, "start_torque_mean_speed", "equation_of_motion"),
    ("translation", "start_torque_mean_speed", "forbidden"),
    ("equation_of_motion", "unknown", "expected one of"),
])
def test_motor_motion_integration(machine, motion, rule, error):
    stage, make = machine
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    motor = make("Motor", "Motor", motor_motionIntegration=rule)
    if motion == "translation":
        region = make("Moving", "Region")
        motor.GetRelationship("motor:movingRegions").SetTargets([region.GetPath()])
        motor.GetAttribute("motor:translationVelocity").Set((1., 0., 0.))
    elif motion is not None:
        motor.GetAttribute("motor:motion").Set(motion)
    if motion == "equation_of_motion":
        motor.GetAttribute("motor:inertia").Set(1.)
        motor.GetAttribute("motor:initialAngularVelocity").Set(0.)
        motor.GetAttribute("motor:rotationAxis").Set((0., 0., 1.))
    if error:
        with pytest.raises(ValueError, match=f"motor:motionIntegration.*{error}"):
            validate_laws(stage)
    else:
        require_known_names(stage)
        validate_laws(stage)


def test_motor_motion_step():
    """Guards sector torque, static friction and mean-speed angle integration."""
    from radia_mcp.modelir.machine_laws import motor_motion_step

    dynamics = dict(inertia=2, load_inertia=1, sector_angle=pi, coulomb_friction=3)
    assert motor_motion_step(0, 1, 4.5, 0.5, **dynamics) == pytest.approx((1, 1.25))
    assert motor_motion_step(0, 1, 1, 0.5, **dynamics) == (0, 1)
    with pytest.raises(ValueError, match="sign change"):
        motor_motion_step(1, 0, -4.5, 0.5, **dynamics)


@pytest.mark.parametrize("groups,previous_flux,flux,series,voltage", [
    (1, 0.5, 1.25, 2, 15), (2, 1, 2.5, 2, 15), (1, 0.5, 1.25, 3, 18),
])
def test_winding_backward_euler_voltage(groups, previous_flux, flux, series, voltage):
    """Guards terminal linkage scaling and end-of-step resistive voltage."""
    from radia_mcp.modelir.machine_laws import winding_backward_euler_voltage

    # Four sectors with one drawn group give two series by two parallel groups.
    # Each series group contributes 3 V. The complete R and L add 8 V and 1 V.
    assert winding_backward_euler_voltage(
        previous_flux, flux, 2, 4, 0.25, 2, 0.125,
        drawn_group_count=groups, series_count=series, parallel_count=2,
    ) == pytest.approx(voltage)


@pytest.mark.parametrize("link", [None, "circuit:source", "circuit:voltage"])
def test_circuit_time_function_rejects_load_stage(machine, link):
    stage, make = machine
    branch = make("Branch", "CircuitBranch", circuit_kind="voltage_source", circuit_voltageAmplitude=1.)
    function = make("Function", "TimeFunction", function_abscissa="load_stage")
    if link:
        branch.GetAttribute("circuit:voltageAmplitude").Clear()
        source = make("Source", "Source")
        branch.GetRelationship(link).SetTargets([source.GetPath()])
        source.GetRelationship("source:timeFunction").SetTargets([function.GetPath()])
    else:
        branch.GetRelationship("circuit:timeFunction").SetTargets([function.GetPath()])
    with pytest.raises(ValueError, match="circuit:timeFunction.*load_stage"):
        validate_laws(stage)


def test_circuit_source_time_rejects_two_linked_laws(machine):
    stage, make = machine
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    branch = make("Branch", "CircuitBranch", circuit_kind="custom_source", circuit_sourceTimeEvaluation="step_end")
    branch.GetRelationship("circuit:source").SetTargets(["/Model/Source"])
    branch.GetRelationship("circuit:voltage").SetTargets(["/Model/Voltage"])
    with pytest.raises(ValueError, match="circuit:sourceTimeEvaluation.*both linked"):
        validate_laws(stage)


def test_rounded_full_period(machine):
    stage, make = machine
    make("Wave", "TimeFunction", function_kind="table", function_times=[0.1, 0.4],
         function_multipliers=[1., 1.], function_period=0.3)
    validate_laws(stage)
    record = dict(times=[0.1, 0.4], multipliers=[1., 1.], period=0.3)
    for time in (0.4 - 2**-54, 0.4, 0.4 + 2**-54):
        assert evaluate_time_function(time, **record) == 1.


@pytest.mark.parametrize("times,period", [([0., 1.], 1.), ([0.1, 0.4], 0.3)])
@pytest.mark.parametrize("interpolation,accepted", [("previous", True), ("linear", False)])
def test_full_period_ends_need_not_agree_for_held_values(machine, times, period, interpolation, accepted):
    stage, make = machine
    make("Wave", "TimeFunction", function_kind="table", function_times=times,
         function_multipliers=[1., 2.], function_period=period, function_interpolation=interpolation)
    if accepted:
        validate_laws(stage)
    else:
        with pytest.raises(ValueError, match="full-period endpoints must agree"):
            validate_laws(stage)


@pytest.mark.parametrize("version", [None, "1.0.0", "1.1.0", "1.2.0"])
def test_sampled_newmark_version_gate(machine, version):
    stage, make = machine
    version_attr = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    if version is None:
        stage.GetDefaultPrim().RemoveProperty("model:irVersion")
    else:
        version_attr.Set(version)
    study = make("Study", "Study", study_timeIntegrationScheme="newmark")
    study.GetAttribute("study:timeIntegrationScheme").Set("newmark", 1.)
    if version == "1.2.0":
        with pytest.raises(ValueError, match="requires a constant USD value"):
            validate_laws(stage)
    else:
        validate_laws(stage)


@pytest.mark.parametrize("relation", ["circuit:source", "circuit:voltage", "circuit:timeFunction"])
def test_circuit_source_time_rejects_multiple_targets(machine, relation):
    stage, make = machine
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    branch = make("Branch", "CircuitBranch", circuit_kind="voltage_source",
                  circuit_sourceTimeEvaluation="step_end")
    branch.GetRelationship(relation).SetTargets(["/Model/One", "/Model/Two"])
    with pytest.raises(ValueError, match=f"{relation} allows at most one target"):
        validate_laws(stage)


@pytest.mark.parametrize("relation", ["circuit:source", "circuit:voltage"])
def test_circuit_source_time_rejects_several_linked_time_laws(machine, relation):
    stage, make = machine
    source = make("Source", "Source")
    source.GetRelationship("source:timeFunction").SetTargets(["/Model/One", "/Model/Two"])
    branch = make("Branch", "CircuitBranch", circuit_kind="custom_source",
                  circuit_sourceTimeEvaluation="step_mean")
    branch.GetRelationship(relation).SetTargets([source.GetPath()])
    with pytest.raises(ValueError, match="several source:timeFunction targets"):
        validate_laws(stage)


@pytest.mark.parametrize("dt,counts,error", [
    (0, {}, "step length"), (-1, {}, "step length"),
    (float("inf"), {}, "step length"), (float("nan"), {}, "step length"),
    (1, {"series_count": 1.5}, "positive integers"),
    (1, {"parallel_count": float("nan")}, "positive integers"),
    (1, {"drawn_group_count": True}, "positive integers"),
])
def test_winding_backward_euler_voltage_rejects_invalid_step(dt, counts, error):
    from radia_mcp.modelir.machine_laws import winding_backward_euler_voltage

    with pytest.raises(ValueError, match=error):
        winding_backward_euler_voltage(0, 1, 0, 1, dt, 0, 0, **counts)


@pytest.mark.parametrize("copies,series,accepted", [
    ("whole", 1, True), ("whole", 4, False), ("sector", 4, True), ("sector", 2, False),
    ("sector_with_boundary", 2, False), ("periodic", 4, True), ("antiperiodic", 4, True),
    ("translation", 2, True), ("sector_translation", 2, True),
])
def test_winding_counts_follow_the_stated_copies(machine, copies, series, accepted):
    """Guards the product rule and its exception for an unknown number of copies."""
    stage, make = machine
    motor = make("Motor", "Motor")
    make("Coil", "Winding", winding_seriesCount=series, winding_parallelCount=1)
    motor.GetRelationship("motor:windings").SetTargets(["/Model/Coil"])
    if copies.startswith("sector"):
        motor.GetAttribute("motor:sectorAngle").Set(pi / 2)
    if copies.endswith("translation"):
        make("Mover", "Region")
        motor.GetRelationship("motor:movingRegions").SetTargets(["/Model/Mover"])
        motor.GetAttribute("motor:translationVelocity").Set((1., 0., 0.))
    elif copies not in ("whole", "sector"):
        kind = "periodic" if copies == "sector_with_boundary" else copies
        make("Side", "BoundaryCondition", boundary_kind=kind)
    if accepted:
        validate_laws(stage)
    else:
        with pytest.raises(ValueError, match="must match series times parallel"):
            validate_laws(stage)
