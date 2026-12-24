"""Guards: optional ModelIR law validation and reference calculations.
Assumes: synthetic stages and SI units.
"""

import pytest

from test_modelir_optional_laws import _link, _node, _round_trip, _set, _stage
from radia_mcp.modelir.laws import cylindrical_material_axes, validate_laws


@pytest.mark.parametrize("name,value", [
    ("directionLaw", "unknown"), ("directionLaw", "uniform"),
    ("origin", None), ("axis", None), ("axis", (0, 0, 2)),
    ("xAxisComponents", None), ("xAxisComponents", (0, 0, 1)),
    ("zAxisComponents", None), ("zAxisComponents", (0, 0, 2)),
    ("xAxis", (1, 0, 0)), ("yAxis", (0, 1, 0)),
])
def test_cylindrical_frame_rejections(name, value):
    stage, frame, _ = _cylindrical_frame()
    _set(frame, "coordinateSystem:" + name, value)
    with pytest.raises(ValueError, match="coordinateSystem"):
        validate_laws(stage)


def _cylindrical_frame(version="1.1.0"):
    stage = _stage(version)
    frame = _node(stage, "Frame", "CoordinateSystem",
                  coordinateSystem_directionLaw="cylindrical_components",
                  coordinateSystem_origin=(0, 0, 0), coordinateSystem_axis=(0, 0, 1),
                  coordinateSystem_xAxisComponents=(-1, 0, 0),
                  coordinateSystem_zAxisComponents=(0, 0, 1))
    region = _node(stage, "Region", "Region")
    _link(region, "region:coordinateSystem", frame)
    return stage, frame, region


def test_cylindrical_frame():
    stage, frame, region = _cylindrical_frame()
    _round_trip(stage)
    _set(region, "region:generatedShape", "box")
    with pytest.raises(ValueError, match="constant frame"):
        validate_laws(stage)
    _set(region, "region:generatedShape", None)
    model = stage.GetDefaultPrim()
    model.ApplyAPI("ModelSpaceAPI")
    _set(model, "space:kind", "planar")
    _round_trip(stage)
    _set(frame, "coordinateSystem:axis", (1, 0, 0))
    with pytest.raises(ValueError, match="plane normal"):
        validate_laws(stage)
    _set(model, "space:kind", "axisymmetric")
    with pytest.raises(ValueError, match="axisymmetric"):
        validate_laws(stage)


def test_cylindrical_frame_legacy():
    stage, frame, _ = _cylindrical_frame("1.0.0")
    _set(frame, "coordinateSystem:axis", None)
    _round_trip(stage)


def test_cylindrical_reference():
    data = ((0, 0, 0), (0, 0, 1), (-1, 0, 0), (0, 0, 1))
    x, y, z = cylindrical_material_axes((1, 1, 5), *data)
    assert x == pytest.approx((-2**-0.5, -2**-0.5, 0))
    def conductivity(i, j):
        return 3 * x[i] * x[j] + y[i] * y[j] + z[i] * z[j]
    assert [conductivity(i, j) for i, j in ((0, 0), (0, 1), (1, 1), (2, 2))] == pytest.approx([2, 1, 2, 1])
    with pytest.raises(ValueError, match="on the cylindrical axis"):
        cylindrical_material_axes((0, 0, 5), *data)

def _thermal(stage):
    return _node(stage, "Heat", "Field", field_formulation="heat_transfer")


@pytest.mark.parametrize("name,value", [
    ("filmCoefficient", None), ("filmCoefficient", 0), ("filmExponent", None),
    ("filmExponent", -1), ("ambientTemperature", None), ("plateFactor", 1),
    ("characteristicLength", 1), ("heatTransferCoefficient", 1),
    ("convectionModel", "natural_plate"),
])
def test_power_law_validation(name, value):
    stage = _stage()
    wall = _node(stage, "Wall", "BoundaryCondition", boundary_kind="convection",
                 boundary_convectionModel="power_law_film", boundary_filmCoefficient=2,
                 boundary_filmExponent=0.25, boundary_ambientTemperature=300)
    _link(wall, "boundary:field", _thermal(stage))
    _round_trip(stage)
    _set(wall, "boundary:" + name, value)
    with pytest.raises(ValueError, match="boundary:"):
        validate_laws(stage)
    _set(stage.GetDefaultPrim(), "model:irVersion", "1.0.0")
    _round_trip(stage)


def test_thermal_reference():
    from radia_mcp.modelir.thermal_laws import evaluate_surface_emissivity, power_law_film_flux

    assert power_law_film_flux(316, 300, 2, 0.25) == 64
    assert power_law_film_flux(284, 300, 2, 0.25) == -64
    assert evaluate_surface_emissivity(350, [300, 400], [0.8, 0.6]) == pytest.approx(0.7)
    with pytest.raises(ValueError, match="outside"):
        evaluate_surface_emissivity(450, [300, 400], [0.8, 0.6])


@pytest.mark.parametrize("name,value", [
    ("independentQuantity", "pressure"), ("independentUnit", "Pa"),
    ("dependentUnit", "K"), ("temperatureMeaning", "ambient"),
    ("inputs", [400, 300]), ("values", [1.1, 0.6]), ("values", [-0.1, 0.6]),
    ("values", [0.6]),
])
def test_emissivity_validation(name, value):
    stage = _stage()
    wall = _node(stage, "Wall", "BoundaryCondition", boundary_kind="surface_radiation")
    _link(wall, "boundary:field", _thermal(stage))
    table = _node(stage, "Table", "PropertyTable", table_independentQuantity="temperature",
                  table_independentUnit="K", table_dependentUnit="1",
                  table_temperatureMeaning="surface", table_inputs=[300, 400], table_values=[0.8, 0.6])
    _link(wall, "boundary:surfaceEmissivityTable", table)
    _round_trip(stage)
    _set(table, "table:" + name, value)
    with pytest.raises(ValueError, match="table:"):
        validate_laws(stage)
    _set(wall, "boundary:surfaceEmissivity", 0.5)
    with pytest.raises(ValueError, match="incompatible"):
        validate_laws(stage)


@pytest.mark.parametrize("name,value", [
    ("thermostatStatistic", None), ("thermostatStatistic", "mean"),
    ("thermostatLowerTemperature", 0), ("thermostatUpperTemperature", 300),
    ("thermostatInitialState", None), ("thermostatEvaluation", "other"),
    ("thermostatEvaluation", None),
    ("volumetricHeating", None),
])
def test_thermostat_validation(name, value):
    stage = _stage()
    field = _thermal(stage)
    region = _node(stage, "Sensor", "Region")
    _link(field, "field:regions", region)
    study = _node(stage, "Study", "Study", study_kind="transient")
    source = _node(stage, "Source", "DistributedSource", distributedSource_volumetricHeating=100,
                   distributedSource_thermostatStatistic="maximum",
                   distributedSource_thermostatLowerTemperature=300,
                   distributedSource_thermostatUpperTemperature=320,
                   distributedSource_thermostatInitialState="on",
                   distributedSource_thermostatEvaluation="previous_step")
    assert source.ApplyAPI("SourceAPI")
    _link(source, "source:field", field)
    _link(source, "distributedSource:thermostatRegions", region)
    _round_trip(stage)
    _set(study, "study:kind", "stationary")
    with pytest.raises(ValueError, match="transient studies"):
        validate_laws(stage)
    _set(study, "study:kind", "transient")
    _set(source, "distributedSource:" + name, value)
    if name == "thermostatEvaluation" and value is None:
        _round_trip(stage)
        validate_laws(stage)
        return
    with pytest.raises(ValueError, match="thermostat"):
        validate_laws(stage)


def test_thermostat_reference():
    from radia_mcp.modelir.thermal_laws import next_state

    assert next_state("on", 321, 300, 320) == "off"
    assert next_state("off", 299, 300, 320) == "on"
    for sensor in (300, 310, 320):
        assert next_state("on", sensor, 300, 320) == "on"
        assert next_state("off", sensor, 300, 320) == "off"

def test_hall_reference():
    from radia_mcp.modelir.electric_laws import hall_current_density, hall_electric_field, plating_growth_rate

    flux = (0, 0, 0.5)
    current = (10, 0, 0)
    electric = hall_electric_field(1e-3, 2e-4, flux, current)
    assert electric == pytest.approx((0.01, 0.001, 0))
    assert hall_current_density(1e-3, 2e-4, flux, electric) == pytest.approx(current)
    flux, current = (-0.2, 0.3, 0.5), (10, 4, -3)
    electric = hall_electric_field(1e-3, -2e-4, flux, current)
    assert hall_current_density(1e-3, -2e-4, flux, electric) == pytest.approx(current)
    assert plating_growth_rate(1e-7, 1e4, 0.9, 100) == pytest.approx(9e-10)


def test_hall_metadata():
    stage = _stage()
    field = _node(stage, "Current", "Field", field_formulation="electric_currents",
                  field_hallMagneticFluxDensity=(0, 0, 0.5))
    _round_trip(stage)
    material = _node(stage, "Material", "Material", material_hallCoefficient=-2e-4)
    _set(field, "field:hallMagneticFluxDensity", None)
    _round_trip(stage)
    _set(material, "material:hallCoefficient", float("inf"))
    with pytest.raises(ValueError, match="hallCoefficient"):
        validate_laws(stage)
    _set(material, "material:hallCoefficient", 2e-4)
    _set(field, "field:hallMagneticFluxDensity", (0, 0, 0.5))
    model = stage.GetDefaultPrim()
    assert model.ApplyAPI("ModelSpaceAPI")
    _set(model, "space:kind", "planar")
    _round_trip(stage)
    _set(field, "field:hallMagneticFluxDensity", (1, 0, 0))
    with pytest.raises(ValueError, match="plane normal"):
        validate_laws(stage)
    _set(model, "space:kind", "axisymmetric")
    with pytest.raises(ValueError, match="axisymmetric"):
        validate_laws(stage)
    _set(field, "field:formulation", "elastic")
    with pytest.raises(ValueError, match="electric currents"):
        validate_laws(stage)
    _set(model, "model:irVersion", "1.0.0")
    _round_trip(stage)


@pytest.mark.parametrize("name,value", [
    ("electrochemicalEquivalent", None), ("electrochemicalEquivalent", 0),
    ("depositDensity", None), ("depositDensity", 0), ("currentEfficiency", None),
    ("currentEfficiency", 0), ("currentEfficiency", 1.01),
])
def test_plating_validation(name, value):
    stage = _stage()
    field = _node(stage, "Current", "Field", field_formulation="electric_currents")
    face = stage.DefinePrim("/Model/Face")
    wall = _node(stage, "Electrode", "BoundaryCondition", boundary_kind="electrode_kinetics",
                 boundary_electrodeKineticsLaw="linear_cathodic",
                 boundary_electrodeEquilibriumPotential=0, boundary_electrodeOverpotentialOffset=0,
                 boundary_electrodeArealResistance=1, boundary_electricPotential=-1,
                 boundary_electrochemicalEquivalent=1e-7, boundary_depositDensity=1e4,
                 boundary_currentEfficiency=0.9)
    _link(wall, "boundary:field", field)
    _link(wall, "boundary:supports", face)
    _round_trip(stage)
    _set(wall, "boundary:" + name, value)
    with pytest.raises(ValueError, match=name):
        validate_laws(stage)

@pytest.mark.parametrize("activation", [["released", "active"], ["active"], []])
def test_frame_schedule(activation):
    stage = _stage()
    frame = _node(stage, "Frame", "FrameMotion", frame_acceleration=(0, 0, -9.8),
                  frame_stageActivation=["active", "zero"])
    field = _node(stage, "Solid", "Field", field_formulation="elastic")
    _link(frame, "frame:field", field)
    study = _node(stage, "Study", "Study", study_loadStepCount=2)
    _round_trip(stage)
    _set(frame, "frame:stageActivation", activation)
    with pytest.raises(ValueError, match="frame:stageActivation"):
        validate_laws(stage)
    _set(frame, "frame:stageActivation", ["active", "zero"])
    _set(field, "field:formulation", "electric_currents")
    with pytest.raises(ValueError, match="frame:field"):
        validate_laws(stage)
    _set(field, "field:formulation", "elastic")
    _set(study, "study:loadStepCount", 3)
    with pytest.raises(ValueError, match="loadStepCount"):
        validate_laws(stage)
    _set(stage.GetDefaultPrim(), "model:irVersion", "1.0.0")
    _round_trip(stage)


def test_staged_force_reference():
    from radia_mcp.modelir.stage_laws import staged_body_force_density

    assert staged_body_force_density(10, (0, 0, -2), ["active", "zero"], 1, 0.25) == (0, 0, -5)
    centrifugal_acceleration = 4**2 * 2
    assert staged_body_force_density(
        10, (centrifugal_acceleration, 0, 0), ["active", "zero"], 2, 0.75
    ) == (80, 0, 0)


@pytest.mark.parametrize("name,value", [
    ("generatedCylinderStart", None), ("generatedCylinderEnd", None),
    ("generatedCylinderEnd", (0, 0, 0)), ("generatedCylinderEnd", (0, 0, float("inf"))),
    ("generatedRadius", None), ("generatedRadius", 0),
    ("generatedCenter", (0, 0, 0)), ("generatedBoundsMin", (-1, -1, -1)),
    ("generatedBoundsMax", (1, 1, 1)), ("generatedScaleRule", "centred_cube"),
    ("generatedAxis", (1, 0, 0)), ("generatedShape", "sphere"),
])
def test_cylinder_validation(name, value):
    from radia_mcp.modelir.exterior import validate_region_extent

    stage = _stage()
    region = _node(stage, "Cylinder", "Region", region_generatedShape="cylinder",
                   region_generatedCylinderStart=(0, 0, 0), region_generatedCylinderEnd=(0, 0, 2),
                   region_generatedRadius=1)
    _round_trip(stage)
    assert validate_region_extent(region) == ((0, 0, 0), (0, 0, 2), 1)
    with pytest.raises(ValueError, match="three-dimensional"):
        validate_region_extent(region, geometry="planar")
    model = stage.GetDefaultPrim()
    assert model.ApplyAPI("ModelSpaceAPI")
    _set(model, "space:kind", "axisymmetric")
    with pytest.raises(ValueError, match="three-dimensional"):
        validate_laws(stage)
    _set(model, "space:kind", "three_dimensional")
    _set(region, "region:" + name, value)
    with pytest.raises(ValueError, match="region:generated"):
        validate_laws(stage)

def test_cylindrical_frame_relationships():
    from pxr import Sdf

    stage, frame, region = _cylindrical_frame()
    other = stage.DefinePrim("/Model/Other")
    relationship = other.CreateRelationship("constantFrame")
    relationship.SetTargets([frame.GetPath()])
    with pytest.raises(ValueError, match="constant coordinate frame"):
        validate_laws(stage)
    relationship.ClearTargets(True)
    _link(region, "region:coordinateSystem", frame, other)
    with pytest.raises(ValueError, match="one coordinate frame"):
        validate_laws(stage)
    region.GetRelationship("region:coordinateSystem").ClearTargets(True)
    frame.RemoveAPI("CoordinateSystemAPI")
    frame.CreateAttribute("coordinateSystem:directionLaw", Sdf.ValueTypeNames.Token).Set("cylindrical_components")
    with pytest.raises(ValueError, match="CoordinateSystemAPI"):
        validate_laws(stage)


def test_thermal_relationship_rejections():
    stage = _stage()
    field = _thermal(stage)
    wall = _node(stage, "Wall", "BoundaryCondition", boundary_kind="convection",
                 boundary_convectionModel="power_law_film", boundary_filmCoefficient=2,
                 boundary_filmExponent=0.25, boundary_ambientTemperature=300)
    _link(wall, "boundary:field", field)
    wrong = stage.DefinePrim("/Model/Wrong")
    _link(wall, "boundary:heatTransferCoefficientTable", wrong)
    with pytest.raises(ValueError, match="convectionModel"):
        validate_laws(stage)
    wall.GetRelationship("boundary:heatTransferCoefficientTable").ClearTargets(True)
    _link(wall, "boundary:surfaceEmissivityTable", wrong)
    with pytest.raises(ValueError, match="PropertyTableAPI"):
        validate_laws(stage)
    _link(wall, "boundary:surfaceEmissivityTable")
    with pytest.raises(ValueError, match="PropertyTableAPI"):
        validate_laws(stage)


def test_plating_requires_electrode_kinetics():
    stage = _stage()
    _node(stage, "Wall", "BoundaryCondition", boundary_kind="free", boundary_currentEfficiency=1)
    with pytest.raises(ValueError, match="electrode_kinetics"):
        validate_laws(stage)


def test_new_words_outside_their_boundary_kind_or_load():
    """Guards: film power laws, emissivity tables and frame stages are never silently ignored."""
    stage = _stage()
    field = _thermal(stage)
    film = _node(stage, "Film", "BoundaryCondition", boundary_kind="prescribed_temperature",
                 boundary_convectionModel="power_law_film", boundary_filmCoefficient=2,
                 boundary_filmExponent=0.25, boundary_ambientTemperature=300)
    _link(film, "boundary:field", field)
    with pytest.raises(ValueError, match="requires boundary:kind convection"):
        validate_laws(stage)
    _set(film, "boundary:kind", "convection")
    table = _node(stage, "Table", "PropertyTable", table_independentQuantity="temperature",
                  table_independentUnit="K", table_dependentUnit="1",
                  table_temperatureMeaning="surface", table_inputs=[300, 400], table_values=[0.8, 0.6])
    _link(film, "boundary:surfaceEmissivityTable", table)
    _round_trip(stage)
    wall = _node(stage, "Wall", "BoundaryCondition", boundary_kind="no_flux")
    _link(wall, "boundary:field", field)
    _link(wall, "boundary:surfaceEmissivityTable", table)
    with pytest.raises(ValueError, match="surface_radiation or convection"):
        validate_laws(stage)
    _set(wall, "boundary:kind", "surface_radiation")
    solid = _node(stage, "Solid", "Field", field_formulation="elastic")
    study = _node(stage, "Load", "Study", study_kind="stationary", study_loadStepCount=2)
    _link(study, "study:fields", solid)
    frame = _node(stage, "Frame", "FrameMotion", frame_stageActivation=["active", "zero"])
    _link(frame, "frame:field", solid)
    with pytest.raises(ValueError, match="acceleration or angular velocity"):
        validate_laws(stage)
    _set(frame, "frame:angularVelocity", (0, 0, 10))
    _round_trip(stage)


def _nodal_frame(version="1.1.0", columns="z", interpolation="nodal_tensor"):
    stage = _stage(version)
    frame = _node(stage, "Frame", "CoordinateSystem",
                  coordinateSystem_directionLaw="nodal_axes",
                  coordinateSystem_axisValues="axes.h5",
                  coordinateSystem_axisValuesSha256="a" * 64,
                  coordinateSystem_axisValuesMeshSha256="b" * 64,
                  coordinateSystem_axisColumns=columns,
                  coordinateSystem_axisInterpolation=interpolation)
    region = _node(stage, "Region", "Region")
    _link(region, "region:coordinateSystem", frame)
    return stage, frame, region


@pytest.mark.parametrize("columns", ["z", "z_x"])
@pytest.mark.parametrize("interpolation", ["nodal_tensor", "element_mean"])
def test_nodal_axes_schema(columns, interpolation):
    stage, _, _ = _nodal_frame(columns=columns, interpolation=interpolation)
    _round_trip(stage)


@pytest.mark.parametrize("word,value", [
    ("axisValues", None), ("axisValuesSha256", "A" * 64), ("axisValuesMeshSha256", "b"),
    ("axisColumns", None), ("axisColumns", "x"), ("axisInterpolation", None),
    ("axisInterpolation", "linear"), ("origin", (0, 0, 0)), ("axis", (0, 0, 1)),
    ("xAxis", (1, 0, 0)), ("yAxis", (0, 1, 0)), ("xAxisComponents", (1, 0, 0)),
    ("zAxisComponents", (0, 0, 1)), ("directionLaw", "uniform"),
    ("directionLaw", "cylindrical_components"),
])
def test_nodal_axes_invalid_words(word, value):
    stage, frame, _ = _nodal_frame()
    _set(frame, "coordinateSystem:" + word, value)
    with pytest.raises(ValueError, match="coordinateSystem"):
        validate_laws(stage)


@pytest.mark.parametrize("kind", ["planar", "axisymmetric"])
def test_nodal_axes_three_dimensional_only(kind):
    stage, _, _ = _nodal_frame()
    model = stage.GetDefaultPrim()
    model.ApplyAPI("ModelSpaceAPI")
    _set(model, "space:kind", kind)
    with pytest.raises(ValueError, match="three-dimensional"):
        validate_laws(stage)


def test_nodal_axes_legacy():
    stage, frame, _ = _nodal_frame(version="1.0.0")
    _set(frame, "coordinateSystem:axisInterpolation", None)
    _round_trip(stage)


def test_nodal_axes_calculations():
    from radia_mcp.modelir.laws import element_mean_axes, interpolate_nodal_tensor

    rows = [(0, 0, 1, 1, 0, 0), (1, 0, 0, 0, 0, -1)]
    x, y, z = element_mean_axes(rows)
    assert x == pytest.approx((2**-0.5, 0, -2**-0.5))
    assert y == pytest.approx((0, 1, 0))
    assert z == pytest.approx((2**-0.5, 0, 2**-0.5))
    tensor = ((1, 0, 0), (0, 1, 0), (0, 0, 3))
    for inputs, weights, expected in [
        (rows, (0.5, 0.5), ((2, 0, 0), (0, 1, 0), (0, 0, 2))),
        ([(*z, *x)], (1,), ((2, 0, 1), (0, 1, 0), (1, 0, 2))),
        ([(0, 0, 1), (0, 0, -1)], (0.5, 0.5), tensor),
    ]:
        for actual, target in zip(interpolate_nodal_tensor(inputs, weights, tensor), expected):
            assert actual == pytest.approx(target)
    first = interpolate_nodal_tensor([(0, 0, 1, 1, 0, 0)], (1,), tensor)
    second = interpolate_nodal_tensor([(0, 0, 1, 0, 1, 0)], (1,), tensor)
    assert first == second
    with pytest.raises(ValueError, match="degenerate"):
        element_mean_axes([(0, 0, 1), (0, 0, -1)])
    _, _, z = element_mean_axes([(0, 0, 1)] * 4 + [(1, 0, 0)] * 6)
    assert z == pytest.approx((0.8320502943, 0, 0.5547001962))


@pytest.mark.parametrize("columns,row", [("z", (0., 0., 1.)), ("z_x", (0., 0., 1., 1., 0., 0.))])
def test_nodal_axis_reader(tmp_path, columns, row):
    from hashlib import sha256

    h5py = pytest.importorskip("h5py")
    from radia_mcp.modelir.laws import read_nodal_axes

    path = tmp_path / "axes.h5"
    with h5py.File(path, "w") as f:
        f.create_dataset("index", data=[4, 2], dtype="int64")
        f.create_dataset("values", data=[row, row], dtype="float64")
    digest = sha256(path.read_bytes()).hexdigest()
    assert read_nodal_axes(path, digest, [2, 4], columns).tolist() == [list(row)] * 2
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        read_nodal_axes(path, "0" * 64, [2, 4], columns)
    with pytest.raises(ValueError, match="coverage"):
        read_nodal_axes(path, digest, [4], columns)
    with h5py.File(path, "r+") as f:
        f["values"][0, 2] = 0.9
    with pytest.raises(ValueError, match="unit length"):
        read_nodal_axes(path, sha256(path.read_bytes()).hexdigest(), [2, 4], columns)


@pytest.mark.parametrize("epsilon", [0.0, 1e-7])
def test_nodal_axis_reader_rejects_parallel_rows(tmp_path, epsilon):
    from hashlib import sha256
    from math import sqrt

    h5py = pytest.importorskip("h5py")
    from radia_mcp.modelir.laws import read_nodal_axes

    path = tmp_path / "axes.h5"
    with h5py.File(path, "w") as f:
        f.create_dataset("index", data=[0], dtype="int64")
        f.create_dataset("values", data=[(0, 0, 1, epsilon, 0, sqrt(1 - epsilon**2))],
                         dtype="float64")
    with pytest.raises(ValueError, match="parallel"):
        read_nodal_axes(path, sha256(path.read_bytes()).hexdigest(), [0], "z_x")


@pytest.mark.parametrize("on_support", [False, True])
def test_nodal_axes_mesh_identity(on_support):
    stage, _, region = _nodal_frame()
    binding = _node(stage, "Support", "SupportDescriptor") if on_support else region
    if on_support:
        _link(region, "region:supports", binding)
    binding.ApplyAPI("GeometryBindingAPI")
    _set(binding, "geometry:meshAsset", "mesh.vol")
    _set(binding, "geometry:meshSha256", "b" * 64)
    validate_laws(stage)
    _set(binding, "geometry:meshSha256", "c" * 64)
    with pytest.raises(ValueError, match="axisValuesMeshSha256"):
        validate_laws(stage)


def test_nodal_axes_rejects_nonmaterial_use():
    stage, frame, _ = _nodal_frame()
    frame.CreateRelationship("test:frame").SetTargets([frame.GetPath()])
    with pytest.raises(ValueError, match="constant coordinate frame"):
        validate_laws(stage)


@pytest.mark.parametrize("check", ["material axis", "Hall flux", "incident wave"])
@pytest.mark.parametrize("normal", [None, (0, -2, 0)])
def test_planar_checks_follow_the_plane_normal(check, normal):
    """Guards: planar checks that assume model z is the plane normal."""
    along, across = ((0, 0, 1), (0, -1, 0)) if normal is None else ((0, -1, 0), (0, 0, 1))
    if check == "material axis":
        stage, prim, _ = _cylindrical_frame()
        name, accepted, refused = "coordinateSystem:axis", along, across
    elif check == "Hall flux":
        stage = _stage()
        prim = _node(stage, "Field", "Field", field_formulation="electric_currents")
        name, accepted, refused = "field:hallMagneticFluxDensity", along, across
    else:
        stage = _stage()
        field = _node(stage, "Field", "Field", field_formulation="acoustic")
        _node(stage, "Study", "Study", study_kind="frequency", study_phasorAmplitude="peak")
        prim = _node(stage, "Wave", "IncidentWave", incidentWave_kind="plane",
                     incidentWave_pressureAmplitude=2, incidentWave_phase=0,
                     incidentWave_phaseOrigin=(0, 0, 0))
        _link(prim, "incidentWave:field", field)
        name, accepted, refused = "incidentWave:direction", across, along
    model = stage.GetDefaultPrim()
    model.ApplyAPI("ModelSpaceAPI")
    _set(model, "space:kind", "planar")
    if normal is not None:
        _set(model, "space:planeNormal", normal)
    _set(prim, name, accepted)
    _round_trip(stage)
    _set(prim, name, refused)
    with pytest.raises(ValueError, match="plane"):
        validate_laws(stage)
