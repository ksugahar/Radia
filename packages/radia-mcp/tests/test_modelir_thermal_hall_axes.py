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
    with pytest.raises(ValueError, match="model z axis"):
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
    with pytest.raises(ValueError, match="thermostat"):
        validate_laws(stage)


def test_thermostat_reference():
    from radia_mcp.modelir.thermal_laws import next_state

    assert next_state("on", 321, 300, 320) == "off"
    assert next_state("off", 299, 300, 320) == "on"
    for sensor in (300, 310, 320):
        assert next_state("on", sensor, 300, 320) == "on"
        assert next_state("off", sensor, 300, 320) == "off"
