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
