"""Guards: steady frame validation and laboratory momentum.
Assumes: two levels with parallel axes and geometry at its drawn position.
"""

from math import cos, radians, sin

import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas.
from radia_mcp.modelir.flow_laws import validate_flow_laws
from radia_mcp.modelir.rotating_frames import (
    frame_facet_is_tangential, rotating_frame_acceleration, rotating_frame_velocity,
)


def test_nested_frame_wall_and_facet():
    parent, child = (0, 0, radians(-6)), (0, 0, radians(30))
    center = (1, 0, 0)
    point = (3, 2, 0)
    velocity = rotating_frame_velocity(point, child, center, parent_rate=parent)
    assert velocity == pytest.approx(rotating_frame_velocity(
        point, (0, 0, radians(24)), (1.25, 0, 0)
    ))
    assert rotating_frame_velocity(point, (0, 0, radians(6)), center,
                                   parent_rate=parent) == pytest.approx((0, radians(-6), 0))
    assert frame_facet_is_tangential(velocity, velocity, (0, 1, 0))
    assert frame_facet_is_tangential((1, .1, 0), (0, 0, 0), (0, 1, 0))
    assert not frame_facet_is_tangential((1, .11, 0), (0, 0, 0), (0, 1, 0))


def test_rigid_rotation():
    rate = (0, 0, 2)
    velocity = rotating_frame_velocity((1, 2, 0), rate, (0, 0, 0))
    assert rotating_frame_acceleration(velocity, velocity, ((0, -2, 0), (2, 0, 0), (0, 0, 0)),
                                       rate) == (-4, -8, 0)


def test_lab_time_derivative_of_steady_nested_field():
    def rotate(x, y, angle):
        return cos(angle) * x - sin(angle) * y, sin(angle) * x + cos(angle) * y

    def drawn_velocity(x, y):
        return x*x + y, -2*x*y - x

    def laboratory_velocity(time):
        x, y = rotate(1, 2, -time * 3)
        return rotate(*drawn_velocity(x, y), time * 3) + (0,)

    h = 1e-6
    time_derivative = [(a - b) / (2*h) for a, b in zip(laboratory_velocity(h), laboratory_velocity(-h))]
    velocity = laboratory_velocity(0)
    grad = ((2, 1, 0), (-5, -2, 0), (0, 0, 0))
    advection = [sum(a*b for a, b in zip(row, velocity)) for row in grad]
    child, parent = (0, 0, 4), (0, 0, -1)
    frame = rotating_frame_velocity((1, 2, 0), child, (0, 0, 0), parent_rate=parent)
    assert rotating_frame_acceleration(velocity, frame, grad, child, parent_rate=parent) == pytest.approx(
        [dt + adv for dt, adv in zip(time_derivative, advection)], abs=1e-8
    )


@pytest.mark.parametrize("mode, error", [
    ("nested", None), ("legacy", None), ("missing_model", "motionModel"),
    ("third_level", "parent"), ("cycle", "parent"), ("skew", "parallel"),
    ("acceleration", "acceleration"), ("repeat_region", "only one"),
    ("other_field", "fluid"), ("no_origin", "rotationOrigin"),
    ("no_rate", "angularVelocity"), ("no_regions", "regions"), ("bad_model", "motionModel"),
])
def test_rotating_frame_usd(mode, error):
    stage = Usd.Stage.CreateInMemory()
    field = stage.DefinePrim("/Field")
    stage.SetDefaultPrim(field)
    field.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(
        "1.0.0" if mode == "legacy" else "1.1.0"
    )
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set("thermal" if mode == "other_field" else "fluid")
    frames = []
    for i in range(3 if mode == "third_level" else 2):
        region = stage.DefinePrim(f"/Field/R{i}")
        region.AddAppliedSchema("RegionAPI")
        frame = stage.DefinePrim(f"/Field/F{i}")
        frame.AddAppliedSchema("FrameMotionAPI")
        frame.GetRelationship("frame:field").SetTargets([field.GetPath()])
        if mode != "no_regions":
            target = "/Field/R0" if mode == "repeat_region" else region.GetPath()
            frame.GetRelationship("frame:regions").SetTargets([target])
        if mode != "no_rate":
            frame.GetAttribute("frame:angularVelocity").Set((1, 0, 0) if i and mode == "skew" else (0, 0, 1))
        if mode != "no_origin":
            frame.GetAttribute("frame:rotationOrigin").Set((i, 0, 0))
        if mode not in ("legacy", "missing_model"):
            frame.GetAttribute("frame:motionModel").Set("other" if mode == "bad_model" else "steady_rotating_frame")
            if i:
                frame.GetRelationship("frame:parentFrame").SetTargets([frames[-1].GetPath()])
        frames.append(frame)
    if mode == "acceleration":
        frames[0].GetAttribute("frame:acceleration").Set((0, 0, -1))
    if mode == "cycle":
        frames[0].GetRelationship("frame:parentFrame").SetTargets([frames[1].GetPath()])
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_flow_laws(reopened)
    else:
        validate_flow_laws(reopened)
