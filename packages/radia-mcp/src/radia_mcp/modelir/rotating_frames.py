"""Steady rotating frames with velocities expressed in laboratory axes."""

from .registration import require_schema_registration

from math import hypot

from .flow_laws import _FLUID, _region_materials
from .laws import _cross, _fail, _prim, _require_fields, _targets, _token, _value, _vector


def rotating_frame_velocity(point, rate, origin, *, parent_rate=(0, 0, 0), parent_origin=(0, 0, 0)):
    """Evaluate the drawn frame's laboratory velocity, including its parent."""
    own = _cross(rate, tuple(x - c for x, c in zip(point, origin, strict=True)))
    parent = _cross(parent_rate, tuple(x - r for x, r in zip(point, parent_origin, strict=True)))
    return tuple(v + w for v, w in zip(own, parent, strict=True))


def rotating_frame_acceleration(velocity, frame_velocity, gradient, rate, *, parent_rate=(0, 0, 0)):
    """Evaluate steady transport and rotation terms per unit density."""
    relative = tuple(u - v for u, v in zip(velocity, frame_velocity, strict=True))
    total_rate = tuple(w + W for w, W in zip(rate, parent_rate, strict=True))
    return tuple(sum(a * b for a, b in zip(row, relative, strict=True)) + rotation
                 for row, rotation in zip(gradient, _cross(total_rate, velocity), strict=True))


def frame_facet_is_tangential(first, second, normal):
    """Apply the facet condition using frame velocities at its centroid."""
    difference = tuple(a - b for a, b in zip(first, second, strict=True))
    return abs(sum(d * n for d, n in zip(difference, normal, strict=True))) <= 0.1 * hypot(*difference)


def validate_rotating_frames(stage, prims):
    require_schema_registration()
    model, angular, origin = "frame:motionModel", "frame:angularVelocity", "frame:rotationOrigin"
    field_name, regions, parent = "frame:field", "frame:regions", "frame:parentFrame"
    occupied = set()
    for frame in prims:
        if not frame.HasAPI("FrameMotionAPI"):
            continue
        paths = _targets(frame, field_name)
        if _value(frame, model) is None:
            if _targets(frame, parent):
                _fail(frame, parent, f"requires {model}")
            if _value(frame, angular) is not None and any(
                _value(_prim(stage, path), "field:formulation") in _FLUID for path in paths
            ):
                _fail(frame, angular, f"requires {model} on fluid fields")
            continue
        _token(frame, model, ("steady_rotating_frame",))
        fields = _require_fields(stage, frame, field_name, _FLUID)
        if len(fields) != 1:
            _fail(frame, field_name, "requires exactly one fluid field")
        if _value(frame, "frame:acceleration") is not None:
            _fail(frame, model, "incompatible with frame:acceleration")
        rate = _value(frame, angular)
        if not _vector(rate) or hypot(*rate) == 0:
            _fail(frame, angular, "requires a finite nonzero angular velocity")
        if not _vector(_value(frame, origin)):
            _fail(frame, origin, "requires a finite rotation origin")
        field_regions = {region.GetPath() for region, _ in _region_materials(stage, fields[0], prims)}
        own_regions = set(_targets(frame, regions))
        if not own_regions or not own_regions <= field_regions:
            _fail(frame, regions, "requires regions of the linked fluid field")
        if own_regions & occupied:
            _fail(frame, regions, "a region can belong to only one steady rotating frame")
        occupied.update(own_regions)
        parents = _targets(frame, parent)
        if not parents:
            continue
        owner = _prim(stage, parents[0])
        if (len(parents) != 1 or not owner or not owner.HasAPI("FrameMotionAPI")
                or _value(owner, model) != "steady_rotating_frame"
                or _targets(owner, field_name) != paths or _targets(owner, parent)):
            _fail(frame, parent, "requires one parent of the same field with no parent of its own")
        parent_rate = _value(owner, angular)
        if _vector(parent_rate) and hypot(*parent_rate):
            unit = tuple(w / hypot(*rate) for w in rate)
            parent_unit = tuple(w / hypot(*parent_rate) for w in parent_rate)
            if hypot(*_cross(unit, parent_unit)) > 1e-12:
                _fail(frame, parent, "requires parallel angular velocity axes")
