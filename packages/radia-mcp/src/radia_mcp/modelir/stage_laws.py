"""ModelIR structural load-stage descriptions and load ramps."""

from itertools import pairwise
from math import isfinite

from .laws import _STRUCTURAL, _fail, _attribute_number, _prim, _require_fields, _targets, _token, _value


_ACTIVATIONS = ("active", "zero", "released")
_DISPLACEMENTS = ("fixed_displacement", "prescribed_normal_displacement",
                  "prescribed_rotation", "remote_displacement", "uniform_displacement")


def stage_load_factor(activation, stage, fraction):
    """Return the load multiplier in a one-based stage at fraction in [0, 1]."""
    if (type(stage) is not int or stage < 1 or not isfinite(fraction)
            or not 0 <= fraction <= 1):
        raise ValueError("expected a positive stage and a fraction in [0, 1]")
    if activation is None:
        return fraction if stage == 1 else 1.0
    if stage > len(activation) or any(value not in _ACTIVATIONS for value in activation):
        raise ValueError("expected one valid activation per stage")
    previous = float(stage > 1 and activation[stage - 2] == "active")
    current = activation[stage - 1]
    if current == "released":
        return 0.0 if fraction > 0 else previous
    end = float(current == "active")
    return previous + (end - previous) * fraction


def staged_body_force_density(density, acceleration, activation, stage, fraction):
    """Scale the force density from a model-axis acceleration, including centrifugal acceleration."""
    if activation is not None and any(value not in ("active", "zero") for value in activation):
        raise ValueError("frame stages require active or zero")
    scale = stage_load_factor(activation, stage, fraction)
    return tuple(density * component * scale for component in acceleration)


def _validate_frame_stages(stage, frame, studies, activation):
    name = "frame:stageActivation"
    if not frame.HasAPI("FrameMotionAPI"):
        _fail(frame, name, "requires FrameMotionAPI")
    if all(_value(frame, "frame:" + load) is None for load in ("acceleration", "angularVelocity")):
        _fail(frame, name, "requires an acceleration or angular velocity to stage")
    fields = _require_fields(stage, frame, "frame:field", _STRUCTURAL)
    if not activation or any(value not in ("active", "zero") for value in activation):
        _fail(frame, name, "expected active or zero per stage")
    for field in fields:
        applicable = [study for study in studies if _structural_fields(study, [field])]
        if not applicable or any(_value(study, "study:loadStepCount") != len(activation)
                                 for study in applicable):
            _fail(frame, name, "length must match loadStepCount in every applicable structural study")


def _studies_for_boundary(studies, boundary):
    fields = set(_targets(boundary, "boundary:field"))
    return [study for study in studies if fields and
            (not _targets(study, "study:fields") or fields.intersection(_targets(study, "study:fields")))]


def _validate_stage_activation(stage, boundary, applicable, activation):
    name = "boundary:stageActivation"
    _require_fields(stage, boundary, "boundary:field", _STRUCTURAL)
    if _targets(boundary, "boundary:timeFunction"):
        _fail(boundary, name, "incompatible with boundary:timeFunction")
    if not activation or any(value not in _ACTIVATIONS for value in activation):
        _fail(boundary, name, "expected active, zero or released per stage")
    if not applicable or any(_value(study, "study:loadStepCount") != len(activation)
                             for study in applicable):
        _fail(boundary, name, "length must match loadStepCount in every applicable study")
    if (_value(boundary, "boundary:kind") in _DISPLACEMENTS
            and any(a == "released" and b != "released" for a, b in pairwise(activation))):
        _fail(boundary, name, "a released displacement cannot be imposed again")


def _structural_fields(study, fields):
    selected = _targets(study, "study:fields")
    return [field for field in fields if not selected or field.GetPath() in selected]


def _validate_region_stages(prims, studies):
    fields = [prim for prim in prims if _value(prim, "field:formulation") in _STRUCTURAL]
    applicable = {study: _structural_fields(study, fields) for study in studies}
    for study in studies:
        method_name = "study:inactiveRegionMethod"
        factor_name = "study:inactiveStiffnessFactor"
        method = _value(study, method_name)
        if method is not None:
            _token(study, method_name, ("excluded", "soft_material"))
            if not applicable[study]:
                _fail(study, method_name, "requires a structural field")
        if method == "soft_material":
            if _attribute_number(study, factor_name, positive=True) >= 1:
                _fail(study, factor_name, "must be less than one")
        elif _value(study, factor_name) is not None:
            _fail(study, factor_name, "requires soft_material")
    for region in prims:
        active = _value(region, "region:stageActive")
        if active is None:
            continue
        counts = [_value(study, "study:loadStepCount") for study, selected in applicable.items()
                  if any(not (targets := _targets(field, "field:regions")) or region.GetPath() in targets
                         for field in selected)]
        if not active or not counts or any(count != len(active) for count in counts):
            _fail(region, "region:stageActive", "length must match loadStepCount in every applicable structural study")


def validate_stage_laws(stage):
    """Check stage schedules and their use by boundaries."""
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    _validate_region_stages(prims, studies)
    for study in studies:
        times = _value(study, "study:loadStepTimes")
        if times is None:
            continue
        count = _attribute_number(study, "study:loadStepCount", positive=True)
        if (len(times) != count or not times or times[0] <= 0
                or not all(map(isfinite, times)) or any(a >= b for a, b in pairwise(times))):
            _fail(study, "study:loadStepTimes", "requires one positive increasing end time per stage")
    for boundary in prims:
        frame_activation = _value(boundary, "frame:stageActivation")
        if frame_activation is not None:
            _validate_frame_stages(stage, boundary, studies, frame_activation)
        activation = _value(boundary, "boundary:stageActivation")
        if activation is not None:
            _validate_stage_activation(stage, boundary, _studies_for_boundary(studies, boundary), activation)
        for path in _targets(boundary, "boundary:timeFunction"):
            function = _prim(stage, path)
            if _value(function, "function:abscissa") != "load_stage":
                continue
            name = "boundary:timeFunction"
            if not function.HasAPI("TimeFunctionAPI"):
                _fail(boundary, name, "load_stage requires a TimeFunctionAPI target")
            applicable = _studies_for_boundary(studies, boundary)
            counts = [_value(study, "study:loadStepCount") for study in applicable]
            if not any(count is not None and count > 0 for count in counts):
                _fail(boundary, name, "load_stage requires an applicable study with loadStepCount")
            if _value(function, "function:extrapolation") is None:
                last = _value(function, "function:times")[-1]
                if any(count is not None and last < count for count in counts):
                    _fail(boundary, name, "last stage position must reach loadStepCount")
