"""ModelIR structural load-stage descriptions and load ramps."""

from math import isfinite

from .laws import _STRUCTURAL, _fail, _attribute_number, _prim, _require_fields, _targets, _value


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
            and any(a == "released" and b != "released" for a, b in zip(activation, activation[1:]))):
        _fail(boundary, name, "a released displacement cannot be imposed again")


def validate_stage_laws(stage):
    """Check stage schedules and their use by boundaries."""
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    for study in studies:
        times = _value(study, "study:loadStepTimes")
        if times is None:
            continue
        count = _attribute_number(study, "study:loadStepCount", positive=True)
        if (len(times) != count or not times or times[0] <= 0
                or not all(map(isfinite, times)) or any(a >= b for a, b in zip(times, times[1:]))):
            _fail(study, "study:loadStepTimes", "requires one positive increasing end time per stage")
    for boundary in prims:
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
