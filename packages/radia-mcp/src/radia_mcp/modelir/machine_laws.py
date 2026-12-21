"""Validation and closed-form reference laws for ModelIR machine records."""

from bisect import bisect_right
from math import cos, isfinite, pi, sin

from .laws import _fail, _number, _targets, _token, _value


def evaluate_time_function(t, *, kind="table", times=None, multipliers=None,
                           period=None, frequency=None, phase=0):
    """Evaluate a validated law using linear interpolation and endpoint holding."""
    if kind == "cosine":
        return cos(2 * pi * frequency * t + phase)
    if kind == "sine":
        return sin(2 * pi * frequency * t + phase)
    if period is not None:
        t = (t - times[0]) % period + times[0]
    index = bisect_right(times, t)
    if index == 0:
        return multipliers[0]
    if index < len(times):
        end, value = times[index], multipliers[index]
    elif period is None or times[0] + period <= times[-1]:
        return multipliers[-1]
    else:
        end, value = times[0] + period, multipliers[0]
    start, initial = times[index - 1], multipliers[index - 1]
    return initial + (value - initial) * (t - start) / (end - start)


def _forbid(prim, names):
    for name in names:
        if _value(prim, name) is not None:
            _fail(prim, name, "forbidden for this law")


def _validate_time_function(prim):
    name = "function:kind"
    kind = _value(prim, name)
    table_fields = ("function:times", "function:multipliers", "function:period",
                    "function:interpolation", "function:extrapolation")
    trig_fields = ("function:frequency", "function:phase")
    if kind is None and all(_value(prim, name) is None for name in table_fields + trig_fields):
        return
    if kind is not None:
        _token(prim, name, ("table", "cosine", "sine"))
    if kind in ("cosine", "sine"):
        _forbid(prim, table_fields)
        _number(prim, trig_fields[0], positive=True)
        if _value(prim, trig_fields[1]) is not None:
            _number(prim, trig_fields[1])
        return
    _forbid(prim, trig_fields)
    times, values = (_value(prim, name) for name in table_fields[:2])
    if not times or not all(map(isfinite, times)) or any(a >= b for a, b in zip(times, times[1:])):
        _fail(prim, table_fields[0], "requires finite strictly increasing times")
    if values is None or len(values) != len(times) or not all(map(isfinite, values)):
        _fail(prim, table_fields[1], "requires one finite multiplier per time")
    if _value(prim, "function:period") is None:
        return
    period = _number(prim, "function:period", positive=True)
    _forbid(prim, ("function:extrapolation",))
    span = times[-1] - times[0]
    if span > period:
        _fail(prim, "function:period", "must cover the table span")
    if span == period and abs(values[-1] - values[0]) > 1e-12 * max(map(abs, values)):
        _fail(prim, "function:multipliers", "full-period endpoints must agree")


def validate_machine_laws(stage):
    """Check ModelIR 1.1 machine descriptions."""
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    for prim in stage.Traverse():
        if "TimeFunctionAPI" in prim.GetAppliedSchemas():
            _validate_time_function(prim)
        if _value(prim, "coil:phase") is not None and _targets(prim, "source:timeFunction"):
            _fail(prim, "coil:phase", "harmonic phase cannot be combined with a time function")
