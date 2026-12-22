"""Source time-table validation and reference evaluation."""

from bisect import bisect_left, bisect_right
from math import cos, pi, sin

from .._shared.numbers import is_finite_real


def validate_time_table(table, *, nonnegative=False):
    """Check axes, rows and interpolation for a source multiplier."""
    if (table.independent_quantity, table.dependent_quantity) != ("time", "multiplier"):
        raise ValueError("Expected a time / multiplier table")
    if table.interpolation not in (None, "linear", "previous"):
        raise ValueError("Expected linear or previous interpolation")
    if table.extrapolation not in (None, "constant"):
        raise ValueError("Expected constant extrapolation when specified")
    if not table.samples or any(not isinstance(row, (list, tuple)) or len(row) != 2
                                for row in table.samples):
        raise ValueError("Expected nonempty time / multiplier rows")
    times, values = zip(*table.samples)
    if not all(map(is_finite_real, times)) or any(a >= b for a, b in zip(times, times[1:])):
        raise ValueError("Expected finite strictly increasing times")
    if any(not is_finite_real(value, nonnegative=nonnegative) for value in values):
        raise ValueError("Expected finite multipliers, nonnegative for an amplitude_envelope")


def evaluate_time_table(table, t, *, side="right"):
    """Evaluate a Python time table at time t."""
    validate_time_table(table)
    times, multipliers = zip(*table.samples)
    return evaluate_time_function(t, times=times, multipliers=multipliers,
                                  interpolation=table.interpolation,
                                  extrapolation=table.extrapolation, side=side)


def evaluate_time_function(t, *, kind="table", times=None, multipliers=None,
                           period=None, frequency=None, phase=0, interpolation="linear",
                           extrapolation=None, side="right"):
    """Evaluate a validated time law at the requested one-sided limit."""
    if side not in ("right", "left"):
        raise ValueError("side must be right or left")
    if kind == "cosine":
        return cos(2 * pi * frequency * t + phase)
    if kind == "sine":
        return sin(2 * pi * frequency * t + phase)
    if period is not None:
        t = (t - times[0]) % period + times[0]
    if period is not None and t == times[0] and side == "left":
        t += period
    previous = interpolation == "previous"
    if period is None and (
        t < times[0] or t > times[-1] or (previous and t == times[0] and side == "left")
    ):
        if extrapolation != "constant":
            raise ValueError("Time outside the table requires constant extrapolation")
        return multipliers[0] if t <= times[0] else multipliers[-1]
    index = (bisect_left if previous and side == "left" else bisect_right)(times, t)
    if previous:
        return multipliers[index - 1]
    if index < len(times):
        end, value = times[index], multipliers[index]
    elif period is None or times[0] + period <= times[-1]:
        return multipliers[-1]
    else:
        end, value = times[0] + period, multipliers[0]
    start, initial = times[index - 1], multipliers[index - 1]
    return initial + (value - initial) * (t - start) / (end - start)
