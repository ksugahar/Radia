"""Source time-table validation and reference evaluation."""

from bisect import bisect_left, bisect_right
from itertools import pairwise
from math import cos, fsum, isfinite, pi, sin, ulp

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


def full_period_table(times, period):
    """Compare a table span with its period at the precision of its endpoints."""
    scale = max(abs(times[0]), abs(times[-1]), period)
    return times[-1] > times[0] and abs(times[-1] - times[0] - period) <= 4 * ulp(scale)


def _period_end(times, period):
    return times[-1] if full_period_table(times, period) else times[0] + period


def _reduce_periodic_time(t, times, period):
    lower = times[0]
    upper = _period_end(times, period)
    if lower <= t <= upper:
        # Rows are authored times here; only the period end is computed.
        reduced, candidates = t, (upper,)
    else:
        reduced = (t - lower) % period + lower
        index = bisect_left(times, reduced)
        candidates = (*times[max(0, index - 1):index + 1], upper)
    nearest = min(candidates, key=lambda row: abs(row - reduced))
    left = bisect_left(times, nearest) - 1
    right = bisect_right(times, nearest)
    gaps = [nearest - times[left]] if left >= 0 else []
    if nearest < upper:
        gaps.append((times[right] if right < len(times) else upper) - nearest)
    if nearest in (lower, upper):
        first_gap = (times[1] if len(times) > 1 else upper) - lower
        last_row = bisect_left(times, upper) - 1
        gaps.extend((first_gap, upper - times[last_row]))
    # A switch time written after many periods reduces to within 3 ulp of its row.
    # The cap keeps a time between two rows apart from both when t is too coarse.
    tolerance = min(3 * max(ulp(t), ulp(t - lower), ulp(period), ulp(lower)), 0.1 * min(gaps))
    if abs(nearest - reduced) <= tolerance:
        return lower if nearest == upper else nearest
    return reduced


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
        t = _reduce_periodic_time(t, times, period)
    if period is not None and t == times[0] and side == "left":
        t = _period_end(times, period)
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
    elif period is None or _period_end(times, period) <= times[-1]:
        return multipliers[-1]
    else:
        end, value = _period_end(times, period), multipliers[0]
    start, initial = times[index - 1], multipliers[index - 1]
    return initial + (value - initial) * (t - start) / (end - start)


def mean_time_function(a, b, *, times, multipliers, period=None,
                       interpolation="linear", extrapolation=None):
    """Integrate a validated linear or previous table and divide by step length."""
    if not all(map(isfinite, (a, b))) or b <= a:
        raise ValueError("Expected finite step endpoints with a < b")
    if interpolation not in (None, "linear", "previous"):
        raise ValueError(f"Got {interpolation!r}; expected linear or previous interpolation")

    def value(t, side):
        return evaluate_time_function(t, times=times, multipliers=multipliers,
                                      period=period, interpolation=interpolation,
                                      extrapolation=extrapolation, side=side)

    def integral(start, end):
        cuts = [start, *(t for t in times if start < t < end), end]
        areas = (
            finite((right - left) * (
                value(left, "right") if interpolation == "previous"
                else (value(left, "right") + value(right, "left")) / 2
            ))
            for left, right in pairwise(cuts)
        )
        try:
            return fsum(areas)
        except OverflowError as exc:
            raise ValueError("Time-table mean requires finite intermediate results") from exc

    def finite(value):
        if not isfinite(value):
            raise ValueError("Time-table mean requires finite intermediate results")
        return value

    duration = finite(b - a)
    lower = times[0]
    if period is None:
        if extrapolation != "constant" and (a < lower or b > times[-1]):
            raise ValueError("Time outside the table requires constant extrapolation")
        return finite(integral(a, b) / duration)

    if lower + period == lower:
        raise ValueError("Period is too short to advance the first time")
    upper = finite(_period_end(times, period))
    start = finite(_reduce_periodic_time(a, times, period))
    first = min(duration, upper - start)
    cycles, tail = divmod(duration - first, period)
    finite(cycles)
    total = integral(start, min(start + first, upper)) if first else 0
    if cycles:
        total += cycles * integral(lower, upper)
    if tail:
        total += integral(lower, lower + tail)
    return finite(total / duration)
