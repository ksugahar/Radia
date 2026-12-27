"""Akima B-H validation and reference interpolation."""

from .registration import require_schema_registration

from bisect import bisect_right
from itertools import pairwise
from math import isfinite

from .laws import _check_rows, _fail, _token, _value


def _check_akima_rows(x_rows, y_rows):
    if x_rows is None or len(x_rows) < 3:
        raise ValueError("Akima requires at least three rows")
    _check_rows(x_rows, y_rows, control_points=False)
    if any(a >= b for a, b in pairwise(y_rows)):
        raise ValueError("Akima ordinates must be strictly increasing")


def validate_akima(prim):
    """Check the interpolation variable and authored B-H columns."""
    require_schema_registration()
    interpolation = _value(prim, "bh:interpolation")
    variable = "bh:interpolationVariable"
    variable_name = _value(prim, variable)
    if variable_name is not None:
        if interpolation != "akima" or not prim.HasAPI("BHCurveAPI"):
            _fail(prim, variable, "requires BHCurveAPI and akima interpolation")
        _token(prim, variable, ("flux_density", "field_strength"))
    rule = "bh:startSlopeRule"
    start_slope_rule = _value(prim, rule)
    if start_slope_rule is not None:
        if interpolation != "akima" or not prim.HasAPI("BHCurveAPI"):
            _fail(prim, rule, "requires BHCurveAPI and akima interpolation")
        _token(prim, rule, ("extrapolated", "odd_reflection"))
        for name in ("bh:fieldStrengths", "bh:fluxDensities"):
            if prim.GetAttribute(name).GetNumTimeSamples():
                _fail(prim, rule, f"requires {name} without time samples")
    if interpolation == "akima":
        h_rows = _value(prim, "bh:fieldStrengths")
        b_rows = _value(prim, "bh:fluxDensities")
        try:
            _check_akima_rows(h_rows, b_rows)
        except ValueError as error:
            _fail(prim, "bh:fieldStrengths/bh:fluxDensities", str(error))

        if start_slope_rule == "odd_reflection" and (h_rows[0] != 0 or b_rows[0] != 0):
            _fail(prim, rule, "odd_reflection requires B = H = 0 in the first row")
        if start_slope_rule is not None and variable_name is not None:
            x_rows, y_rows = (b_rows, h_rows) if variable_name == "flux_density" else (h_rows, b_rows)
            try:
                _akima_segments(x_rows, y_rows, start_slope_rule)
            except ValueError as error:
                _fail(prim, rule, str(error))


def _akima_lower_slopes(first, second, start_slope_rule):
    """Return the two lower-end secants in segment order (-2, -1)."""
    if start_slope_rule == "odd_reflection":
        return second, first
    if start_slope_rule == "extrapolated":
        return 3 * first - 2 * second, 2 * first - second
    raise ValueError(f"unknown Akima start slope rule: {start_slope_rule!r}")


def akima_node_slopes(x_rows, y_rows, *, start_slope_rule="extrapolated"):
    """Return ordinary Akima node slopes for increasing B-H columns."""
    _check_akima_rows(x_rows, y_rows)
    slopes = [(y1 - y0) / (x1 - x0)
              for (x0, x1), (y0, y1) in zip(pairwise(x_rows), pairwise(y_rows))]
    first, second = slopes[:2]
    penultimate, last = slopes[-2:]
    if start_slope_rule == "odd_reflection" and (x_rows[0] != 0 or y_rows[0] != 0):
        raise ValueError("odd_reflection requires B = H = 0 in the first row")
    lower = _akima_lower_slopes(first, second, start_slope_rule)
    extended = [*lower, *slopes,
                2 * last - penultimate, 3 * last - 2 * penultimate]
    result = []
    for a, b, c, d in zip(extended, extended[1:], extended[2:], extended[3:]):
        left_weight, right_weight = abs(d - c), abs(b - a)
        total = left_weight + right_weight
        result.append((left_weight * b + right_weight * c) / total if total else (b + c) / 2)
    return tuple(result)


def _akima_segments(x_rows, y_rows, start_slope_rule):
    """Return the cubic of each interval, refusing a nonpositive derivative."""
    slopes = akima_node_slopes(x_rows, y_rows, start_slope_rule=start_slope_rule)
    if any(not isfinite(slope) or slope <= 0 for slope in slopes):
        raise ValueError("Akima derivative must be positive over the B-H table")
    segments = []
    for index, (left, right) in enumerate(pairwise(slopes)):
        width = x_rows[index + 1] - x_rows[index]
        secant = (y_rows[index + 1] - y_rows[index]) / width
        # Cubic in the fraction of the interval, scaled by its width.
        quadratic = 3 * secant - 2 * left - right
        cubic = left + right - 2 * secant
        if cubic > 0:
            minimum = -quadratic / (3 * cubic)
            if 0 < minimum < 1 and left + quadratic * minimum <= 0:
                raise ValueError("Akima derivative must be positive over the B-H table")
        segments.append((width, left, quadratic, cubic))
    return segments


def evaluate_akima_bh(x_rows, y_rows, x, *, start_slope_rule="extrapolated"):
    """Evaluate the positive-slope cubic on the authored abscissa interval."""
    segments = _akima_segments(x_rows, y_rows, start_slope_rule)
    if not isfinite(x) or not x_rows[0] <= x <= x_rows[-1]:
        raise ValueError("x must be finite and inside the B-H table")
    index = min(bisect_right(x_rows, x) - 1, len(segments) - 1)
    width, left, quadratic, cubic = segments[index]
    fraction = (x - x_rows[index]) / width
    return y_rows[index] + width * fraction * (left + fraction * (quadratic + fraction * cubic))
