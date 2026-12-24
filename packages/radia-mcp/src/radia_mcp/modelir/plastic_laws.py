"""Validation and reference interpolation for multilinear hardening."""

from .registration import require_schema_registration

from bisect import bisect_left, bisect_right
from itertools import pairwise
from math import isfinite

from .laws import _fail, _prim, _targets, _token, _value


def _curve_stress(strain, curve):
    inputs, stresses, lower, upper = curve
    index = bisect_left(inputs, strain)
    if index < len(inputs) and inputs[index] == strain:
        return stresses[index]
    if index in (0, len(inputs)):
        rule = lower if index == 0 else upper
        if rule == "constant":
            return stresses[0 if index == 0 else -1]
        if rule != "linear_last_two_rows" or len(inputs) < 2:
            raise ValueError("plastic strain is outside the hardening table")
        index = max(1, min(index, len(inputs) - 1))
    weight = (strain - inputs[index - 1]) / (inputs[index] - inputs[index - 1])
    return stresses[index - 1] + weight * (stresses[index] - stresses[index - 1])


def _curve_tangent(strain, curve):
    inputs, stresses, lower, upper = curve
    index = bisect_right(inputs, strain)
    if index in (0, len(inputs)):
        rule = lower if index == 0 else upper
        if rule == "constant":
            return 0
        if rule != "linear_last_two_rows" or len(inputs) < 2:
            raise ValueError("plastic strain has no hardening tangent")
        index = max(1, min(index, len(inputs) - 1))
    return (stresses[index] - stresses[index - 1]) / (inputs[index] - inputs[index - 1])


def _temperature_value(evaluate, strain, temperature, curves, temperatures, interpolation, extrapolation):
    if not isfinite(strain):
        raise ValueError("requires finite plastic strain")
    if not temperatures and len(curves) == 1:
        return evaluate(strain, curves[0])
    if not isfinite(temperature):
        raise ValueError("requires finite temperature")
    index = bisect_left(temperatures, temperature)
    count = len(temperatures)
    if index < count and temperatures[index] == temperature:
        return evaluate(strain, curves[index])
    outside = index in (0, count)
    if outside:
        if extrapolation == "constant":
            return evaluate(strain, curves[0 if index == 0 else -1])
        if extrapolation != "linear_nearest_two_tables" or count < 2:
            raise ValueError("no hardening extrapolation at this temperature")
        index = max(1, min(index, count - 1))
    elif interpolation != "linear_at_equal_plastic_strain":
        raise ValueError("no hardening interpolation at this temperature")
    weight = (temperature - temperatures[index - 1]) / (temperatures[index] - temperatures[index - 1])
    left, right = curves[index - 1], curves[index]

    def blend(calculate, point):
        low, high = calculate(point, left), calculate(point, right)
        return low + weight * (high - low)

    if outside:
        if blend(_curve_stress, 0) <= 0:
            raise ValueError("extrapolated initial yield stress must be positive")
        knots = sorted(set(left[0]).union(right[0], (strain,)))
        for inputs, _, lower, upper in (left, right):
            if lower != "constant" and (lower != "linear_last_two_rows" or len(inputs) < 2):
                knots = [point for point in knots if inputs[0] <= point]
            if upper != "constant" and (upper != "linear_last_two_rows" or len(inputs) < 2):
                knots = [point for point in knots if point <= inputs[-1]]
        for start, end in pairwise(knots):
            if blend(_curve_stress, end) < blend(_curve_stress, start):
                raise ValueError("extrapolated hardening slope must be nonnegative")
    result = blend(evaluate, strain)
    if outside and evaluate is _curve_tangent and result < 0:
        raise ValueError("extrapolated hardening slope must be nonnegative")
    return result


def multilinear_yield_stress(strain, temperature, curves, *, temperatures=(), interpolation=None,
                             extrapolation=None):
    """Evaluate strain first on each bracketing curve, then temperature."""
    return _temperature_value(_curve_stress, strain, temperature, curves, temperatures,
                              interpolation, extrapolation)


def multilinear_hardening_tangent(strain, temperature, curves, *, temperatures=(), interpolation=None,
                                 extrapolation=None):
    """Evaluate the right-hand strain tangent of a multilinear hardening law."""
    return _temperature_value(_curve_tangent, strain, temperature, curves, temperatures,
                              interpolation, extrapolation)


def uniaxial_back_stress(back_stress, start, end, direction, temperature, curves, **temperature_options):
    """Advance back stress at fixed temperature along a uniaxial plastic loading direction."""
    if direction not in (-1, 1) or not 0 <= start <= end or not isfinite(back_stress):
        raise ValueError("requires increasing equivalent plastic strain and a signed loading direction")
    if end == start:
        return back_stress
    initial = multilinear_yield_stress(start, temperature, curves, **temperature_options)
    final = multilinear_yield_stress(end, temperature, curves, **temperature_options)
    return back_stress + direction * (final - initial)


def validate_hardening_tables(stage, prim):
    """Return whether the prim uses a validated multilinear record."""
    require_schema_registration()
    tables, temperatures, interpolation = ("plastic:hardeningTables", "plastic:hardeningTemperatures",
                                            "plastic:hardeningTemperatureInterpolation")
    targets = _targets(prim, tables)
    knots = _value(prim, temperatures)
    mode = _value(prim, interpolation)
    law = _value(prim, "plastic:law")
    kinematic = "plastic:kinematicModel"
    extrapolation = "plastic:hardeningTemperatureExtrapolation"
    if _value(prim, kinematic) is not None:
        if law != "multilinear_kinematic":
            _fail(prim, kinematic, "requires multilinear_kinematic")
        _token(prim, kinematic, ("accumulated_strain_modulus",))
    if _value(prim, extrapolation) is not None:
        if law not in ("multilinear_isotropic", "multilinear_kinematic") or not knots:
            _fail(prim, extrapolation, "requires a multilinear law with hardeningTemperatures")
        if _token(prim, extrapolation, ("constant", "linear_nearest_two_tables")) == "linear_nearest_two_tables" and len(targets) < 2:
            _fail(prim, extrapolation, "requires at least two tables")
    if law not in ("multilinear_isotropic", "multilinear_kinematic"):
        if targets or knots is not None or mode is not None:
            _fail(prim, tables, "requires a multilinear law")
        return False
    if not targets:
        _fail(prim, tables, "requires at least one PropertyTableAPI target")
    for name in ("plastic:initialYieldStress", "plastic:isotropicHardeningModulus"):
        if _value(prim, name) is not None:
            _fail(prim, name, "forbidden with a multilinear law")
    if len(targets) > 1 or knots is not None:
        if (not knots or len(knots) != len(targets) or not all(isfinite(t) and t > 0 for t in knots)
                or any(a >= b for a, b in pairwise(knots))):
            _fail(prim, temperatures, "requires strictly increasing positive temperatures, one per table")
    if mode is not None:
        _token(prim, interpolation, ("linear_at_equal_plastic_strain",))
    for path in targets:
        table = _prim(stage, path)
        if (not table or not table.HasAPI("PropertyTableAPI")
                or _value(table, "table:independentQuantity") != "equivalent_plastic_strain"
                or _value(table, "table:independentUnit") != "1"
                or _value(table, "table:dependentUnit") != "Pa"):
            _fail(prim, tables, "requires PropertyTableAPI from equivalent plastic strain to Pa")
        inputs, stresses = (_value(table, name) for name in ("table:inputs", "table:values"))
        if (not inputs or inputs[0] != 0 or not all(map(isfinite, inputs))
                or any(a >= b for a, b in pairwise(inputs))):
            _fail(table, "table:inputs", "requires increasing finite strain starting at zero")
        if (not stresses or len(stresses) != len(inputs) or not all(map(isfinite, stresses))
                or stresses[0] <= 0 or any(a > b for a, b in pairwise(stresses))):
            _fail(table, "table:values", "requires nondecreasing finite stresses with positive initial yield")
    return True
