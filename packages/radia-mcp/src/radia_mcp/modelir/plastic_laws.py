"""Validation and reference interpolation for multilinear isotropic hardening."""

from bisect import bisect_left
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


def multilinear_yield_stress(strain, temperature, curves, *, temperatures=(), interpolation=None):
    """Evaluate strain first on each bracketing curve, then temperature."""
    if not isfinite(strain):
        raise ValueError("requires finite plastic strain")
    if len(curves) == 1:
        return _curve_stress(strain, curves[0])
    if not isfinite(temperature):
        raise ValueError("requires finite temperature")
    index = bisect_left(temperatures, temperature)
    if index < len(temperatures) and temperatures[index] == temperature:
        return _curve_stress(strain, curves[index])
    if not 0 < index < len(temperatures) or interpolation != "linear_at_equal_plastic_strain":
        raise ValueError("no hardening interpolation at this temperature")
    weight = (temperature - temperatures[index - 1]) / (temperatures[index] - temperatures[index - 1])
    low = _curve_stress(strain, curves[index - 1])
    high = _curve_stress(strain, curves[index])
    return low + weight * (high - low)


def validate_hardening_tables(stage, prim):
    """Return whether the prim uses a validated multilinear record."""
    tables, temperatures, interpolation = ("plastic:hardeningTables", "plastic:hardeningTemperatures",
                                            "plastic:hardeningTemperatureInterpolation")
    targets = _targets(prim, tables)
    knots = _value(prim, temperatures)
    mode = _value(prim, interpolation)
    if _value(prim, "plastic:law") != "multilinear_isotropic":
        if targets or knots is not None or mode is not None:
            _fail(prim, tables, "requires multilinear_isotropic")
        return False
    if not targets:
        _fail(prim, tables, "requires at least one PropertyTableAPI target")
    for name in ("plastic:initialYieldStress", "plastic:isotropicHardeningModulus"):
        if _value(prim, name) is not None:
            _fail(prim, name, "forbidden with multilinear_isotropic")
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
