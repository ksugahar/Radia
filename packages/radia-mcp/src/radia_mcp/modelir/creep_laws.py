"""Power-law creep descriptions and constant-temperature reference rates."""

from .registration import require_schema_registration
from math import inf, isfinite

from .laws import _attribute_number, _check_rows, _fail, _targets, _token, _value

_COEFFICIENTS = ("creep:a0", "creep:a1", "creep:a2")


def _stress_factor(a0, a1, a2, stress, reference_stress, reference_time):
    if (not all(map(isfinite, (a0, a1, a2, stress, reference_stress, reference_time)))
            or min(a0, stress) < 0 or min(a1, a2, reference_stress, reference_time) <= 0):
        raise ValueError("invalid creep coefficients, stress or reference scales")
    return a0 * (stress / reference_stress) ** a1


def equivalent_creep_strain(a0, a1, a2, stress, reference_stress, elapsed, reference_time):
    factor = _stress_factor(a0, a1, a2, stress, reference_stress, reference_time)
    if not isfinite(elapsed) or elapsed < 0:
        raise ValueError("requires finite nonnegative elapsed time")
    return factor * (elapsed / reference_time) ** a2


def time_hardening_rate(a0, a1, a2, stress, reference_stress, elapsed, reference_time):
    factor = _stress_factor(a0, a1, a2, stress, reference_stress, reference_time)
    if not isfinite(elapsed) or elapsed < 0:
        raise ValueError("requires finite nonnegative elapsed time")
    if factor == 0:
        return 0.0
    if elapsed == 0 and a2 < 1:
        return inf
    return a2 * factor / reference_time * (elapsed / reference_time) ** (a2 - 1)


def strain_hardening_rate(a0, a1, a2, stress, reference_stress, strain, reference_time):
    factor = _stress_factor(a0, a1, a2, stress, reference_stress, reference_time)
    if not isfinite(strain) or strain < 0:
        raise ValueError("requires finite nonnegative accumulated creep strain")
    if factor == 0:
        return 0.0
    if strain == 0 and a2 < 1:
        return inf
    return a2 * factor / reference_time * (strain / factor) ** (1 - 1 / a2)


def validate_creep_laws(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    tables = {}
    for table in stage.Traverse():
        targets = _targets(table, "table:dependentProperty")
        for target in targets:
            name = target.name
            if name not in _COEFFICIENTS:
                continue
            material = stage.GetPrimAtPath(target.GetPrimPath())
            if (len(targets) != 1 or not table.HasAPI("PropertyTableAPI")
                    or not material or not material.HasAPI("MaterialAPI")
                    or _value(table, "table:independentQuantity") != "temperature"
                    or _value(table, "table:independentUnit") != "K"):
                _fail(table, "table:dependentProperty", "requires a creep coefficient on a material and temperature in K")
            _token(table, "table:interpolation", ("linear", "cubic_spline"))
            xs, ys = _value(table, "table:inputs"), _value(table, "table:values")
            try:
                _check_rows(xs, ys, control_points=False)
            except ValueError as error:
                _fail(table, "table:inputs/table:values", str(error))
            if xs[0] <= 0 or any(y < 0 or (name != "creep:a0" and y == 0) for y in ys):
                _fail(table, "table:inputs/table:values", "invalid temperature or creep coefficient")
            coefficients = tables.setdefault(material.GetPath(), {})
            if name in coefficients:
                _fail(table, "table:dependentProperty", "requires one table per creep coefficient")
            coefficients[name] = ys
    for prim in stage.Traverse():
        coefficients = tables.get(prim.GetPath(), {})
        hardening = _value(prim, "creep:hardening")
        if not coefficients and all(_value(prim, name) is None for name in (
                *_COEFFICIENTS, "creep:hardening", "creep:referenceStress", "creep:referenceTime")):
            continue
        if not prim.HasAPI("MaterialAPI"):
            _fail(prim, "creep", "requires MaterialAPI")
        _attribute_number(prim, "creep:referenceStress", positive=True)
        _attribute_number(prim, "creep:referenceTime", positive=True)
        for name in _COEFFICIENTS:
            if name in coefficients:
                if _value(prim, name) is not None:
                    _fail(prim, name, "requires a constant or a table")
            else:
                _attribute_number(prim, name, nonnegative=name == "creep:a0", positive=name != "creep:a0")
        powers = coefficients.get("creep:a2", (_value(prim, "creep:a2"),))
        if hardening is not None or any(power != 1 for power in powers):
            _token(prim, "creep:hardening", ("time", "strain"))
