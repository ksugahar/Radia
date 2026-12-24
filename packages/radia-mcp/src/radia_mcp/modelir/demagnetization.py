"""Irreversible demagnetization with a minimum-field history variable."""

from .registration import require_schema_registration

from bisect import bisect_left
from itertools import pairwise
from math import hypot, isfinite, pi

from .laws import _attribute_number, _check_rows, _fail, _prim, _targets, _token, _value, _vector

MODEL = "magnet:demagnetizationModel"
CURVE = "magnet:demagnetizationCurve"
_STATE = "magnet:demagnetizationState"
_FIELD = "magnet:demagnetizationField"
_REMANENCE = "magnet:remanentFluxDensityNorm"
_RECOIL = "magnet:recoilRelativePermeability"


def _check_demagnetization_rows(strengths, densities):
    _check_rows(strengths, densities, control_points=False)
    if any(a > b for a, b in pairwise(densities)):
        raise ValueError("requires nondecreasing flux density")
    zero = bisect_left(strengths, 0)
    if zero == len(strengths) or strengths[zero] != 0 or densities[zero] <= 0:
        raise ValueError("requires a row at H = 0 with positive flux density")
    return densities[zero]


def validate_demagnetization(stage, magnet):
    """Check the optional law and return whether it supplies remanence."""
    require_schema_registration()
    relation = magnet.GetRelationship(CURVE)
    authored_curve = bool(relation and relation.HasAuthoredTargets())
    if _value(magnet, MODEL) is None:
        for name, authored in ((CURVE, authored_curve), (_STATE, _value(magnet, _STATE) is not None),
                               (_FIELD, _value(magnet, _FIELD) is not None)):
            if authored:
                _fail(magnet, name, f"requires {MODEL}")
        return False
    _token(magnet, MODEL, ("recoil_from_lowest_point",))
    if not magnet.HasAPI("PermanentMagnetAPI"):
        _fail(magnet, MODEL, "requires PermanentMagnetAPI")
    if _value(magnet, _STATE) is not None:
        _token(magnet, _STATE, ("element", "integration_point"))
    if _value(magnet, _FIELD) is not None:
        _token(magnet, _FIELD, ("along_magnetization", "magnitude"))
    if not authored_curve:
        return False
    paths = _targets(magnet, CURVE)
    table = _prim(stage, paths[0]) if len(paths) == 1 else None
    if (not table or not table.HasAPI("PropertyTableAPI")
            or _value(table, "table:independentQuantity") != "magnetic_field_strength"
            or _value(table, "table:independentUnit") != "A/m"
            or _value(table, "table:dependentUnit") != "T"
            or _value(table, "table:interpolation") not in (None, "linear")):
        _fail(magnet, CURVE, "requires one linear property table from H (A/m) to B (T)")
    if _value(magnet, _REMANENCE) is not None:
        _fail(magnet, _REMANENCE, f"cannot be supplied with {CURVE}")
    _attribute_number(magnet, _RECOIL, positive=True)
    try:
        _check_demagnetization_rows(_value(table, "table:inputs"), _value(table, "table:values"))
    except ValueError as error:
        _fail(table, "table:inputs/table:values", str(error))
    return True


def demagnetization_response(strengths, densities, recoil, field, direction, *, lowest=0,
                             measure="along_magnetization"):
    """Return flux density, trial minimum H and demagnetization ratio.

    Pass the previous accepted minimum as lowest; retain the returned minimum
    only after the step is accepted.
    """
    undamaged = _check_demagnetization_rows(strengths, densities)
    if (not _vector(field) or not _vector(direction, unit=True) or not isfinite(lowest)
            or lowest > 0 or not isfinite(recoil) or recoil <= 0):
        raise ValueError("requires finite field, unit direction, nonpositive history and positive recoil")
    along = sum(h * d for h, d in zip(field, direction, strict=True))
    if measure == "along_magnetization":
        minimum = min(lowest, along)
    elif measure == "magnitude":
        minimum = min(lowest, -hypot(*field))
    else:
        raise ValueError("unknown demagnetization field measure")
    index = bisect_left(strengths, minimum)
    if minimum < strengths[0]:
        raise ValueError("demagnetizing field is below the table")
    if strengths[index] == minimum:
        base = densities[index]
    else:
        fraction = (minimum - strengths[index - 1]) / (strengths[index] - strengths[index - 1])
        base = densities[index - 1] + fraction * (densities[index] - densities[index - 1])
    slope = 4e-7 * pi * recoil
    intercept = base - slope * minimum
    flux = tuple(slope * h + intercept * d for h, d in zip(field, direction, strict=True))
    return flux, minimum, 1 - intercept / undamaged
