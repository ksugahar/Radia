"""Incremental magnetic permeability and per-turn DC bias descriptions."""

from bisect import bisect_right
from itertools import pairwise
from math import isfinite

from .laws import (
    _attribute_number, _check_rows, _fail, _prim, _require_fields, _targets, _token, _value,
)
from .materials import FORMULATIONS_BY_PHYSICS
from .registration import require_schema_registration

_CURVE = "magnetic:incrementalBHCurve"
_LOOKUP = "magnetic:incrementalLookup"
_DIRECTION = "magnetic:incrementalDirection"
_BIAS = "coil:biasCurrent"
_MAGNETIC = FORMULATIONS_BY_PHYSICS["magnetostatics"] + FORMULATIONS_BY_PHYSICS["magnetodynamics"]


def _check_bh_rows(strengths, densities):
    _check_rows(strengths, densities, control_points=False)
    if any(first > next_value for first, next_value in pairwise(densities)):
        raise ValueError("flux densities must be nondecreasing")


def incremental_permeability(strengths, densities, value, lookup):
    """Evaluate a segment slope of the incremental curve in H/m."""
    _check_bh_rows(strengths, densities)
    if lookup not in ("H", "B"):
        raise ValueError("lookup must be H or B")
    rows = strengths if lookup == "H" else densities
    if not isfinite(value) or not rows[0] <= value < rows[-1]:
        raise ValueError("lookup has no segment above it within the rows")
    upper = bisect_right(rows, value)
    return (densities[upper] - densities[upper - 1]) / (strengths[upper] - strengths[upper - 1])


def _validate_curve(stage, prim):
    relation = prim.GetRelationship(_CURVE)
    targets = _targets(prim, _CURVE)
    if not (relation and relation.HasAuthoredTargets()):
        for name in (_LOOKUP, _DIRECTION):
            if _value(prim, name) is not None:
                _fail(prim, name, f"requires {_CURVE}")
        return
    if not prim.HasAPI("MagneticMaterialAPI"):
        _fail(prim, _CURVE, "requires MagneticMaterialAPI")
    if _value(prim, _LOOKUP) is not None:
        _token(prim, _LOOKUP, ("H", "B"))
    if _value(prim, _DIRECTION) is not None:
        _token(prim, _DIRECTION, ("parallel_only", "isotropic"))
    main = _targets(prim, "magnetic:bhCurve")
    main_curve = _prim(stage, main[0]) if len(main) == 1 else None
    if not main_curve or not main_curve.HasAPI("BHCurveAPI"):
        _fail(prim, _CURVE, "requires a main magnetic:bhCurve")
    table = _prim(stage, targets[0]) if len(targets) == 1 else None
    if (not table or table == main_curve or not table.HasAPI("PropertyTableAPI")
            or _value(table, "table:independentQuantity") != "magnetic_field_strength"
            or _value(table, "table:independentUnit") != "A/m"
            or _value(table, "table:dependentUnit") != "T"
            or _value(table, "table:interpolation") not in (None, "linear")):
        _fail(prim, _CURVE, "requires a separate linear PropertyTableAPI from H (A/m) to B (T)")
    try:
        _check_bh_rows(_value(table, "table:inputs"), _value(table, "table:values"))
    except ValueError as error:
        _fail(table, "table:inputs/table:values", str(error))


def _validate_coil_current(prim):
    distribution = "coil:currentDistribution"
    condition = "coil:cutCondition"
    surfaces = "coil:cutSurfaces"
    words = {prop.GetName() for prop in prim.GetAuthoredProperties()}
    if not words.intersection((distribution, condition, surfaces)):
        return
    if not prim.HasAPI("CoilAPI"):
        _fail(prim, distribution, "requires CoilAPI")
    _token(prim, distribution, ("stationary_conduction",))
    if condition in words:
        cut = _token(prim, condition, ("equipotential", "constant_jump"))
        if cut == "equipotential" and not _targets(prim, surfaces):
            _fail(prim, surfaces, "requires all equipotential cut surface targets")


def _validate_coil_projection(prim):
    treatment = "coil:divergenceTreatment"
    condition = "coil:divergencePotentialCondition"
    for name, choices, required in (
        (treatment, ("edge_incidence_projection", "volume_weighted_projection"), "coil:currentDistribution"),
        (condition, ("zero", "free"), treatment),
    ):
        attr = prim.GetAttribute(name)
        if not attr or not attr.HasAuthoredValueOpinion():
            continue
        value = _value(prim, name)
        if not prim.HasAPI("CoilAPI"):
            _fail(prim, name, f"got {value!r}; expected CoilAPI")
        if value not in choices:
            _fail(prim, name, f"got {value!r}; expected one of {', '.join(choices)}")
        if _value(prim, required) is None:
            _fail(prim, name, f"got {value!r}; expected authored {required}")


def validate_incremental_magnetics(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    studies = [_targets(prim, "study:fields") for prim in prims
               if prim.HasAPI("StudyAPI") and _value(prim, "study:kind") == "frequency"]
    for prim in prims:
        _validate_curve(stage, prim)
        _validate_coil_current(prim)
        if version is None or version >= (1, 2, 0):
            _validate_coil_projection(prim)
        if _value(prim, _BIAS) is None:
            continue
        _attribute_number(prim, _BIAS)
        if not prim.HasAPI("CoilAPI"):
            _fail(prim, _BIAS, "requires CoilAPI")
        fields = _require_fields(stage, prim, "source:field", _MAGNETIC)
        if not any(not paths or any(field.GetPath() in paths for field in fields) for paths in studies):
            _fail(prim, _BIAS, "requires a frequency study of the coil field")
