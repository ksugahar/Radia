"""Incremental magnetic permeability and per-turn DC bias descriptions."""

from bisect import bisect_right
from itertools import pairwise
from math import isfinite

from .laws import (
    _attribute_number, _check_rows, _evaluate_bspline, _fail, _model_space, _prim,
    _require_fields, _targets, _token, _value,
)
from .materials import FORMULATIONS_BY_PHYSICS
from .registration import require_schema_registration

_CURVE = "magnetic:incrementalBHCurve"
_LOOKUP = "magnetic:incrementalLookup"
_DIRECTION = "magnetic:incrementalDirection"
_SPLINE = "cubic_bspline_control_points"
_EVALUATION = "field:incrementalPermeabilityEvaluation"
_BIAS = "coil:biasCurrent"
_MAGNETIC = FORMULATIONS_BY_PHYSICS["magnetostatics"] + FORMULATIONS_BY_PHYSICS["magnetodynamics"]


def _check_bh_rows(strengths, densities, *, spline=False):
    _check_rows(strengths, densities, control_points=spline)
    if any(first > next_value for first, next_value in pairwise(densities)):
        raise ValueError("flux densities must be nondecreasing")


def incremental_permeability(strengths, densities, value, lookup, *, interpolation="linear"):
    """Evaluate the incremental B-H slope in H/m."""
    if interpolation not in (None, "linear", _SPLINE):
        raise ValueError(f"Got {interpolation!r}; expected linear or {_SPLINE}")
    spline = interpolation == _SPLINE
    _check_bh_rows(strengths, densities, spline=spline)
    if lookup not in ("H", "B"):
        raise ValueError("lookup must be H or B")
    if spline:
        return _evaluate_bspline(strengths, densities, value, slope=True, lookup_by_y=lookup == "B")
    rows = strengths if lookup == "H" else densities
    if not isfinite(value) or not rows[0] <= value < rows[-1]:
        raise ValueError("lookup has no segment above it within the rows")
    upper = bisect_right(rows, value)
    return (densities[upper] - densities[upper - 1]) / (strengths[upper] - strengths[upper - 1])


def _validate_curve(stage, prim, *, current_version):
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
            or _value(table, "table:dependentUnit") != "T"):
        _fail(prim, _CURVE, "requires a separate PropertyTableAPI from H (A/m) to B (T)")
    interpolation = _value(table, "table:interpolation")
    if interpolation == _SPLINE and not current_version:
        _fail(table, "table:interpolation", f"got {_SPLINE}; requires ModelIR 1.2.0 for an incremental curve")
    if interpolation not in (None, "linear", _SPLINE):
        _fail(table, "table:interpolation", f"got {interpolation!r}; expected linear or {_SPLINE}")
    try:
        _check_bh_rows(_value(table, "table:inputs"), _value(table, "table:values"),
                       spline=interpolation == _SPLINE)
    except ValueError as error:
        _fail(table, "table:inputs/table:values", str(error))


def _validate_coil_current(stage, prim):
    distribution = "coil:currentDistribution"
    condition = "coil:cutCondition"
    surfaces = "coil:cutSurfaces"
    words = {prop.GetName() for prop in prim.GetAuthoredProperties()}
    point = "coil:windingAxisPoint"
    direction = "coil:windingAxisDirection"
    projected = "projected_angle_gradient"
    for name in (point, direction):
        if name in words and _value(prim, distribution) != projected:
            _fail(prim, name, f"requires {distribution}={projected}")
    if not words.intersection((distribution, condition, surfaces)):
        return
    if not prim.HasAPI("CoilAPI"):
        _fail(prim, distribution, "requires CoilAPI")
    mode = _token(prim, distribution, ("stationary_conduction", "stationary_conduction_by_material", projected))
    if mode == projected:
        for name in (point, direction):
            attr = prim.GetAttribute(name)
            if not attr:
                continue
            values = [_value(prim, name), *(attr.Get(sample) for sample in attr.GetTimeSamples())]
            for value in values:
                if value is None:
                    continue
                if not all(isfinite(component) for component in value):
                    _fail(prim, name, "requires finite components")
                if name == direction and not any(value):
                    _fail(prim, name, "requires a nonzero direction")
        for name in (surfaces, condition, "coil:positiveTerminal", "coil:negativeTerminal",
                     "coil:windingDirection", "coil:sheetCurrentQuadrature"):
            if name in words:
                _fail(prim, name, f"incompatible with {distribution}={projected}")
        name = "coil:returnConvention"
        if _value(prim, name) not in (None, "closed_loop"):
            _fail(prim, name, f"{projected} requires closed_loop when stated")
        locations = [prim, *(_prim(stage, path) for path in _targets(prim, "source:field"))]
        for location in locations:
            kind = _value(_model_space(location), "space:kind") if location else None
            if kind not in (None, "three_dimensional"):
                _fail(prim, "space:kind", f"{projected} requires three_dimensional space")
    if mode == "stationary_conduction_by_material":
        if _value(prim, "coil:returnConvention") == "closed_loop":
            _fail(prim, distribution, "incompatible with coil:returnConvention=closed_loop")
        for name in (surfaces, condition):
            if name in words:
                _fail(prim, distribution, f"incompatible with authored {name}")
    if condition in words:
        cut = _token(prim, condition, ("equipotential", "constant_jump"))
        if cut == "equipotential" and not _targets(prim, surfaces):
            _fail(prim, surfaces, "requires all equipotential cut surface targets")


def _validate_sheet_current_quadrature(prim):
    name = "coil:sheetCurrentQuadrature"
    attr = prim.GetAttribute(name)
    if not attr or not attr.HasAuthoredValueOpinion():
        return
    if not prim.HasAPI("CoilAPI"):
        _fail(prim, name, "requires CoilAPI")
    _token(prim, name, ("edge_midpoints",))
    if _value(prim, "coil:currentDistribution") != "stationary_conduction_by_material":
        _fail(prim, name, "requires coil:currentDistribution=stationary_conduction_by_material")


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


def _validate_evaluation(prim):
    option = _value(prim, _EVALUATION)
    if option is None:
        return
    if option != "element_centroid":
        _fail(prim, _EVALUATION, f"got {option!r}; expected element_centroid")
    formulation = _value(prim, "field:formulation")
    known = {name for names in FORMULATIONS_BY_PHYSICS.values() for name in names}
    allowed = tuple(name for name in _MAGNETIC if name != "magnetic_scalar")
    if formulation in known and formulation not in allowed:
        _fail(prim, _EVALUATION, f"got formulation {formulation!r}; expected one of {', '.join(allowed)}")


def validate_incremental_magnetics(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    studies = [_targets(prim, "study:fields") for prim in prims
               if prim.HasAPI("StudyAPI") and _value(prim, "study:kind") == "frequency"]
    current_version = version is None or version >= (1, 2, 0)
    for prim in prims:
        _validate_curve(stage, prim, current_version=current_version)
        _validate_coil_current(stage, prim)
        if current_version:
            _validate_coil_projection(prim)
            _validate_sheet_current_quadrature(prim)
            if prim.HasAPI("FieldAPI"):
                _validate_evaluation(prim)
        if _value(prim, _BIAS) is None:
            continue
        _attribute_number(prim, _BIAS)
        if not prim.HasAPI("CoilAPI"):
            _fail(prim, _BIAS, "requires CoilAPI")
        fields = _require_fields(stage, prim, "source:field", _MAGNETIC)
        if not any(not paths or any(field.GetPath() in paths for field in fields) for paths in studies):
            _fail(prim, _BIAS, "requires a frequency study of the coil field")
