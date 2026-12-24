"""Temperature-dependent small-strain thermal expansion."""

from .registration import require_schema_registration
from .laws import (
    _attribute_number, _check_rows, _fail, _linear_table_value, _targets, _token, _value,
)


def validate_expansion_tables(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    meaning = "table:expansionMeaning"
    reference = "table:expansionReferenceTemperature"
    tensor = "table:expansionTensorValues"
    for prim in stage.Traverse():
        authored = [name for name in (meaning, reference, tensor) if _value(prim, name) is not None]
        targets = _targets(prim, "table:dependentProperty")
        property_name = targets[0].name if len(targets) == 1 else ""
        if not authored and property_name != "material:thermalExpansionCoefficientTensor":
            continue
        if (not prim.HasAPI("PropertyTableAPI")
                or _value(prim, "table:independentQuantity") != "temperature"
                or property_name not in ("material:thermalExpansionCoefficient",
                                         "material:thermalExpansionCoefficientTensor")):
            _fail(prim, authored[0] if authored else tensor, "requires a temperature expansion table")
        if meaning in authored:
            _token(prim, meaning, ("tangent", "secant"))
        if _value(prim, meaning) == "secant":
            _attribute_number(prim, reference, positive=True)
        elif reference in authored:
            _fail(prim, reference, "requires secant expansion")
        if property_name == "material:thermalExpansionCoefficientTensor":
            matrices = _value(prim, tensor)
            if not matrices or _value(prim, "table:values") is not None:
                _fail(prim, tensor, "requires matrix rows in place of scalar values")
            columns = ([matrix[i][j] for matrix in matrices]
                       for i in range(3) for j in range(3))
        elif tensor in authored:
            _fail(prim, tensor, "requires a tensor dependent property")
        else:
            columns = (_value(prim, "table:values"),)
        for rows in columns:
            try:
                _check_rows(_value(prim, "table:inputs"), rows, control_points=False)
            except ValueError as error:
                _fail(prim, "table:inputs", str(error))


def linear_expansion_strain(temperatures, coefficients, initial, final, meaning, reference=None):
    """Return scalar strain within the row range for piecewise linear coefficients."""
    _check_rows(temperatures, coefficients, control_points=False)
    if not all(temperatures[0] <= t <= temperatures[-1] for t in (initial, final)):
        raise ValueError("integration endpoints must lie within the table")

    def alpha(t):
        return _linear_table_value(temperatures, coefficients, t)

    if meaning == "secant" and reference is not None and reference > 0:
        return alpha(final) * (final - reference) - alpha(initial) * (initial - reference)
    if meaning != "tangent" or reference is not None:
        raise ValueError("requires tangent expansion or secant expansion with a positive reference")
    lower, upper = sorted((initial, final))
    knots = [lower, *(t for t in temperatures if lower < t < upper), upper]
    integral = sum((b - a) * (alpha(a) + alpha(b)) / 2 for a, b in zip(knots, knots[1:]))
    return integral if final >= initial else -integral
