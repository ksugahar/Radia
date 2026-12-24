"""Periodic field factors and paired boundary validation."""

from .registration import require_schema_registration

from .laws import _attribute_number, _boundary_study_fields, _fail, _prim, _targets, _value


def periodic_partner(factor, value, stress_or_flux):
    """Return partner value, partner stress or flux component, and test factor."""
    return factor * value, factor * stress_or_flux, 1 / factor


def validate_periodic_factors(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    real, imaginary = "boundary:periodicFactorReal", "boundary:periodicFactorImaginary"
    studies = [prim for prim in stage.Traverse() if prim.HasAPI("StudyAPI")]
    for prim in stage.Traverse():
        if not any(prim.HasProperty(name) and prim.GetProperty(name).IsAuthored()
                   for name in (real, imaginary)):
            continue
        if not prim.HasAPI("BoundaryConditionAPI") or _value(prim, "boundary:kind") != "periodic":
            _fail(prim, real, "requires a periodic boundary")
        factor = complex(_attribute_number(prim, real), _attribute_number(prim, imaginary))
        if factor == 0:
            _fail(prim, real, "periodic factor must be nonzero")
        own, partner = (_targets(prim, name) for name in ("boundary:supports", "boundary:pairedSupport"))
        if len(own) != 1 or len(partner) != 1 or own == partner:
            _fail(prim, "boundary:supports", "requires one own support and one distinct pairedSupport")
        paths = _targets(prim, "boundary:field")
        field = _prim(stage, paths[0]) if len(paths) == 1 else None
        if not field or not field.HasAPI("FieldAPI"):
            _fail(prim, "boundary:field", "requires exactly one field")
        if factor.imag:
            kinds = [_value(study, "study:kind") for study in _boundary_study_fields(studies, prim)]
            if not kinds or any(kind not in ("frequency", "eigenfrequency") for kind in kinds):
                _fail(prim, imaginary, "complex factors require frequency or eigenfrequency studies")
