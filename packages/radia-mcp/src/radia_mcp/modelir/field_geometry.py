"""Field-scoped planar depth and surface integration options."""

from .laws import _attribute_number, _fail, _model_space, _token, _value
from .registration import require_schema_registration


def field_thickness(field, space, *, region=None):
    """Resolve positive planar depth with region, field, then space precedence."""
    from .usd_io import _stage_version

    version = _stage_version(field.GetStage(), optional=True)
    if version is None or version >= (1, 1, 0):
        for owner, name in ((region, "region:thickness"), (field, "field:thickness")):
            if _value(owner, name) is not None:
                return _attribute_number(owner, name, positive=True)
    return _attribute_number(space, "space:thickness", positive=True)


def validate_field_geometry(stage):
    """Check the optional field depth and surface integration rule."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    for field in stage.Traverse():
        if not field.HasAPI("FieldAPI"):
            continue
        thickness = field.GetAttribute("field:thickness")
        if thickness.HasAuthoredValueOpinion():
            if _value(_model_space(field), "space:kind") != "planar":
                _fail(field, "field:thickness", "requires planar space")
            _attribute_number(field, "field:thickness", positive=True)
        if field.GetAttribute("field:surfaceQuadrature").HasAuthoredValueOpinion():
            _token(field, "field:surfaceQuadrature", ("edge_midpoints",))
