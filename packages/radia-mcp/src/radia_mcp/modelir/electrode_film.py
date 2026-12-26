"""Validation for extruded electrode films."""

from .exterior import _mesh_cell_selection, bound_element_kinds
from .laws import _attribute_number, _fail, _model_space, _targets, _token, _value


def validate_electrode_film(boundary, fields, film, reversal):
    """Validate the film configuration and any mesh-bound reversed faces."""
    model, thickness = film
    _token(boundary, model, ("extruded_flat_facet",))
    _attribute_number(boundary, thickness, positive=True)
    if _value(boundary, "boundary:current") is not None:
        _fail(boundary, "boundary:current", "incompatible with an electrode film")
    if _value(boundary, "boundary:electrodeSurfacePotential") is not None:
        _fail(boundary, model, "incompatible with boundary:electrodeSurfacePotential")
    stage = boundary.GetStage()
    for prim in [boundary, *(stage.GetPrimAtPath(path) for path in fields)]:
        if _value(_model_space(prim), "space:kind") not in (None, "three_dimensional"):
            _fail(boundary, model, "requires three_dimensional space")
    kinds = bound_element_kinds(stage.Traverse(), set(_targets(boundary, "boundary:supports")), surface=True)
    if kinds - {"tri6"}:
        _fail(boundary, model, f"got support element kinds {sorted(kinds)}, expected tri6")
    if reversal is None:
        return
    for path in reversal.GetTargets():
        binding = stage.GetPrimAtPath(path) if path.IsPrimPath() else None
        if not binding:
            _fail(boundary, reversal.GetName(), f"missing geometry binding {path}")
        try:
            _mesh_cell_selection(binding)
        except ValueError as exc:
            _fail(boundary, reversal.GetName(), f"{path}: {exc}")
        if _value(binding, "geometry:elementKind") != "tri6":
            _fail(boundary, reversal.GetName(), f"{path}: requires geometry:elementKind tri6")
