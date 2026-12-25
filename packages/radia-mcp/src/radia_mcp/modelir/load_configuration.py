"""Validate previous-step surface traction descriptions."""

from .laws import _boundary_study_fields, _fail, _token, _value


def validate_load_configuration(stage):
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 2, 0):
        return
    name = "boundary:loadConfiguration"
    prims = list(stage.Traverse())
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")]
    fields = [prim.GetPath() for prim in prims if prim.HasAPI("FieldAPI")]
    for boundary in prims:
        if _value(boundary, name) is None:
            continue
        _token(boundary, name, ("previous_step",))
        kind = _value(boundary, "boundary:kind")
        if not boundary.HasAPI("BoundaryConditionAPI") or kind != "mechanical_surface_load":
            _fail(boundary, name, f"got kind {kind!r}, expected mechanical_surface_load on BoundaryConditionAPI")
        if _value(boundary, "boundary:traction") is None:
            _fail(boundary, "boundary:traction", f"got no value, expected traction for {name}")
        pressure = _value(boundary, "boundary:pressure")
        if pressure is not None:
            _fail(boundary, "boundary:pressure", f"got {pressure!r}, expected no pressure for {name}")
        for study in _boundary_study_fields(studies, boundary, default_fields=fields):
            for attribute, expected in (
                ("study:kind", ("transient",)),
                ("study:geometricNonlinearity", (False,)),
                ("study:timeStepPolicy", (None, "prescribed")),
            ):
                value = _value(study, attribute)
                if value not in expected:
                    _fail(study, attribute, f"got {value!r}, expected {expected!r} for {boundary.GetPath()} {name}")
            steps = _value(study, "study:timeSteps")
            if steps is None or not len(steps):
                _fail(study, "study:timeSteps", f"got {steps!r}, expected stated steps for {boundary.GetPath()} {name}")
