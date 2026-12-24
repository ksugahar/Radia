"""Validate eigenfrequency descriptions about a deformed stationary state."""

from .registration import require_schema_registration

from .laws import _fail, _prim, _targets, _token, _value


_BASE = "study:linearizationStudy"
_STATE = "study:linearizationState"


def _authored(prim):
    return {_BASE, _STATE}.intersection(prop.GetName() for prop in prim.GetAuthoredProperties())


def validate_linearization(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    imported_shapes = {
        path for prim in prims
        if prim.HasAPI("ImportedStateAPI") and _value(prim, "importedState:role") == "deformed_geometry"
        for path in _targets(prim, "importedState:study")
    }
    for study in prims:
        authored = _authored(study)
        if not authored:
            continue
        if not study.HasAPI("StudyAPI") or _value(study, "study:kind") != "eigenfrequency":
            _fail(study, _BASE, "requires an eigenfrequency StudyAPI")
        _token(study, _STATE, ("deformed_state",))
        targets = _targets(study, _BASE)
        base = _prim(stage, targets[0]) if len(targets) == 1 else None
        if (not base or base == study or not base.HasAPI("StudyAPI")
                or _value(base, "study:kind") != "stationary"):
            _fail(study, _BASE, "requires exactly one different stationary StudyAPI")
        if _authored(base):
            _fail(study, _BASE, "the base study cannot declare a linearization state or study")
        if study.GetPath() in imported_shapes:
            _fail(study, _BASE, "incompatible with an imported deformed_geometry for this study")
