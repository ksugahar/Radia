"""Field-scoped planar depth and surface integration options."""

from .._shared.numbers import is_finite_real
from .exterior import bound_element_kinds
from .laws import _prim, _attribute_number, _fail, _model_space, _targets, _token, _value
from .materials import FORMULATIONS_BY_PHYSICS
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
    prims = list(stage.Traverse())
    studies = [(_targets(prim, "study:fields"), _value(prim, "study:kind"))
               for prim in prims if prim.HasAPI("StudyAPI")]
    if version is None or version >= (1, 2, 0):
        for binding in prims:
            _validate_magnetic_sheet(stage, binding)
        for study in prims:
            if study.HasAPI("StudyAPI"):
                _validate_source_time_evaluation(study)
                _validate_thermal_time_options(study)
    for field in prims:
        if version is None or version >= (1, 2, 0):
            _validate_edge_space(field)
        if not field.HasAPI("FieldAPI"):
            continue
        thickness = field.GetAttribute("field:thickness")
        if thickness.HasAuthoredValueOpinion():
            if _value(_model_space(field), "space:kind") != "planar":
                _fail(field, "field:thickness", "requires planar space")
            _attribute_number(field, "field:thickness", positive=True)
        if field.GetAttribute("field:surfaceQuadrature").HasAuthoredValueOpinion():
            _token(field, "field:surfaceQuadrature", ("edge_midpoints",))

        if version is None or version >= (1, 2, 0):
            kinds = {kind for paths, kind in studies if not paths or field.GetPath() in paths}
            materials = _field_materials(field, prims)
            _validate_edge_volume_quadrature(field, kinds, materials)
            _validate_quadrature(field, kinds if studies else None, materials, prims)
            _validate_inertia(field, prims)


_VECTOR_POTENTIAL = tuple(
    form for physics in ("magnetostatics", "magnetodynamics")
    for form in FORMULATIONS_BY_PHYSICS[physics] if form != "magnetic_scalar"
)


def _validate_edge_space(field):
    name = "field:edgeSpace"
    attribute = field.GetAttribute(name)
    if not attribute or not attribute.HasAuthoredValueOpinion():
        return
    if not field.HasAPI("FieldAPI"):
        _fail(field, name, "requires FieldAPI")
    _token(field, name, ("second_order_serendipity",))
    formulation = _value(field, "field:formulation")
    if formulation not in (None, *_VECTOR_POTENTIAL):
        _fail(field, name, "requires a magnetic vector-potential formulation")
    space = _value(_model_space(field), "space:kind")
    if space not in (None, "three_dimensional"):
        _fail(field, name, f"got space {space!r}; expected three_dimensional")


def _field_materials(field, prims):
    regions = _targets(field, "field:regions")
    return {
        _prim(field.GetStage(), path)
        for region in prims
        if region.HasAPI("RegionAPI") and (not regions or region.GetPath() in regions)
        for path in _targets(region, "region:material")
    }


def _validate_edge_volume_quadrature(field, study_kinds, materials):
    name = "field:edgeVolumeQuadrature"
    if not field.GetAttribute(name).HasAuthoredValueOpinion():
        return
    _token(field, name, ("eleven_and_twenty_four_point",))
    space = field.GetAttribute("field:edgeSpace")
    if not space.HasAuthoredValueOpinion() or space.Get() != "second_order_serendipity":
        _fail(field, name, "requires authored field:edgeSpace=second_order_serendipity")
    if study_kinds - {None, "frequency"}:
        _fail(field, name, "requires frequency studies only")
    if any(_targets(material, "magnetic:bhCurve") and not _targets(material, "magnetic:incrementalBHCurve")
           for material in materials):
        _fail(field, name, "incompatible with a nonlinear magnetic B-H law")


def _validate_magnetic_sheet(stage, binding):
    name = "geometry:sheetMagneticFields"
    relation = binding.GetRelationship(name)
    if not relation or not relation.HasAuthoredTargets():
        return
    if not binding.HasAPI("GeometryBindingAPI"):
        _fail(binding, name, "requires GeometryBindingAPI")
    thickness = binding.GetAttribute("geometry:sheetThickness")
    if thickness and thickness.HasAuthoredValueOpinion():
        values = [thickness.Get(), *(thickness.Get(time) for time in thickness.GetTimeSamples())]
        if not any(value is not None for value in values) or any(
            not is_finite_real(value, positive=True) for value in values if value is not None
        ):
            _fail(binding, "geometry:sheetThickness", f"requires a positive finite value with {name}")
    for path in relation.GetTargets():
        field = stage.GetPrimAtPath(path.GetPrimPath())
        if not path.IsPrimPath() or not field or not field.HasAPI("FieldAPI"):
            _fail(binding, name, f"target {path} must exist and have FieldAPI")
        formulation = _value(field, "field:formulation")
        if formulation not in (None, *_VECTOR_POTENTIAL):
            _fail(binding, name, f"target {path} requires a magnetic vector-potential formulation")
        space = _value(_model_space(field), "space:kind")
        if space not in (None, "three_dimensional"):
            _fail(binding, name, f"target {path} requires three_dimensional space")


_STRUCTURAL = FORMULATIONS_BY_PHYSICS["elasticity"] + FORMULATIONS_BY_PHYSICS["piezoelectricity"]
_MAGNETIC = FORMULATIONS_BY_PHYSICS["magnetostatics"] + FORMULATIONS_BY_PHYSICS["magnetodynamics"]
_THERMAL = FORMULATIONS_BY_PHYSICS["heat transfer"]
_CURRENT = FORMULATIONS_BY_PHYSICS["electric currents"]
_STIFFNESS = ("acoustic",) + _STRUCTURAL + FORMULATIONS_BY_PHYSICS["electrostatics"] + _THERMAL + _CURRENT
_STUDY_KINDS = {"stationary", "transient", "frequency", "eigenfrequency", "linearized_buckling"}


def _validate_source_time_evaluation(study):
    name = "study:sourceTimeEvaluation"
    if not study.GetAttribute(name).HasAuthoredValueOpinion():
        return
    mode = _value(study, name)
    if mode not in ("step_mean", "step_end"):
        _fail(study, name, f"got {mode!r}; expected step_mean or step_end")
    kind = _value(study, "study:kind")
    if kind in _STUDY_KINDS and kind != "transient":
        _fail(study, name, f"got study kind {kind!r}; expected transient")
    stage = study.GetStage()
    targets = _targets(study, "study:fields")
    fields = ([stage.GetPrimAtPath(path) for path in targets] if targets
              else [prim for prim in stage.Traverse() if prim.HasAPI("FieldAPI")])
    formulations = [_value(field, "field:formulation") for field in fields]
    if formulations and all(formulation in _STRUCTURAL for formulation in formulations):
        _fail(study, name, f"got formulations {formulations!r}; expected first-order time fields")


def _validate_inertia(field, prims):
    name = "field:inertia"
    if not field.GetAttribute(name).HasAuthoredValueOpinion():
        return
    _token(field, name, ("neglected",))
    formulation = _value(field, "field:formulation")
    if formulation not in (None, *_STRUCTURAL):
        _fail(field, name, f"got formulation {formulation!r}; expected a structural formulation")
    if field.GetAttribute("field:massQuadrature").HasAuthoredValueOpinion():
        _fail(field, name, "incompatible with field:massQuadrature")
    studies = [prim for prim in prims if prim.HasAPI("StudyAPI")
               and (not _targets(prim, "study:fields") or field.GetPath() in _targets(prim, "study:fields"))]
    kinds = {_value(study, "study:kind") for study in studies}
    if studies and not kinds & {None, "transient"}:
        _fail(field, name, f"got study kinds {sorted(kinds)}; expected a transient study")
    for study in studies:
        if _value(study, "study:timeIntegrationScheme") == "newmark":
            _fail(field, name, f"incompatible with study:timeIntegrationScheme=newmark in {study.GetPath()}")


def _validate_thermal_time_options(study):
    scheme = "study:timeIntegrationScheme"
    initial = "study:initialPrescribedValues"
    backward = _value(study, scheme) == "backward_euler"
    prescribed = _value(study, initial) is not None
    boundary = "study:boundaryCoefficientTime"
    boundary_time = study.GetAttribute(boundary).HasAuthoredValueOpinion()
    if boundary_time:
        _token(study, boundary, ("step_end",))
        if _value(study, scheme) == "newmark":
            _fail(study, boundary, f"incompatible with {scheme}=newmark")
    if not backward and not prescribed and not boundary_time:
        return
    name = boundary if boundary_time else (scheme if backward else initial)
    if prescribed:
        _token(study, initial, ("prescribed",))
    kind = _value(study, "study:kind")
    if kind not in (None, "transient"):
        _fail(study, name, f"got study kind {kind!r}; expected transient")
    stage = study.GetStage()
    targets = _targets(study, "study:fields")
    fields = ([stage.GetPrimAtPath(path) for path in targets] if targets
              else [prim for prim in stage.Traverse() if prim.HasAPI("FieldAPI")])
    formulations = [(field.GetPath(), _value(field, "field:formulation")) for field in fields]
    if backward:
        second_order = [str(path) for path, form in formulations if form in FORMULATIONS_BY_PHYSICS["acoustics"]]
        if second_order:
            _fail(study, scheme, f"second-order time fields: {', '.join(second_order)}")
        for parameter in ("newmarkBeta", "newmarkGamma", "timeIntegrationParameterMode"):
            attribute = study.GetAttribute(f"study:{parameter}")
            if attribute and attribute.HasAuthoredValueOpinion():
                _fail(study, scheme, f"incompatible with study:{parameter}")
        if formulations and all(form not in (None, *_THERMAL, *_MAGNETIC) for _, form in formulations):
            _fail(study, scheme, "requires a thermal or magnetic formulation")
    if formulations and all(form not in (None, *_THERMAL) for _, form in formulations):
        for option, stated in ((initial, prescribed), (boundary, boundary_time)):
            if stated:
                _fail(study, option, "requires a thermal formulation")


_RULES = {
    "field:stiffnessQuadrature": ("four_point", "edge_midpoints", "fourteen_point", "gauss_3x3"),
    "field:massQuadrature": ("four_point", "eleven_point", "five_point", "seven_point", "gauss_3x3"),
    "field:bodyForceQuadrature": ("four_point",),
    "field:boundaryMatrixQuadrature": ("edge_midpoints",),
    "field:magneticQuadrature": ("vertices_and_face_centers",),
}


def _validate_quadrature(field, study_kinds, materials, prims):
    formulation = _value(field, "field:formulation")
    plate = "field:plateCoefficientEvaluation"
    if field.GetAttribute(plate).HasAuthoredValueOpinion():
        mode = _value(field, plate)
        if mode != "nodal_maximum":
            _fail(field, plate, f"got {mode!r}; expected nodal_maximum")
        if formulation not in (None, *_THERMAL):
            _fail(field, plate, f"got formulation {formulation!r}; expected a thermal formulation")
        quadrature = field.GetAttribute("field:boundaryMatrixQuadrature")
        if not quadrature.HasAuthoredValueOpinion():
            _fail(field, plate, f"got {mode!r}; expected authored field:boundaryMatrixQuadrature")
    for name, choices in _RULES.items():
        if not field.GetAttribute(name).HasAuthoredValueOpinion():
            continue
        rule = _value(field, name)
        if rule not in choices:
            _fail(field, name, f"got {rule!r}; expected one of {', '.join(choices)}")
        if rule == "gauss_3x3":
            _validate_gauss_3x3(field, name, formulation, study_kinds, prims)
            continue
        if name == "field:stiffnessQuadrature" and formulation not in (None, *_STIFFNESS):
            _fail(field, name, f"got formulation {formulation!r}; expected one of {', '.join(_STIFFNESS)}")
        if name == "field:stiffnessQuadrature" and rule in ("edge_midpoints", "fourteen_point"):
            expected = "tri6" if rule == "edge_midpoints" else "hex20"
            kinds = bound_element_kinds(prims, set(_targets(field, "field:bodies")),
                                        surface=rule == "edge_midpoints")
            if kinds - {expected}:
                _fail(field, name, f"got element kinds {sorted(kinds)}, expected {expected}")
            if formulation in FORMULATIONS_BY_PHYSICS["elasticity"] and any(
                _value(material, "elastic:stiffnessTensor") is not None
                or _value(material, "elastic:stiffnessTemperatureValues") is not None
                for material in materials
            ):
                _fail(field, name, "requires isotropic elasticity")
        if name == "field:stiffnessQuadrature" and rule == "edge_midpoints":
            elastic = FORMULATIONS_BY_PHYSICS["elasticity"]
            if formulation not in (None, "acoustic", *elastic):
                _fail(field, name, f"got formulation {formulation!r}; expected acoustic or elastic")
            model_space = _model_space(field)
            space = _value(model_space, "space:kind")
            if space not in (None, "planar"):
                _fail(field, name, f"got space {space!r}; expected planar")
            plane = _value(model_space, "space:planeFormulation")
            allowed_planes = ("plane_stress",)
            if _value(field, "field:finiteStrainLaw") == "green_lagrange_linear":
                allowed_planes += ("plane_strain",)
            if formulation in elastic and plane is not None and plane not in allowed_planes:
                _fail(field, name, f"got plane formulation {plane!r}; expected {' or '.join(allowed_planes)}")
            continue
        if name == "field:stiffnessQuadrature" and rule == "fourteen_point":
            if formulation not in (None, *FORMULATIONS_BY_PHYSICS["elasticity"]):
                _fail(field, name, f"got formulation {formulation!r}; expected elastic")
            space = _value(_model_space(field), "space:kind")
            if space not in (None, "three_dimensional"):
                _fail(field, name, f"got space {space!r}; expected three_dimensional")
            continue
        if name == "field:stiffnessQuadrature" and formulation in _CURRENT:
            space = _value(_model_space(field), "space:kind")
            if space not in (None, "three_dimensional"):
                _fail(field, name, f"got space {space!r}; expected three_dimensional")
            unsupported = (study_kinds or set()) - {None, "stationary"}
            if unsupported:
                _fail(field, name, f"got study kinds {sorted(unsupported)}; expected stationary")
        acoustic_volume = (name == "field:stiffnessQuadrature" and formulation == "acoustic"
                           or name == "field:massQuadrature" and rule == "five_point")
        if acoustic_volume:
            space = _value(_model_space(field), "space:kind")
            if space not in (None, "three_dimensional"):
                _fail(field, name, f"got space {space!r}; expected three_dimensional")
        if name == "field:massQuadrature":
            if rule == "seven_point":
                _validate_seven_point(field, name, formulation, study_kinds)
            elif rule == "five_point":
                if formulation not in (None, "acoustic"):
                    _fail(field, name, f"got formulation {formulation!r}; expected acoustic")
                if study_kinds is not None and (not study_kinds or study_kinds - {None, "frequency"}):
                    _fail(field, name, "five_point requires frequency studies only")
            else:
                if formulation not in (None, *_STRUCTURAL):
                    _fail(field, name, f"got formulation {formulation!r}; expected one of {', '.join(_STRUCTURAL)}")
                if (study_kinds is not None and None not in study_kinds
                        and not study_kinds & {"frequency", "eigenfrequency", "transient"}):
                    actual = sorted(study_kinds) if study_kinds else "no study using this field"
                    _fail(field, name, f"got {actual}; expected a frequency or eigenfrequency or transient study using this field")
        if name == "field:magneticQuadrature":
            if formulation not in (None, "magnetostatic", "magnetostatic_A"):
                _fail(field, name, f"got formulation {formulation!r}; expected magnetostatic or magnetostatic_A")
            space = _value(_model_space(field), "space:kind")
            if space not in (None, "three_dimensional"):
                _fail(field, name, f"got space {space!r}; expected three_dimensional")
            unsupported = (study_kinds or set()) - {None, "stationary"}
            if unsupported:
                _fail(field, name, f"got study kinds {sorted(unsupported)}; expected stationary")


def _validate_seven_point(field, name, formulation, study_kinds):
    elastic = FORMULATIONS_BY_PHYSICS["elasticity"]
    if formulation not in (None, "acoustic", *elastic):
        _fail(field, name, f"got formulation {formulation!r}; expected acoustic or elastic")
    space = _value(_model_space(field), "space:kind")
    spaces = ("planar", "axisymmetric") if formulation not in elastic else ("planar",)
    if space not in (None, *spaces):
        _fail(field, name, f"got space {space!r}; expected {' or '.join(spaces)}")
    if study_kinds is None:
        return
    if formulation == "acoustic" or space == "axisymmetric":
        if not study_kinds or study_kinds - {None, "frequency"}:
            _fail(field, name, "seven_point requires frequency studies only")
    elif None not in study_kinds and not study_kinds & {"frequency", "eigenfrequency", "transient"}:
        _fail(field, name, "seven_point requires a frequency or eigenfrequency or transient study using this field")


def _validate_gauss_3x3(field, name, formulation, study_kinds, prims):
    mass = name == "field:massQuadrature"
    allowed = _STRUCTURAL if mass else _STRUCTURAL + FORMULATIONS_BY_PHYSICS["electrostatics"]
    if formulation not in (None, *allowed):
        _fail(field, name, f"got formulation {formulation!r}; expected one of {', '.join(allowed)}")
    space = _value(_model_space(field), "space:kind")
    if space not in (None, "planar"):
        _fail(field, name, f"got space {space!r}; expected planar")
    kinds = bound_element_kinds(prims, set(_targets(field, "field:bodies")), surface=True)
    if kinds - {"quad8"}:
        _fail(field, name, f"got element kinds {sorted(kinds)}; expected quad8")
    if mass and study_kinds is not None and None not in study_kinds and not (
        study_kinds & {"frequency", "eigenfrequency", "transient"}
    ):
        _fail(field, name, "gauss_3x3 requires a frequency or eigenfrequency or transient study using this field")
    if not mass and _value(field, "field:finiteStrainLaw") is not None:
        _fail(field, name, "gauss_3x3 is incompatible with field:finiteStrainLaw")
