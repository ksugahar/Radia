"""Small-strain references and structural region validation."""

from math import cos, hypot, isfinite, sin

from .._shared.numbers import is_finite_real
from .laws import _STRUCTURAL, _cross, _fail, _model_space, _targets, _token, _value, _vector


from .registration import require_schema_registration


def stress_free_stretch(strain, fraction):
    """Return I plus the nominal strain scaled by the load-stage fraction."""
    if not is_finite_real(fraction) or not 0 <= fraction <= 1:
        raise ValueError("requires a fraction in [0, 1]")
    tensor = _strain_tensor(strain)
    return tuple(tuple((i == j) + fraction * component for j, component in enumerate(row))
                 for i, row in enumerate(tensor))


def _strain_tensor(value):
    if is_finite_real(value):
        return tuple(tuple(value if i == j else 0 for j in range(3)) for i in range(3))
    if (not hasattr(value, "__len__") or len(value) != 3
            or any(len(row) != 3 for row in value)
            or not all(isfinite(x) for row in value for x in row)
            or any(value[i][j] != value[j][i] for i in range(3) for j in range(i))):
        raise ValueError("requires a finite symmetric strain tensor or finite scalar")
    return value


def isotropic_initial_strain_stress(strain, initial_strain, young_modulus, poisson_ratio):
    """Return the isotropic small-strain Cauchy stress tensor in the strain axes."""
    strain, initial = _strain_tensor(strain), _strain_tensor(initial_strain)
    if not is_finite_real(young_modulus, positive=True) or not -1 < poisson_ratio < 0.5:
        raise ValueError("requires positive Young modulus and Poisson ratio in (-1, 0.5)")
    delta = [[strain[i][j] - initial[i][j] for j in range(3)] for i in range(3)]
    twice_shear = young_modulus / (1 + poisson_ratio)
    hydrostatic = twice_shear * poisson_ratio * sum(delta[i][i] for i in range(3)) / (1 - 2 * poisson_ratio)
    return tuple(tuple(twice_shear * delta[i][j] + (hydrostatic if i == j else 0)
                       for j in range(3)) for i in range(3))


def validate_initial_strain(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    fields = [prim for prim in prims if prim.HasAPI("FieldAPI")
              and _value(prim, "field:formulation") in _STRUCTURAL]
    for prim in prims:
        authored = {prop.GetName() for prop in prim.GetAuthoredProperties()}
        words = authored.intersection(("initialStrain:value", "initialStrain:tensor"))
        measure = "initialStrain:measure"
        scaling = "initialStrain:loadStepScaling"
        options = authored.intersection((measure, scaling))
        if not words and not options:
            continue
        matching = {field.GetPath() for field in fields
                    if not _targets(field, "field:regions")
                    or prim.GetPath() in _targets(field, "field:regions")}
        if not prim.HasAPI("RegionAPI") or not matching:
            _fail(prim, "initialStrain", "requires a region of a structural field")
        if len(words) != 1:
            _fail(prim, "initialStrain", "requires exactly one representation")
        name, = words
        value = _value(prim, name)
        if value is None or (name.endswith(":value") and not is_finite_real(value)):
            _fail(prim, name, "requires a finite strain")
        try:
            _strain_tensor(value)
        except ValueError as exc:
            _fail(prim, name, str(exc))
        nonlinear = any(
            study.HasAPI("StudyAPI") and _value(study, "study:geometricNonlinearity") is True
            and matching.intersection(_targets(study, "study:fields") or matching)
            for study in prims
        )
        if nonlinear:
            _token(prim, measure, ("nominal",))
            _token(prim, scaling, ("proportional",))
        elif options:
            _fail(prim, "initialStrain", "measure and scaling require a geometrically nonlinear study")


def shell_director(rotation, director, load_factor):
    """Rotate a reference director by the scaled, right-handed rotation vector."""
    angle = hypot(*rotation)
    if angle == 0:
        return tuple(director)
    axis = tuple(component / angle for component in rotation)
    cosine, sine = cos(load_factor * angle), sin(load_factor * angle)
    projection = sum(a * b for a, b in zip(axis, director))
    return tuple(cosine * d + sine * cross + (1 - cosine) * projection * a
                 for d, cross, a in zip(director, _cross(axis, director), axis))


def validate_sheets(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    sheet_model = "region:sheetModel"
    surface = "region:sheetReferenceSurface"
    shear = "region:transverseShear"
    rotation = "boundary:shellRotation"
    active = "boundary:shellRotationActive"
    moment = "boundary:edgeMomentResultant"
    for prim in stage.Traverse():
        authored = {prop.GetName() for prop in prim.GetAuthoredProperties()}
        if authored.intersection((sheet_model, surface, shear)):
            if (not prim.HasAPI("RegionAPI") or _value(prim, "region:thickness") is None
                    or _value(_model_space(prim), "space:kind") != "three_dimensional"):
                _fail(prim, sheet_model, "requires a region with thickness in three-dimensional space")
            model = _value(prim, sheet_model)
            if sheet_model in authored:
                _token(prim, sheet_model, ("shell", "membrane"))
            if surface in authored:
                _token(prim, surface, ("mid_surface",))
            if shear in authored:
                if model != "shell":
                    _fail(prim, shear, "requires sheetModel shell")
                _token(prim, shear, ("included", "neglected"))
        kind = _value(prim, "boundary:kind")
        if kind == "prescribed_shell_rotation" or authored.intersection((rotation, active)):
            if not prim.HasAPI("BoundaryConditionAPI") or kind != "prescribed_shell_rotation":
                _fail(prim, rotation, "requires prescribed_shell_rotation")
            if not _vector(_value(prim, rotation)):
                _fail(prim, rotation, "requires a finite rotation vector")
            flags = _value(prim, active)
            if flags is None or len(flags) != 3:
                _fail(prim, active, "requires three activation flags")
        if moment in authored:
            if not prim.HasAPI("BoundaryConditionAPI") or kind != "edge_load":
                _fail(prim, moment, "requires edge_load")
            if not _vector(_value(prim, moment)):
                _fail(prim, moment, "requires a finite moment vector")
