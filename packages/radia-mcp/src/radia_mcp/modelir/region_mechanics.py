"""Small-strain references and structural region validation."""

from math import isfinite

from .._shared.numbers import is_finite_real
from .laws import _STRUCTURAL, _fail, _targets, _value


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
        if not words:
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
        for study in prims:
            if (study.HasAPI("StudyAPI") and _value(study, "study:geometricNonlinearity") is True
                    and matching.intersection(_targets(study, "study:fields") or matching)):
                _fail(prim, name, "incompatible with study:geometricNonlinearity")
