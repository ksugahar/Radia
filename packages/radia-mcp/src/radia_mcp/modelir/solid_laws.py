"""Joint loads and isotropic thermoelastic coupling in ModelIR."""

from .registration import require_schema_registration

from math import hypot, isfinite

from .laws import _attribute_number, _fail, _prim, _require_fields, _targets, _value, _vector
from .materials import FORMULATIONS_BY_PHYSICS


def joint_load_forces(primary, secondary, force):
    """Return the opposing forces on the primary and secondary support sets."""
    if not _vector(primary) or not _vector(secondary) or not isfinite(force):
        raise ValueError("requires finite centroids and force")
    delta = tuple(b - a for a, b in zip(primary, secondary))
    distance = hypot(*delta)
    if distance == 0:
        raise ValueError("joint support centroids coincide")
    pull = tuple(force * (component / distance) for component in delta)
    return pull, tuple(-component for component in pull)


def thermoelastic_heat_source(temperature, expansion, lame_lambda, shear_modulus, dilation_rate):
    """Return the isotropic thermoelastic heat source in W/m^3."""
    if (not all(map(isfinite, (temperature, expansion, lame_lambda, shear_modulus, dilation_rate)))
            or temperature <= 0):
        raise ValueError("requires finite inputs and positive reference temperature")
    return -temperature * expansion * (3 * lame_lambda + 2 * shear_modulus) * dilation_rate


def _joint_load(stage, boundary):
    _require_fields(stage, boundary, "boundary:field", FORMULATIONS_BY_PHYSICS["elasticity"])
    primary = _targets(boundary, "boundary:supports")
    secondary = _targets(boundary, "boundary:pairedSupport")
    if (not primary or not secondary or set(primary).intersection(secondary)
            or any(not _prim(stage, path) for path in (*primary, *secondary))):
        _fail(boundary, "boundary:pairedSupport", "requires nonempty disjoint existing support sets")
    _attribute_number(boundary, "boundary:jointForce")
    if _value(boundary, "boundary:jointLateralConstraint") is None:
        _fail(boundary, "boundary:jointLateralConstraint", "requires an authored boolean")


def _thermoelastic(stage, coupling, studies, regions):
    fields = []
    for role in ("sourceField", "targetField"):
        name = "coupling:" + role
        selected = _require_fields(stage, coupling, name, (
            *FORMULATIONS_BY_PHYSICS["elasticity"], *FORMULATIONS_BY_PHYSICS["heat transfer"],
        ))
        if len(selected) != 1:
            _fail(coupling, name, "requires exactly one field")
        fields.extend(selected)
    elastic = [field for field in fields if _value(field, "field:formulation") == "elastic"]
    if len(elastic) != 1:
        _fail(coupling, "coupling:quantity", "requires one elastic and one thermal field")
    paths = {field.GetPath() for field in fields}
    if not any(_value(study, "study:kind") in ("frequency", "eigenfrequency")
               and (not (selected := _targets(study, "study:fields")) or paths.issubset(selected))
               for study in studies):
        _fail(coupling, "coupling:quantity", "requires a frequency or eigenfrequency study with both fields")
    _attribute_number(coupling, "coupling:referenceTemperature", positive=True)
    selected = _targets(elastic[0], "field:regions")
    for region in regions:
        if selected and region.GetPath() not in selected:
            continue
        for path in _targets(region, "region:material"):
            material = _prim(stage, path)
            if any(_value(material, name) is not None for name in (
                    "elastic:stiffnessTensor", "material:thermalExpansionCoefficientTensor")):
                _fail(coupling, "coupling:quantity", "requires isotropic thermoelastic material")


def validate_solid_laws(stage):
    """Check version 1.1 structural joint loads and thermoelastic damping."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    studies = [p for p in prims if p.HasAPI("StudyAPI")]
    regions = [p for p in prims if p.HasAPI("RegionAPI")]
    for prim in prims:
        if _value(prim, "boundary:kind") == "joint_load":
            _joint_load(stage, prim)
        else:
            for name in ("boundary:jointForce", "boundary:jointLateralConstraint"):
                if _value(prim, name) is not None:
                    _fail(prim, name, "requires boundary:kind joint_load")
        if prim.HasAPI("CouplingAPI") and _value(prim, "coupling:quantity") == "thermoelastic_damping":
            _thermoelastic(stage, prim, studies, regions)
        elif _value(prim, "coupling:referenceTemperature") is not None:
            _fail(prim, "coupling:referenceTemperature", "requires thermoelastic_damping coupling")
