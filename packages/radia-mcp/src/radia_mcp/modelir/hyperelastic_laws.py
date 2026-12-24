"""Isochoric neo-Hookean material descriptions and reference responses."""

import numpy as np

from .laws import _STRUCTURAL, _attribute_number, _fail, _targets, _token, _value

from .registration import require_schema_registration

_LAW = "hyperelastic:law"
_VOLUME = "hyperelastic:volumetricLaw"
_SHEAR = "hyperelastic:initialShearModulus"
_BULK = "hyperelastic:initialBulkModulus"
_LINEAR = {
    "elastic:youngModulus", "elastic:poissonRatio", "elastic:stiffnessTensor",
    "elastic:stiffnessTemperatures", "elastic:stiffnessTemperatureValues",
    "elastic:stiffnessTemperatureInterpolation",
}


def _kinematics(deformation_gradient):
    gradient = np.asarray(deformation_gradient, dtype=float)
    if gradient.shape != (3, 3) or not np.isfinite(gradient).all():
        raise ValueError("requires a finite 3x3 deformation gradient")
    jacobian = np.linalg.det(gradient)
    if not np.isfinite(jacobian) or jacobian <= 0:
        raise ValueError("requires a positive finite determinant")
    tensor = gradient @ gradient.T
    return jacobian, tensor, np.trace(tensor)


def neo_hookean_energy_density(deformation_gradient, shear_modulus, bulk_modulus):
    """Return strain energy per unit reference volume."""
    jacobian, _, invariant = _kinematics(deformation_gradient)
    return (shear_modulus / 2 * (jacobian ** (-2 / 3) * invariant - 3)
            + bulk_modulus / 2 * (jacobian - 1) ** 2)


def neo_hookean_cauchy_stress(deformation_gradient, shear_modulus, bulk_modulus):
    """Return the Cauchy stress tensor in the deformed configuration."""
    jacobian, tensor, invariant = _kinematics(deformation_gradient)
    identity = np.eye(3)
    return (shear_modulus * jacobian ** (-5 / 3) * (tensor - invariant / 3 * identity)
            + bulk_modulus * (jacobian - 1) * identity)


def validate_hyperelastic_laws(stage):
    require_schema_registration()
    from .creep_laws import _COEFFICIENTS
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    prims = list(stage.Traverse())
    materials = set()
    for prim in prims:
        authored = {prop.GetName() for prop in prim.GetAuthoredProperties()}
        hyperelastic = {name for name in authored if name.startswith("hyperelastic:")}
        if not hyperelastic:
            continue
        if not prim.HasAPI("MaterialAPI") or not prim.HasAPI("HyperelasticMaterialAPI"):
            _fail(prim, _LAW, "requires MaterialAPI and HyperelasticMaterialAPI")
        for name in sorted(hyperelastic - {_LAW, _VOLUME, _SHEAR, _BULK}):
            _fail(prim, name, "unknown hyperelastic property")
        _token(prim, _LAW, ("neo_hookean_isochoric",))
        _token(prim, _VOLUME, ("quadratic_volume_ratio",))
        _attribute_number(prim, _SHEAR, positive=True)
        _attribute_number(prim, _BULK, positive=True)
        for name in sorted(authored):
            if name in _LINEAR or name.startswith(("prony:", "creep:")):
                _fail(prim, name, "incompatible with a hyperelastic law")
        materials.add(prim.GetPath())
    for prim in prims:
        for target in _targets(prim, "table:dependentProperty"):
            if target.GetPrimPath() in materials and target.name in (*_COEFFICIENTS, *_LINEAR):
                _fail(prim, "table:dependentProperty", "incompatible with a hyperelastic law")

    structural_fields = _fields_with_hyperelastic_material(prims, materials)
    for study in prims:
        if study.HasAPI("StudyAPI") and structural_fields.intersection(
                _targets(study, "study:fields") or structural_fields):
            base = _targets(study, "study:linearizationStudy")
            if _value(study, "study:kind") == "eigenfrequency" and base:
                study = stage.GetPrimAtPath(base[0])
            _require_geometric_nonlinearity(study)


def _fields_with_hyperelastic_material(prims, materials):
    regions = {prim.GetPath() for prim in prims if prim.HasAPI("RegionAPI")
               and materials.intersection(_targets(prim, "region:material"))}
    return {
        field.GetPath() for field in prims
        if field.HasAPI("FieldAPI") and _value(field, "field:formulation") in _STRUCTURAL
        and regions.intersection(_targets(field, "field:regions") or regions)
    }


def _require_geometric_nonlinearity(study):
    name = "study:geometricNonlinearity"
    if _value(study, name) is not True:
        _fail(study, name, "requires true when using a hyperelastic material")
