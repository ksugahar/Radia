"""Versioned validation and reference calculations for field couplings."""

from .registration import require_schema_registration

from math import sqrt

from .laws import _fail, _require_fields, _targets, _token, _value
from .materials import FORMULATIONS_BY_PHYSICS as FORMULATIONS

_THERMAL = FORMULATIONS["heat transfer"]
_ELASTIC = FORMULATIONS["elasticity"]
_STRUCTURAL = _ELASTIC + FORMULATIONS["piezoelectricity"]
_MAGNETIC = FORMULATIONS["magnetostatics"] + FORMULATIONS["magnetodynamics"]
_ELECTROSTATIC = FORMULATIONS["electrostatics"]
_CONDUCTION = FORMULATIONS["electric currents"]
_ELECTROMAGNETIC = (
    _MAGNETIC + _ELECTROSTATIC + _CONDUCTION
    + FORMULATIONS["piezoelectricity"] + FORMULATIONS["electromagnetic waves"]
)
_FLUID = FORMULATIONS["fluid flow"]
_ACOUSTIC = FORMULATIONS["acoustics"]
_ALL_FIELDS = tuple(form for forms in FORMULATIONS.values() for form in forms)
_ENDPOINTS = {
    "temperature": (_THERMAL, _ELASTIC + _ELECTROMAGNETIC + _FLUID),
    "joule_heating": (_CONDUCTION + _MAGNETIC, _THERMAL),
    "electromagnetic_loss": (_ELECTROMAGNETIC, _THERMAL),
    "magnetic_force": (_MAGNETIC, _STRUCTURAL),
    "lorentz_force": (_MAGNETIC, _STRUCTURAL),
    "electrostatic_force": (_ELECTROSTATIC, _STRUCTURAL),
    "fluid_traction": (_FLUID, _STRUCTURAL),
    "structural_velocity": (_STRUCTURAL, _ACOUSTIC),
    "acoustic_pressure": (_ACOUSTIC, _STRUCTURAL),
    "displacement": (_STRUCTURAL, _ALL_FIELDS),
    # The existing solid law checks that exactly one field is thermal.
    "thermoelastic_damping": (_ELASTIC + _THERMAL, _ELASTIC + _THERMAL),
}
_LOSS_COMPONENTS = ("conduction", "hysteresis", "lamination_eddy", "excess", "dielectric", "total_core_loss")
_FORCE_QUANTITIES = ("magnetic_force", "lorentz_force", "electrostatic_force")
_FORCE_REPRESENTATIONS = ("body_force_density", "surface_traction", "nodal_force")
_LOSS_QUANTITIES = ("joule_heating", "electromagnetic_loss")
_PHASOR_MODES = ("period_average", "harmonic", "second_harmonic")
_DIRECTIONS = ("one_way", "two_way")
_TEMPORAL_MODES = ("stationary", "instantaneous", *_PHASOR_MODES)


def _endpoint(stage, prim, name, formulations):
    fields = _require_fields(stage, prim, name, formulations)
    if len(fields) != 1:
        _fail(prim, name, "requires exactly one field")
    return fields[0].GetPath()


def _validate_options(prim, quantity, source, frequency_studies):
    name = "coupling:lossComponents"
    components = _value(prim, name)
    if components is not None:
        if quantity != "electromagnetic_loss":
            _fail(prim, name, "requires electromagnetic_loss")
        if not components or len(set(components)) != len(components):
            _fail(prim, name, "requires nonempty, distinct components")
        if any(component not in _LOSS_COMPONENTS for component in components):
            _fail(prim, name, f"expected components from {', '.join(_LOSS_COMPONENTS)}")
        if "total_core_loss" in components and set(components).intersection(
                ("hysteresis", "lamination_eddy", "excess")):
            _fail(prim, name, "total_core_loss cannot be combined with separate core-loss components")
        if list(components) == ["conduction"]:
            _fail(prim, name, "use joule_heating for conduction loss alone")

    name = "coupling:forceRepresentation"
    if _value(prim, name) is not None:
        if quantity not in _FORCE_QUANTITIES:
            _fail(prim, name, "requires magnetic_force, lorentz_force or electrostatic_force")
        representation = _token(prim, name, _FORCE_REPRESENTATIONS)
        if quantity == "lorentz_force" and representation == "surface_traction":
            _fail(prim, name, "lorentz_force does not support surface_traction")

    name = "coupling:temporalMode"
    if _value(prim, name) is not None:
        if quantity == "thermoelastic_damping":
            _fail(prim, name, "not used with thermoelastic_damping")
        mode = _token(prim, name, _TEMPORAL_MODES)
        if mode == "harmonic" and quantity in _LOSS_QUANTITIES:
            _fail(prim, name, "harmonic is invalid for quadratic losses")
        if mode == "second_harmonic" and quantity not in _FORCE_QUANTITIES + _LOSS_QUANTITIES:
            _fail(prim, name, "second_harmonic requires an electromagnetic force or loss")
        if mode in _PHASOR_MODES:
            for study, fields in frequency_studies:
                if not fields or source in fields:
                    _token(study, "study:phasorAmplitude", ("peak", "rms"))


def validate_coupling_laws(stage):
    """Check the field coupling vocabulary for ModelIR 1.1 and later."""
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return

    prims = list(stage.Traverse())
    frequency_studies = [
        (prim, _targets(prim, "study:fields"))
        for prim in prims
        if prim.HasAPI("StudyAPI") and _value(prim, "study:kind") == "frequency"
    ]
    directed = {}
    name = "coupling:direction"
    for prim in prims:
        if not prim.HasAPI("CouplingAPI"):
            continue
        quantity = _token(prim, "coupling:quantity", _ENDPOINTS)
        source_forms, target_forms = _ENDPOINTS[quantity]
        source = _endpoint(stage, prim, "coupling:sourceField", source_forms)
        target = _endpoint(stage, prim, "coupling:targetField", target_forms)
        if source == target:
            _fail(prim, "coupling:targetField", "requires a field different from the source")
        _validate_options(prim, quantity, source, frequency_studies)
        if _value(prim, name) is not None:
            if quantity == "thermoelastic_damping":
                _fail(prim, name, "not used with thermoelastic_damping")
            direction = _token(prim, name, _DIRECTIONS)
            directed.setdefault((source, target), []).append((prim, direction))

    for (source, target), couplings in directed.items():
        reverse = {direction for _, direction in directed.get((target, source), ())}
        for prim, direction in couplings:
            if "one_way" in reverse or (direction == "one_way" and reverse):
                _fail(prim, name, "opposite couplings cannot include one_way")
            if direction == "two_way" and "two_way" not in reverse:
                _fail(prim, name, "two_way requires an opposite two_way coupling")


def period_average_product(a, b, amplitude):
    """Return the mean product of two sinusoids with peak or RMS phasors."""
    product = (a * b.conjugate()).real
    if amplitude == "peak":
        return product / 2
    if amplitude == "rms":
        return product
    raise ValueError("amplitude must be peak or rms")


def second_harmonic_product(a, b, amplitude):
    """Return the twice-frequency phasor under the input amplitude convention."""
    product = a * b
    if amplitude == "peak":
        return product / 2
    if amplitude == "rms":
        return product / sqrt(2)
    raise ValueError("amplitude must be peak or rms")


def fluid_traction(pressure, viscous_stress, normal):
    """Return -p n + tau n for a unit normal pointing from solid to fluid."""
    return tuple(
        -pressure * component + sum(stress * axis for stress, axis in zip(row, normal, strict=True))
        for component, row in zip(normal, viscous_stress, strict=True)
    )
