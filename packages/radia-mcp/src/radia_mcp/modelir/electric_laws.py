"""Hall and electrode deposit reference laws and validation."""

from .registration import require_schema_registration

from math import hypot, isfinite, tau

from .laws import _EPSILON_0, _attribute_number, _cross, _fail, _model_space, _plane_unit_normal, _value, _vector
from .materials import FORMULATIONS_BY_PHYSICS


def _angular_frequency(frequency, convention):
    if convention not in ("exp(+jwt)", "exp(-jwt)"):
        raise ValueError("unknown phasor time convention")
    omega = tau * frequency
    if not isfinite(omega) or omega <= 0:
        raise ValueError("frequency must be finite and positive")
    return omega, 1 if convention == "exp(+jwt)" else -1


def _lossy_relative_permittivity(relative_permittivity, loss_tangent, sign):
    if not isfinite(relative_permittivity):
        raise ValueError("relative permittivity must be finite")
    if not isfinite(loss_tangent) or loss_tangent < 0:
        raise ValueError("loss tangent must be finite and nonnegative")
    return complex(relative_permittivity, -sign * relative_permittivity * loss_tangent)


def complex_conductivity(frequency, conductivity, relative_permittivity, convention="exp(+jwt)", *,
                         loss_tangent=0.0):
    """Return scalar complex conductivity for a frequency in Hz."""
    omega, sign = _angular_frequency(frequency, convention)
    if not isfinite(conductivity) or conductivity < 0:
        raise ValueError("conductivity must be finite and nonnegative")
    permittivity = _lossy_relative_permittivity(relative_permittivity, loss_tangent, sign)
    return conductivity + sign * 1j * omega * _EPSILON_0 * permittivity


def _hall_vector(resistivity, hall_coefficient, magnetic_flux_density, vector):
    if (not isfinite(resistivity) or resistivity <= 0 or not isfinite(hall_coefficient)
            or not _vector(magnetic_flux_density) or not _vector(vector)):
        raise ValueError("requires positive isotropic resistivity and finite Hall inputs")
    return tuple(hall_coefficient * b for b in magnetic_flux_density)


def hall_electric_field(resistivity, hall_coefficient, magnetic_flux_density, current_density):
    """Return E from J for the isotropic Hall law."""
    h = _hall_vector(resistivity, hall_coefficient, magnetic_flux_density, current_density)
    return tuple(resistivity * j + term for j, term in zip(current_density, _cross(h, current_density)))


def hall_current_density(resistivity, hall_coefficient, magnetic_flux_density, electric_field):
    """Invert the isotropic Hall law to return J from E."""
    h = _hall_vector(resistivity, hall_coefficient, magnetic_flux_density, electric_field)
    rho = resistivity
    denominator = rho**2 + sum(component**2 for component in h)
    projection = sum(b * e for b, e in zip(h, electric_field))
    return tuple((rho * e - cross + b * projection / rho) / denominator
                 for e, cross, b in zip(electric_field, _cross(h, electric_field), h))


def plating_growth_rate(equivalent, density, efficiency, current_magnitude):
    """Return the normal deposit growth speed in m/s."""
    if (not all(map(isfinite, (equivalent, density, efficiency, current_magnitude)))
            or equivalent <= 0 or density <= 0 or not 0 < efficiency <= 1 or current_magnitude < 0):
        raise ValueError("invalid deposit properties or current magnitude")
    return efficiency * equivalent * current_magnitude / density


def validate_electric_laws(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    coefficient, flux = "material:hallCoefficient", "field:hallMagneticFluxDensity"
    equivalent, density, efficiency = ("boundary:electrochemicalEquivalent",
                                       "boundary:depositDensity", "boundary:currentEfficiency")
    for prim in stage.Traverse():
        if _value(prim, coefficient) is not None:
            if not prim.HasAPI("MaterialAPI"):
                _fail(prim, coefficient, "requires MaterialAPI")
            _attribute_number(prim, coefficient)
        magnetic_flux = _value(prim, flux)
        if magnetic_flux is not None:
            if not prim.HasAPI("FieldAPI") or _value(prim, "field:formulation") not in FORMULATIONS_BY_PHYSICS["electric currents"]:
                _fail(prim, flux, "requires an electric currents field")
            if not _vector(magnetic_flux):
                _fail(prim, flux, "requires a finite vector")
            space = _model_space(prim)
            kind = _value(space, "space:kind")
            if kind == "axisymmetric":
                _fail(prim, flux, "Hall law is undefined in axisymmetric space")
            if kind == "planar" and (hypot(*_cross(magnetic_flux, _plane_unit_normal(space)))
                                     > 1e-9 * hypot(*magnetic_flux)):
                _fail(prim, flux, "planar Hall flux density must be along the plane normal")
        if any(_value(prim, name) is not None for name in (equivalent, density, efficiency)):
            if not prim.HasAPI("BoundaryConditionAPI") or _value(prim, "boundary:kind") != "electrode_kinetics":
                _fail(prim, equivalent, "requires electrode_kinetics")
            _attribute_number(prim, equivalent, positive=True)
            _attribute_number(prim, density, positive=True)
            if _attribute_number(prim, efficiency, positive=True) > 1:
                _fail(prim, efficiency, "must not exceed one")
