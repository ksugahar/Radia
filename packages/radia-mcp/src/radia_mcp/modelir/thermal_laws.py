"""Thermal metadata and scalar reference laws for ModelIR 1.1."""

from math import isfinite

from .._shared.numbers import is_finite_real
from .laws import (
    _FILM_REL, _attribute_number, _check_film_rows, _fail, _prim, _require_fields,
    _targets, _temperature_table_value, _token, _value,
)
from .materials import FORMULATIONS_BY_PHYSICS
from .registration import require_schema_registration

_THERMAL = FORMULATIONS_BY_PHYSICS["heat transfer"]
_EMISSIVITY = "boundary:surfaceEmissivityTable"


STEFAN_BOLTZMANN = 5.670374419e-8  # W/(m^2 K^4)


def validate_surface_radiation_parameters(emissivity, ambient_temperature):
    if not is_finite_real(emissivity, nonnegative=True) or emissivity > 1:
        raise ValueError("surface_emissivity must be finite and within [0, 1]")
    if not is_finite_real(ambient_temperature, positive=True):
        raise ValueError("radiation_ambient_temperature must be finite and positive")


def surface_radiation_flux(temperature, ambient_temperature, emissivity, stefan_boltzmann=STEFAN_BOLTZMANN):
    """Return outward radiative flux in W/m^2 to a black ambient."""
    validate_surface_radiation_parameters(emissivity, ambient_temperature)
    if not is_finite_real(temperature, nonnegative=True):
        raise ValueError("surface temperature must be finite and nonnegative")
    if not is_finite_real(stefan_boltzmann, positive=True):
        raise ValueError("Stefan-Boltzmann constant must be finite and positive")
    return emissivity * stefan_boltzmann * (temperature**4 - ambient_temperature**4)


def power_law_film_flux(temperature, ambient, coefficient, exponent):
    """Return signed outward heat flux in W/m^2."""
    if not all(map(isfinite, (temperature, ambient, coefficient, exponent))) or coefficient <= 0 or exponent < 0:
        raise ValueError("requires finite inputs, a positive coefficient and a nonnegative exponent")
    delta = temperature - ambient
    return coefficient * abs(delta)**exponent * delta


def _check_emissivity_rows(temperatures, values):
    _check_film_rows(temperatures, values)
    if any(value > 1 for value in values):
        raise ValueError("requires emissivities between zero and one")


def evaluate_surface_emissivity(temperature, temperatures, values, *, interpolation="linear",
                                lower_extrapolation=None, upper_extrapolation=None):
    """Evaluate dimensionless emissivity at the surface temperature."""
    _check_emissivity_rows(temperatures, values)
    if not isfinite(temperature):
        raise ValueError("requires finite surface temperature")
    value = _temperature_table_value(temperature, temperatures, values, interpolation,
                                     lower_extrapolation, upper_extrapolation)
    if not 0 <= value <= 1:
        raise ValueError("extrapolated emissivity is outside [0, 1]")
    return value


def next_state(state, sensor, lower, upper):
    """Return the thermostat state after evaluating the sensor."""
    if (state not in ("on", "off") or not all(map(isfinite, (sensor, lower, upper)))
            or not 0 < lower < upper):
        raise ValueError("requires a valid state, finite sensor and increasing positive limits")
    if sensor > upper:
        return "off"
    if sensor < lower:
        return "on"
    return state


def _validate_power_law(stage, prim):
    model = "boundary:convectionModel"
    coefficient, exponent = "boundary:filmCoefficient", "boundary:filmExponent"
    if _value(prim, model) != "power_law_film":
        for name in (coefficient, exponent):
            if _value(prim, name) is not None:
                _fail(prim, name, "requires power_law_film")
        return
    if not prim.HasAPI("BoundaryConditionAPI"):
        _fail(prim, model, "requires BoundaryConditionAPI")
    if _value(prim, "boundary:kind") not in (None, "convection"):
        _fail(prim, model, "power_law_film requires boundary:kind convection")
    _require_fields(stage, prim, "boundary:field", _THERMAL)
    _attribute_number(prim, coefficient, positive=True)
    _attribute_number(prim, exponent, nonnegative=True)
    _attribute_number(prim, "boundary:ambientTemperature", positive=True)
    if _targets(prim, _FILM_REL) or any(_value(prim, "boundary:" + suffix) is not None
                                       for suffix in ("heatTransferCoefficient", "plateFactor", "characteristicLength")):
        _fail(prim, model, "incompatible with linear film and plate inputs")


def _validate_emissivity(stage, prim):
    targets = _targets(prim, _EMISSIVITY)
    relationship = prim.GetRelationship(_EMISSIVITY)
    if not relationship or not relationship.HasAuthoredTargets():
        return
    if not prim.HasAPI("BoundaryConditionAPI"):
        _fail(prim, _EMISSIVITY, "requires BoundaryConditionAPI")
    if _value(prim, "boundary:kind") not in (None, "convection", "surface_radiation"):
        _fail(prim, _EMISSIVITY, "requires boundary:kind surface_radiation or convection")
    _require_fields(stage, prim, "boundary:field", _THERMAL)
    if _value(prim, "boundary:surfaceEmissivity") is not None:
        _fail(prim, _EMISSIVITY, "incompatible with surfaceEmissivity")
    table = _prim(stage, targets[0]) if len(targets) == 1 else None
    if not table or not table.HasAPI("PropertyTableAPI"):
        _fail(prim, _EMISSIVITY, "requires one PropertyTableAPI target")
    for name, value in (("independentQuantity", "temperature"), ("independentUnit", "K"),
                        ("temperatureMeaning", "surface"), ("dependentUnit", "1")):
        _token(table, "table:" + name, (value,))
    try:
        _check_emissivity_rows(_value(table, "table:inputs") or (), _value(table, "table:values") or ())
    except ValueError as error:
        _fail(table, "table:inputs/table:values", str(error))


def _validate_thermostat(stage, prim, studies):
    from .flow_laws import _region_materials

    prefix = "distributedSource:thermostat"
    regions, statistic, lower, upper, state, evaluation = (
        prefix + name for name in ("Regions", "Statistic", "LowerTemperature",
                                   "UpperTemperature", "InitialState", "Evaluation")
    )
    targets = _targets(prim, regions)
    relationship = prim.GetRelationship(regions)
    if (not (relationship and relationship.HasAuthoredTargets())
            and all(_value(prim, name) is None for name in (statistic, lower, upper, state, evaluation))):
        return
    if not prim.HasAPI("DistributedSourceAPI") or all(
        _value(prim, "distributedSource:" + name) is None for name in ("totalHeatPower", "volumetricHeating")
    ):
        _fail(prim, regions, "requires a distributed heat source")
    fields = _require_fields(stage, prim, "source:field", _THERMAL)
    for field in fields:
        valid_regions = {region.GetPath() for region, _ in _region_materials(stage, field, stage.Traverse())}
        if not targets or not set(targets).issubset(valid_regions):
            _fail(prim, regions, "requires regions of the same thermal field")
        applicable = [study for study in studies if not (selected := _targets(study, "study:fields"))
                      or field.GetPath() in selected]
        if not applicable or any(_value(study, "study:kind") != "transient" for study in applicable):
            _fail(prim, regions, "requires transient studies")
    _token(prim, statistic, ("maximum", "minimum", "volume_average"))
    _token(prim, state, ("on", "off"))
    if _value(prim, evaluation) is not None:
        _token(prim, evaluation, ("previous_step", "current_step"))
    if _attribute_number(prim, lower, positive=True) >= _attribute_number(prim, upper, positive=True):
        _fail(prim, upper, "must exceed the lower temperature")


def validate_thermal_laws(stage):
    require_schema_registration()
    from .plate_convection import validate_plate_convection
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    studies = [prim for prim in stage.Traverse() if prim.HasAPI("StudyAPI")]
    constant = "study:stefanBoltzmannConstant"
    for study in studies:
        if not study.GetAttribute(constant).HasAuthoredValueOpinion():
            continue
        value = _value(study, constant)
        if not is_finite_real(value, positive=True):
            _fail(study, constant, f"got {value!r}; expected a finite positive constant")
        paths = _targets(study, "study:fields")
        formulations = [_value(_prim(stage, path), "field:formulation") for path in paths]
        if formulations and all(formulations) and not set(formulations).intersection(_THERMAL):
            _fail(study, constant, f"got formulations {formulations!r}; expected a thermal field")
    for prim in stage.Traverse():
        validate_plate_convection(prim)
        _validate_power_law(stage, prim)
        _validate_emissivity(stage, prim)
        _validate_thermostat(stage, prim, studies)
