"""Prony relaxation and temperature shift descriptions."""

from .registration import require_schema_registration
from itertools import pairwise
from math import exp, expm1, fsum, isfinite

from .laws import _attribute_number, _check_rows, _fail, _prim, _targets, _token, _value


def _check_series(ratios, times):
    if ratios is None or times is None or not ratios or len(ratios) != len(times):
        raise ValueError("requires nonempty ratios and times of equal length")
    if any(not isfinite(ratio) or ratio <= 0 for ratio in ratios) or fsum(ratios) > 1:
        raise ValueError("requires positive ratios with sum at most one")
    if (any(not isfinite(time) or time <= 0 for time in times)
            or any(a >= b for a, b in pairwise(times))):
        raise ValueError("requires positive, strictly increasing relaxation times")


def relaxation_modulus(instantaneous, ratios, times, elapsed):
    """Evaluate a shear or bulk Prony series at elapsed reduced time."""
    _check_series(ratios, times)
    if not isfinite(instantaneous) or instantaneous <= 0 or not isfinite(elapsed) or elapsed < 0:
        raise ValueError("requires positive modulus and nonnegative elapsed time")
    relaxing = fsum(ratio * exp(-elapsed / time) for ratio, time in zip(ratios, times))
    return instantaneous * (1 - fsum(ratios) + relaxing)


def hereditary_increment(history, ratio, time, reduced_increment, stress_increment):
    """Update one Prony term for a constant rate of instantaneous stress."""
    x = reduced_increment / time
    weight = -expm1(-x) / x if x else 1
    return exp(-x) * history + ratio * weight * stress_increment


def validate_hereditary_integration(stage, study):
    name = "study:hereditaryIntegration"
    if _value(study, name) is None:
        return
    _token(study, name, ("exponential_constant_rate",))
    kind = _value(study, "study:kind")
    if kind not in (None, "transient", "stationary"):
        _fail(study, name, "requires a transient study or timed stationary load steps")
    times = _value(study, "study:loadStepTimes")
    if kind == "stationary" and not times:
        _fail(study, name, "requires timed stationary load steps")

    materials = []
    incomplete = not _targets(study, "study:fields")
    for field_path in _targets(study, "study:fields"):
        field = _prim(stage, field_path)
        formulation = _value(field, "field:formulation")
        if formulation is None:
            incomplete = True
        if formulation != "elastic":
            continue
        regions = _targets(field, "field:regions")
        incomplete |= not regions
        for region_path in regions:
            region = _prim(stage, region_path)
            strain = _value(region, "initialStrain:value")
            tensor = _value(region, "initialStrain:tensor")
            if strain or (tensor is not None and any(value for row in tensor for value in row)):
                _fail(region, name, "incompatible with nonzero initial strain")
            links = _targets(region, "region:material")
            incomplete |= not links
            for link in links:
                material = _prim(stage, link)
                incomplete |= not material
                materials.append(material)
    if not incomplete and not any(_value(m, "prony:deviatoricRatios") for m in materials):
        _fail(study, name, "requires a Prony material on a selected elastic field")


def wlf_log_shift(c1, c2, temperature, reference):
    delta = temperature - reference
    denominator = c2 + delta
    if denominator <= 0:
        raise ValueError(f"WLF temperature must exceed {reference - c2:g} K (Tref - C2)")
    return -c1 * delta / denominator


def wlf_two_branch_log_shift(c1, c2, c1_below, c2_below, temperature, reference):
    """Evaluate log10(aT), using the lower coefficient pair below reference."""
    if temperature < reference:
        # Both lower-branch coefficients are negative. Use the temperature
        # drop from reference with a positive denominator for this branch.
        return wlf_log_shift(c1_below, -c2_below, reference, temperature)
    return wlf_log_shift(c1, c2, temperature, reference)


def arrhenius_log_shift(activation_energy, temperature, reference):
    return activation_energy / 8.314462618 * (1 / temperature - 1 / reference)


def _validate_shift(stage, prim, values, paths, authored):
    law = values["shiftLaw"]
    reference = "prony:referenceTemperature"
    if values["referenceTemperature"] is not None or law in ("wlf", "wlf_two_branch", "arrhenius", "table"):
        _attribute_number(prim, reference, positive=True)
    if law is not None:
        _token(prim, "prony:shiftLaw", ("none", "wlf", "wlf_two_branch", "arrhenius", "table"))
    permitted = {
        None: {"referenceTemperature"},
        "none": set(),
        "wlf": {"referenceTemperature", "wlfC1", "wlfC2"},
        "wlf_two_branch": {"referenceTemperature", "wlfC1", "wlfC2", "wlfC1Below", "wlfC2Below"},
        "arrhenius": {"referenceTemperature", "activationEnergy"},
        "table": {"referenceTemperature", "shiftTable"},
    }[law]
    for name in ("referenceTemperature", "wlfC1", "wlfC2", "activationEnergy", "shiftTable"):
        if values[name] is not None and name not in permitted:
            _fail(prim, "prony:" + name, "incompatible with the authored shift law")
    if law in ("wlf", "wlf_two_branch"):
        _attribute_number(prim, "prony:wlfC1", positive=law == "wlf_two_branch")
        _attribute_number(prim, "prony:wlfC2", positive=True)
    for name in ("prony:wlfC1Below", "prony:wlfC2Below"):
        if law == "wlf_two_branch":
            if _attribute_number(prim, name) >= 0:
                _fail(prim, name, "requires a negative coefficient")
        elif name in authored:
            _fail(prim, name, "incompatible with the authored shift law")
    if law == "arrhenius":
        _attribute_number(prim, "prony:activationEnergy")
    if law == "table":
        table = _prim(stage, paths[0]) if len(paths) == 1 else None
        if (not table or not table.HasAPI("PropertyTableAPI")
                or _value(table, "table:independentQuantity") != "temperature"
                or _value(table, "table:independentUnit") != "K"):
            _fail(prim, "prony:shiftTable", "requires one log10 shift table over temperature in K")
        try:
            temperatures = _value(table, "table:inputs")
            _check_rows(temperatures, _value(table, "table:values"), control_points=False)
        except ValueError as error:
            _fail(table, "table:inputs/table:values", str(error))
        if temperatures[0] <= 0:
            _fail(table, "table:inputs", "requires positive absolute temperatures")


def validate_prony_laws(stage):
    require_schema_registration()
    from .usd_io import _stage_version

    version = _stage_version(stage, optional=True)
    if version is not None and version < (1, 1, 0):
        return
    names = ("deviatoricRatios", "deviatoricTimes", "bulkRatios", "bulkTimes",
             "shiftLaw", "referenceTemperature", "wlfC1", "wlfC2", "activationEnergy")
    for prim in stage.Traverse():
        if (version is None or version >= (1, 2, 0)) and prim.HasAPI("StudyAPI"):
            validate_hereditary_integration(stage, prim)
        paths = _targets(prim, "prony:shiftTable")
        values = {name: _value(prim, "prony:" + name) for name in names}
        relation = prim.GetRelationship("prony:shiftTable")
        values["shiftTable"] = paths if relation and relation.HasAuthoredTargets() else None
        authored = {prop.GetName() for prop in prim.GetAuthoredProperties()}
        if (not authored.intersection(("prony:wlfC1Below", "prony:wlfC2Below"))
                and all(value is None for value in values.values())):
            continue
        if not prim.HasAPI("MaterialAPI") or not prim.HasAPI("ElasticMaterialAPI"):
            _fail(prim, "prony", "requires MaterialAPI with isotropic ElasticMaterialAPI")
        _attribute_number(prim, "elastic:youngModulus", positive=True)
        nu = _attribute_number(prim, "elastic:poissonRatio")
        if not -1 < nu < 0.5:
            _fail(prim, "elastic:poissonRatio", "requires -1 < nu < 0.5")
        for name in ("elastic:stiffnessTensor", "elastic:stiffnessTemperatures",
                     "elastic:stiffnessTemperatureValues", "elastic:stiffnessTemperatureInterpolation"):
            if _value(prim, name) is not None:
                _fail(prim, name, "Prony series require isotropic stiffness")
        for prefix in ("deviatoric", "bulk"):
            ratios, times = values[prefix + "Ratios"], values[prefix + "Times"]
            if prefix == "bulk" and ratios is None and times is None:
                continue
            try:
                _check_series(ratios, times)
            except ValueError as error:
                _fail(prim, "prony:" + prefix + "Ratios", str(error))
        _validate_shift(stage, prim, values, paths, authored)
