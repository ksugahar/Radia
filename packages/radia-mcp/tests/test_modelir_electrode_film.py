"""Uniform electrolyte potential checks through the USD law validator."""

import pytest

from test_modelir_laws import stage
from radia_mcp.modelir.laws import electrode_current_density, validate_laws
from radia_mcp.modelir.names import require_known_names

SURFACE = "boundary:electrodeSurfacePotential"


@pytest.fixture
def uniform(stage):
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    boundary = stage.GetPrimAtPath("/Model/Electrode")
    assert boundary.GetAttribute(SURFACE).Set("uniform_electrolyte")
    return stage, boundary


def set_linear(boundary, sign):
    boundary.GetAttribute("boundary:electrodeKineticsLaw").Set(
        "linear_anodic" if sign > 0 else "linear_cathodic"
    )
    boundary.GetAttribute("boundary:current").Set(sign * 6)
    boundary.GetAttribute("boundary:electrodeTafelSlope").Clear()
    boundary.GetAttribute("boundary:electrodeExchangeCurrentDensity").Clear()
    boundary.GetAttribute("boundary:electrodeOverpotentialOffset").Set(0.1)
    boundary.GetAttribute("boundary:electrodeArealResistance").Set(0.002)


@pytest.mark.parametrize("sign", [1, -1])
def test_uniform_electrolyte_linear_law(uniform, sign):
    stage, boundary = uniform
    set_linear(boundary, sign)
    require_known_names(stage)
    validate_laws(stage)

    area, electrolyte, equilibrium = 0.03, 0.8, 0.2
    metal = electrolyte + equilibrium + sign * (0.1 + 0.002 * 6 / area)
    law = boundary.GetAttribute("boundary:electrodeKineticsLaw").Get()
    density = electrode_current_density(
        law, overpotential=metal - electrolyte - equilibrium,
        offset=0.1, resistance=0.002,
    )
    assert area * density == pytest.approx(sign * 6)


@pytest.mark.parametrize("case", ["tafel", "missing_current", "potential", "wrong_kind", "bad_token"])
def test_uniform_electrolyte_refusals(uniform, case):
    stage, boundary = uniform
    if case != "tafel":
        set_linear(boundary, 1)
    if case == "missing_current":
        boundary.GetAttribute("boundary:current").Clear()
    if case == "potential":
        boundary.GetAttribute("boundary:electricPotential").Set(1)
    if case == "wrong_kind":
        boundary.GetAttribute("boundary:kind").Clear()
    if case == "bad_token":
        boundary.GetAttribute(SURFACE).Set("other")
    with pytest.raises(ValueError, match=SURFACE):
        validate_laws(stage)


def test_uniform_electrolyte_requires_v12(uniform):
    stage, boundary = uniform
    set_linear(boundary, 1)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match=SURFACE):
        require_known_names(stage)
