"""Guards: core-loss table shape, log interpolation and loss component scope.
Assumes: synthetic peak flux amplitudes and volumetric losses.
"""

import pytest

from radia_mcp.modelir import CoreLossTable, Material, ModelIR
from radia_mcp.modelir.core_loss import core_loss_density
from radia_mcp.modelir.laws import validate_laws
from test_modelir_acoustic_laws import api, record, round_trip
from test_modelir_couplings import coupling, fields


@pytest.mark.parametrize("flux,frequency,expected", [
    (1.2, 50, 6555.44943), (2, 50, 26164.0014), (.7, 70, 3127.379367),
    (1.2, 200, 40242.34534), (.25, 50, 250), (0, 50, 0),
])
def test_core_loss_reference(flux, frequency, expected):
    table = CoreLossTable([50, 100], [3, 2], [.5, 1, 1.5, .5, 1],
                          [1000, 4000, 12000, 2500, 11000])
    assert core_loss_density(table, flux, frequency) == pytest.approx(expected)


def test_single_frequency_and_material_dictionary():
    table = CoreLossTable([50000], [2], [.05, .5], [5000, 500000])
    assert core_loss_density(table, 1.5, 50000) == pytest.approx(4.5e6)
    with pytest.raises(ValueError, match="single tabulated frequency"):
        core_loss_density(table, 1.5, 49000)
    model = ModelIR("Core loss", materials=[Material("Core", "Core", core_loss_table=table)])
    assert ModelIR.from_dict(model.to_dict()).materials[0].core_loss_table == table


_VALID = {
    "frequencies": [50, 100], "rowCounts": [3, 2],
    "fluxDensities": [.5, 1, 1.5, .5, 1], "lossDensities": [1000, 4000, 12000, 2500, 11000],
    "interpolation": "log_log", "extrapolation": "log_log_end_slope", "content": "total_core_loss",
}


@pytest.mark.parametrize("word,value", [
    (None, None), ("MaterialAPI", None),
    *((name, None) for name in _VALID),
    ("frequencies", []), ("frequencies", [0, 100]), ("frequencies", [50, 50]),
    ("frequencies", [50, float("inf")]), ("rowCounts", [3]), ("rowCounts", [3, 1]),
    ("fluxDensities", [.5, 1]), ("fluxDensities", [.5, 1, 1, .5, 1]),
    ("fluxDensities", [0, 1, 1.5, .5, 1]), ("fluxDensities", [.5, 1, 1.5, .5, float("inf")]),
    ("lossDensities", [1000]), ("lossDensities", [1000, 4000, 4000, 2500, 11000]),
    ("lossDensities", [0, 4000, 12000, 2500, 11000]), ("lossDensities", [1000, 4000, 12000, 2500, float("inf")]),
    ("interpolation", "linear"), ("extrapolation", "constant"), ("content", "hysteresis"),
])
def test_core_loss_record(word, value):
    stage = record()
    values = dict(_VALID)
    if word in values:
        values[word] = value
    material = api(stage, "Core", "CoreLossTableAPI",
                   [("coreLoss:" + name, data) for name, data in values.items() if data is not None])
    if word != "MaterialAPI":
        material.AddAppliedSchema("MaterialAPI")
    stage = round_trip(stage, check_names=word is None)
    if word is not None:
        with pytest.raises(ValueError, match=word):
            validate_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)


@pytest.mark.parametrize("component", ["conduction", "dielectric", "hysteresis", "lamination_eddy", "excess"])
def test_total_core_loss_components(component):
    stage = record()
    endpoints = fields(stage, "magnetodynamic", "thermal")
    coupling(stage, "electromagnetic_loss", *endpoints, lossComponents=["total_core_loss", component])
    stage = round_trip(stage)
    if component not in {"conduction", "dielectric"}:
        with pytest.raises(ValueError, match="total_core_loss"):
            validate_laws(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_laws(stage)


def test_single_frequency_record():
    stage = record()
    values = dict(_VALID, frequencies=[50], rowCounts=[2],
                  fluxDensities=[.5, 1], lossDensities=[1000, 4000])
    material = api(stage, "Core", "CoreLossTableAPI",
                   [("coreLoss:" + name, value) for name, value in values.items()])
    material.AddAppliedSchema("MaterialAPI")
    validate_laws(round_trip(stage))
