import re

import pytest

from radia_mcp.induction_heating.server import induction_heating_peec


def test_fin_volume_provisional_guidance():
    text = induction_heating_peec("bem_sibc")
    assert "exponent 2 only" in text
    assert "provisional 5% absolute resistance-error target" in text
    assert "Both entry points raise ValueError outside the range" in text
    assert "Every requested" in text
    assert "Energy and residual gates" in text
    assert "FIN_PEEC_PRIMA_REPRODUCE.md" in text


def test_fin_volume_guidance_matches_radia_limits():
    solver = pytest.importorskip("radia.fin_volume")
    limits = getattr(solver, "_FIN_VOLUME_RANGE", None)
    if limits is None:
        pytest.skip("Installed Radia predates the fin-volume provisional range")

    rows = re.findall(r"^\| (\d+) \| ([\d.]+) \| ([\d.]+) \|$", induction_heating_peec("bem_sibc"), re.M)
    assert {int(layers): (float(first), float(interior)) for layers, first, interior in rows} == limits
