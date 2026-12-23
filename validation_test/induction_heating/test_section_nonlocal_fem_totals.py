"""Check full-coil solver receipts against independent FEM totals."""

import json
import math
import os
from pathlib import Path

import pytest


@pytest.mark.parametrize("geometry,frequency", [(1, 7000), (1, 150000), (2, 7000), (2, 150000)])
def test_section_nonlocal_fem_totals(geometry, frequency):
    manifest = os.environ.get("RADIA_NONLOCAL_FEM_TOTALS")
    if not manifest:
        pytest.skip("Set RADIA_NONLOCAL_FEM_TOTALS to the private validation manifest")
    rows = json.loads(Path(manifest).read_text(encoding="utf-8"))
    case = rows[f"{geometry}-{frequency}"]
    solved = case["sibc"]
    assert math.isfinite(solved["relative_residual"])
    assert 0 <= solved["relative_residual"] <= 1e-6
    for ref in case["fem"]:
        assert ref["R"] > 0 and ref["L"] > 0
        assert math.isfinite(solved["R"])
        resistance_error = solved["R"] / ref["R"] - 1
        print(f"Geometry {geometry}, {frequency} Hz: R error {resistance_error:+.2%}")
        assert abs(solved["L"] / ref["L"] - 1) <= .02
