"""Regression coverage for matched-time meridian acceptance evidence."""

import json
from pathlib import Path
import runpy

import pytest


ROOT = Path(__file__).resolve().parents[1]
ENTRY = ROOT / "validation_test/induction_heating/meridian_esim_acceptance.py"
RECORD = ROOT / "validation_records/induction_heating/20261210_meridian_esim"


@pytest.mark.parametrize("mutate", [None, "power_meridian_W", "probe_meridian_C"])
def test_refined_meridian_evidence_detects_changed_results(mutate):
    evaluate = runpy.run_path(str(ENTRY))["evaluate"]
    data = json.loads((RECORD / "comparison.json").read_text(encoding="utf-8"))
    if mutate == "power_meridian_W":
        data[mutate][0] *= 1.10
    elif mutate == "probe_meridian_C":
        data[mutate][-1] += 1
    assert evaluate(data)["passed"] is (mutate is None)
