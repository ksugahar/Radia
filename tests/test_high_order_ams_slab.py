"""Surrogate tests for the high-order AMS on the linear conducting slab.

Guards: HighOrderAMS solutions with conductor gradients, compared with the
errors stored at the coarsest level of the adopted slab.
Assumes: surrogate test of adoption record induction_heating/20261228_high_order_ams_slab (convergence level 1).
Orders 1 and 2 on the coarse mesh. The adopted case checks accuracy on the wheel.
"""
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RECORD = ROOT / "validation_records/induction_heating/20261228_high_order_ams_slab"


@pytest.mark.parametrize("p", [1, 2])
def test_coarse_slab_matches_adopted_level(p):
    spec = importlib.util.spec_from_file_location("adopted_f1_cpu", ROOT / "tools/adopted_f1_cpu.py")
    slab = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(slab)
    actual = slab.solve_high_order(2, p, {"direct": "sparsecholesky"})
    cases = json.loads((RECORD / "adoption-result.json").read_text(encoding="utf-8"))["cases"]
    expected = next(case for case in cases if (case["m"], case["p"]) == (2, p))
    assert actual["true_residual"] <= 1e-6
    assert max(actual["parity"].values()) <= 1e-6
    assert actual["errors"] == pytest.approx(expected["errors"], rel=1e-2, abs=0)
