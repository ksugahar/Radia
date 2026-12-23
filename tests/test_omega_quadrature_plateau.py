import copy
import importlib.util
import json
import hashlib
from pathlib import Path

import pytest


PATH = Path(__file__).resolve().parents[1] / "validation_test/omega_quadrature/assess_plateau.py"
SPEC = importlib.util.spec_from_file_location("omega_plateau", PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def test_ci_candidate_bonus12_16_replays_recorded_evidence():
    root = PATH.parents[1] / "esrf_three_engine/results/candidate_59b094d8"
    raw = root / "omega_algebraic_bonus12_16.json"
    report = root / "omega_plateau_bonus12_16.json"
    assert hashlib.sha256(raw.read_bytes()).hexdigest() == (
        "471ccd21da98371702f80219a627fc0f050a640a811a08b67020e89ff53d176b")
    assert hashlib.sha256(report.read_bytes()).hexdigest() == (
        "fa1577ebf844f56e81ae68362756ae84e88301a00146fbe5b2b7506df6a99a18")
    payload = json.loads(raw.read_text(encoding="utf-8"))
    wheel = payload["runtime"]["direct_url"]["archive_info"]["hashes"]["sha256"]
    assert wheel == "46e3aa1ddd89010e21419e1d28f6e44e403cf95014d7e5486109eca4232145b9"
    result = MODULE.assess(payload, 12, 16)
    assert result == json.loads(report.read_text(encoding="utf-8"))
    assert result["passed"] is True


def payload(delta=1e-5):
    def row(bonus, value):
        return {
            "bonus": bonus,
            "order": 2,
            "source_hodge": {"bonus_intorder": bonus, "relative_tangential_residual": 0.0025},
            "linear_residual": {"free_dofs": {"relative": 1e-12}},
            "block_action_residual": {"blocks": {
                name: {"action_relative": 1e-12}
                for name in ("phi_reduced", "phi_total", "interface_constraint")}},
            "field_observations": {"samples_m": [[0, 0, 0], [1, 0, 0]],
                                   "B_samples_T": [[1, 0, 0], [0, value, 0]]},
        }
    return {"completed": True, "source_unchanged": True, "mesh_unchanged": True,
            "runtime": {"mode": "wheel", "direct_url": {"archive_info": {
                "hashes": {"sha256": "a" * 64}}}},
            "rows": [row(8, delta), row(12, 0.0)]}


def test_formal_plateau_passes_only_with_matched_high_rule_evidence():
    result = MODULE.assess(payload())
    assert result["passed"] is True
    assert result["scope"].startswith("ESRF6 nominal order-2")
    assert json.loads(json.dumps(result, allow_nan=False))["passed"] is True


def test_formal_plateau_rejects_field_drift_and_hodge_mismatch():
    drifting = payload(delta=0.1)
    assert MODULE.assess(drifting)["passed"] is False
    mismatched = copy.deepcopy(payload())
    mismatched["rows"][1]["source_hodge"]["bonus_intorder"] = 8
    result = MODULE.assess(mismatched)
    assert result["passed"] is False
    assert result["checks"]["hodge_bonus_12"] is False


@pytest.mark.parametrize("missing", [None, "phi_reduced", "phi_total", "interface_constraint"])
def test_missing_residual_blocks_cannot_pass(missing):
    data = payload()
    blocks = data["rows"][0]["block_action_residual"]["blocks"]
    if missing is None:
        blocks.clear()
    else:
        del blocks[missing]
    result = MODULE.assess(data)
    assert result["passed"] is False
    assert result["checks"]["block_action_8"] is False


def test_committed_empty_blocks_reproduction_is_rejected():
    path = PATH.parents[1] / "esrf_three_engine/results/candidate_59b094d8/omega_algebraic_bonus12_16.json"
    data = json.loads(path.read_bytes())
    for row in data["rows"]:
        row["block_action_residual"]["blocks"] = {}
    assert MODULE.assess(data, 12, 16)["passed"] is False


def test_duplicate_rows_are_rejected():
    data = payload()
    data["rows"].append(copy.deepcopy(data["rows"][0]))
    with pytest.raises(ValueError, match="duplicate"):
        MODULE.assess(data)


@pytest.mark.parametrize("level", ["block_action_residual", "blocks"])
def test_missing_block_diagnostics_are_rejected(level):
    data = payload()
    row = data["rows"][0]
    if level == "blocks":
        del row["block_action_residual"]["blocks"]
    else:
        del row[level]
    assert MODULE.assess(data)["passed"] is False


@pytest.mark.parametrize("value", [float("nan"), float("inf"), -1.0])
def test_invalid_source_projection_residual_is_rejected(value):
    data = payload()
    data["rows"][0]["source_hodge"]["relative_tangential_residual"] = value
    with pytest.raises(ValueError, match="source projection"):
        MODULE.assess(data)


@pytest.mark.parametrize("key", ["samples_m", "B_samples_T"])
@pytest.mark.parametrize("value", [[], [[0, 0]], [[0, 0, 0]],
                                   [[0, 0, float("nan")], [1, 0, 0]]])
def test_invalid_observation_arrays_are_rejected(key, value):
    data = payload()
    data["rows"][0]["field_observations"][key] = value
    with pytest.raises(ValueError, match="Nx3"):
        MODULE.assess(data)
