"""Oracle audit staleness contract.

Guards: a coverage ledger whose recorded oracle digest no longer matches the
checked oracle being reported as passing.
Assumes: the pinned clean radia-optuna source checkout (RADIA_OPTUNA_SOURCE).
"""
import json
from pathlib import Path

from radia_mcp.matlab import optuna_oracle
from radia_mcp.matlab.optuna_evidence import PIN, checked_source


def test_oracle_audit_rejects_a_stale_coverage_oracle_digest(monkeypatch):
    package = checked_source()
    ledger = json.loads((package / PIN["source"]["evidence_manifest"]).read_text(encoding="utf-8"))
    coverage_name = Path(ledger["files"]["api_coverage"]["path"]).name
    original = optuna_oracle._json

    def stale(path):
        data = original(path)
        if path.name == coverage_name:
            data = dict(data, upstream_oracle_sha256="0" * 64)
        return data

    monkeypatch.setattr(optuna_oracle, "_json", stale)
    result = optuna_oracle.matlab_optuna_oracle_audit()
    assert result["status"] == "fail", result
    assert "MATLAB API coverage was not generated from the checked oracle" in result["errors"], result["errors"]
