"""Optuna add-on identity, evidence, planning and release contracts.

Guards: an installed add-on that is missing, stale (other source SHA or
version), tampered (MEX differs from its receipt) or of the wrong identity
being accepted; damaged source-bound evidence being accepted; a wrong source
checkout being accepted; wrong release/planning boundaries and incomplete API
closure.
Assumes: the pinned clean radia-optuna source checkout (RADIA_OPTUNA_SOURCE)
and the ``optuna_addon`` fixture: a temporary add-on folder with the pinned
MATLAB tree and a presence-only placeholder MEX whose hash replaces the pinned
MEX hash for the test. No MATLAB or native execution claim is made here.
"""

import json
import os
from copy import deepcopy
from pathlib import Path
import shutil
import subprocess

import pytest

from radia_mcp.matlab import optuna_evidence, optuna_quality
from radia_mcp.matlab.optuna_evidence import (
    OptunaAddonIdentityError,
    OptunaAddonMissingError,
    OptunaAddonStaleError,
    OptunaAddonTamperError,
    OptunaSourceError,
    checked_addon,
    checked_evidence,
    checked_source,
)
from radia_mcp.matlab.optuna_oracle import matlab_optuna_compatibility_contract
from radia_mcp.matlab.optuna_quality import (
    matlab_optuna_benchmark_plan,
    matlab_optuna_health,
    matlab_optuna_oracle_plan,
    matlab_optuna_release_gate,
)

PIN = optuna_evidence.PIN
SOURCE = Path(os.environ["RADIA_OPTUNA_SOURCE"]).resolve()
PACKAGE = SOURCE / PIN["source"]["package_dir"]


def _ledger_path(key: str) -> Path:
    ledger = json.loads((PACKAGE / PIN["source"]["evidence_manifest"]).read_text(encoding="utf-8"))
    return PACKAGE / ledger["files"][key]["path"]


def test_health_reads_identity_from_addon_and_counts_from_pinned_source(optuna_addon):
    health = matlab_optuna_health()
    coverage = json.loads(_ledger_path("api_coverage").read_text(encoding="utf-8"))
    test_manifest = json.loads(_ledger_path("test_manifest").read_text(encoding="utf-8"))
    declarations = json.loads((PACKAGE / PIN["source"]["declarations"]).read_text(encoding="utf-8"))

    assert health["source_kind"] == "installed-addon", health["source_kind"]
    assert health["addon"]["root"] == str(optuna_addon.resolve()), health["addon"]
    assert health["addon"]["identifier"] == PIN["addon"]["identifier"], health["addon"]
    assert health["addon"]["source_sha"] == PIN["source"]["sha"], health["addon"]
    assert health["distribution"]["version"] == PIN["addon"]["version"], health["distribution"]
    assert health["distribution"]["upstream_version"] == PIN["upstream"]["optuna"]
    assert health["distribution"]["tree_matches_source"] is True, health["distribution"]["tree_differences"]
    assert health["distribution"]["matlab_file_count"] == health["distribution"]["expected_matlab_file_count"]
    assert health["native"]["path"] == str(optuna_addon.resolve() / "optuna_mex.mexw64")
    assert health["native"]["sha256"] == PIN["addon"]["mex_sha256"], health["native"]["sha256"]
    assert health["native"]["command_count"] == declarations["native_command_count"], (
        health["native"]["command_count"], declarations["native_command_count"])
    assert health["simulink"]["entry_count"] == len(declarations["simulink_entry_points"])
    assert health["simulink"]["missing_entries"] == []
    assert health["public_api"]["entry_count"] == len(coverage["entries"])
    assert health["public_api"]["complete"] is coverage["full_compatibility_complete"]
    assert health["oracle"]["recorded_fixture_sha256"] == health["oracle"]["actual_fixture_sha256"]
    assert health["oracle"]["recorded_inventory_sha256"] == health["oracle"]["actual_inventory_sha256"]
    assert health["test_policy"]["entry_count"] == len(test_manifest["entries"])
    assert health["ok"] is (not health["errors"]), health["errors"]


def test_addon_tree_change_is_reported_against_the_pinned_source(optuna_addon):
    target = optuna_addon / "+radia/+optuna/Study.m"
    target.write_text(target.read_text(encoding="utf-8") + "\n% local edit\n", encoding="utf-8")
    health = matlab_optuna_health()
    assert health["distribution"]["tree_differences"]["changed"] == ["+radia/+optuna/Study.m"], (
        health["distribution"]["tree_differences"])
    assert any("add-on tree changed" in error for error in health["errors"]), health["errors"]


def test_missing_addon_raises_a_missing_error(optuna_addon, monkeypatch, tmp_path):
    monkeypatch.delenv(optuna_evidence.ADDON_ENV)
    with pytest.raises(OptunaAddonMissingError, match="RADIA_OPTUNA_ADDON_ROOT"):
        checked_addon()
    with pytest.raises(OptunaAddonMissingError, match="does not exist"):
        checked_addon(tmp_path / "absent")
    (optuna_addon / "optuna_mex.mexw64").unlink()
    with pytest.raises(OptunaAddonMissingError, match="optuna_mex.mexw64"):
        checked_addon(optuna_addon)
    with pytest.raises(OptunaAddonMissingError):
        matlab_optuna_health(str(optuna_addon))


@pytest.mark.parametrize("record, field, value", [
    ("radia_optuna_native_build.json", "source_sha", "0" * 40),
    ("upstream.json", "optuna", "5.0.0"),
])
def test_stale_addon_raises_a_stale_error(optuna_addon, record, field, value):
    path = optuna_addon / record
    data = json.loads(path.read_text(encoding="utf-8"))
    data[field] = value
    path.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(OptunaAddonStaleError, match="actual="):
        checked_addon()
    with pytest.raises(OptunaAddonStaleError):
        matlab_optuna_health()


def test_stale_addon_version_raises_a_stale_error(optuna_addon):
    core = optuna_addon / PIN["addon"]["addon_core"]
    core.write_text(core.read_text(encoding="utf-8").replace(PIN["addon"]["version"], "5.1.0.4"),
                    encoding="utf-8")
    with pytest.raises(OptunaAddonStaleError, match="5.1.0.4"):
        checked_addon()


def test_tampered_mex_raises_a_tamper_error(optuna_addon):
    mex = optuna_addon / "optuna_mex.mexw64"
    mex.write_bytes(mex.read_bytes() + b"tampered")
    with pytest.raises(OptunaAddonTamperError, match="differs from its build receipt"):
        checked_addon()


def test_wrong_identity_raises_an_identity_error(optuna_addon, monkeypatch):
    identifier = optuna_addon / PIN["addon"]["identifier_file"]
    original = identifier.read_text(encoding="utf-8")
    identifier.write_text(original.replace(PIN["addon"]["identifier"],
                                           "00000000-0000-0000-0000-000000000000"), encoding="utf-8")
    with pytest.raises(OptunaAddonIdentityError, match="Add-on identifier"):
        checked_addon()
    identifier.write_text(original, encoding="utf-8")
    # A self-consistent MEX and receipt that is not the pinned build.
    placeholder = PIN["addon"]["mex_sha256"]
    monkeypatch.setitem(PIN["addon"], "mex_sha256", "f" * 64)
    with pytest.raises(OptunaAddonIdentityError, match="not the pinned build"):
        checked_addon()
    monkeypatch.setitem(PIN["addon"], "mex_sha256", placeholder)
    receipt = optuna_addon / PIN["addon"]["receipt"]
    data = json.loads(receipt.read_text(encoding="utf-8"))
    data["schema"] = "radia.optuna.native-build.v1"
    receipt.write_text(json.dumps(data), encoding="utf-8")
    with pytest.raises(OptunaAddonIdentityError, match="receipt schema"):
        checked_addon(optuna_addon)


def test_source_checkout_must_be_the_clean_pinned_root(tmp_path, monkeypatch):
    assert checked_source() == PACKAGE.resolve()
    with pytest.raises(OptunaSourceError, match="checkout root"):
        checked_source(PACKAGE)
    other = tmp_path / "other"
    other.mkdir()
    subprocess.run(["git", "init", "-q", str(other)], check=True)
    subprocess.run(["git", "-C", str(other), "-c", "user.name=t", "-c", "user.email=t@t",
                    "commit", "-q", "--allow-empty", "-m", "x"], check=True)
    with pytest.raises(OptunaSourceError, match="Wrong Optuna source commit"):
        checked_source(other)
    monkeypatch.delenv("RADIA_OPTUNA_SOURCE")
    with pytest.raises(OptunaSourceError, match="RADIA_OPTUNA_SOURCE"):
        checked_source()


def test_source_bound_evidence_rejects_tamper_missing_and_unsafe_paths(tmp_path):
    copy = tmp_path / "package"
    for relative in ("matlab", "oracles"):
        shutil.copytree(PACKAGE / relative, copy / relative,
                        ignore=shutil.ignore_patterns("+radia", "*.slx", "*.py", "*.md"))
    ledger = copy / PIN["source"]["evidence_manifest"]
    ledger.parent.mkdir(parents=True)
    shutil.copy2(PACKAGE / PIN["source"]["evidence_manifest"], ledger)
    assert set(checked_evidence(copy)) >= {"python_oracle", "evidence_manifest"}

    fixture = _ledger_path("python_oracle")
    target = copy / fixture.relative_to(PACKAGE)
    content = target.read_bytes()
    target.write_bytes(content + b" ")
    with pytest.raises(OptunaSourceError, match="hash mismatch: python_oracle"):
        checked_evidence(copy)
    target.unlink()
    with pytest.raises(OptunaSourceError, match="Missing Optuna evidence python_oracle"):
        checked_evidence(copy)
    target.write_bytes(content)
    original = ledger.read_bytes()
    unsafe = json.loads(original)
    unsafe["files"]["python_oracle"]["path"] = "../outside.json"
    ledger.write_text(json.dumps(unsafe), encoding="utf-8")
    with pytest.raises(OptunaSourceError, match="Unsafe"):
        checked_evidence(copy)
    stale = json.loads(original)
    stale["oracle_version"] = "5.0.0"
    ledger.write_text(json.dumps(stale), encoding="utf-8")
    with pytest.raises(OptunaSourceError, match="oracle_version"):
        checked_evidence(copy)


def test_compatibility_contract_is_source_bound_and_needs_no_addon(monkeypatch):
    monkeypatch.delenv(optuna_evidence.ADDON_ENV, raising=False)
    contract = matlab_optuna_compatibility_contract()
    assert contract["ok"] is True, contract["errors"]
    assert contract["source_kind"] == "pinned-source"
    assert contract["source_sha"] == PIN["source"]["sha"]
    assert contract["oracle_versions"]["optuna"] == PIN["upstream"]["optuna"]


def _mock_complete_health(monkeypatch):
    health = deepcopy(matlab_optuna_health())
    health.update(ok=True, status="ready", errors=[])
    monkeypatch.setattr(optuna_quality, "matlab_optuna_health", lambda *a, **k: health)
    return health


def test_oracle_plan_runs_source_tests_against_the_installed_addon(optuna_addon, monkeypatch):
    plan = matlab_optuna_oracle_plan("all")
    assert plan["ok"] is matlab_optuna_health()["ok"]
    health = _mock_complete_health(monkeypatch)
    plan = matlab_optuna_oracle_plan("all")
    assert plan["ok"] is True
    assert plan["execute_with"] == "evaluate_matlab_code"
    assert plan["runtime_owner"] == "MathWorks official MATLAB MCP Server"
    assert plan["ownership"]["seeded_numeric_oracle"] == f"direct optuna=={PIN['upstream']['optuna']}"
    assert plan["addon_root"] == str(optuna_addon.resolve())
    assert plan["repository_root"] == str(PACKAGE.resolve())
    addon_literal = str(optuna_addon.resolve()).replace("\\", "/")
    assert f"addpath('{addon_literal}')" in plan["matlab_code"], plan["matlab_code"]
    assert "generate_optuna_mcp_oracle.py" in " ".join(plan["fixture_regeneration"]["commands"])
    assert "testsuite" in plan["matlab_code"] and "runtests" not in plan["matlab_code"]
    assert plan["output"].endswith("radia-optuna-all-summary.json")
    assert plan["expected_test_count"] == health["test_policy"]["entry_count"]


def test_benchmark_plan_reads_checked_workload_settings_and_separates_startup(optuna_addon, monkeypatch):
    plan = matlab_optuna_benchmark_plan("", "", r"C:\temp\radia-optuna-quality-test")
    assert plan["ok"] is matlab_optuna_health()["ok"]
    health = _mock_complete_health(monkeypatch)
    plan = matlab_optuna_benchmark_plan("", "", r"C:\temp\radia-optuna-quality-test")
    assert plan["ok"] is True
    assert plan["settings"] == {
        "trials": 100,
        "total_repeats": 11,
        "warmup_repeats": 3,
        "reported_repeats": 8,
        "scalar_seed": 37,
        "grouped_conditional_seed": 101,
    }
    assert plan["same_host_required"] is True
    assert plan["addon_mex_sha256"] == health["native"]["sha256"]
    assert f"-ExpectedCommandCount {health['native']['command_count']}" in (
        plan["cold_start"]["powershell_command"])
    assert "-AddonRoot" in plan["cold_start"]["powershell_command"]
    assert plan["python_warmed"]["runtime"] == f"direct optuna=={PIN['upstream']['optuna']}"
    assert plan["acceptance"]["max_matlab_to_python_warmed_time_ratio"] == 1.0
    assert plan["acceptance"]["startup_measured_separately"] is True


def _passing_release_evidence(health) -> dict[str, object]:
    command_count = health["native"]["command_count"]
    test_count = health["test_policy"]["entry_count"]
    settings = {"trials": 100, "total_repeats": 11, "warmup_repeats": 3, "reported_repeats": 8}

    def runtime(name, versions, scale):
        return {
            "schema": "radia.validation.optuna50-performance-runtime.v1",
            "runtime": name, "host": "runtime-fixture", "versions": versions,
            "settings": settings,
            "scalar": {"median_warmed_seconds": 2.0 * scale, "checksum": 20.0},
            "grouped_conditional": {"median_warmed_seconds": 4.0 * scale, "checksum": 104.0},
            "trials_dataframe": {"median_warmed_seconds": 0.2 * scale, "rows": 1000, "columns": 7},
        }

    return {
        "matlab_tests": {"schema": "radia.optuna.oracle-test-summary.v1", "total": test_count,
                         "passed": test_count, "failed": 0, "incomplete": 0},
        "simulink_e2e": {"schema": "radia-optuna.standalone-simulink-test.v1", "ok": True,
                         "complete_trials": 4, "failed_trials": 1, "simulink_block_trials": 4},
        "table_resume": {"schema": "radia-optuna.table-resume-test.v1", "ok": True,
                         "source_trial_count": 4, "restored_trial_count": 4,
                         "table_names": ["TrialTable", "ObjectiveTable", "ParamTable",
                                         "IntermediateTable", "UserAttrTable", "ConstraintTable",
                                         "SamplerStateTable"]},
        "performance": {
            "python": runtime("python-upstream", {"optuna": health["distribution"]["upstream_version"]}, 1.0),
            "matlab": runtime("matlab", {"optuna_mex_command_count": command_count}, 0.5),
            "mex_cold": {"schema": "radia.validation.optuna-mex-first-call.v1", "host": "runtime-fixture",
                         "median_first_call_seconds": 0.01, "binary_sha256": health["native"]["sha256"]},
        },
    }


def test_release_gate_binds_addon_identity_and_rejects_regression(optuna_addon, monkeypatch):
    actual_health = matlab_optuna_health()
    evidence = _passing_release_evidence(actual_health)
    result = matlab_optuna_release_gate(evidence)
    assert result["ok"] is actual_health["ok"], result["errors"]
    assert "wheel_verification" not in json.dumps(result) and "doctor" not in result
    _mock_complete_health(monkeypatch)
    result = matlab_optuna_release_gate(evidence, archive_sha256=PIN["addon"]["archive_sha256"])
    assert result["ok"] is True, result["errors"]
    assert result["addon_identity"]["mex_sha256"] == PIN["addon"]["mex_sha256"]
    assert result["addon_identity"]["archive_sha256_verified"] is True
    assert result["performance"]["observed_matlab_to_python_ratios"] == {
        "scalar": 0.5, "grouped_conditional": 0.5, "trials_dataframe": 0.5}

    unverified = matlab_optuna_release_gate(evidence)
    assert unverified["ok"] is True and unverified["addon_identity"]["archive_sha256_verified"] is False
    wrong_archive = matlab_optuna_release_gate(evidence, archive_sha256="0" * 64)
    assert any("archive SHA-256 differs" in error for error in wrong_archive["errors"]), wrong_archive

    evidence["performance"]["mex_cold"]["binary_sha256"] = "a" * 64
    evidence["performance"]["matlab"]["scalar"]["median_warmed_seconds"] = 2.1
    evidence["table_resume"]["table_names"].remove("SamplerStateTable")
    result = matlab_optuna_release_gate(json.dumps(evidence), max_warmed_time_ratio=1.0)
    assert result["ok"] is False
    assert any("scalar MATLAB/Python" in error for error in result["errors"]), result["errors"]
    assert any("SamplerStateTable" in error for error in result["errors"]), result["errors"]
    assert any("differs from the installed add-on" in error for error in result["errors"]), result["errors"]
