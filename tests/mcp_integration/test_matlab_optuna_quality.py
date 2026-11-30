"""Guards: deployed add-on identity and MATLAB-resolved MEX path checks."""
import json

import pytest

from radia_mcp.matlab.optuna_evidence import (
    ADDON_ENV, PIN, OptunaAddonIdentityError, OptunaAddonMissingError,
    OptunaAddonStaleError, OptunaAddonTamperError, checked_addon,
)
from radia_mcp.matlab.optuna_quality import matlab_optuna_health


def test_health_checks_installed_addon_and_observed_mex(optuna_addon, tmp_path):
    expected = str(optuna_addon / PIN["addon"]["mex"])
    assert matlab_optuna_health()["status"] == "installed"
    result = matlab_optuna_health(active_mex=expected)
    assert result["ok"]
    assert result["status"] == "ready"
    assert result["addon"]["version"] == PIN["addon"]["version"]
    assert result["addon"]["mex"]["sha256"] == PIN["addon"]["mex_sha256"]
    wrong = matlab_optuna_health(active_mex=str(tmp_path / PIN["addon"]["mex"]))
    assert not wrong["ok"]
    assert wrong["status"] == "wrong-mex"


def test_missing_addon_raises_a_missing_error(optuna_addon, monkeypatch, tmp_path):
    monkeypatch.delenv(ADDON_ENV)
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
