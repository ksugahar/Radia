"""cubit_doctor, the all-calls JSONL log and cubit_session_status.
No Cubit license needed."""

import asyncio
import json

import pytest

from radia_mcp.cubit import server as cubit_server
from radia_mcp.cubit import session as cubit_session
from radia_mcp.cubit.server import cubit_doctor, cubit_session_status


def test_doctor_returns_per_check_statuses():
    pytest.importorskip("radia.cubit_locator")
    out = json.loads(cubit_doctor())
    assert out["status"] in ("ok", "problems_found")
    checks = out["checks"]
    for key in ("install", "license", "export_worker", "server", "check_vol_deps"):
        assert key in checks, key
        assert checks[key].get("status") in ("ok", "warn", "error",
                                             "skipped"), checks[key]
    if out["status"] == "ok":
        assert out["problems"] == []


def test_session_status_counts_failed_commands(monkeypatch):
    pytest.importorskip("radia.cubit_locator")
    sess = cubit_session.CubitSession()
    sess._command_history = [{"line": "brick x 1", "ok": True},
                             {"line": "mesh volume 99", "ok": False}]
    monkeypatch.setattr(cubit_session, "_SINGLETON", sess)
    out = json.loads(cubit_session_status())
    assert out["alive"] is False and out["gui_started"] is False
    assert (out["n_commands"], out["n_failed"]) == (2, 1)


def test_call_log_records_tool_calls(monkeypatch, tmp_path):
    pytest.importorskip("radia.cubit_locator")
    monkeypatch.setenv("RADIA_MCP_STATE_DIR", str(tmp_path))
    monkeypatch.setattr(cubit_session, "_SINGLETON", None)
    asyncio.run(cubit_server.mcp.call_tool("cubit_session_status", {}))
    log = tmp_path / "logs" / "cubit_mcp_tool_calls.jsonl"
    lines = [json.loads(l) for l in log.read_text(encoding="utf-8").splitlines()]
    assert any(r["tool"] == "cubit_session_status" and r["ok"]
               and "ms" in r for r in lines)
