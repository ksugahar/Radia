import inspect
import json
from pathlib import Path

import pytest
from radia_mcp.cubit import server, session


def test_cubit_session_defaults_to_batch(tmp_path, monkeypatch):
    monkeypatch.setattr(session, "find_cubit_install", lambda: tmp_path)

    sess = session.CubitSession()

    assert sess._mode == "batch"


def test_singleton_refuses_execution_mode_drift(tmp_path, monkeypatch):
    monkeypatch.setattr(session, "find_cubit_install", lambda: tmp_path)
    monkeypatch.setattr(session, "_SINGLETON", None)

    headless = session.CubitSession.get(mode="batch")
    assert headless._mode == "batch"
    with pytest.raises(session.CubitSessionError, match="refusing requested mode='gui'"):
        session.CubitSession.get(mode="gui")


def test_mcp_session_helper_requests_batch_explicitly(monkeypatch):
    requested = []

    class FakeSession:
        @classmethod
        def get(cls, mode):
            requested.append(mode)
            return cls()

        def ensure_started(self):
            return {"ready": True, "mode": "batch"}

    monkeypatch.setattr(server._cs, "CubitSession", FakeSession)

    sess, error = server._cubit_session_or_error()

    assert error is None
    assert isinstance(sess, FakeSession)
    assert requested == ["batch"]


def test_command_reply_reports_that_no_gui_started(monkeypatch):
    import subprocess
    sess = session.CubitSession()
    monkeypatch.setattr(sess, "ensure_started", lambda: {"ready": True})
    out = session._RESULT_MARK + '[{"line": "brick x 1", "ok": true, "rc": 1}]'
    monkeypatch.setattr(sess, "_cubitc", lambda args, **kw: subprocess.CompletedProcess(args, 0, out, ""))
    response = sess.call("cmd", ["brick x 1"])
    assert response["execution_mode"] == "batch"
    assert response["gui_started"] is False


def test_exec_exposes_bounded_mesh_command_deadline(monkeypatch):
    deadlines = []

    class FakeSession:
        def call(self, op, args, timeout_s=None):
            deadlines.append((op, timeout_s))
            if op == "cmd":
                return {"ok": True, "result": [{"line": args[0], "ok": True}]}
            return {"result": {}}

    monkeypatch.setattr(server, "_cubit_session_or_error", lambda: (FakeSession(), None))
    result = json.loads(server.cubit_exec(["mesh volume all"], timeout_s=600))
    assert result["all_ok"] is True, result
    assert ("cmd", 600.0) in deadlines
    n = len(deadlines)
    bad = json.loads(server.cubit_exec(["mesh volume all"], timeout_s=float("inf")))
    assert bad["kind"] == "input"
    assert len(deadlines) == n


def test_public_mesh_tools_expose_only_headless_session_language():
    for tool in server.mcp._tool_manager._tools.values():
        parameters = tool.parameters.get("properties", {})
        assert "commit_to_gui" not in parameters
        assert "cubit_exe" not in parameters
        assert "detach" not in parameters
        assert "include_human" not in parameters

    assert "apply_to_session" in inspect.signature(
        server.cubit_mesh_auto
    ).parameters
    assert "apply_to_session" in inspect.signature(
        server.cubit_mesh_race
    ).parameters


def test_mcp_surface_does_not_publish_gui_execution_tools():
    tool_names = set(server.mcp._tool_manager._tools)

    assert "cubit_load" not in tool_names
    for retired in ("cubit_stage", "cubit_import_journal", "cubit_session_journal",
                    "cubit_checkpoint", "cubit_restore", "cubit_probe"):
        assert retired not in tool_names, retired
    assert {"cubit_python", "cubit_rpc", "cubit_api_help"} <= tool_names
    assert "cubit_show" not in tool_names
    assert "open_in_cubit" not in tool_names
    assert "cubit_mesh_race_with_human" not in tool_names


def test_race_defaults_to_one_disposable_license_seat():
    for name in ("cubit_mesh_race", "cubit_mesh_race_review",
                 "cubit_mesh_race_review_async", "cubit_mesh_race_smart",
                 "cubit_mesh_race_smart_async"):
        assert inspect.signature(getattr(server, name)).parameters[
            "max_concurrent"].default == 1


def test_retired_snapshot_is_not_advertised():
    assert "cubit_snapshot" not in server.mcp._tool_manager._tools
    assert not hasattr(server, "cubit_snapshot")


def test_cubit_llm_bridge_names_the_batch_session():
    cubit_source = inspect.getsource(server._cubit_session_or_error)
    start_source = inspect.getsource(session.CubitSession._start_locked)
    assert 'CubitSession.get(mode="batch")' in cubit_source
    assert '"-nographics"' in start_source and '"-rpcport"' in start_source
    assert "never opens a window" in " ".join(server._SERVER_INSTRUCTIONS.split())


@pytest.mark.parametrize("platform", ["win32", "linux", "darwin"])
def test_cubit_temp_root_platform_default(tmp_path, monkeypatch, platform):
    monkeypatch.delenv("CUBIT_MCP_TEMP", raising=False)
    monkeypatch.setattr(session.sys, "platform", platform)
    monkeypatch.setattr(session.tempfile, "gettempdir", lambda: str(tmp_path))
    expected = Path("C:/temp") if platform == "win32" else tmp_path
    assert session._cubit_temp_root() == expected
