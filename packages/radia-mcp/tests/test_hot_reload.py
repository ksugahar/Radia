"""A running MCPServer server picks up edited source without a restart."""
from __future__ import annotations

import asyncio
import importlib
import json
import os
import sys
import textwrap
import time
from pathlib import Path
from types import ModuleType

import pytest
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from radia_mcp.common.mcp_sdk import MCPServer, lowlevel_server
from radia_mcp._shared import hot_reload

_clock = [time.time() + 2]


@pytest.fixture
def editable_runtime(monkeypatch):
    from radia_mcp.common import status

    monkeypatch.setattr(status, "_distribution_provenance", lambda *args: {"editable": True})
    monkeypatch.delenv("RADIA_MCP_HOT_RELOAD", raising=False)
    return status


@pytest.mark.parametrize("provenance", [{}, {"editable": False},
                                      {"editable": None}, {"editable": "true"}])
def test_reload_is_not_registered_without_verified_editable(provenance, editable_runtime, monkeypatch):
    monkeypatch.setattr(editable_runtime, "_distribution_provenance", lambda *args: provenance)
    server = MCPServer("closed-reload")
    before = lowlevel_server(server).create_initialization_options().capabilities
    hot_reload.register_reload_tool(server, "closed_reload_code")
    after = lowlevel_server(server).create_initialization_options().capabilities
    assert not server._tool_manager.list_tools()
    assert after == before


def test_reload_opt_out_precedes_provenance_and_registration(editable_runtime, monkeypatch):
    def must_not_probe():
        raise AssertionError("explicit opt-out must take precedence")

    monkeypatch.setenv("RADIA_MCP_HOT_RELOAD", "0")
    monkeypatch.setattr(editable_runtime, "_distribution_provenance", must_not_probe)
    server = MCPServer("disabled-reload")
    hot_reload.register_reload_tool(server, "disabled_reload_code")
    assert not server._tool_manager.list_tools()
    assert not getattr(lowlevel_server(server), "_radia_declares_tool_list_changed", False)


def test_reload_unreadable_provenance_fails_closed(editable_runtime, monkeypatch):
    def unreadable(*args):
        raise OSError("metadata unavailable")

    monkeypatch.setattr(editable_runtime, "_distribution_provenance", unreadable)
    server = MCPServer("unreadable-reload")
    hot_reload.register_reload_tool(server, "unreadable_reload_code")
    assert not server._tool_manager.list_tools()


def test_refresh_does_not_match_a_similarly_named_package(monkeypatch):
    module = ModuleType("sample_extra")
    exec("def sample_ping(): return 'old'", module.__dict__)
    monkeypatch.setitem(sys.modules, module.__name__, module)
    server = MCPServer("boundary")
    server.add_tool(module.sample_ping)
    exec("def sample_ping(): return 'new'", module.__dict__)
    report = hot_reload.refresh_tools(server, "sample", reloaded_modules={module.__name__})
    assert report["updated"] == []
    assert _call(server, "sample_ping") == "old"


def _write(path, body: str) -> None:
    path.write_text(textwrap.dedent(body), encoding="utf-8")
    # Python validates a cached .pyc by whole-second source mtime and size, so
    # two writes of equal length inside one second would reuse the stale
    # bytecode. Give every write its own, strictly later, whole second.
    _clock[0] += 3
    os.utime(path, (_clock[0], _clock[0]))


def _call(mcp: MCPServer, name: str):
    result = asyncio.run(mcp.call_tool(name, {}))
    # Depending on the SDK version this is (content, structured), a dict, or
    # a list of content blocks whose first text block is JSON.
    if isinstance(result, tuple):
        return result[1]
    if isinstance(result, dict):
        return result
    try:
        return json.loads(getattr(result, "content", result)[0].text)
    except json.JSONDecodeError:
        return getattr(result, "content", result)[0].text


def test_reload_updates_registered_tools_without_publishing_new_callables(tmp_path, monkeypatch, editable_runtime):
    pkg = tmp_path / "hotpkg"
    pkg.mkdir()
    _write(pkg / "__init__.py", "")
    _write(pkg / "_helper.py", "VALUE = 'one'\n")
    _write(
        pkg / "tools.py",
        """
        from . import _helper

        def hot_ping() -> dict:
            return {"value": _helper.VALUE}
        """,
    )
    monkeypatch.syspath_prepend(str(tmp_path))
    sys.modules.pop("hotpkg", None)
    tools = importlib.import_module("hotpkg.tools")

    mcp = MCPServer("hot-test")
    mcp.add_tool(tools.hot_ping)
    hot_reload.register_reload_tool(mcp, "hot_reload_code", module_prefix="hotpkg")
    assert _call(mcp, "hot_ping") == {"value": "one"}

    # Edit a dependency and add a same-prefix callable: only the registered
    # tool is refreshed; matching names are not authority to publish tools.
    _write(pkg / "_helper.py", "VALUE = 'two'  # edited while the server ran\n")
    _write(
        pkg / "tools.py",
        """
        from . import _helper

        def hot_ping() -> dict:
            return {"value": _helper.VALUE}

        def hot_pong() -> dict:
            return {"value": _helper.VALUE + "!"}
        """,
    )
    report = hot_reload.reload_and_refresh(mcp, "hotpkg")

    assert set(report["reloaded"]) >= {"hotpkg._helper", "hotpkg.tools"}
    assert report["errors"] == {}
    assert report["updated"] == ["hot_ping"]
    assert report["added"] == []
    assert report["removed"] == []
    assert report["added_tools_need_reconnect_for_server_policy"] is False
    assert _call(mcp, "hot_ping") == {"value": "two"}
    assert "hot_pong" not in mcp._tool_manager._tools
    assert "hot_reload_code" in {t.name for t in mcp._tool_manager.list_tools()}

    # Nothing changed since: nothing reloaded, nothing re-registered.
    again = hot_reload.reload_and_refresh(mcp, "hotpkg")
    assert again["reloaded"] == [] and again["updated"] == [] and again["added"] == []

    # Register a new tool explicitly, as normal startup would do. Removing
    # its source function subsequently removes the stale registration.
    mcp.add_tool(tools.hot_pong)
    _write(
        pkg / "tools.py",
        """
        from . import _helper

        def hot_ping() -> dict:
            return {"value": _helper.VALUE}
        """,
    )
    removed = hot_reload.reload_and_refresh(mcp, "hotpkg")
    assert removed["removed"] == ["hot_pong"]
    assert "hot_pong" not in {t.name for t in mcp._tool_manager.list_tools()}

    for name in [m for m in sys.modules if m.startswith("hotpkg")]:
        sys.modules.pop(name, None)


def test_registered_mtime_baseline_handles_a_file_server_clock_skew(
    tmp_path, monkeypatch, editable_runtime
):
    pkg = tmp_path / "skewpkg"
    pkg.mkdir()
    _write(pkg / "__init__.py", "")
    _write(pkg / "tools.py", "def skew_ping(): return 'one'\n")
    monkeypatch.syspath_prepend(str(tmp_path))
    tools = importlib.import_module("skewpkg.tools")
    mcp = MCPServer("skew-test")
    mcp.add_tool(tools.skew_ping)
    hot_reload.register_reload_tool(mcp, "skew_reload_code", module_prefix="skewpkg")

    path = pkg / "tools.py"
    path.write_text("def skew_ping(): return 'two'\n", encoding="utf-8")
    remote_past = time.time() - 3600
    os.utime(path, (remote_past, remote_past))

    report = hot_reload.reload_and_refresh(mcp, "skewpkg")

    assert "skewpkg.tools" in report["reloaded"]
    assert _call(mcp, "skew_ping") == "two"

    for name in [m for m in sys.modules if m.startswith("skewpkg")]:
        sys.modules.pop(name, None)


def test_reload_tool_declares_tools_list_changed_capability(editable_runtime):
    mcp = MCPServer("cap-test")
    hot_reload.register_reload_tool(mcp, "cap_reload_code", module_prefix="radia_mcp")

    options = lowlevel_server(mcp).create_initialization_options()

    assert options.capabilities.tools is not None
    assert options.capabilities.tools.model_dump(by_alias=True)["listChanged"] is True


async def _probe_reload_notification_over_stdio(editable, opt_out) -> dict:
    package_root = Path(__file__).resolve().parents[1]
    env = os.environ.copy()
    env["PYTHONPATH"] = os.pathsep.join(
        [str(package_root / "src"), env.get("PYTHONPATH", "")]
    ).rstrip(os.pathsep)
    if opt_out is None:
        env.pop("RADIA_MCP_HOT_RELOAD", None)
    else:
        env["RADIA_MCP_HOT_RELOAD"] = opt_out
    notifications: list[str] = []

    async def handle_message(message) -> None:
        root = getattr(message, "root", message)
        if root is not None:
            notifications.append(type(root).__name__)

    params = StdioServerParameters(
        command=sys.executable,
        # Simulate install provenance, not the protocol: use an actual server
        # and actual stdio calls without repointing the developer's install.
        args=["-c", "from radia_mcp.common import status; "
              f"status._distribution_provenance=lambda *args: {{'editable': {editable!r}}}; "
              "from radia_mcp.bayesian_opt.server import main; main()"],
        cwd=str(package_root),
        env=env,
    )
    async with stdio_client(params) as (read_stream, write_stream):
        async with ClientSession(
            read_stream,
            write_stream,
            message_handler=handle_message,
        ) as session:
            initialized = await session.initialize()
            listed = await session.list_tools()
            exposed = "bayesian_opt_reload_code" in {tool.name for tool in listed.tools}
            if not exposed:
                return {"exposed": False, "notifications": notifications}
            called = await session.call_tool("bayesian_opt_reload_code", {})
            await asyncio.sleep(0.05)
            return {
                "exposed": True,
                "list_changed": initialized.capabilities.tools.model_dump(by_alias=True)["listChanged"],
                "payload": json.loads(called.content[0].text),
                "notifications": notifications,
            }


@pytest.mark.parametrize("editable,opt_out,exposed", [
    (True, None, True), (True, "0", False),
    (False, None, False), (False, "1", False),
])
def test_reload_tool_registration_and_notification_over_stdio(editable, opt_out, exposed):
    result = asyncio.run(_probe_reload_notification_over_stdio(editable, opt_out))

    assert result["exposed"] is exposed
    if not exposed:
        assert result["notifications"] == []
        return
    assert result["list_changed"] is True
    assert result["payload"]["client_notified"] is True
    assert "ToolListChangedNotification" in result["notifications"]


def test_reload_failure_restores_previous_module_and_tool(tmp_path, monkeypatch):
    pkg = tmp_path / "rollbackpkg"
    pkg.mkdir()
    _write(pkg / "__init__.py", "")
    _write(pkg / "tools.py", "def rollback_ping(): return 'one'\n")
    monkeypatch.syspath_prepend(str(tmp_path))
    tools = importlib.import_module("rollbackpkg.tools")
    mcp = MCPServer("rollback-test")
    mcp.add_tool(tools.rollback_ping)

    _write(pkg / "tools.py", "def rollback_ping(:\n    return 'broken'\n")
    syntax = hot_reload.reload_and_refresh(mcp, "rollbackpkg")
    assert syntax["errors"]
    assert syntax["rolled_back"] is False
    assert _call(mcp, "rollback_ping") == "one"

    _write(
        pkg / "tools.py",
        """
        def rollback_ping():
            return 'partial'
        raise RuntimeError('import failed')
        """,
    )
    runtime = hot_reload.reload_and_refresh(mcp, "rollbackpkg")
    assert runtime["errors"]
    assert runtime["rolled_back"] is True
    assert _call(mcp, "rollback_ping") == "one"

    _write(pkg / "tools.py", "def rollback_ping(): return 'two'\n")
    fixed = hot_reload.reload_and_refresh(mcp, "rollbackpkg")
    assert fixed["errors"] == {}
    assert _call(mcp, "rollback_ping") == "two"

    for name in [m for m in sys.modules if m.startswith("rollbackpkg")]:
        sys.modules.pop(name, None)


def test_server_module_that_owns_live_mcp_requires_restart(tmp_path, monkeypatch):
    pkg = tmp_path / "ownerpkg"
    pkg.mkdir()
    _write(pkg / "__init__.py", "")
    _write(pkg / "server.py", "def owner_ping(): return 'one'\n")
    monkeypatch.syspath_prepend(str(tmp_path))
    server = importlib.import_module("ownerpkg.server")
    mcp = MCPServer("owner-test")
    server.LIVE_MCP = mcp
    mcp.add_tool(server.owner_ping)

    _write(pkg / "server.py", "def owner_ping(): return 'two'\n")
    report = hot_reload.reload_and_refresh(mcp, "ownerpkg")
    assert "ownerpkg.server" not in report["reloaded"]
    assert report["restart_required"] == ["ownerpkg.server"]
    assert _call(mcp, "owner_ping") == "one"

    sys.modules.pop("ownerpkg.server", None)
    sys.modules.pop("ownerpkg", None)


def test_tool_refresh_failure_rolls_back_code_and_registry(tmp_path, monkeypatch):
    pkg = tmp_path / "registrypkg"
    pkg.mkdir()
    _write(pkg / "__init__.py", "")
    _write(pkg / "tools.py", "def registry_ping(): return 'one'\n")
    monkeypatch.syspath_prepend(str(tmp_path))
    tools = importlib.import_module("registrypkg.tools")
    mcp = MCPServer("registry-test")
    mcp.add_tool(tools.registry_ping)
    original_add_tool = mcp.add_tool

    _write(pkg / "tools.py", "def registry_ping(): return 'two'\n")

    def fail_add(*args, **kwargs):
        raise RuntimeError("registry rejected replacement")

    monkeypatch.setattr(mcp, "add_tool", fail_add)
    report = hot_reload.reload_and_refresh(mcp, "registrypkg")
    assert report["rolled_back"] is True
    assert "tool_registry" in report["errors"]
    assert _call(mcp, "registry_ping") == "one"

    monkeypatch.setattr(mcp, "add_tool", original_add_tool)
    fixed = hot_reload.reload_and_refresh(mcp, "registrypkg")
    assert fixed["errors"] == {}
    assert _call(mcp, "registry_ping") == "two"

    sys.modules.pop("registrypkg.tools", None)
    sys.modules.pop("registrypkg", None)


def test_name_imported_from_a_reloaded_module_is_rebound(tmp_path, monkeypatch):
    pkg = tmp_path / "rebindpkg"
    pkg.mkdir()
    _write(pkg / "__init__.py", "")
    _write(pkg / "knowledge.py", "def get_text(): return 'one'\n")
    _write(pkg / "server.py", "from .knowledge import get_text\n\ndef rebind_ping(): return get_text()\n")
    monkeypatch.syspath_prepend(str(tmp_path))
    server = importlib.import_module("rebindpkg.server")
    mcp = MCPServer("rebind-test")
    server.LIVE_MCP = mcp
    mcp.add_tool(server.rebind_ping)
    hot_reload._prime_mtimes("rebindpkg")

    _write(pkg / "knowledge.py", "def get_text(): return 'two'  # edited\n")
    report = hot_reload.reload_and_refresh(mcp, "rebindpkg")
    assert report["reloaded"] == ["rebindpkg.knowledge"]
    assert report["rebound"] == ["rebindpkg.server.get_text"]
    assert _call(mcp, "rebind_ping") == "two"

    for name in [m for m in sys.modules if m.startswith("rebindpkg")]:
        sys.modules.pop(name, None)


def test_every_module_owning_a_server_is_protected(tmp_path, monkeypatch):
    pkg = tmp_path / "packpkg"
    (pkg / "a").mkdir(parents=True)
    (pkg / "b").mkdir()
    for path in (pkg / "__init__.py", pkg / "a" / "__init__.py", pkg / "b" / "__init__.py"):
        _write(path, "")
    body = "from radia_mcp.common.mcp_sdk import MCPServer\nmcp = MCPServer('{0}')\n"
    _write(pkg / "a" / "server.py", body.format("a"))
    _write(pkg / "b" / "server.py", body.format("b"))
    monkeypatch.syspath_prepend(str(tmp_path))
    a = importlib.import_module("packpkg.a.server")
    importlib.import_module("packpkg.b.server")
    hot_reload._prime_mtimes("packpkg")

    _write(pkg / "b" / "server.py", body.format("b") + "# edited\n")
    report = hot_reload.reload_and_refresh(a.mcp, "packpkg")
    assert report["reloaded"] == []
    assert report["restart_required"] == ["packpkg.b.server"]

    for name in [m for m in sys.modules if m.startswith("packpkg")]:
        sys.modules.pop(name, None)
