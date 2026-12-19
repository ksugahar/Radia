"""Security and server-responsiveness regression contracts."""
import asyncio
import json
import threading
import time

from radia_mcp.common.mcp_sdk import MCPServer

from radia_mcp.cubit import server


def test_race_history_rejects_path_like_identifiers(monkeypatch, tmp_path):
    monkeypatch.setattr(server, "_race_history_dir", lambda: tmp_path)
    outside = tmp_path.parent / "outside.json"
    outside.write_text(
        json.dumps({"all_results": [{"name": "bad", "is_ai": True,
                                     "recipe": ["exit"]}]}),
        encoding="utf-8",
    )

    status = json.loads(server.cubit_mesh_race_status("../outside"))
    applied = json.loads(server.cubit_mesh_apply_choice("../outside", "bad"))

    assert status["status"] == "error"
    assert applied["status"] == "error"
    assert "opaque identifier" in status["error"]
    assert outside.exists()


def test_registered_tools_are_async_and_do_not_block_event_loop():
    probe = MCPServer("thread-offload-probe")

    @probe.tool()
    def slow_probe() -> str:
        time.sleep(0.08)
        return "done"

    assert server._offload_sync_tool_functions(probe) == 1
    tool = probe._tool_manager._tools["slow_probe"]
    assert tool.is_async is True

    async def exercise():
        started = time.perf_counter()
        slow = asyncio.create_task(tool.run({}, context=None))
        await asyncio.sleep(0.01)
        heartbeat_at = time.perf_counter() - started
        result = await slow
        return heartbeat_at, result

    heartbeat_at, result = asyncio.run(exercise())
    assert heartbeat_at < 0.05
    assert result == "done"
    assert server._OFFLOADED_TOOL_COUNT > 0
    assert all(tool.is_async
               for tool in server.mcp._tool_manager._tools.values())


def test_long_cubit_calls_do_not_exhaust_status_workers():
    probe = MCPServer("separate-cubit-worker-pools")
    release = threading.Event()
    started = 0
    lock = threading.Lock()

    def long_work() -> str:
        nonlocal started
        with lock:
            started += 1
        release.wait(timeout=3)
        return "done"

    for name in ("cubit_exec", "cubit_python", "cubit_batch_try",
                 "cubit_mesh_auto"):
        probe.tool(name=name)(long_work)

    @probe.tool()
    def cubit_status() -> str:
        return "ready"

    assert server._offload_sync_tool_functions(probe) == 5

    async def exercise():
        tasks = [asyncio.create_task(probe._tool_manager._tools[name].run({}, context=None))
                 for name in ("cubit_exec", "cubit_python", "cubit_batch_try",
                              "cubit_mesh_auto")]
        try:
            for _ in range(200):
                with lock:
                    if started == 4:
                        break
                await asyncio.sleep(0.005)
            assert started == 4
            return await asyncio.wait_for(
                probe._tool_manager._tools["cubit_status"].run({}, context=None), timeout=0.5)
        finally:
            release.set()
            await asyncio.gather(*tasks)

    assert asyncio.run(exercise()) == "ready"
