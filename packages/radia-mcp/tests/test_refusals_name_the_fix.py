"""A malformed call is refused through MCP with a short message naming the fix.

Guards: ``radia_mcp.common.argument_check`` as installed by
``register_status_tool``: unknown, misplaced, missing and mistyped arguments,
unknown tool names, the message cap, and that no sent value is repeated.
Assumes: MCPServer raises ``ToolError`` for a refused call.
"""

from __future__ import annotations

import asyncio
import sys

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client

import pytest
from radia_mcp.common.mcp_sdk import MCPServer, ToolError

from radia_mcp.common.argument_check import MESSAGE_CAP
from radia_mcp.common.status import register_status_tool

SECRET = "DO_NOT_ECHO_" + "x" * 900


@pytest.fixture()
def mcp(monkeypatch):
    monkeypatch.setenv("RADIA_MCP_CALL_LOG", "0")
    server = MCPServer("refusal-test")
    ran = []

    @server.tool()
    def mesh_size(filepath: str, max_size: float = 1.0) -> dict:
        """Inspect a mesh file."""
        ran.append(filepath)
        return {"filepath": filepath}

    @server.tool()
    def render_view(view: int, png_out: str = "") -> dict:
        """Inspect one view."""
        return {"view": view}

    register_status_tool(server, server_name="refusal-test",
                         description="refusal fixture", subpackage="radia_mcp.guide")
    server.ran = ran
    return server


def _refused(mcp, name, arguments) -> str:
    with pytest.raises(ToolError) as caught:
        asyncio.run(mcp.call_tool(name, arguments))
    message = str(caught.value)
    assert len(message) <= MESSAGE_CAP, len(message)
    assert "DO_NOT_ECHO_" not in message
    return message


def test_a_misspelled_argument_is_named_with_the_right_one_and_the_tool_does_not_run(mcp):
    message = _refused(mcp, "mesh_size", {"filepath": "a.vol", "max_sise": 2.0})
    assert "'max_sise' is not an argument of mesh_size" in message
    assert "did you mean 'max_size'?" in message
    assert mcp.ran == []


def test_an_argument_of_another_tool_names_that_tool(mcp):
    message = _refused(mcp, "mesh_size", {"filepath": "a.vol", "png_out": SECRET})
    assert "render_view takes it" in message


def test_every_missing_required_argument_is_named(mcp):
    message = _refused(mcp, "mesh_size", {})
    assert "Missing required: filepath." in message
    assert "filepath (string, required)" in message


def test_a_wrong_type_names_the_argument_without_repeating_the_value(mcp):
    message = _refused(mcp, "render_view", {"view": SECRET})
    assert "'view'" in message and "integer" in message


def test_an_unknown_tool_is_named_with_the_closest_tool(mcp):
    message = _refused(mcp, "render_veiw", {"view": 1})
    assert "There is no tool 'render_veiw'" in message
    assert "Did you mean 'render_view'?" in message


def test_a_correct_call_runs(mcp):
    asyncio.run(mcp.call_tool("mesh_size", {"filepath": "a.vol"}))
    assert mcp.ran == ["a.vol"]


@pytest.mark.parametrize(
    ("module", "tool_name", "arguments", "fix"),
    [
        ("guide", "radia_mcp_validate_solver_artifact", {}, "Missing required: artifact"),
        ("capability_packs", "no_such_tool", {}, "Unknown tool: no_such_tool"),
    ],
)
def test_refusal_fix_reaches_stdio_client(module, tool_name, arguments, fix):
    """Guards: direct servers and capability packs publish expected refusals."""
    script = (
        "from radia_mcp.guide.server import main; main()"
        if module == "guide"
        else "from radia_mcp.radia_analysis.server import main; main()"
    )

    async def check():
        params = StdioServerParameters(command=sys.executable, args=["-B", "-c", script])
        async with stdio_client(params) as (read, write):
            async with ClientSession(read, write) as session:
                await session.initialize()
                await session.list_tools()
                answer = (await session.call_tool(tool_name, arguments)).model_dump(by_alias=True)
                assert answer["isError"]
                assert fix in answer["content"][0]["text"]

    asyncio.run(asyncio.wait_for(check(), timeout=30))
