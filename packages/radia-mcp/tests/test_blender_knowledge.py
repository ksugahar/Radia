import asyncio

from radia_mcp.blender.server import blender_usage, mcp


def test_blender_usage_routes_general_work_to_blender_lab():
    guide = blender_usage()
    scope = guide.split("## Scope\n", 1)[1].split("\n## ", 1)[0]
    assert "For general Blender work" in scope
    assert "official Blender Lab MCP server" in scope
    assert "https://projects.blender.org/lab/blender_mcp" in scope
    assert "Blender 5.1+" in scope


def test_blender_tool_inventory():
    tools = asyncio.run(mcp.list_tools())
    assert sorted(tool.name for tool in tools) == [
        "blender_field_animation",
        "blender_field_lines",
        "blender_field_lines_video",
        "blender_reload_code",
        "blender_status",
        "blender_usage",
    ]
