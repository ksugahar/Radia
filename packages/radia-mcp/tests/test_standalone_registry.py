"""Guards: direct NGSolve launch serves the canonical tool registry once."""

import asyncio
import os
import sys

from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client


async def _tools(arguments, stderr):
    params = StdioServerParameters(
        command=sys.executable, args=arguments, env=os.environ.copy()
    )
    async with stdio_client(params, errlog=stderr) as (read, write):
        async with ClientSession(read, write) as session:
            await session.initialize()
            return (await session.list_tools()).tools


def test_standalone_uses_canonical_ngsolve_registry(tmp_path):
    async def check():
        stderr_path = tmp_path / "standalone.stderr"
        with stderr_path.open("w", encoding="utf-8") as stderr:
            standalone = await _tools(["-m", "radia_mcp.radia_ngsolve.server"], stderr)
            canonical = await _tools(
                ["-c", "from radia_mcp.radia_ngsolve.server import main; main()"],
                stderr,
            )
        assert standalone == canonical
        names = [tool.name for tool in standalone]
        assert names and len(names) == len(set(names))
        assert "Tool already exists" not in stderr_path.read_text(encoding="utf-8")

    asyncio.run(asyncio.wait_for(check(), timeout=45))


def test_standalone_guide_matches_maintenance(tmp_path):
    async def check():
        with (tmp_path / "guide.stderr").open("w", encoding="utf-8") as stderr:
            standalone = await _tools(["-m", "radia_mcp.guide.server"], stderr)
            canonical = await _tools(
                ["-m", "radia_mcp.maintenance", "serve", "radia-mcp.guide"], stderr
            )
        assert standalone == canonical
        names = [tool.name for tool in standalone]
        assert names and len(names) == len(set(names))

    asyncio.run(asyncio.wait_for(check(), timeout=45))
