"""Entry point shared by the knowledge-only servers: serve, or print a selftest."""

from __future__ import annotations

import sys
from collections.abc import Callable, Mapping


def serve_or_selftest(mcp, title: str, sections: Mapping[str, Callable[[str], str]]) -> None:
    """With ``--selftest``, print each section's size for topic ``all``; else serve."""
    if "--selftest" not in sys.argv:
        mcp.run()
        return
    print(f"{title} MCP server self-test:")
    for name, read in sections.items():
        print(f"  {name}: {len(read('all'))} chars")
    print("OK")
