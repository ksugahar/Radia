"""Owned process entry point for thread-sensitive dimension-2 force solves."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from radia_mcp._shared.values import prefer_sibling_radia_source as _prefer_sibling_radia_source


def main() -> None:
    _prefer_sibling_radia_source()
    from .vol2d_force import FORCE_SCHEMA, analyze_vol2d_force

    try:
        request = json.loads(sys.stdin.read())
        result = analyze_vol2d_force(request)
    except (json.JSONDecodeError, TypeError, ValueError, RuntimeError) as exc:
        result = {"schema": FORCE_SCHEMA, "status": "invalid_input", "error": str(exc)}
    sys.stdout.write(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
