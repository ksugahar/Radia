"""Owned process entry point for thread-sensitive 2-D dynamic solves."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from radia_mcp._shared.values import prefer_sibling_radia_source as _prefer_sibling_radia_source


def main() -> None:
    _prefer_sibling_radia_source()
    from .vol2d_dynamics import DYNAMIC_SCHEMA
    from ..modelir.routes.axisym_eddy_circuit import run_vol2d_request

    try:
        request = json.loads(sys.stdin.read())
        result = run_vol2d_request(request)
    except (json.JSONDecodeError, TypeError, ValueError, RuntimeError) as exc:
        result = {"schema": DYNAMIC_SCHEMA, "status": "invalid_input", "error": str(exc)}
    sys.stdout.write(json.dumps(result, separators=(",", ":")))


if __name__ == "__main__":
    main()
