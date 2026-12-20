"""Disposable working-directory root for generated MCP artifacts."""

from __future__ import annotations

import os
import tempfile
from pathlib import Path


def scratch_root() -> Path:
    """Return ``RADIA_MCP_TEMP``, or the OS temporary directory."""
    configured = os.environ.get("RADIA_MCP_TEMP", "").strip()
    if configured:
        return Path(configured)
    return Path(tempfile.gettempdir())
