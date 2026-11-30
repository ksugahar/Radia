"""Inspect the deployed Optuna add-on from the consuming environment."""
from pathlib import Path
from typing import Any

from .optuna_evidence import checked_addon


def matlab_optuna_health(addon_root: str = "", active_mex: str = "") -> dict[str, Any]:
    """Check the pinned add-on and compare MATLAB's observed MEX path when supplied."""
    addon = checked_addon(addon_root or None)
    expected = Path(addon["mex"]["path"]).resolve()
    matched = Path(active_mex).resolve() == expected if active_mex else None
    return {
        "schema": "radia-mcp.matlab-optuna-health/v3",
        "ok": matched is not False,
        "status": "ready" if matched else "wrong-mex" if matched is False else "installed",
        "addon": addon,
        "matlab": {
            "checked": bool(active_mex),
            "command": "which('optuna_mex')",
            "active_mex": active_mex,
            "matches": matched,
        },
    }
