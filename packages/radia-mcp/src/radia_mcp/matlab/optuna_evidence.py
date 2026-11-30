"""Identity checks for an installed radia-optuna MATLAB add-on."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
from typing import Any
import xml.etree.ElementTree as ElementTree

PIN_PATH = Path(__file__).with_name("optuna_pin.json")
PIN: dict[str, Any] = json.loads(PIN_PATH.read_text(encoding="utf-8"))
if PIN.get("schema") != "radia-mcp.optuna-pin.v1":
    raise RuntimeError(f"Unsupported Optuna pin record schema: {PIN.get('schema')!r}")
UPSTREAM_OPTUNA: str = PIN["upstream"]["optuna"]

ADDON_ENV = "RADIA_OPTUNA_ADDON_ROOT"

class OptunaAddonError(RuntimeError):
    """The installed add-on cannot be identified as the pinned build."""


class OptunaAddonMissingError(OptunaAddonError, FileNotFoundError):
    """The add-on folder or one of its required files is absent."""


class OptunaAddonStaleError(OptunaAddonError):
    """The add-on was built from, or declares, a different release than the pin."""


class OptunaAddonIdentityError(OptunaAddonError):
    """The add-on identifier, receipt contract or MEX build is not the pinned one."""


class OptunaAddonTamperError(OptunaAddonError):
    """The MEX bytes no longer match the add-on's own build receipt."""


def sha256_bytes(path: Path) -> str:
    """Lower-case SHA-256 of the raw file bytes (binary identity)."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _addon_file(root: Path, relative: str) -> Path:
    path = root / relative
    if not path.is_file():
        raise OptunaAddonMissingError(f"Installed radia-optuna add-on lacks {relative}: {path}")
    return path


def checked_addon(addon_root: str | os.PathLike[str] | None = None) -> dict[str, Any]:
    """Return the identity record of the installed add-on, or raise.

    Checks, in order: folder and required files exist (missing); receipt
    schema and build route (identity); receipt source SHA (stale); MEX bytes
    against the receipt (tamper) and against the pin (identity); add-on
    identifier (identity); declared add-on version and upstream Optuna version
    (stale).
    """
    pin = PIN["addon"]
    configured = str(addon_root or "").strip() or os.environ.get(ADDON_ENV, "").strip()
    if not configured and os.name == "nt":
        installed = Path(os.environ.get("ProgramData", "C:/ProgramData"))
        configured = str(installed / "Optuna" / f"radia-optuna-{pin['version']}" / "Toolboxes" / "radia-optuna")
    if not configured:
        raise OptunaAddonMissingError(
            f"Set {ADDON_ENV} to the installed radia-optuna add-on folder "
            f"(the folder holding {pin['mex']})")
    root = Path(configured).expanduser().resolve()
    if not root.is_dir():
        raise OptunaAddonMissingError(f"Installed radia-optuna add-on folder does not exist: {root}")
    receipt_path = _addon_file(root, pin["receipt"])
    mex_path = _addon_file(root, pin["mex"])
    identifier_path = _addon_file(root, pin["identifier_file"])
    upstream_path = _addon_file(root, pin["upstream_record"])
    core_path = _addon_file(root, pin["addon_core"])

    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    if receipt.get("schema") != pin["receipt_schema"]:
        raise OptunaAddonIdentityError(
            f"Add-on build receipt schema: actual={receipt.get('schema')!r}, "
            f"expected={pin['receipt_schema']!r}")
    if receipt.get("build_route") != pin["build_route"]:
        raise OptunaAddonIdentityError(
            f"Add-on build route: actual={receipt.get('build_route')!r}, expected={pin['build_route']!r}")
    if receipt.get("source_sha") != PIN["source"]["sha"]:
        raise OptunaAddonStaleError(
            f"Add-on built from a different source: actual={receipt.get('source_sha')!r}, "
            f"expected={PIN['source']['sha']!r}")
    mex_sha = sha256_bytes(mex_path)
    if mex_sha != str(receipt.get("mex_sha256", "")).lower():
        raise OptunaAddonTamperError(
            f"Add-on MEX differs from its build receipt: actual={mex_sha}, "
            f"receipt={receipt.get('mex_sha256')!r}")
    if mex_sha != pin["mex_sha256"]:
        raise OptunaAddonIdentityError(
            f"Add-on MEX is not the pinned build: actual={mex_sha}, expected={pin['mex_sha256']}")
    match = re.search(r'value\s*=\s*"([^"]+)"', identifier_path.read_text(encoding="utf-8"))
    identifier = match.group(1) if match else None
    if identifier != pin["identifier"]:
        raise OptunaAddonIdentityError(
            f"Add-on identifier: actual={identifier!r}, expected={pin['identifier']!r}")
    core = ElementTree.parse(core_path).getroot()
    core_identifier = (core.findtext("identifier") or "").strip()
    if core_identifier != pin["identifier"]:
        raise OptunaAddonIdentityError(
            f"Add-on metadata identifier: actual={core_identifier!r}, expected={pin['identifier']!r}")
    version = (core.findtext("version") or "").strip()
    if version != pin["version"]:
        raise OptunaAddonStaleError(f"Add-on version: actual={version!r}, expected={pin['version']!r}")
    upstream = json.loads(upstream_path.read_text(encoding="utf-8"))
    if upstream.get("optuna") != UPSTREAM_OPTUNA:
        raise OptunaAddonStaleError(
            f"Add-on upstream Optuna version: actual={upstream.get('optuna')!r}, expected={UPSTREAM_OPTUNA!r}")
    return {
        "schema": "radia-mcp.optuna-addon-identity.v1",
        "root": str(root),
        "version": version,
        "identifier": identifier,
        "source_sha": receipt["source_sha"],
        "upstream_optuna": upstream["optuna"],
        "upstream_optuna_mcp": upstream.get("optuna_mcp"),
        "receipt": {"path": str(receipt_path), "schema": receipt["schema"],
                    "build_route": receipt["build_route"], "sha256": sha256_bytes(receipt_path)},
        "mex": {"path": str(mex_path), "sha256": mex_sha, "size_bytes": mex_path.stat().st_size},
        "archive_sha256_pinned": pin["archive_sha256"],
    }
