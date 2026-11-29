"""Identity checks for the installed radia-optuna MATLAB add-on and its source.

radia-optuna ships only a MATLAB add-on (.mltbx). Two explicit inputs bind
every Optuna contract in this package; neither is ever discovered or replaced:

* ``RADIA_OPTUNA_ADDON_ROOT`` (or an explicit ``addon_root`` argument): the
  installed add-on folder, i.e. the folder that holds ``optuna_mex.mexw64``,
  the native build receipt and the ``+radia`` tree.
* ``RADIA_OPTUNA_SOURCE`` (or an explicit ``source_root`` argument): the root
  of a clean ksugahar/optuna checkout at the pinned commit. Oracle evidence is
  source-bound and read only from here; the add-on carries no oracles.

The pin record ``optuna_pin.json`` is the single source of truth for the
source SHA, the evidence-ledger path inside the source and the published
add-on identity. Moving the pin edits that record only. Nothing here imports
Optuna, radia-optuna or MATLAB, and nothing executes upstream producers.
"""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
from typing import Any
import xml.etree.ElementTree as ElementTree

PIN_PATH = Path(__file__).with_name("optuna_pin.json")
PIN: dict[str, Any] = json.loads(PIN_PATH.read_text(encoding="utf-8"))
if PIN.get("schema") != "radia-mcp.optuna-pin.v1":
    raise RuntimeError(f"Unsupported Optuna pin record schema: {PIN.get('schema')!r}")
UPSTREAM_OPTUNA: str = PIN["upstream"]["optuna"]

ADDON_ENV = "RADIA_OPTUNA_ADDON_ROOT"
SOURCE_ENV = "RADIA_OPTUNA_SOURCE"

_REQUIRED_EVIDENCE = {"compatibility", "api_coverage", "python_oracle", "public_api_inventory",
                      "mcp_oracle", "test_manifest", "cuda_oracle", "cuda_density_oracle"}
_BINARY_SUFFIXES = {".mexw64", ".slx", ".png", ".mat", ".mltbx"}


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


class OptunaSourceError(ValueError):
    """The Optuna source checkout or its evidence ledger is not the pinned one."""


def sha256_bytes(path: Path) -> str:
    """Lower-case SHA-256 of the raw file bytes (binary identity)."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sha256_lf(path: Path) -> str:
    """Lower-case SHA-256 over UTF-8/LF-normalized bytes (text evidence)."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _git(root: Path, *arguments: str) -> str:
    try:
        return subprocess.check_output(["git", "-C", str(root), *arguments], text=True,
                                       stderr=subprocess.PIPE).strip()
    except (OSError, subprocess.CalledProcessError) as error:
        detail = getattr(error, "stderr", "") or error
        raise OptunaSourceError(f"Optuna source {root} is not a readable git checkout: {detail}") from error


def checked_source(source_root: str | os.PathLike[str] | None = None) -> Path:
    """Return the pinned package directory after checking the source checkout.

    The checkout must be the git top level (not a subdirectory), clean, at the
    pinned SHA, and must hold the pinned evidence ledger.
    """
    configured = str(source_root or "").strip() or os.environ.get(SOURCE_ENV, "").strip()
    expected = PIN["source"]["sha"]
    if not configured:
        raise OptunaSourceError(
            f"Set {SOURCE_ENV} to the root of a {PIN['source']['repository']} checkout at {expected}")
    root = Path(configured).expanduser().resolve()
    if not root.is_dir():
        raise OptunaSourceError(f"Optuna source checkout does not exist: {root}")
    top = Path(_git(root, "rev-parse", "--show-toplevel")).resolve()
    if top != root:
        raise OptunaSourceError(
            f"{SOURCE_ENV} must name the checkout root: actual={root}, expected={top}")
    head = _git(root, "rev-parse", "HEAD")
    if head != expected:
        raise OptunaSourceError(f"Wrong Optuna source commit: actual={head}, expected={expected}")
    dirty = _git(root, "status", "--porcelain", "--untracked-files=all")
    if dirty:
        raise OptunaSourceError(f"Pinned Optuna checkout is not clean: {dirty.splitlines()[:5]}")
    package = root / PIN["source"]["package_dir"]
    ledger = package / PIN["source"]["evidence_manifest"]
    if not ledger.is_file():
        raise OptunaSourceError(f"Pinned evidence ledger is missing: {ledger}")
    return package


def checked_evidence(package_root: Path) -> dict[str, Path]:
    """Resolve the pinned ledger and reject missing, unsafe or altered evidence."""
    root = package_root.resolve()
    manifest_path = root / PIN["source"]["evidence_manifest"]
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    identity = {"schema": "radia-optuna.compatibility-evidence.v1",
                "version": PIN["addon"]["version"], "oracle_version": UPSTREAM_OPTUNA,
                "hash_basis": "utf8-lf-bytes"}
    wrong = {key: (manifest.get(key), value) for key, value in identity.items()
             if manifest.get(key) != value}
    if wrong:
        raise OptunaSourceError(f"Invalid Optuna evidence identity (actual, expected): {wrong}")
    records = manifest.get("files", {})
    if set(records) != _REQUIRED_EVIDENCE:
        raise OptunaSourceError(
            f"Incomplete Optuna evidence inventory: actual={sorted(records)}, "
            f"expected={sorted(_REQUIRED_EVIDENCE)}")
    paths = {}
    for key, record in records.items():
        relative = PurePosixPath(record["path"])
        if (len(relative.parts) != 2 or relative.parts[0] not in {"oracles", "matlab"}
                or relative.suffix != ".json" or ".." in relative.parts
                or "\\" in str(relative) or ":" in str(relative)):
            raise OptunaSourceError(f"Unsafe Optuna evidence path: {relative}")
        path = (root / str(relative)).resolve()
        if not path.is_relative_to(root):
            raise OptunaSourceError(f"Optuna evidence escapes its package: {relative}")
        if not path.is_file():
            raise OptunaSourceError(f"Missing Optuna evidence {key}: {path}")
        actual = sha256_lf(path)
        if actual != record["sha256"]:
            raise OptunaSourceError(
                f"Optuna evidence hash mismatch: {key}: actual={actual}, expected={record['sha256']}")
        paths[key] = path
    paths["evidence_manifest"] = manifest_path
    return paths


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


def addon_tree_differences(addon_root: Path, package_root: Path) -> dict[str, list[str]]:
    """Compare the add-on file tree with the pinned source MATLAB tree."""
    source = package_root / PIN["source"]["matlab_tree"]
    extras = set(PIN["addon"]["addon_only_files"])

    def inventory(root: Path, skip: set[str]) -> dict[str, Path]:
        return {path.relative_to(root).as_posix(): path for path in root.rglob("*")
                if path.is_file() and path.relative_to(root).as_posix() not in skip}

    installed = inventory(addon_root, extras)
    expected = inventory(source, set())

    def digest(path: Path) -> str:
        return sha256_bytes(path) if path.suffix.lower() in _BINARY_SUFFIXES else sha256_lf(path)

    return {
        "missing": sorted(set(expected) - set(installed)),
        "unexpected": sorted(set(installed) - set(expected)),
        "changed": sorted(name for name in set(expected) & set(installed)
                          if digest(expected[name]) != digest(installed[name])),
    }
