"""Checked upstream-Optuna compatibility evidence for the MATLAB domain layer.

This module deliberately does not import Optuna.  Upstream Optuna and the
official optuna-mcp server remain external oracle owners; radia-mcp reads and
audits the checked evidence they produced, bound to the pinned radia-optuna
source checkout (``RADIA_OPTUNA_SOURCE``, see ``optuna_evidence``).  The
installed MATLAB add-on carries no oracles and is never read here.
"""

from __future__ import annotations

from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re
from typing import Any

from .optuna_evidence import PIN, UPSTREAM_OPTUNA, checked_evidence, checked_source


# Any local function declaration, including bracketed output lists.  The name
# filter below then applies MATLAB's own rule.  Matching only ``test``-prefixed
# names missed a shared-behavior test named ``...Test`` entirely: it appeared
# in neither the discovered set nor the unclassified list, so the manifest
# gate reported "pass" while the test went unclassified.
_FUNCTION_DECLARATION = re.compile(
    r"(?mi)^[ \t]*function\s+"
    r"(?:\[[^\]]*\]\s*=\s*|[A-Za-z]\w*\s*=\s*)?"
    r"([A-Za-z]\w*)\s*\("
)


def _is_matlab_test_name(name: str) -> bool:
    """Apply MATLAB's rule: a test begins or ends with "test", any case."""
    lowered = name.lower()
    return lowered.startswith("test") or lowered.endswith("test")


def _sha256(path: Path) -> str:
    content = path.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(content).hexdigest().upper()


def _json(path: Path) -> dict[str, Any]:
    value = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(value, dict):
        raise ValueError(f"Expected a JSON object: {path}")
    return value


# The checked evidence the compatibility claim rests on, named explicitly.
# A key-suffix filter used to select these and silently dropped api_coverage
# and public_api_inventory -- precisely the artifacts that back the reported
# public-API closure counts -- so the provenance hashes omitted them.
_EVIDENCE_KEYS = (
    "compatibility",
    "api_coverage",
    "python_oracle",
    "public_api_inventory",
    "mcp_oracle",
    "test_manifest",
)


# Producers stay in the radia-optuna source repository; radia-mcp only checks
# that they exist next to the evidence they produced.
_GENERATORS = {
    "python_generator": "oracles/generate_optuna_oracle.py",
    "api_inventory_generator": "oracles/generate_optuna_api_inventory.py",
    "api_coverage_generator": "tools/generate_optuna_api_coverage.py",
    "mcp_generator": "oracles/generate_optuna_mcp_oracle.py",
    "manifest_generator": "tools/generate_optuna_test_manifest.py",
}


def _evidence_paths(root: Path) -> dict[str, Path]:
    evidence = checked_evidence(root)
    paths = {name: evidence[name] for name in _EVIDENCE_KEYS}
    paths.update({name: root / relative for name, relative in _GENERATORS.items()})
    return paths


def matlab_optuna_compatibility_contract(
    source_root: str | os.PathLike[str] | None = None,
) -> dict[str, Any]:
    """Read stored evidence from the pinned radia-optuna source checkout.

    The checkout must be clean and at the pinned SHA; damaged evidence raises.
    This does not execute numerical tests.
    """
    root = checked_source(source_root)
    paths = checked_evidence(root)
    compatibility = _json(paths["compatibility"])
    api_coverage = _json(paths["api_coverage"])
    python_oracle = _json(paths["python_oracle"])
    public_api = _json(paths["public_api_inventory"])
    mcp_oracle = _json(paths["mcp_oracle"])
    manifest = _json(paths["test_manifest"])
    counts = Counter(
        str(entry.get("classification", "")) for entry in manifest.get("entries", [])
    )
    errors: list[str] = []
    if compatibility.get("schema") != "radia.optuna-upstream-compatibility.v2":
        errors.append("unexpected compatibility schema")
    claim = str(compatibility.get("claim", ""))
    # The drop-in boundary may sit in the claim or in the explicit not-claimed
    # list; either way the contract must reject binary drop-in parity.
    not_claimed = " ".join(str(item) for item in compatibility.get("unsupported_or_not_claimed", []))
    if not (
        any(boundary in claim
            for boundary in ("not a drop-in replacement", "not a Python binary drop-in"))
        or "binary drop-in replacement" in not_claimed
    ):
        errors.append("compatibility contract must reject binary drop-in parity")
    pinned = UPSTREAM_OPTUNA
    versions = {
        "direct Python oracle": python_oracle.get("optuna_version"),
        "official MCP oracle": mcp_oracle.get("optuna_version"),
        "test manifest": manifest.get("upstream_version"),
        "public API inventory": public_api.get("optuna_version"),
        "MATLAB API coverage": api_coverage.get("upstream_version"),
    }
    for label, actual in versions.items():
        if actual != pinned:
            errors.append(f"{label} is not pinned to optuna=={pinned}: actual={actual!r}")
    if mcp_oracle.get("optuna_mcp_version") != PIN["upstream"]["optuna_mcp"]:
        errors.append(
            f"official MCP oracle is not optuna-mcp {PIN['upstream']['optuna_mcp']}: "
            f"actual={mcp_oracle.get('optuna_mcp_version')!r}")
    if mcp_oracle.get("transport") != "stdio":
        errors.append("official MCP oracle was not captured over stdio")
    if public_api.get("schema") != "radia.test.optuna50-public-api.v1":
        errors.append("unexpected Optuna public API inventory schema")
    if api_coverage.get("schema") != "radia.optuna50-api-coverage.v1":
        errors.append("unexpected MATLAB Optuna API coverage schema")
    if api_coverage.get("upstream_inventory_sha256") != _sha256(
        paths["public_api_inventory"]
    ):
        errors.append("MATLAB API coverage was not generated from the checked inventory")
    if api_coverage.get("upstream_oracle_sha256") != _sha256(
        paths["python_oracle"]
    ):
        errors.append("MATLAB API coverage was not generated from the checked oracle")
    if bool(api_coverage.get("full_compatibility_complete")):
        if (
            int(api_coverage.get("surface_missing_count", -1)) != 0
            or int(api_coverage.get("oracle_unmapped_count", -1)) != 0
            or int(api_coverage.get("oracle_partial_count", -1)) != 0
            or int(api_coverage.get("required_oracle_asserted_count", -1)) != 0
            or int(api_coverage.get("required_oracle_unmapped_count", -1)) != 0
            or int(api_coverage.get("required_oracle_mapped_count", -1))
            != int(api_coverage.get("required_entry_count", -2))
        ):
            errors.append("full API compatibility was claimed before closure")
    return {
        "schema": "radia-mcp.matlab-optuna-compatibility/v1",
        "status": "ready" if not errors else "error",
        "ok": not errors,
        "runtime_owner": "MathWorks MATLAB MCP Server",
        "oracle_owner": f"optuna=={UPSTREAM_OPTUNA} and official optuna/optuna-mcp",
        "claim": claim,
        "root": str(root),
        "source_kind": "pinned-source",
        "source_sha": PIN["source"]["sha"],
        "evidence_manifest_sha256": _sha256(paths["evidence_manifest"]),
        "oracle_versions": {
            "optuna": python_oracle.get("optuna_version"),
            "python": python_oracle.get("python_version"),
            "numpy": python_oracle.get("numpy_version"),
            "scipy": python_oracle.get("scipy_version"),
            "torch": python_oracle.get("torch_version"),
            "cmaes": python_oracle.get("cmaes_version"),
            "optuna_mcp": mcp_oracle.get("optuna_mcp_version"),
        },
        "transport": {
            "seeded_numerical_oracle": "direct-python",
            "public_mcp_contract": mcp_oracle.get("transport"),
            "mcp_sampler_seed_supported": bool(
                mcp_oracle.get("sampler_seed_supported", False)
            ),
        },
        "test_counts": {
            "upstream_python": counts["upstream-python"],
            "upstream_mcp": counts["upstream-mcp"],
            "matlab_integration": counts["matlab-integration"],
            "total": sum(counts.values()),
        },
        "shared_behavior_verified": compatibility.get(
            "shared_behavior_verified", []
        ),
        "matlab_integration_only": compatibility.get(
            "matlab_integration_only", []
        ),
        "unsupported_or_not_yet_oracled": compatibility.get(
            "unsupported_or_not_claimed", []
        ),
        "public_api_closure": {
            key: api_coverage.get(key)
            for key in (
                "surface_entry_count",
                "surface_present_count",
                "surface_missing_count",
                "oracle_verified_count",
                "oracle_asserted_count",
                "oracle_partial_count",
                "oracle_unmapped_count",
                "required_entry_count",
                "required_present_count",
                "required_oracle_mapped_count",
                "required_oracle_asserted_count",
                "required_oracle_unmapped_count",
                "full_compatibility_complete",
            )
        },
        "evidence_sha256": {
            name: _sha256(paths[name]) if paths[name].is_file() else None
            for name in _EVIDENCE_KEYS
        },
        "errors": errors,
    }


def matlab_optuna_oracle_audit(
    source_root: str | os.PathLike[str] | None = None,
) -> dict[str, Any]:
    """Audit fixture provenance, policy sync, and test-manifest completeness."""
    root = checked_source(source_root)
    contract = matlab_optuna_compatibility_contract(source_root)
    paths = _evidence_paths(root)
    manifest = _json(paths["test_manifest"])
    expected = {
        (str(entry.get("file")), str(entry.get("test")))
        for entry in manifest.get("entries", [])
    }
    discovered: set[tuple[str, str]] = set()
    for path in sorted((root / "tests" / "matlab").glob("test_optuna*.m")):
        for name in _FUNCTION_DECLARATION.findall(path.read_text(encoding="utf-8")):
            if name != path.stem and _is_matlab_test_name(name):
                discovered.add((path.name, name))

    agent_policy = (root / "AGENTS.md").read_text(encoding="utf-8").strip()
    missing = sorted(discovered - expected)
    stale = sorted(expected - discovered)
    errors = list(contract["errors"])
    if missing:
        errors.append(f"unclassified MATLAB tests: {missing}")
    if stale:
        errors.append(f"stale manifest entries: {stale}")
    if not agent_policy:
        errors.append("Standalone Optuna execution policy is empty")
    missing_files = [str(path) for path in paths.values() if not path.is_file()]
    if missing_files:
        errors.append(f"missing evidence files: {missing_files}")

    return {
        "schema": "radia-mcp.matlab-optuna-oracle-audit/v1",
        "status": "pass" if not errors else "fail",
        "ok": not errors,
        "root": str(root),
        "upstream_version": UPSTREAM_OPTUNA,
        "source_sha": PIN["source"]["sha"],
        "test_function_count": len(discovered),
        "manifest_entry_count": len(expected),
        "missing_manifest_entries": [list(item) for item in missing],
        "stale_manifest_entries": [list(item) for item in stale],
        "policy_source": "radia-optuna/AGENTS.md",
        "policy_sha256": (
            hashlib.sha256(agent_policy.encode("utf-8")).hexdigest().upper()
            if agent_policy
            else None
        ),
        "evidence_sha256": {
            name: _sha256(path) for name, path in paths.items() if path.is_file()
        },
        "regeneration_owner": "radia-optuna source repository; never generated by radia-mcp",
        "regeneration_commands": [
            "python oracles/generate_optuna_oracle.py",
            "python oracles/generate_optuna_api_inventory.py",
            "python tools/generate_optuna_api_coverage.py",
            "python oracles/generate_optuna_mcp_oracle.py",
            "python tools/generate_optuna_test_manifest.py --test-directory tests/matlab --output oracles/optuna_test_manifest.json",
        ],
        "matlab_verification": {
            "execute_with": "official MATLAB MCP run_matlab_test_file",
            "test_glob": "tests/matlab/test_optuna*.m",
        },
        "errors": errors,
    }


__all__ = [
    "matlab_optuna_compatibility_contract",
    "matlab_optuna_oracle_audit",
]
