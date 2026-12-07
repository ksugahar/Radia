"""Generic per-server status / introspection tool factory.

Pattern adopted 2026-05-24 from wjc9011/private_reference_solver_Multiphysics_MCP
(private_reference_solver_status, pdf_search_status, pdf_list_modules — each server
gives a clear "what can I do, am I healthy" snapshot).

Why this helps LLMs (and humans):
  - The live radia_mcp catalog is intentionally broad, so picking the right
    server is a discovery problem. Never hard-code its count; query
    ``radia_mcp_overview()``. mcp-server-legacy_reference_solver is a separate
    PyPI package (`pip install mcp-server-legacy_reference_solver`) and not in this
    catalog.
  - Each server's `<name>_status()` tool returns:
      - server name + module path
      - tool list (auto-introspected from FastMCP)
      - optional-dependency probe (e.g. chromadb installed?)
      - lightweight `--selftest` command and optional heavier audit command
      - one-line "what am I for" description
      - cross-link to companion servers
  - LLM can chain `<server>_status()` -> understand server -> call
    the right knowledge tool without trial-and-error

Usage in a server's server.py:

    from mcp.server.fastmcp import FastMCP
    from radia_mcp.common.status import register_status_tool

    mcp = FastMCP("bayesian-opt")

    # ... register your @mcp.tool() decorators here ...

    register_status_tool(
        mcp,
        server_name="bayesian-opt",
        description="Bayesian optimization for EM engineering",
        subpackage="radia_mcp.bayesian_opt",
        related_servers=["topology-optimization", "evolutionary"],
        optional_deps=["pymc", "emcee", "numpyro"],
    )
"""

from __future__ import annotations
from functools import lru_cache
import hashlib
import importlib
import importlib.metadata
import inspect
import json
from pathlib import Path
import re
import sys
from typing import Optional

@lru_cache(maxsize=None)
def _probe_dep(module_name: str) -> dict:
    """Check if an optional dep is importable without importing it.

    Status tools are called frequently by agents. Importing optional packages
    such as chromadb, matplotlib, or ngsolve just to read ``__version__`` makes
    status calls slow and can trigger side effects. ``find_spec`` plus package
    metadata is enough for an MCP health hint.
    """
    spec = importlib.util.find_spec(module_name)
    if spec is None:
        return {"installed": False, "version": None}
    try:
        version = importlib.metadata.version(module_name)
    except importlib.metadata.PackageNotFoundError:
        version = "unknown"
    except Exception as e:
        version = "unknown"
        return {"installed": True, "version": version,
                "version_probe_error": str(e)}
    return {"installed": True, "version": version}


def _selftest_command(server_name: str, subpackage: str) -> str:
    """Served keys run through `radia-mcp serve`; pack domains run their module."""
    from radia_mcp.guide.catalog import CATALOG
    if "entry_point" in CATALOG.get(server_name, {}):
        return f"radia-mcp serve {server_name} --selftest"
    return f"python -m {subpackage}.server --selftest"


def build_status_payload(
    server_name: str,
    description: str,
    subpackage: str,
    related_servers: Optional[list[str]] = None,
    optional_deps: Optional[list[str]] = None,
    mcp_tools: Optional[list[str]] = None,
    audit_command: Optional[str] = None,
    tool_groups: Optional[list[dict]] = None,
    runtime_contract: Optional[dict] = None,
    runtime_provenance: Optional[dict] = None,
) -> dict:
    """Build the status dict shape that every radia_mcp.* server returns."""
    payload = {
        "schema": "radia-mcp.server-status.v2",
        "status": "ready",
        "server": server_name,
        "subpackage": subpackage,
        "description": description,
        "selftest_command": _selftest_command(server_name, subpackage),
        "python_version": (f"{sys.version_info.major}."
                            f"{sys.version_info.minor}."
                            f"{sys.version_info.micro}"),
    }
    if audit_command:
        payload["audit_command"] = audit_command
    if mcp_tools is not None:
        payload["tools"] = sorted(mcp_tools)
        payload["n_tools"] = len(mcp_tools)
    if tool_groups:
        payload["tool_groups"] = tool_groups
        profiles = {str(group.get("profile", "")) for group in tool_groups}
        if len(profiles) == 1:
            payload["tool_profile"] = profiles.pop()
        payload["n_grouped_operations"] = sum(
            int(group.get("grouped_operations", 0)) for group in tool_groups
        )
    if related_servers:
        payload["related_servers"] = related_servers
    if optional_deps:
        payload["optional_deps"] = {
            d: dict(_probe_dep(d)) for d in optional_deps
        }
        payload["all_optional_deps_installed"] = all(
            v["installed"] for v in payload["optional_deps"].values()
        )
    if runtime_contract is not None:
        payload["runtime_contract"] = runtime_contract
    if runtime_provenance is not None:
        payload["runtime_provenance"] = runtime_provenance
    return payload


def _distribution_provenance(distribution_name: str = "radia-mcp") -> dict:
    """Return installed-distribution facts that expose editable-path drift."""
    result = {"name": distribution_name, "version": "unknown"}
    try:
        distribution = importlib.metadata.distribution(distribution_name)
    except importlib.metadata.PackageNotFoundError:
        return result
    result["version"] = distribution.version
    try:
        result["location"] = str(Path(distribution.locate_file("")).resolve())
    except OSError:
        result["location"] = str(distribution.locate_file(""))
    direct_url = distribution.read_text("direct_url.json")
    if direct_url:
        try:
            parsed = json.loads(direct_url)
            result["editable"] = bool(
                parsed.get("dir_info", {}).get("editable", False)
            )
            if parsed.get("url"):
                result["source_url"] = parsed["url"]
        except (TypeError, ValueError):
            result["direct_url_parse_error"] = True
    return result


def _distribution_for_subpackage(subpackage: str) -> str:
    root = subpackage.split(".")[0]
    return root.replace("_", "-")


def _runtime_provenance(subpackage: str) -> dict:
    """Identify the exact Python/MCP implementation loaded by this process."""
    module_name = f"{subpackage}.server"
    module = sys.modules.get(module_name)
    module_file = getattr(module, "__file__", None)
    if module_file is None:
        try:
            spec = importlib.util.find_spec(module_name)
        except (ImportError, AttributeError, ValueError):
            spec = None
        module_file = getattr(spec, "origin", None)
    result = {
        "python_executable": sys.executable,
        "module": module_name,
        "module_file": str(Path(module_file).resolve()) if module_file else None,
        "distribution": _distribution_provenance(_distribution_for_subpackage(subpackage)),
    }
    try:
        result["mcp_sdk_version"] = importlib.metadata.version("mcp")
    except importlib.metadata.PackageNotFoundError:
        result["mcp_sdk_version"] = "unknown"
    if module_file:
        try:
            result["module_file_sha256"] = hashlib.sha256(
                Path(module_file).read_bytes()
            ).hexdigest()
        except OSError:
            result["module_file_sha256"] = None
    return result


def _introspect_fastmcp_tools(mcp) -> list[str]:
    """Best-effort: list tool names registered on a FastMCP instance.

    FastMCP keeps tools in an internal registry; the exact attribute
    name varies by version. Falls back to None if introspection fails.
    """
    manager = getattr(mcp, "_tool_manager", None)
    if manager is not None:
        tools = getattr(manager, "_tools", None)
        if isinstance(tools, dict):
            return list(tools.keys())

    # Try the common attribute names across mcp 1.0+ versions
    for attr in ("_tools", "tools", "_tool_registry"):
        if hasattr(mcp, attr):
            obj = getattr(mcp, attr)
            if isinstance(obj, dict):
                return list(obj.keys())
            if hasattr(obj, "_tools"):   # nested
                inner = obj._tools
                if isinstance(inner, dict):
                    return list(inner.keys())
    # Try Pydantic-style or list iteration
    try:
        tools = mcp.list_tools()
        if inspect.isawaitable(tools):
            tools.close()
            return []
        return [t.name for t in tools]
    except Exception:
        return []


def control_tool_stem(server_name: str) -> str:
    """Convert a public server key to the stable ASCII tool-name stem."""
    return re.sub(r"[^A-Za-z0-9_]", "_", server_name)


def register_status_tool(
    mcp,
    server_name: str,
    description: str,
    subpackage: str,
    related_servers: Optional[list[str]] = None,
    optional_deps: Optional[list[str]] = None,
    audit_command: Optional[str] = None,
    tool_name: Optional[str] = None,
) -> None:
    """Register a `<server>_status` MCP tool that returns the dict above.

    Args:
        mcp: FastMCP instance (already created in the server module)
        server_name: e.g. "bayesian-opt"
        description: one-line "what am I for"
        subpackage: e.g. "radia_mcp.bayesian_opt"
        related_servers: list of MCP server short names that pair well
                          (e.g. ["topology-optimization", "evolutionary"])
        optional_deps: pip package names to probe (chromadb, pymc, etc.)
        audit_command: optional heavier repo-wide validation/audit command,
                       separate from the lightweight `--selftest` health check.
        tool_name: override the auto-generated tool name (default:
                    normalized server key, plus "_status")
    """
    if tool_name is None:
        tool_name = f"{control_tool_stem(server_name)}_status"

    @mcp.tool(name=tool_name)
    def _status() -> dict[str, object]:
        return build_status_payload(
            server_name=server_name,
            description=description,
            subpackage=subpackage,
            related_servers=related_servers,
            optional_deps=optional_deps,
            mcp_tools=_introspect_fastmcp_tools(mcp),
            audit_command=audit_command,
            tool_groups=list(getattr(mcp, "_radia_tool_groups", ())),
        )
    # docstring set after definition so it appears in tool description
    _status.__doc__ = (
        f"Status / introspection for {server_name}.\n\n"
        f"Returns a dict with: server name, subpackage path, tool list,\n"
        f"optional dependency probe, Python version, selftest command,\n"
        f"optional audit command, and related servers.\n"
        f"Call this first if you're unsure whether the server is healthy\n"
        f"or what tools it exposes."
    )
    status_tool = mcp._tool_manager._tools[tool_name]
    status_tool.description = _status.__doc__

    # Every server that has a status tool also gets ``<server>_reload_code``:
    # the package is an editable install, and until 2026-09-02 each code
    # change still meant restarting the server because the running process
    # kept the old modules, FastMCP kept the old function objects, and the
    # client kept the tool list it saw at connection.
    # Keep this import lazy: document/conversion helpers import
    # ``radia_mcp.common`` in lightweight environments that intentionally do
    # not install the MCP SDK, while a server calling this function always has
    # it available.
    from radia_mcp._shared.hot_reload import register_reload_tool

    register_reload_tool(mcp, tool_name.removesuffix("_status") + "_reload_code",
                         module_prefix=subpackage.split('.')[0])

    # MathWorks-style runtime contract: every server exposes complete tool
    # annotations and exact loaded-source provenance.  This happens after the
    # shared status/reload controls are registered so those tools are covered
    # too.  Server-specific annotation passes may refine the inferred presets.
    from radia_mcp.common.mcp_contract import (
        apply_tool_contract,
        audit_tool_contract,
        get_client_connection_state,
    )
    from radia_mcp.common.server_hardening import install_call_log

    distribution = _distribution_provenance(_distribution_for_subpackage(subpackage))
    apply_tool_contract(
        mcp,
        server_name=server_name,
        version=str(distribution.get("version", "unknown")),
    )
    from radia_mcp.common.argument_check import install_argument_check

    # Inside the call log, so a refused call is logged as refused.
    install_argument_check(mcp)
    short = server_name.replace("-", "_")
    install_call_log(
        mcp,
        f"{short}_tool_calls.jsonl",
        f"RADIA_MCP_{short.upper()}_CALL_LOG",
    )

    # The closure deliberately computes the audit at call time: a later
    # server-specific policy pass or hot reload must be visible immediately.
    original_status = _status
    tool = mcp._tool_manager._tools[tool_name]
    meta = dict(getattr(tool, "meta", None) or {})
    meta["caeai.control_plane"] = "status"
    tool.meta = meta
    registration_provenance = _runtime_provenance(subpackage)

    def _status_with_runtime_contract() -> dict:
        payload = original_status()
        payload["runtime_contract"] = audit_tool_contract(mcp)
        payload["client_connection"] = get_client_connection_state(mcp)
        provenance = _runtime_provenance(subpackage)
        registered_hash = registration_provenance.get("module_file_sha256")
        current_hash = provenance.get("module_file_sha256")
        provenance["module_sha256_at_registration"] = registered_hash
        provenance["source_changed_since_registration"] = (
            bool(registered_hash and current_hash)
            and registered_hash != current_hash
        )
        payload["runtime_provenance"] = provenance
        return payload

    tool.fn = _status_with_runtime_contract
