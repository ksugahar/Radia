"""
MCP Server: radia_mcp.meta

Cross-server catalog + health check for the radia_mcp
ecosystem. Use this server as the FIRST stop when you don't know
which other server to call.

Usage:
    python -m radia_mcp.maintenance serve radia-mcp.meta              # stdio
    python -m radia_mcp.maintenance serve radia-mcp.meta --selftest   # self-test
"""

import copy
import importlib
import shutil
import sys
import time
from typing import Any

from mcp.server.fastmcp import FastMCP
from mcp.types import ToolAnnotations

from radia_mcp.common import register_status_tool
from radia_mcp.common.mcp_contract import validate_solver_artifact_identity
from . import bug_patterns, catalog, operations
from .knowledge.tests_design import get_tests_design_guide

mcp = FastMCP("radia-mcp.meta")

_HEALTH_CACHE: dict | None = None
_HEALTH_CACHE_AT = 0.0
_HEALTH_CACHE_TTL_S = 30.0


# ============================================================
# Catalog tools
# ============================================================

@mcp.tool(annotations=ToolAnnotations(readOnlyHint=True, destructiveHint=False,
                                    idempotentHint=True, openWorldHint=False))
def radia_mcp_operations(topic: str = "") -> dict[str, Any]:
    """List/read locally registered HPC, scheduler and runtime operations notes.

    Empty topic lists available ids. Exact topic ids return curated instructions
    with source provenance. Site data stays outside public packages. This tool
    only reads knowledge: it never connects to hosts or executes/submits jobs.
    Site queue limits are dated observations, not policy or submission permission.
    """
    return operations.lookup(topic)


@mcp.tool()
def radia_mcp_overview(full: bool = False) -> dict:
    """Compact first-call catalog of all radia_mcp.* servers.

    Use this as your FIRST tool call if you don't know which radia_mcp
    server has the knowledge you need. Returns a dict with:
        - n_servers: how many subpackages exist
        - servers: list of {name, description, tags} by default

    Filter by tag with `radia_mcp_by_tag`; drill into a single server
    with `radia_mcp_get`. Pass full=True for the previous full entries.

    Args:
        full: Return complete catalog entries instead of the compact list.
    """
    servers = catalog.list_all()
    external = catalog.list_external()
    return {
        "n_servers": len(servers),
        "servers": servers if full else [
            {key: server[key] for key in ("name", "description", "tags")}
            for server in servers
        ],
        "tags_available": sorted({
            t for s in servers for t in s.get("tags", [])
        }),
        "external_packages": external,
        "n_external_packages": len(external),
        "next_step_hint":
            "Call radia_mcp_get(name) for one complete catalog entry, or "
            "<server>_status() for live introspection + dependency probe. "
            "External packages "
            "(optuna-mcp / legacy_reference_solver) ship from their own "
            "repos — see entries in `external_packages` for install paths.",
    }


@mcp.tool()
def radia_mcp_naming_conventions() -> dict:
    """Return the canonical naming contract used by every bundled MCP server."""
    return {
        "client_key": "radia-mcp.<name> (dots for sub-servers/packs), equal to the catalog key",
        "python": "radia_mcp.<python_module>",
        "command": "radia-mcp serve <catalog-key>",
        "catalog_key": "<catalog-key>",
        "domains": "pack members have no command of their own; serve their pack",
        "tool_prefix": "<domain>_ (underscores)",
        "compatibility": "No aliases: retired names are deleted, not redirected. Cubit GUI-only tools such as cubit_show were removed by the headless policy; use current tools/list and headless journal workflows instead.",
        "servers": catalog.list_all(),
    }


@mcp.tool()
def radia_mcp_get(name: str) -> dict:
    """Look up one server by short name (e.g. 'bayesian-opt', 'ih', 'kelvin')."""
    info = catalog.get(name)
    if info is None:
        info = next(({"external": True, **entry} for entry in catalog.list_external()
                     if name in {entry["name"], entry.get("entry_point")}), None)
    if info is None:
        return {
            "error": f"Unknown server '{name}'",
            "available": sorted(catalog.CATALOG.keys()),
        }
    return {"name": name, **info}


@mcp.tool()
def radia_mcp_by_tag(tag: str) -> dict:
    """Servers tagged with `tag`.

    Common tags: 'fem', 'bem', 'application', 'theory', 'optimization',
    'ml', 'cad', 'mesh', 'solver', 'materials', 'meta', 'benchmark'.
    """
    matches = catalog.find_by_tag(tag)
    return {
        "tag": tag,
        "n_matches": len(matches),
        "servers": matches,
    }


@mcp.tool()
def radia_mcp_related(name: str) -> dict:
    """Servers that pair well with `name` (e.g. radia_mcp_related('bayesian-opt')
    returns evolutionary + topology-optimization + related ML servers)."""
    related = catalog.find_related(name)
    return {
        "name": name,
        "n_related": len(related),
        "related": related,
    }


@mcp.tool()
def radia_mcp_validate_solver_artifact(
    artifact: dict[str, Any],
) -> dict[str, Any]:
    """Validate neutral solver-artifact identity before domain-specific gates.

    This rejects stale or ambiguous result packages that omit solver and
    producer versions, UTC creation time, SI units, coordinate system,
    digests, or bounded timing evidence. It does not assert physical
    correctness; pass the accepted artifact to its domain-specific gate next.
    """
    return validate_solver_artifact_identity(artifact)


# ============================================================
# Health check
# ============================================================

@mcp.tool()
def radia_mcp_health(force_refresh: bool = False) -> dict:
    """Probe importability of every radia_mcp.* subpackage.

    Returns per-subpackage import_ok status. Surfaces broken installs
    (missing entry points, half-applied editable install, etc.) early.

    Args:
        force_refresh: Ignore the short in-process cache and re-import/probe all
            cataloged subpackages. Defaults to False for fast repeated MCP calls.
    """
    global _HEALTH_CACHE, _HEALTH_CACHE_AT

    now = time.monotonic()
    if (not force_refresh and _HEALTH_CACHE is not None
            and now - _HEALTH_CACHE_AT <= _HEALTH_CACHE_TTL_S):
        cached = copy.deepcopy(_HEALTH_CACHE)
        cached["from_cache"] = True
        cached["cache_age_s"] = round(now - _HEALTH_CACHE_AT, 6)
        return cached

    t0 = time.perf_counter()
    out = []
    for name, info in catalog.CATALOG.items():
        subpkg = info["subpackage"]
        result = {"name": name, "subpackage": subpkg}
        try:
            importlib.import_module(subpkg)
            result["import_ok"] = True
        except ImportError as e:
            result["import_ok"] = False
            result["error"] = str(e)
        except Exception as e:
            result["import_ok"] = False
            result["error"] = f"{type(e).__name__}: {e}"
        out.append(result)

    healthy = sum(1 for r in out if r["import_ok"])
    payload = {
        "n_servers_total": len(out),
        "n_servers_healthy": healthy,
        "all_healthy": healthy == len(out),
        "results": out,
        "python_version": (f"{sys.version_info.major}."
                            f"{sys.version_info.minor}."
                            f"{sys.version_info.micro}"),
        "elapsed_ms": round((time.perf_counter() - t0) * 1000.0, 3),
        "from_cache": False,
        "cache_ttl_s": _HEALTH_CACHE_TTL_S,
    }
    _HEALTH_CACHE = copy.deepcopy(payload)
    _HEALTH_CACHE_AT = now
    return payload


@mcp.tool()
def radia_mcp_golden_gate(check_path: bool = False) -> dict:
    """Machine-readable golden-quality gate for the radia-mcp server fleet.

    This is intentionally lightweight: it audits catalog, discovery, related
    links, external-MCP boundaries, and optional entry-point visibility without
    launching every server selftest. For the full gate, run the commands
    returned under ``full_gate_commands``.

    For numerical lock authoring, use ``tests_design_guide``; this fleet gate
    does not certify physical accuracy or approve numerical baselines.
    """
    servers = catalog.list_all()
    catalog_names = set(catalog.CATALOG)
    external_names = set(catalog.EXTERNAL_PACKAGES)
    checks: list[dict] = []

    def add(name: str, ok: bool, detail: str, evidence: dict | None = None) -> None:
        row = {"name": name, "ok": bool(ok), "detail": detail}
        if evidence is not None:
            row["evidence"] = evidence
        checks.append(row)

    missing_required = []
    missing_selftest = []
    bad_entrypoints = []
    for entry in servers:
        name = entry["name"]
        served = entry.get("kind") != "domain"
        required = ("subpackage", "description", "primary_tools", "tags")
        for key in (*required, "entry_point") if served else required:
            if key not in entry or entry[key] in ("", [], None):
                missing_required.append(f"{name}.{key}")
        if not served:
            continue
        entry_point = entry.get("entry_point", "")
        if entry_point != f"radia-mcp serve {name}":
            bad_entrypoints.append(f"{name}: {entry_point}")
        expected_selftest = f"{entry_point} --selftest"
        if entry.get("selftest_command") != expected_selftest:
            missing_selftest.append(f"{name}: {entry.get('selftest_command')}")

    add(
        "catalog_required_fields",
        not missing_required,
        "Every catalog entry declares subpackage, description, tools and tags; served keys also declare their command.",
        {"missing": missing_required[:10], "n_missing": len(missing_required)},
    )
    add(
        "entrypoint_naming",
        not bad_entrypoints,
        "Every served key runs as `radia-mcp serve <key>`.",
        {"bad": bad_entrypoints[:10], "n_bad": len(bad_entrypoints)},
    )
    add(
        "selftest_command_coverage",
        not missing_selftest,
        "Every served key exposes a lightweight --selftest command.",
        {"bad": missing_selftest[:10], "n_bad": len(missing_selftest)},
    )

    missing_related = []
    asymmetric = []
    for name, info in catalog.CATALOG.items():
        related = set(info.get("related", []))
        for other in related:
            if other not in catalog_names and other not in external_names:
                missing_related.append(f"{name} -> {other}")
            elif other in catalog_names and name not in set(catalog.CATALOG[other].get("related", [])):
                asymmetric.append(f"{name} -> {other}")
    add(
        "related_links_resolve",
        not missing_related,
        "All related links point to a cataloged server or declared external MCP package.",
        {"missing": missing_related[:10], "n_missing": len(missing_related)},
    )
    add(
        "internal_related_links_bidirectional",
        not asymmetric,
        "Internal related links are bidirectional for reliable agent navigation.",
        {"asymmetric": asymmetric[:10], "n_asymmetric": len(asymmetric)},
    )

    external_entrypoints = {
        name: info.get("entry_point", "")
        for name, info in catalog.EXTERNAL_PACKAGES.items()
    }
    radia_matlab = catalog.CATALOG.get("matlab-mcp-lab", {})
    radia_matlab_tools = set(radia_matlab.get("primary_tools", []))
    optuna_mcp_related = set(
        catalog.EXTERNAL_PACKAGES.get("optuna-mcp", {}).get("related", [])
    )
    add(
        "optuna_external_boundary",
        (
            "optuna" not in catalog_names
            and "optuna-mcp" in external_names
            and "matlab_optuna_mcp_route" in radia_matlab_tools
            and "matlab-mcp-lab" in optuna_mcp_related
        ),
        "Shared Optuna operation stays upstream; radia-mcp exposes only the MATLAB difference route.",
        {
            "catalog_has_optuna": "optuna" in catalog_names,
            "external_has_optuna_mcp": "optuna-mcp" in external_names,
            "optuna_entry_point": external_entrypoints.get("optuna-mcp"),
            "matlab_difference_tool": "matlab_optuna_mcp_route",
            "upstream_links_radia_matlab_difference": (
                "matlab-mcp-lab" in optuna_mcp_related
            ),
        },
    )

    if check_path:
        missing_cli = [] if shutil.which("radia-mcp") else ["radia-mcp"]
        add(
            "entrypoints_on_path",
            not missing_cli,
            "The radia-mcp console script is visible on PATH in this environment.",
            {"missing": missing_cli[:10], "n_missing": len(missing_cli)},
        )
    else:
        add(
            "entrypoints_on_path",
            True,
            "Skipped PATH probing; pass check_path=True for local editable-install verification.",
            {"skipped": True},
        )

    all_passed = all(row["ok"] for row in checks)
    return {
        "level": "golden" if all_passed else "needs_attention",
        "all_passed": all_passed,
        "n_servers": len(servers),
        "n_external_packages": len(external_names),
        "checks": checks,
        "full_gate_commands": [
            "python tools/policy_lint.py --tracked-only",
            "pytest tests/test_meta_health.py tests/test_each_server_selftest.py tests/test_policy_lint.py",
        ],
    }


# ============================================================
# Bug-pattern catalog -- learned anti-patterns the lab has hit
# (call BEFORE writing new code in the affected area).
# ============================================================

@mcp.tool()
def tests_design_guide(section: str = "overview") -> dict:
    """Read the AI-authored electromagnetic tests design manual, one section.

    Start with overview; the response lists section IDs. Covers sensitive locks,
    production mutation evidence, coverage limits and execution preflight.
    Read-only: does not execute cases, modify baselines or approve criteria.
    Unknown section IDs raise with the allowed choices.
    """
    return get_tests_design_guide(section)


@mcp.tool()
def bug_patterns_lookup(topic: str = "",
                        severity: str = "",
                        recent_days: int = 0) -> dict:
    """Query the learned bug-pattern catalog.

    USE THIS BEFORE writing new panel / calc_*.py / release / Cubit
    plugin / license-handling code -- the catalog records every
    bug class the lab has hit in real incidents, with the prevention
    rule for each.  Saves repeating the same mistakes.

    For the lock-creation procedure, use ``tests_design_guide``. This lookup
    remains the incident catalog rather than a second design manual.

    Args:
        topic: substring filter against tags + id + title.
            Examples: "panel", "release", "cubit-license", "taskmanager".
            Empty = no filter.
        severity: "high" | "medium" | "low".  Empty = any.
        recent_days: only patterns observed within the last N days.
            0 = no age filter.

    Returns:
        ``{"matched": N, "patterns": [...]}`` where each entry has
        ``id`` / ``title`` / ``severity`` / ``what`` / ``root_cause``
        / ``prevention`` / ``detection`` / ``related``.

    Example use cases:
      - Before editing radia_<topic>.py: ``bug_patterns_lookup("panel")``
      - Before tagging a release: ``bug_patterns_lookup("release")``
      - Before touching Cubit licensing: ``bug_patterns_lookup("cubit-license")``
      - Weekly digest: ``bug_patterns_lookup(recent_days=14)``
    """
    matched = bug_patterns.lookup(
        topic=topic or None,
        severity=severity or None,
        recent_days=recent_days or None,
    )
    return {
        "matched": len(matched),
        "patterns": matched,
        "hint": ("Read 'prevention' first; that's the rule to follow.  "
                 "Check 'detection' to know which test/audit catches "
                 "the regression if you forget."),
    }


@mcp.tool()
def bug_patterns_stats() -> dict:
    """Counts of catalogued bug patterns by severity + topic.

    Quick health check for the bug catalog itself.  Use to see
    which areas of the codebase have the most learned anti-patterns
    (= the areas that historically bite the most)."""
    return bug_patterns.stats()


# ============================================================
# Self-introspection (uniform with other radia_mcp servers)
# ============================================================

register_status_tool(
    mcp,
    server_name="radia-mcp.meta", tool_name='radia_meta_status',
    description="Cross-server catalog of all radia_mcp.* servers "
                "(★ recommended first call when picking a tool)",
    subpackage="radia_mcp.meta",
    related_servers=[],
    optional_deps=[],
)


# ============================================================
# Entry point
# ============================================================

def main():
    if "--selftest" in sys.argv:
        print("radia-mcp meta server self-test:")
        ov = radia_mcp_overview()
        print(f"  servers cataloged: {ov['n_servers']}")
        print(f"  tags available:    {len(ov['tags_available'])}")
        # Quick health (lighter — don't fail selftest if some
        # subpackages are unbuildable on this machine)
        h = radia_mcp_health()
        print(f"  health: {h['n_servers_healthy']}/{h['n_servers_total']} import OK")
        if not h["all_healthy"]:
            unhealthy = [r for r in h["results"] if not r["import_ok"]]
            print(f"  unhealthy subpackages ({len(unhealthy)}):")
            for r in unhealthy[:5]:
                print(f"    - {r['name']}: {r.get('error', '?')[:60]}")
            if len(unhealthy) > 5:
                print(f"    ... and {len(unhealthy) - 5} more")
        # Tag query
        opt = radia_mcp_by_tag("optimization")
        print(f"  servers tagged 'optimization': {opt['n_matches']}")
        # Related query
        rel = radia_mcp_related("bayesian-opt")
        print(f"  related to bayesian-opt: {[r['name'] for r in rel['related']]}")
        gate = radia_mcp_golden_gate()
        print(f"  golden gate: {gate['level']} ({len(gate['checks'])} checks)")
        assert gate["all_passed"], gate
        guide = tests_design_guide()
        assert guide["section"] == "overview" and guide["read_only"] is True
        print(f"  tests design guide: {len(guide['sections'])} sections")
        print("  PASSED")
        return

    mcp.run(transport="stdio")


if __name__ == "__main__":
    main()
