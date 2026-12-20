"""Test that all cataloged radia_mcp.* subpackages import + have status_tool wired.

This is the canonical "is the package healthy" test — run on every PR
+ release. Catches:
  - import-time errors in any subpackage (broken refactor)
  - missing register_status_tool call in new servers (policy violation)
  - catalog.py drift from actual subpackage list
"""

import re
from pathlib import Path

import pytest


def test_meta_health_all_subpackages_import():
    """All cataloged subpackages must import cleanly."""
    from radia_mcp.guide.server import radia_mcp_health
    h = radia_mcp_health()
    assert h["all_healthy"], (
        f"{h['n_servers_total'] - h['n_servers_healthy']} subpackages "
        f"failed to import: "
        f"{[r['name'] + ': ' + r.get('error', '?')[:80] for r in h['results'] if not r['import_ok']]}"
    )


def test_meta_health_caches_repeated_probe_in_process():
    """Repeated MCP health calls should not re-probe the whole fleet."""
    from radia_mcp.guide.server import radia_mcp_health

    fresh = radia_mcp_health(force_refresh=True)
    assert fresh["from_cache"] is False
    assert fresh["elapsed_ms"] >= 0.0
    assert fresh["cache_ttl_s"] > 0.0

    cached = radia_mcp_health()
    assert cached["from_cache"] is True
    assert cached["cache_age_s"] >= 0.0
    assert cached["n_servers_total"] == fresh["n_servers_total"]
    assert cached["n_servers_healthy"] == fresh["n_servers_healthy"]

    refreshed = radia_mcp_health(force_refresh=True)
    assert refreshed["from_cache"] is False


def test_status_optional_dep_probe_avoids_runtime_import(monkeypatch):
    """Status tools should use import metadata, not import heavy deps."""
    from radia_mcp.common import status as status_mod

    status_mod._probe_dep.cache_clear()

    def _boom(name):
        raise AssertionError(f"unexpected import of optional dependency {name}")

    monkeypatch.setattr(status_mod.importlib, "import_module", _boom)
    payload = status_mod.build_status_payload(
        server_name="test",
        description="test",
        subpackage="radia_mcp.test",
        optional_deps=["json"],
    )

    assert payload["optional_deps"]["json"]["installed"] is True
    assert "version" in payload["optional_deps"]["json"]


def test_meta_catalog_has_at_least_30_servers():
    """Sanity floor — catalog should not silently shrink."""
    from radia_mcp.guide import catalog
    assert len(catalog.CATALOG) >= 30, \
        f"catalog only has {len(catalog.CATALOG)} entries"


def test_meta_catalog_does_not_require_local_mcp_client_config():
    """The package catalog must not depend on an ignored workstation file."""
    from radia_mcp.guide import catalog

    assert ".mcp.json" not in (catalog.__doc__ or "")


def test_catalog_control_tool_names_are_valid_and_unique():
    from radia_mcp.common.status import control_tool_stem
    from radia_mcp.guide.catalog import CATALOG

    names = [
        f"{control_tool_stem(key)}_{suffix}"
        for key in CATALOG
        for suffix in ("status", "reload_code")
    ]
    assert all(re.fullmatch(r"[A-Za-z0-9_-]{1,64}", name) for name in names)
    assert len(names) == len(set(names))
    assert control_tool_stem("é /") == "___"


def test_every_cataloged_server_has_register_status_tool():
    """Policy: every server.py in catalog must wire register_status_tool.

    Applies uniformly to all servers including `meta` itself — meta has its
    own status tool reporting on the catalog server's runtime state.
    """
    from radia_mcp.guide import catalog
    repo_root = Path(__file__).resolve().parent.parent
    src_root = repo_root / "src"

    missing = []
    for name, info in catalog.CATALOG.items():
        if info.get("kind") == "capability-pack":
            # Public protocol status/schema coverage lives in test_capability_packs.
            assert "capability_pack_status" in info["primary_tools"]
            continue
        subpkg_dir = Path(*info["subpackage"].split("."))
        server_py = src_root / subpkg_dir / "server.py"
        if not server_py.exists():
            missing.append(f"{name}: server.py missing at {server_py}")
            continue
        src = server_py.read_text(encoding="utf-8")
        if "register_status_tool" not in src:
            missing.append(f"{name}: register_status_tool not wired")

    assert not missing, "Status tool wiring missing:\n" + "\n".join(missing)


def test_meta_overview_returns_expected_shape():
    """The recommended first call stays compact; full details remain opt-in."""
    import json

    from radia_mcp.guide.server import radia_mcp_get, radia_mcp_overview

    ov = radia_mcp_overview()
    full = radia_mcp_overview(full=True)
    assert "n_servers" in ov
    assert "servers" in ov
    assert "tags_available" in ov
    assert ov["n_servers"] == len(ov["servers"]) == len(full["servers"])
    assert [srv["name"] for srv in ov["servers"]] == [
        srv["name"] for srv in full["servers"]
    ]
    assert ov["tags_available"] == full["tags_available"]
    for srv in ov["servers"]:
        assert set(srv) == {"name", "description", "tags"}
        detail = radia_mcp_get(srv["name"])
        assert srv == {
            key: detail[key]
            for key in ("name", "description", "tags")
        }
    assert len(json.dumps(ov, ensure_ascii=False)) < (
        len(json.dumps(full, ensure_ascii=False)) / 2
    )


def test_meta_overview_mcp_call_defaults_to_compact_entries():
    """The public MCP schema and dispatch must preserve the compact default."""
    import asyncio
    import json

    from radia_mcp.guide.server import mcp

    async def exercise():
        tools = await mcp.list_tools()
        overview = next(tool for tool in tools if tool.name == "radia_mcp_overview")
        assert overview.model_dump(by_alias=True)['inputSchema']["properties"]["full"]["default"] is False
        for arguments, expected_full in (({}, False), ({"full": True}, True)):
            result = await mcp.call_tool("radia_mcp_overview", arguments)
            content = result[0] if isinstance(result, tuple) else getattr(result, 'content', result)
            payload = json.loads(content[0].text)
            first = payload["servers"][0]
            assert ("entry_point" in first) is expected_full

    asyncio.run(exercise())


def test_meta_golden_gate_passes_catalog_contracts():
    """Meta server should expose a compact machine-readable golden gate."""
    from radia_mcp.guide.server import radia_mcp_golden_gate

    gate = radia_mcp_golden_gate()
    assert gate["level"] == "golden", gate
    assert gate["all_passed"] is True
    assert gate["n_servers"] >= 30
    assert any(c["name"] == "optuna_external_boundary" and c["ok"]
               for c in gate["checks"])
    assert all("gen_tools_doc" not in command
               for command in gate["full_gate_commands"])


def test_readme_mcp_entrypoints_are_cataloged_or_external():
    """README discovery snippets must not advertise removed server commands."""
    from radia_mcp.guide import catalog

    pkg_root = Path(__file__).resolve().parents[1]
    readme = (pkg_root / "README.md").read_text(encoding="utf-8")
    mentioned = set(re.findall(r"\bmcp-server-[a-z0-9-]+\b", readme))
    allowed = set()
    allowed.update(
        str(info.get("entry_point", ""))
        for info in catalog.EXTERNAL_PACKAGES.values()
        if str(info.get("entry_point", "")).startswith("mcp-server-")
    )
    unknown = sorted(mentioned - allowed)
    assert not unknown, f"README advertises unknown MCP entry points: {unknown}"


def test_meta_by_tag_optimization_finds_at_least_4():
    """Sanity: at least 4 optimization servers (bayesian-opt /
    evolutionary / data-assimilation / topology-optimization)."""
    from radia_mcp.guide.server import radia_mcp_by_tag
    result = radia_mcp_by_tag("optimization")
    assert result["n_matches"] >= 4, \
        f"only {result['n_matches']} optimization servers"


def test_meta_related_exposes_external_optuna_mcp_without_catalog_import():
    """Official optuna-mcp is external but should still be discoverable."""
    from radia_mcp.guide.server import radia_mcp_related

    from_optuna = radia_mcp_related("optuna-mcp")
    from_optuna_names = [r["name"] for r in from_optuna["related"]]
    assert {"bayesian-opt", "evolutionary", "topology-optimization",
            "streamfunction"}.issubset(from_optuna_names)

    from_bayes = radia_mcp_related("bayesian-opt")
    optuna = [r for r in from_bayes["related"] if r["name"] == "optuna-mcp"]
    assert optuna, f"bayesian-opt related: {[r['name'] for r in from_bayes['related']]}"
    assert optuna[0]["external"] is True
    assert optuna[0]["entry_point"] == "optuna-mcp"

    from_matlab = radia_mcp_related("matlab-mcp-lab")
    upstream = [
        row for row in from_matlab["related"] if row["name"] == "optuna-mcp"
    ]
    assert upstream
    assert upstream[0]["owns"].startswith("Every shared Optuna operation")


def test_meta_related_mesh_chain_points_to_radia_ngsolve_registry():
    """CAD/mesh servers should point agents toward radia-ngsolve validation."""
    from radia_mcp.guide.server import radia_mcp_related
    from radia_mcp.guide.catalog import CATALOG, EXTERNAL_PACKAGES

    assert CATALOG["cubit-mcp"]["subpackage"] == "radia_mcp.cubit"
    assert "cubit-mcp" not in EXTERNAL_PACKAGES

    for name in ("build123d-mcp", "radia-mcp.gmsh", "cubit-mcp"):
        related = radia_mcp_related(name)
        names = [r["name"] for r in related["related"]]
        assert "radia-mcp.ngsolve" in names, f"{name} related: {names}"

    reverse = radia_mcp_related("radia-mcp.ngsolve")
    reverse_names = [r["name"] for r in reverse["related"]]
    for name in ("build123d-mcp", "radia-mcp.gmsh"):
        assert name in reverse_names, f"radia-ngsolve related: {reverse_names}"


def test_meta_catalog_exposes_selftest_and_heavy_audit_commands():
    """Agents should discover lightweight health checks separately from audits."""
    from radia_mcp.guide.server import radia_mcp_get, radia_mcp_overview

    overview = radia_mcp_overview(full=True)
    by_name = {entry["name"]: entry for entry in overview["servers"]}

    for name, entry in by_name.items():
        if entry.get("kind") == "domain" and name != "radia-mcp.blender":
            assert "selftest_command" not in entry, name
            continue
        assert entry["selftest_command"] == f"{entry['entry_point']} --selftest", name

    cubit = radia_mcp_get("cubit-mcp")
    gmsh = radia_mcp_get("radia-mcp.gmsh")
    assert cubit["audit_command"] == "radia-mcp serve cubit-mcp --selftest --audit-repo"
    assert gmsh["audit_command"] == "radia-mcp serve radia-mcp.gmsh --selftest --audit-repo"
    assert "audit_command" not in radia_mcp_get("radia-ngsolve")


def test_ih_catalog_tools_and_fem_links_match_status():
    import asyncio

    from radia_mcp.induction_heating.server import mcp
    from radia_mcp.guide.catalog import CATALOG

    expected_tools = ["induction_heating_peec", "induction_heating_esim", "induction_heating_sibc", "induction_heating"]
    fem_keys = {"radia-mcp.ngsolve", "fem"}
    entry = CATALOG["induction-heating"]
    assert entry["primary_tools"] == expected_tools
    assert fem_keys <= set(entry["related"])
    assert all("induction-heating" in CATALOG[key]["related"] for key in fem_keys)

    async def check_tools():
        names = {tool.name for tool in await mcp.list_tools()}
        assert set(expected_tools) <= names
        result = await mcp.call_tool("induction_heating_status", {})
        status = result[1] if isinstance(result, tuple) else result.model_dump(by_alias=True)["structuredContent"]
        assert status["related_servers"] == entry["related"]


    asyncio.run(check_tools())


def test_all_related_links_are_bidirectional():
    """If A's related list contains B, then B's must contain A.

    LLMs navigating the catalog expect cross-server links to work in
    both directions. The 2026-05-24 thorough review found 33 one-way
    edges that silently broke navigation (e.g. `fem` -> `bem` but
    `bem` had no `fem` back-link). This test pins the invariant.
    """
    from radia_mcp.guide import catalog
    adj = {n: set(info.get("related", []))
           for n, info in (catalog.CATALOG | catalog.EXTERNAL_PACKAGES).items()}
    asymmetric = []
    for a, bs in adj.items():
        if a not in catalog.CATALOG:
            continue  # External packages do not own the local catalog graph.
        for b in bs:
            if b not in adj:
                asymmetric.append(f"{a} -> {b} (target missing from catalog)")
            elif a not in adj.get(b, set()):
                asymmetric.append(
                    f"{a} -> {b}, but {b}'s related = "
                    f"{sorted(adj.get(b, []))} (missing reverse '{a}')"
                )
    assert not asymmetric, (
        "Found one-way related edges:\n  " + "\n  ".join(asymmetric)
    )


def test_topics_dispatcher_sync_for_dispatcher_servers():
    """For every dispatcher-style server (one tool with `topic` param +
    TOPICS dict in knowledge), verify that calling the dispatcher with
    each declared TOPICS key returns substantial content (not the
    "Unknown topic" error message).

    Catches drift where a topic gets renamed in the dispatcher's if-chain
    but the TOPICS dict in knowledge.py is not updated, or vice versa.
    The 2026-05-24 review identified this as a high-value safety net.
    """
    import asyncio
    import importlib
    import inspect
    from radia_mcp.guide import catalog

    server_loaders = {
        "radia_mcp.accelerator": lambda: importlib.import_module("radia_mcp.accelerator.server"),
        "radia_mcp.acoustic_fembem": lambda: importlib.import_module("radia_mcp.acoustic_fembem.server"),
        "radia_mcp.bayesian_opt": lambda: importlib.import_module("radia_mcp.bayesian_opt.server"),
        "radia_mcp.bem": lambda: importlib.import_module("radia_mcp.bem.server"),
        "radia_mcp.blender": lambda: importlib.import_module("radia_mcp.blender.server"),
        "radia_mcp.build123d": lambda: importlib.import_module("radia_mcp.build123d.server"),
        "radia_mcp.cubit": lambda: importlib.import_module("radia_mcp.cubit.server"),
        "radia_mcp.data_assimilation": lambda: importlib.import_module("radia_mcp.data_assimilation.server"),
        "radia_mcp.differential_forms": lambda: importlib.import_module("radia_mcp.differential_forms.server"),
        "radia_mcp.electromagnet": lambda: importlib.import_module("radia_mcp.electromagnet.server"),
        "radia_mcp.evolutionary": lambda: importlib.import_module("radia_mcp.evolutionary.server"),
        "radia_mcp.fem": lambda: importlib.import_module("radia_mcp.fem.server"),
        "radia_mcp.force": lambda: importlib.import_module("radia_mcp.force.server"),
        "radia_mcp.fusion_reactor": lambda: importlib.import_module("radia_mcp.fusion_reactor.server"),
        "radia_mcp.gmsh": lambda: importlib.import_module("radia_mcp.gmsh.server"),
        "radia_mcp.gnn": lambda: importlib.import_module("radia_mcp.gnn.server"),
        "radia_mcp.induction_heating": lambda: importlib.import_module("radia_mcp.induction_heating.server"),
        "radia_mcp.litz_wire": lambda: importlib.import_module("radia_mcp.litz_wire.server"),
        "radia_mcp.maglev": lambda: importlib.import_module("radia_mcp.maglev.server"),
        "radia_mcp.magnetic_materials": lambda: importlib.import_module("radia_mcp.magnetic_materials.server"),
        "radia_mcp.mathematica": lambda: importlib.import_module("radia_mcp.mathematica.server"),
        "radia_mcp.matlab": lambda: importlib.import_module("radia_mcp.matlab.server"),
        "radia_mcp.matrix_solvers": lambda: importlib.import_module("radia_mcp.matrix_solvers.server"),
        "radia_mcp.guide": lambda: importlib.import_module("radia_mcp.guide.server"),
        "radia_mcp.metamaterial": lambda: importlib.import_module("radia_mcp.metamaterial.server"),
        "radia_mcp.mor": lambda: importlib.import_module("radia_mcp.mor.server"),
        "radia_mcp.motor": lambda: importlib.import_module("radia_mcp.motor.server"),
        "radia_mcp.pcb": lambda: importlib.import_module("radia_mcp.pcb.server"),
        "radia_mcp.peec": lambda: importlib.import_module("radia_mcp.peec.server"),
        "radia_mcp.pinn": lambda: importlib.import_module("radia_mcp.pinn.server"),
        "radia_mcp.radia_acoustic_workflows": lambda: importlib.import_module("radia_mcp.radia_acoustic_workflows.server"),
        "radia_mcp.radia_analysis": lambda: importlib.import_module("radia_mcp.radia_analysis.server"),
        "radia_mcp.radia_electromagnet": lambda: importlib.import_module("radia_mcp.radia_electromagnet.server"),
        "radia_mcp.radia_ih": lambda: importlib.import_module("radia_mcp.radia_ih.server"),
        "radia_mcp.radia_learning": lambda: importlib.import_module("radia_mcp.radia_learning.server"),
        "radia_mcp.radia_maglev": lambda: importlib.import_module("radia_mcp.radia_maglev.server"),
        "radia_mcp.radia_motor": lambda: importlib.import_module("radia_mcp.radia_motor.server"),
        "radia_mcp.radia_ngsolve": lambda: importlib.import_module("radia_mcp.radia_ngsolve.server"),
        "radia_mcp.radia_optimize": lambda: importlib.import_module("radia_mcp.radia_optimize.server"),
        "radia_mcp.radia_pcb": lambda: importlib.import_module("radia_mcp.radia_pcb.server"),
        "radia_mcp.radia_postprocess": lambda: importlib.import_module("radia_mcp.radia_postprocess.server"),
        "radia_mcp.radia_rna": lambda: importlib.import_module("radia_mcp.radia_rna.server"),
        "radia_mcp.reluctance_network": lambda: importlib.import_module("radia_mcp.reluctance_network.server"),
        "radia_mcp.streamfunction": lambda: importlib.import_module("radia_mcp.streamfunction.server"),
        "radia_mcp.team_benchmark": lambda: importlib.import_module("radia_mcp.team_benchmark.server"),
        "radia_mcp.topology_optimization": lambda: importlib.import_module("radia_mcp.topology_optimization.server"),
    }
    knowledge_loaders = {
        "radia-mcp.blender": (
            lambda: importlib.import_module("radia_mcp.blender.knowledge"),
        ),
        "radia-mcp.ngsolve": (
            lambda: importlib.import_module("radia_mcp.radia_ngsolve.knowledge"),
        ),
        "force": (
            lambda: importlib.import_module("radia_mcp.force.knowledge"),
        ),
        "streamfunction": (
            lambda: importlib.import_module("radia_mcp.streamfunction.knowledge"),
            lambda: importlib.import_module("radia_mcp.streamfunction.streamfunction_knowledge"),
        ),
        "induction-heating": (
            lambda: importlib.import_module("radia_mcp.induction_heating.ih_knowledge"),
        ),
        "peec": (
            lambda: importlib.import_module("radia_mcp.peec.peec_knowledge"),
        ),
        "electromagnet": (
            lambda: importlib.import_module("radia_mcp.electromagnet.em_knowledge"),
        ),
        "accelerator": (
            lambda: importlib.import_module("radia_mcp.accelerator.knowledge"),
        ),
        "fusion-reactor": (
            lambda: importlib.import_module("radia_mcp.fusion_reactor.knowledge"),
        ),
        "litz-wire": (
            lambda: importlib.import_module("radia_mcp.litz_wire.knowledge"),
        ),
        "reluctance-network": (
            lambda: importlib.import_module("radia_mcp.reluctance_network.knowledge"),
        ),
        "bayesian-opt": (
            lambda: importlib.import_module("radia_mcp.bayesian_opt.knowledge"),
        ),
        "evolutionary": (
            lambda: importlib.import_module("radia_mcp.evolutionary.knowledge"),
        ),
        "data-assimilation": (
            lambda: importlib.import_module("radia_mcp.data_assimilation.knowledge"),
        ),
        "gnn": (
            lambda: importlib.import_module("radia_mcp.gnn.knowledge"),
        ),
        "pinn": (
            lambda: importlib.import_module("radia_mcp.pinn.knowledge"),
        ),
        "metamaterial": (
            lambda: importlib.import_module("radia_mcp.metamaterial.knowledge"),
        ),
        "maglev": (
            lambda: importlib.import_module("radia_mcp.maglev.knowledge"),
        ),
        "radia-mcp.guide": (
            lambda: importlib.import_module("radia_mcp.guide.knowledge"),
        ),
    }
    assert server_loaders.keys() == {info["subpackage"] for info in catalog.CATALOG.values()}
    drift = []
    skipped = []
    for name, info in catalog.CATALOG.items():
        subpkg = info["subpackage"]
        try:
            mod = server_loaders[subpkg]()
        except Exception as e:
            skipped.append(f"{name}: server import failed ({type(e).__name__})")
            continue
        mcp = getattr(mod, "mcp", None)
        if mcp is None:
            continue
        # Find the dispatcher tool: a tool with a `topic` parameter,
        # excluding the auto-wired *_topics and *_status helpers.
        tools = list(mcp._tool_manager._tools.items())
        dispatchers = []
        for tname, tool in tools:
            if tname.endswith("_topics") or tname.endswith("_status"):
                continue
            fn = getattr(tool, "fn", None)
            if fn is None:
                continue
            try:
                sig = inspect.signature(fn)
            except (TypeError, ValueError):
                continue
            if "topic" in sig.parameters:
                dispatchers.append((tname, fn))
        if not dispatchers:
            continue  # multi-tool server with no `topic`-arg dispatcher
        if len(dispatchers) > 1:
            # Multiple dispatchers — accept (e.g. magnetic_materials),
            # check each.
            pass

        # Find the TOPICS dict in the same subpackage's knowledge module
        topics_dict = None
        for load_knowledge in knowledge_loaders.get(name, ()):
            try:
                kn = load_knowledge()
            except ImportError:
                continue
            for attr in ("TOPICS",):
                t = getattr(kn, attr, None)
                if isinstance(t, dict) and t:
                    topics_dict = t
                    break
            if topics_dict:
                break
        if topics_dict is None:
            continue  # no TOPICS exposed (multi-tool / multi-knowledge-file server)

        # Call the dispatcher for each TOPICS key and verify
        for dname, dfn in dispatchers:
            for tk in topics_dict:
                try:
                    result = dfn(topic=tk)
                except Exception as e:
                    drift.append(f"{name}::{dname}(topic={tk!r}) raised "
                                  f"{type(e).__name__}: {str(e)[:80]}")
                    continue
                if not isinstance(result, str):
                    continue  # non-text response, skip
                head = result[:80].lower()
                if "unknown topic" in head or "not found" in head:
                    drift.append(
                        f"{name}::{dname}(topic={tk!r}) returned "
                        f"unknown-topic error although TOPICS lists it"
                    )

    if skipped:
        import warnings
        warnings.warn(f"Servers skipped: {skipped[:3]}")
    assert not drift, (
        "TOPICS / dispatcher chain out of sync:\n  " +
        "\n  ".join(drift)
    )


def test_all_tags_in_canonical_keep_set():
    """Tags must come from the 9-tag canonical set.

    The 2026-05-24 review found 48 distinct tags, 36 of which were
    1-server-limited (zero filter value). Consolidation drops the
    long tail and pins the keep-set so `radia_mcp_by_tag(...)` returns
    meaningful buckets.
    """
    from radia_mcp.guide import catalog
    KEEP = {"application", "optimization", "theory",
            "cad", "mesh", "fem", "solver", "ml", "meta"}
    seen = set()
    bad = []
    for n, info in catalog.CATALOG.items():
        for t in info.get("tags", []):
            seen.add(t)
            if t not in KEEP:
                bad.append(f"{n}: tag '{t}' outside keep-set")
    assert not bad, (
        f"Non-canonical tags present ({len(bad)}):\n  " +
        "\n  ".join(bad) +
        f"\nKeep-set: {sorted(KEEP)}"
    )
    # Also report tags that exist in keep-set but are NEVER used —
    # useful signal that the keep-set itself should shrink.
    unused = KEEP - seen
    if unused:
        # Not a hard failure, just a warning surfaced in pytest -v.
        import warnings
        warnings.warn(f"Keep-set tags never used: {sorted(unused)}")


def test_acoustic_catalog_routes_clients_to_the_existing_pack():
    from radia_mcp.guide.catalog import CATALOG

    pack = CATALOG["radia-mcp.acoustic"]
    assert {"production", "education"} <= set(pack["profiles"])
    assert {"bem", "radia-mcp.ngsolve"} <= set(pack["related"])
    assert all("radia-mcp.acoustic" in CATALOG[key]["related"] for key in pack["related"])


def test_catalog_has_no_retired_fem_routes():
    from radia_mcp.guide.catalog import CATALOG

    retired_prefix = "ngsolve-mcp" + "."
    assert not any(key.startswith(retired_prefix) for key in CATALOG)
    assert not any(
        target.startswith(retired_prefix)
        for entry in CATALOG.values()
        for target in entry["related"]
    )
