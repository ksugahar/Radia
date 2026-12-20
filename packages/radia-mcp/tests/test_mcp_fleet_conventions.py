"""Conventions every radia-mcp server keeps, checked over the live registries.

Guards: the instructions an MCP client keeps, one meaning per argument name,
and that every tool refuses a misnamed or missing argument by name.
Assumes: each catalog server module exposes its MCPServer instance as ``mcp``;
capability packs compose those members and are covered through them.
"""

from __future__ import annotations

import asyncio
import importlib
import json

import pytest

from radia_mcp.common.argument_check import MESSAGE_CAP, refusal

# Claude Code keeps the first 2048 characters of a server's instructions.
INSTRUCTIONS_BUDGET = 2048

# Argument names that mean different things in different tools, with why.
# The list may only shrink: a name that no longer differs fails the test.
KNOWN_DIFFERENCES = {
    "axis": "the machine axis vector in gmsh_gap_harmonics, a stacking letter in gmsh_volume_render",
    "component": "radial/tangential/axial in gmsh_gap_harmonics, a vector index in other Gmsh tools",
    "magnetic_flux_density_radial_t": "one value in force_air_gap_torque, a series in the *_samples tools",
    "magnetic_flux_density_tangential_t": "one value in force_air_gap_torque, a series in the *_samples tools",
    "periodic": "a named periodic request in cubit_export_vol, a flag in the force tools",
    "view": "a Gmsh view (a list in the renderers that draw several), a report mode in motor_hollaus_genealogy",
}


# Literal imports keep each server statically resolvable for the impact
# selection; the coverage test fails when the catalog gains a server.
_SERVER_IMPORTS = {
    "accelerator": lambda: importlib.import_module("radia_mcp.accelerator.server"),
    "acoustic-fembem": lambda: importlib.import_module("radia_mcp.acoustic_fembem.server"),
    "bayesian-opt": lambda: importlib.import_module("radia_mcp.bayesian_opt.server"),
    "bem": lambda: importlib.import_module("radia_mcp.bem.server"),
    "radia-mcp.blender": lambda: importlib.import_module("radia_mcp.blender.server"),
    "build123d-mcp": lambda: importlib.import_module("radia_mcp.build123d.server"),
    "cubit-mcp": lambda: importlib.import_module("radia_mcp.cubit.server"),
    "data-assimilation": lambda: importlib.import_module("radia_mcp.data_assimilation.server"),
    "differential-forms": lambda: importlib.import_module("radia_mcp.differential_forms.server"),
    "electromagnet": lambda: importlib.import_module("radia_mcp.electromagnet.server"),
    "evolutionary": lambda: importlib.import_module("radia_mcp.evolutionary.server"),
    "fem": lambda: importlib.import_module("radia_mcp.fem.server"),
    "force": lambda: importlib.import_module("radia_mcp.force.server"),
    "fusion-reactor": lambda: importlib.import_module("radia_mcp.fusion_reactor.server"),
    "radia-mcp.gmsh": lambda: importlib.import_module("radia_mcp.gmsh.server"),
    "gnn": lambda: importlib.import_module("radia_mcp.gnn.server"),
    "induction-heating": lambda: importlib.import_module("radia_mcp.induction_heating.server"),
    "litz-wire": lambda: importlib.import_module("radia_mcp.litz_wire.server"),
    "maglev": lambda: importlib.import_module("radia_mcp.maglev.server"),
    "magnetic-materials": lambda: importlib.import_module("radia_mcp.magnetic_materials.server"),
    "radia-mcp.mathematica": lambda: importlib.import_module("radia_mcp.mathematica.server"),
    "matlab-mcp-lab": lambda: importlib.import_module("radia_mcp.matlab.server"),
    "matrix-solvers": lambda: importlib.import_module("radia_mcp.matrix_solvers.server"),
    "radia-mcp.guide": lambda: importlib.import_module("radia_mcp.guide.server"),
    "metamaterial": lambda: importlib.import_module("radia_mcp.metamaterial.server"),
    "mor": lambda: importlib.import_module("radia_mcp.mor.server"),
    "motor": lambda: importlib.import_module("radia_mcp.motor.server"),
    "pcb": lambda: importlib.import_module("radia_mcp.pcb.server"),
    "peec": lambda: importlib.import_module("radia_mcp.peec.server"),
    "pinn": lambda: importlib.import_module("radia_mcp.pinn.server"),
    "radia-mcp.ngsolve": lambda: importlib.import_module("radia_mcp.radia_ngsolve.server"),
    "reluctance-network": lambda: importlib.import_module("radia_mcp.reluctance_network.server"),
    "streamfunction": lambda: importlib.import_module("radia_mcp.streamfunction.server"),
    "team-benchmark": lambda: importlib.import_module("radia_mcp.team_benchmark.server"),
    "topology-optimization": lambda: importlib.import_module("radia_mcp.topology_optimization.server"),
}


def test_every_catalog_server_is_checked():
    from radia_mcp.guide import catalog

    served = {e["name"] for e in catalog.list_all() if e.get("kind") != "capability-pack"}
    assert served == set(_SERVER_IMPORTS), served ^ set(_SERVER_IMPORTS)


def _servers() -> dict[str, object]:
    return {name: load().mcp for name, load in _SERVER_IMPORTS.items()}


@pytest.fixture(scope="module")
def servers():
    return _servers()


def test_primary_catalog_tools_exist_in_each_live_server(servers):
    # The catalog names entry points for agents; a name the server does not
    # register sends them to a tool that does not exist.
    from radia_mcp.guide.catalog import CATALOG

    missing = {}
    for key, mcp in servers.items():
        live = {tool.name for tool in asyncio.run(mcp.list_tools())}
        absent = [name for name in CATALOG[key].get("primary_tools", ()) if name not in live]
        if absent:
            missing[key] = absent
    assert missing == {}


def _shape(schema: dict) -> str:
    """The type an argument takes, without prose, defaults or nullability."""
    schema = {k: v for k, v in schema.items() if k not in ("description", "title", "default")}
    options = schema.get("anyOf")
    if options is not None:
        kept = [o for o in options if o.get("type") != "null"]
        schema = kept[0] if len(kept) == 1 else {"anyOf": kept}
    return json.dumps(schema, sort_keys=True)


def test_every_server_keeps_its_instructions_within_the_client_budget(servers):
    over = {name: len(mcp.instructions or "") for name, mcp in servers.items()
            if len(mcp.instructions or "") > INSTRUCTIONS_BUDGET}
    assert over == {}, f"instructions longer than {INSTRUCTIONS_BUDGET} characters: {over}"


def test_one_argument_name_has_one_type_across_the_fleet(servers):
    shapes: dict[str, dict[str, list[str]]] = {}
    for server, mcp in servers.items():
        for tool_name, tool in mcp._tool_manager._tools.items():
            for arg, schema in (tool.parameters or {}).get("properties", {}).items():
                shapes.setdefault(arg, {}).setdefault(_shape(schema), []).append(
                    f"{server}:{tool_name}")
    differing = {arg: kinds for arg, kinds in shapes.items() if len(kinds) > 1}
    unexplained = {arg: kinds for arg, kinds in differing.items() if arg not in KNOWN_DIFFERENCES}
    assert unexplained == {}, unexplained
    settled = sorted(set(KNOWN_DIFFERENCES) - set(differing))
    assert settled == [], f"no longer differ, remove from KNOWN_DIFFERENCES: {settled}"


def _misspelled(name: str) -> str:
    return name[:-1] if len(name) > 4 else name + "x"


def test_every_tool_refuses_a_misnamed_or_missing_argument_by_name(servers):
    silent = []
    for server, mcp in servers.items():
        manager = mcp._tool_manager
        assert getattr(manager, "_radia_argument_check_installed", False), server
        tools = manager._tools
        for tool_name, tool in tools.items():
            schema = tool.parameters or {}
            if schema.get("additionalProperties") is True:
                continue
            properties = list(schema.get("properties", {}))
            wrong = _misspelled(properties[0]) if properties else "unexpected"
            if wrong in properties:
                continue
            message = refusal(tools, tool_name, {wrong: 1})
            if message is None or f"'{wrong}'" not in message or len(message) > MESSAGE_CAP:
                silent.append(f"{server}:{tool_name}")
                continue
            for required in schema.get("required", ()):
                if required not in message:
                    silent.append(f"{server}:{tool_name} (missing {required})")
    assert silent == [], silent
