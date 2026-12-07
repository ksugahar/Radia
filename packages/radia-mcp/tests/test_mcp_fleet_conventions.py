"""Conventions every radia-mcp server keeps, checked over the live registries.

Guards: the instructions an MCP client keeps, one meaning per argument name,
and that every tool refuses a misnamed or missing argument by name.
Assumes: each catalog server module exposes its FastMCP instance as ``mcp``;
capability packs that compose members have no instance of their own and are
covered through their members.
"""

from __future__ import annotations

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


def _servers() -> dict[str, object]:
    from radia_mcp.meta import catalog

    found = {}
    for entry in catalog.list_all():
        module = importlib.import_module(entry["subpackage"] + ".server")
        if getattr(module, "mcp", None) is not None:
            found[entry["name"]] = module.mcp
    return found


@pytest.fixture(scope="module")
def servers():
    return _servers()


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
