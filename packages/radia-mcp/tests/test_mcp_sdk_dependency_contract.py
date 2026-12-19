"""Keep package metadata and minimal CI on the supported MCPServer SDK line."""

import asyncio
import importlib.metadata
import json
import os
from pathlib import Path
import re

try:
    import tomllib
except ModuleNotFoundError:  # pragma: no cover - Python 3.10
    from importlib import import_module

    tomllib = import_module("tomli")


PACKAGE_ROOT = Path(__file__).resolve().parents[1]
SDK_REQUIREMENT = "mcp>=1.21.1,<3"


def test_mcp_sdk_dependency_declares_supported_floor():
    metadata = tomllib.loads(
        (PACKAGE_ROOT / "pyproject.toml").read_text(encoding="utf-8")
    )
    project = metadata["project"]
    assert SDK_REQUIREMENT in project["dependencies"]
    assert metadata["build-system"]["requires"] == ["setuptools>=77.0"]
    assert project["license"] == "Apache-2.0"
    assert project["license-files"] == ["LICENSE", "NOTICE", "THIRD_PARTY_NOTICES.md"]
    from packaging.requirements import Requirement
    names = {Requirement(item).name for item in project['dependencies']}
    assert not {'cae-mcp-core', 'radia'}.intersection(names)


def test_checker_extras_exclude_radia_without_vol_check():
    """Guards: extras whose code imports radia.vol_check cannot resolve to a
    Radia release that predates it (5.4.6 and earlier)."""
    from packaging.requirements import Requirement

    extras = tomllib.loads((PACKAGE_ROOT / "pyproject.toml").read_text(encoding="utf-8"))[
        "project"]["optional-dependencies"]
    for extra in ("cubit", "build123d"):
        radia = [Requirement(item) for item in extras[extra] if Requirement(item).name == "radia"]
        assert len(radia) == 1, (extra, extras[extra])
        assert not radia[0].specifier.contains("5.4.6", prereleases=True), (extra, str(radia[0]))


def test_public_description_and_optional_cubit_ownership():
    from packaging.requirements import Requirement

    project = tomllib.loads((PACKAGE_ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert len(project["description"]) <= 512
    assert "Cubit MCP, the curved .vol worker and check-vol" in project["description"]
    assert "mcp-server-cubit" not in project["scripts"]
    assert "check-vol" not in project["scripts"]  # radia owns check-vol (radia.vol_check)
    cubit_names = {Requirement(item).name for item in project["optional-dependencies"]["cubit"]}
    assert "radia" in cubit_names, cubit_names
    readme = (PACKAGE_ROOT / "README.md").read_text(encoding="utf-8")
    assert "core (Cubit" not in readme
    assert "| **Cubit** | `mcp-server-cubit`" not in readme
    discovery_surfaces = [
        PACKAGE_ROOT / "README.md",
        PACKAGE_ROOT / "REGISTRY_SUBMISSION.md",
        PACKAGE_ROOT / "src" / "radia_mcp" / "common" / "status.py",
        *(PACKAGE_ROOT / "src" / "radia_mcp" / "guide").glob("*.py"),
    ]
    for path in discovery_surfaces:
        if path.exists():
            text = path.read_text(encoding="utf-8")
            assert re.search(r"\b\d+[- ]servers?\b", text, re.IGNORECASE) is None, path
    from radia_mcp.guide.catalog import CATALOG
    from radia_mcp.guide.server import radia_mcp_overview

    overview = radia_mcp_overview()
    assert overview["n_servers"] == len(CATALOG)
    assert len(overview["servers"]) == len(CATALOG)
    registry_path = PACKAGE_ROOT / "REGISTRY_SUBMISSION.md"
    if registry_path.exists():
        registry = registry_path.read_text(encoding="utf-8")
        assert "radia-mcp serve cubit-mcp" in registry
        assert "Entry points (3 MCP servers shipped in one wheel)" not in registry
        assert "mcp-server-cubit         # Coreform Cubit" not in registry
    assert not (PACKAGE_ROOT / "docs" / "SHARED_LIB_DESIGN.md").exists()


def test_retired_cae_mcp_core_cannot_return_as_shared_policy() -> None:
    readme = (PACKAGE_ROOT / "README.md").read_text(encoding="utf-8")
    assert "`cae-mcp-core` foundation is retired" in readme
    assert "not a dependency or\nshared runtime" in readme



def test_supported_sdk_registers_metadata_lists_schema_and_calls_tool():
    from radia_mcp.common.mcp_sdk import MCPServer
    from radia_mcp.common.server_hardening import ANN_READONLY

    expected = os.environ.get("RADIA_MCP_EXPECTED_SDK")
    if expected:
        assert importlib.metadata.version("mcp") == expected
    server = MCPServer("sdk-contract")

    def increment(value: int, step: int = 1) -> dict:
        """Increment a number without external state."""
        return {"value": value + step}

    # Same metadata arguments used when Radia refreshes registered tools.
    server.add_tool(increment, annotations=ANN_READONLY, icons=None,
                    meta={"radia": {"contract": "sdk-floor"}})

    async def exercise():
        tools = await server.list_tools()
        tool = next(item for item in tools if item.name == "increment")
        assert tool.meta == {"radia": {"contract": "sdk-floor"}}
        assert tool.annotations.model_dump(by_alias=True)["readOnlyHint"] is True
        assert tool.model_dump(by_alias=True)["inputSchema"]["required"] == ["value"]
        assert tool.model_dump(by_alias=True)["inputSchema"]["properties"]["step"]["default"] == 1
        result = await server.call_tool("increment", {"value": "4"})
        # MCPServer may return content alone or (content, structured output).
        content = result[0] if isinstance(result, tuple) else getattr(result, 'content', result)
        assert json.loads(content[0].text) == {"value": 5}

    asyncio.run(exercise())


def test_sdk_server_imports_are_centralized():
    """Guards: upstream server imports are confined to the SDK boundary."""
    import ast

    root = Path(__file__).resolve().parents[1] / "src" / "radia_mcp"
    boundary = root / "common" / "mcp_sdk.py"
    prefixes = ("mcp.server.fastmcp", "mcp.server.mcpserver")
    violations = []
    for path in root.rglob("*.py"):
        if path == boundary:
            continue
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.ImportFrom):
                modules = [node.module or ""]
                if node.module == "mcp.server":
                    modules.extend(f"mcp.server.{alias.name}" for alias in node.names)
            elif isinstance(node, ast.Import):
                modules = [alias.name for alias in node.names]
            else:
                continue
            if any(module.startswith(prefixes) for module in modules):
                violations.append(f"{path.relative_to(root)}:{node.lineno}")
    assert not violations, violations
