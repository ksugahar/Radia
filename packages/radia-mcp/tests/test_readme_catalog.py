"""Guards: README server references and the generated table match the live catalog."""

import json
import re
import runpy
import tomllib
from pathlib import Path

from radia_mcp.guide.catalog import CATALOG, EXTERNAL_PACKAGES

PACKAGE = Path(__file__).resolve().parents[1]
GENERATOR = runpy.run_path(str(PACKAGE / "tools" / "update_readme_catalog.py"))
README = GENERATOR["README"]
START = GENERATOR["START"]
END = GENERATOR["END"]


def test_readme_catalog_table():
    readme = README.read_text(encoding="utf-8")
    assert readme.count(START) == readme.count(END) == 1
    actual = readme.split(START, 1)[1].split(END, 1)[0]
    assert actual == GENERATOR["render_table"]()


def test_readme_server_references():
    readme = README.read_text(encoding="utf-8")
    prose = re.sub(re.escape(START) + r".*?" + re.escape(END), "", readme, flags=re.S)
    expected = {key for key, info in CATALOG.items() if info.get("entry_point")}
    commands = set(re.findall(r"\bserve\s+([\w.-]+)", prose))
    for block in re.findall(r"```json\s*(.*?)```", prose, re.S):
        for key, config in json.loads(block)["mcpServers"].items():
            assert config["command"] == "radia-mcp"
            action, target, *_ = config["args"]
            assert action == "serve"
            assert key == target
            commands.add(target)
    assert commands <= expected, f"README serve keys: {sorted(commands)}; expected subset of {sorted(expected)}"

    inline = set(re.findall(r"`([a-z][a-z0-9.-]*)`", prose.split("## Optional install extras", 1)[0] +
                           prose.split("## MCP servers", 1)[1]))
    names = {
        name for name in inline
        if name in CATALOG or name.startswith("radia-mcp.") or "-" in name
    }
    allowed = expected | set(EXTERNAL_PACKAGES) | {"radia-mcp", "check-vol"}
    assert names <= allowed, f"README server references: {sorted(names)}; expected subset of {sorted(allowed)}"


def test_readme_install_extras():
    project = tomllib.loads((PACKAGE / "pyproject.toml").read_text(encoding="utf-8"))
    expected = set(project["project"]["optional-dependencies"])
    readme = README.read_text(encoding="utf-8")
    section = readme.split("## Optional install extras", 1)[1].split("\n## ", 1)[0]
    listed = set(re.findall(r"`([a-z][a-z0-9-]*)`", section))
    examples = re.findall(r"radia-mcp\[([^\]]+)\]", readme)
    used = {extra.strip() for example in examples for extra in example.split(",")}
    assert listed == expected
    assert used <= expected, f"README extras: {sorted(used)}; expected subset of {sorted(expected)}"
