"""Refresh the README server table from the installed radia-mcp catalog."""

from pathlib import Path

from radia_mcp.guide.catalog import CATALOG

README = Path(__file__).resolve().parents[1] / "README.md"
START = "<!-- BEGIN SERVED CATALOG -->"
END = "<!-- END SERVED CATALOG -->"


def served_catalog():
    return {
        key: info for key, info in CATALOG.items()
        if info.get("entry_point") == f"radia-mcp serve {key}"
    }


def render_table():
    lines = ["| Server key | Description |", "| --- | --- |"]
    for key, info in sorted(served_catalog().items()):
        description = info["description"].replace("|", r"\|")
        lines.append(f"| `{key}` | {description} |")
    return "\n" + "\n".join(lines) + "\n"


if __name__ == "__main__":
    before, rest = README.read_text(encoding="utf-8").split(START, 1)
    _, after = rest.split(END, 1)
    README.write_text(before + START + render_table() + END + after,
                      encoding="utf-8", newline="\n")
