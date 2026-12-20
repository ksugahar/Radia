"""Guards: source and package metadata do not disclose private workstation paths."""

from pathlib import Path
import re


PRIVATE_PATH = re.compile(
    r"(?i)(?<![\w:])(?:[WS]:[\\/]+|C:[\\/]+(?:tools|temp|users)\b|"
    r"/(?:home|Users)/[\w.-]+|\\\\[\w.-]+\\[\w.-]+)"
)
TEXT_SUFFIXES = {".py", ".md", ".toml", ".json", ".ipynb", ".m", ".wls", ".jou", ".usda"}
MASKING_TOKEN = "private-" "runtime-path"
# Approved for distribution on 2026-12-20 as the generic Windows lock default.
WINDOWS_LOCK_DEFAULT = "    Path(r\"C:\\temp\") if os.name == \"nt\" else Path(tempfile.gettempdir())"


def path_issue(relative, line):
    if relative == "src/radia_mcp/_maintenance_guard.py" and line == WINDOWS_LOCK_DEFAULT:
        return False
    return PRIVATE_PATH.search(line) is not None or MASKING_TOKEN in line


def path_hits(path, relative):
    text = path.read_text(encoding="utf-8")
    return [number for number, line in enumerate(text.splitlines(), 1) if path_issue(relative, line)]


def test_public_package_paths():
    package = Path(__file__).resolve().parents[1]
    sources = (p for p in (package / "src" / "radia_mcp").rglob("*") if p.suffix in TEXT_SUFFIXES)
    files = [package / "pyproject.toml", *package.glob("*.md"), *(package / "docs").rglob("*.md"), *sources]
    hits = [
        f"{path.relative_to(package)}:{line}"
        for path in files
        for line in path_hits(path, path.relative_to(package).as_posix())
    ]
    assert not hits, "Absolute path findings (values masked):\n" + "\n".join(hits)
