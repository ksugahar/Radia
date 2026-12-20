"""Guard public package content against private paths, names, and lab cases."""

import json
import os
import re
from pathlib import Path


PRIVATE_PATH = re.compile(
    r"(?i)(?<![\w:])(?:[WS]:[\\/]+|C:[\\/]+(?:tools|temp|users)\b|"
    r"/(?:home|Users)/[\w.-]+|\\\\[\w.-]+\\[\w.-]+)"
)
LAB_CASE = re.compile(r"3turncoil", re.IGNORECASE)
TEXT_SUFFIXES = {".py", ".md", ".toml", ".json", ".ipynb", ".m", ".wls", ".jou", ".usda"}
MASKING_TOKEN = "private-" "runtime-path"
# Approved for distribution on 2026-12-20 as the generic Windows lock default.
WINDOWS_LOCK_DEFAULT = r'    Path(r"C:\temp") if os.name == "nt" else Path(tempfile.gettempdir())'


def path_issue(relative, line):
    if relative == "src/radia_mcp/_maintenance_guard.py" and line == WINDOWS_LOCK_DEFAULT:
        return False
    return PRIVATE_PATH.search(line) is not None or MASKING_TOKEN in line


def path_hits(path, relative):
    text = path.read_text(encoding="utf-8")
    return [number for number, line in enumerate(text.splitlines(), 1) if path_issue(relative, line)]



def private_policy(variable, key, compile_pattern):
    """Load private policy through either a file or an inline JSON payload."""
    filename = os.environ.get(f"{variable}_FILE")
    payload = os.environ.get(f"{variable}_JSON")
    if filename and payload:
        raise ValueError(f"Set only one input for {variable}")
    if not filename and not payload:
        return ()
    try:
        raw = Path(filename).read_text(encoding="utf-8") if filename else payload
        entries = json.loads(raw)[key]
        if not isinstance(entries, list) or any(
            not isinstance(entry, str) or not entry.strip() for entry in entries
        ):
            raise ValueError
        return tuple(re.compile(compile_pattern(entry), re.IGNORECASE) for entry in entries)
    except (OSError, ValueError, KeyError, TypeError, re.error):
        raise ValueError(f"Invalid input for {variable}") from None


def private_name_patterns():
    names = private_policy(
        "RADIA_PUBLIC_PEOPLE", "names",
        lambda name: re.escape(name) if any("\u4e00" <= char <= "\u9fff" for char in name)
        else rf"(?<!\w){re.escape(name)}(?!\w)",
    )
    return (*private_policy("RADIA_PUBLIC_NAME_RULES", "patterns", str), *names)


def test_public_package_paths():
    package = Path(__file__).resolve().parents[1]
    sources = (p for p in (package / "src" / "radia_mcp").rglob("*") if p.suffix in TEXT_SUFFIXES)
    files = [package / "pyproject.toml", *package.glob("*.md"), *(package / "docs").rglob("*.md"), *sources]
    restricted = (LAB_CASE, *private_name_patterns())
    findings = []
    for path in files:
        relative = path.relative_to(package).as_posix()
        if any(pattern.search(relative) for pattern in restricted):
            findings.append("Restricted filename (masked)")
            continue
        for number in path_hits(path, relative):
            findings.append(f"{relative}:{number} (path)")
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            if any(pattern.search(line) for pattern in restricted):
                findings.append(f"{relative}:{number} (restricted content)")
    assert not findings, "Public package findings (values masked):\n" + "\n".join(findings)
