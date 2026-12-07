"""Small value readers and digests shared by radia-mcp modules.

Standard library only at import time.
"""

from __future__ import annotations

import hashlib
import json
import sys
from collections.abc import Mapping, Sequence
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
from typing import Any


def package_version() -> str:
    """The installed radia-mcp version, or ``source-tree`` when not installed."""
    try:
        return version("radia-mcp")
    except PackageNotFoundError:
        return "source-tree"


def file_sha256(path: Path) -> str:
    """SHA-256 of a file's bytes, read in 1 MiB blocks."""
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def payload_sha256(value: Mapping[str, Any], *, exclude: str) -> str:
    """SHA-256 of compact sorted JSON of ``value`` without its own digest field."""
    payload = dict(value)
    payload.pop(exclude, None)
    raw = json.dumps(payload, ensure_ascii=True, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def json_object(value: Mapping[str, Any] | str) -> Mapping[str, Any]:
    """A mapping, or JSON text that decodes to an object."""
    if isinstance(value, Mapping):
        return value
    parsed = json.loads(value)
    if not isinstance(parsed, Mapping):
        raise TypeError("artifact JSON must decode to an object")
    return parsed


def nonempty_text(value: Any, name: str) -> str:
    """``value`` as stripped text that is not empty."""
    text = str(value or "").strip()
    if not text:
        raise ValueError(f"{name} must be nonempty")
    return text


def object_rows(value: object, name: str, minimum: int) -> list[Mapping[str, object]]:
    """A sequence of at least ``minimum`` mappings."""
    if not isinstance(value, Sequence) or isinstance(value, (str, bytes)):
        raise ValueError(f"{name} must be an array")
    rows = list(value)
    if len(rows) < minimum or any(not isinstance(row, Mapping) for row in rows):
        raise ValueError(f"{name} must contain at least {minimum} objects")
    return rows


def name_list(value: Any) -> list[str]:
    """Names from ``"a; b, c"`` or a list of names or ``{name|label|id: ...}`` items."""
    if value is None:
        return []
    if isinstance(value, str):
        return [part.strip() for part in value.replace(";", ",").split(",") if part.strip()]
    names = []
    for item in value:
        raw = item.get("name", item.get("label", item.get("id", ""))) if isinstance(item, dict) else item
        text = str(raw).strip()
        if text:
            names.append(text)
    return names


def truthy(value: Any) -> bool:
    """A flag from a bool, a number or text such as ``yes``/``on``/``1``."""
    if isinstance(value, str):
        return value.strip().lower() in {"1", "true", "yes", "y", "on"}
    return bool(value)


def first_present(mapping: Mapping[str, Any], *keys: str, default: Any = None) -> Any:
    """The value of the first key that is present and not ``None``."""
    for key in keys:
        if key in mapping and mapping[key] is not None:
            return mapping[key]
    return default


def parse_iso_datetime(value: Any):
    """An ISO-8601 datetime (``Z`` allowed, zone kept as given), or ``None``."""
    from datetime import datetime

    text = str(value or "").strip()
    if not text:
        return None
    try:
        return datetime.fromisoformat(text.replace("Z", "+00:00"))
    except ValueError:
        return None


def as_list(value: Any) -> list:
    """``None`` as ``[]``, a list or tuple as a list, anything else as one item."""
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        return list(value)
    return [value]


def float_or_none(value: Any) -> float | None:
    """``float(value)``, or ``None`` when it does not parse (inf and nan pass)."""
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def int_or_none(value: Any) -> int | None:
    """``int(value)``, or ``None`` when it does not parse."""
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def contains_in_order(commands: Sequence[str], required: Sequence[str]) -> bool:
    """Each ``required`` fragment occurs inside a later command than the one before."""
    cursor = 0
    for command in commands:
        if cursor < len(required) and required[cursor] in command:
            cursor += 1
    return cursor == len(required)


def prefer_sibling_radia_source() -> None:
    """Put the checkout's ``src`` (sibling radia) first on ``sys.path`` when present."""
    package_file = Path(__file__).resolve()
    if len(package_file.parents) >= 6:
        source = package_file.parents[5] / "src"
        if source.is_dir() and str(source) not in sys.path:
            sys.path.insert(0, str(source))


def require_vol_line(line: str | None, context: str) -> str:
    """The next data line of a .vol, or a clear error at the end of the file."""
    if line is None:
        raise ValueError(f"unexpected end of .vol while reading {context}")
    return line
