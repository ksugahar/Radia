"""Cut a list for a reply without hiding that it was cut.

A reply that shows the first items of a longer list must say how many it left
out and how to read the rest; otherwise an agent takes the shown items for
the whole. ``capped`` is the one place a reply list is cut. The pattern
follows cognitohazard/ltspice-mcp (``lib/reply_cuts.py``).
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import Any


def capped(name: str, items: Iterable[Any], limit: int, *, rest: str) -> dict[str, Any]:
    """Return ``{name: first limit items}``, plus what was left out if any.

    When the list is longer than ``limit`` the result also carries
    ``<name>_omitted`` (how many were left out) and ``<name>_rest`` (how to
    read them: a file, a larger limit or another call). Spread it into a
    reply: ``{"status": "ok", **capped("failed", failed, 10, rest=...)}``.
    """
    if not rest:
        raise ValueError("capped() needs rest: say how to read what is left out")
    values = list(items)
    limit = max(0, int(limit))
    result: dict[str, Any] = {name: values[:limit]}
    if len(values) > limit:
        result[f"{name}_omitted"] = len(values) - limit
        result[f"{name}_rest"] = rest
    return result
