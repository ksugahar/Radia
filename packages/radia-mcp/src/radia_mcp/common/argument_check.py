"""Refuse a malformed tool call with a message that names the fix.

MCPServer drops an argument a tool does not take without a word, and reports a
missing or mistyped one as pydantic's multi-line text. An agent then believes
a setting was applied, or spends turns reading the error. This check runs
before the tool and answers in one short message:

- an argument the tool does not take, with the closest name it does take and
  the other tools on this server that take that argument;
- every required argument that is missing;
- for a value of the wrong type, the argument and what it must be.

The message never repeats a value the caller sent, and it is capped, so a long
or private input cannot come back through an error. The pattern follows
cognitohazard/ltspice-mcp (``errors.compact_validation_error``).
"""

from __future__ import annotations

import difflib
from typing import Any

from radia_mcp.common.mcp_sdk import ToolArgumentError, ToolError, tool_manager

MESSAGE_CAP = 600


def _kind(schema: dict[str, Any]) -> str:
    if "type" in schema:
        kind = schema["type"]
        return "/".join(kind) if isinstance(kind, list) else str(kind)
    options = [_kind(option) for option in schema.get("anyOf", ())
               if option.get("type") != "null"]
    return "/".join(dict.fromkeys(options)) or "any"


def _accepted(properties: dict[str, Any], required: list[str]) -> str:
    parts = [f"{name} ({_kind(schema)}{', required' if name in required else ''})"
             for name, schema in properties.items()]
    return ", ".join(parts) if parts else "no arguments"


def _cap(text: str) -> str:
    return text if len(text) <= MESSAGE_CAP else text[: MESSAGE_CAP - 3] + "..."


def refusal(tools: dict[str, Any], name: str, arguments: dict[str, Any] | None) -> str | None:
    """Return the refusal for a call, or ``None`` when its names are right."""
    tool = tools.get(name)
    if tool is None:
        close = difflib.get_close_matches(name, list(tools), n=1)
        hint = f" Did you mean '{close[0]}'?" if close else ""
        return _cap(f"There is no tool '{name}' on this server.{hint}")
    schema = getattr(tool, "parameters", None) or {}
    if schema.get("additionalProperties") is True:
        return None
    properties = schema.get("properties", {})
    required = list(schema.get("required", ()))
    sent = arguments or {}
    problems = []
    for key in sent:
        if key in properties:
            continue
        text = f"'{key}' is not an argument of {name}"
        close = difflib.get_close_matches(str(key), list(properties), n=1, cutoff=0.6)
        if close:
            text += f"; did you mean '{close[0]}'?"
        elsewhere = sorted(other for other, t in tools.items() if other != name
                           and key in ((getattr(t, "parameters", None) or {}).get("properties", {})))
        if elsewhere:
            text += f" ({', '.join(elsewhere[:3])} take{'s' if len(elsewhere) == 1 else ''} it)"
        problems.append(text + ".")
    missing = [key for key in required if key not in sent]
    if missing:
        problems.append(f"Missing required: {', '.join(missing)}.")
    if not problems:
        return None
    return _cap(" ".join(problems) + f" {name} takes: {_accepted(properties, required)}.")


def _type_refusal(name: str, error: BaseException) -> str | None:
    """Rewrite pydantic's argument errors without the values sent."""
    cause = error.__cause__
    errors = getattr(cause, "errors", None)
    if not callable(errors) or not str(getattr(cause, "title", "")).endswith("Arguments"):
        return None
    lines = []
    for item in errors(include_url=False, include_input=False):
        place = ".".join(str(part) for part in item.get("loc", ())) or "arguments"
        lines.append(f"'{place}': {item.get('msg', 'invalid value')}.")
    return _cap(f"{name} refused its arguments. " + " ".join(lines))


def install_argument_check(mcp: Any) -> bool:
    """Check every call's argument names before the tool runs.

    Idempotent. Returns ``True`` when the check was installed.
    """
    manager = tool_manager(mcp)
    if getattr(manager, "_radia_argument_check_installed", False):
        return False
    original = manager.call_tool

    async def checked_call_tool(name, arguments, context=None, convert_result=False):
        message = refusal(manager._tools, name, arguments)
        if message is not None:
            raise ToolArgumentError(message)
        try:
            return await original(name, arguments, context=context,
                                  convert_result=convert_result)
        except ToolError as error:
            rewritten = _type_refusal(name, error)
            if rewritten is None:
                raise
            raise ToolArgumentError(rewritten) from None

    manager.call_tool = checked_call_tool
    manager._radia_argument_check_installed = True
    return True
