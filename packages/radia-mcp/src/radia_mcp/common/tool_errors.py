"""Translate operational tool failures at the MCP result boundary."""

import json
import logging
from collections.abc import Awaitable

from pydantic import ValidationError

from .error_ids import ErrorId
from .mcp_sdk import ToolArgumentError, ToolError, UnexpectedToolError, types
from .tool_error_policy import RUN_TOOLS, VALIDATION_TOOLS

_LOG = logging.getLogger(__name__)
_KINDS = {
    "input": ErrorId.INVALID_ARGUMENT,
    "environment": ErrorId.UNAVAILABLE,
    "internal": ErrorId.FAILED,
    "policy": ErrorId.INVALID_ARGUMENT,
    "timeout": ErrorId.TIMEOUT,
}
_CHECK_STATES = {
    "fail", "failed", "rejected", "invalid", "blocked", "not_ready",
    "needs_attention", "infeasible", "invalid_proximal_evidence",
}
_CHECK_FLAGS = ("ok", "pass", "passed", "all_passed", "valid", "all_healthy")


def _failure(code: ErrorId, report: dict | None = None, *, detail: str = "") -> types.CallToolResult:
    identifier, message = code.value
    text = f"{identifier} {detail or message}"
    if report is not None:
        text += "\n" + json.dumps(report, ensure_ascii=True)
    return types.CallToolResult(
        content=[types.TextContent(type="text", text=text)],
        is_error=True,
    )


def _report_error(report: dict, validation: bool) -> ErrorId | None:
    status = report.get("status")
    status = status.lower() if isinstance(status, str) else ""
    kind = report.get("kind")
    if status == "invalid_input":
        return ErrorId.INVALID_ARGUMENT
    if status == "unsupported_runtime":
        return ErrorId.UNAVAILABLE
    if status in {"worker_failed", "fixer_error"}:
        return ErrorId.FAILED
    if status in {"timeout", "timed_out"}:
        return ErrorId.TIMEOUT
    if report.get("converged") is False or status == "not_converged":
        return ErrorId.NOT_CONVERGED
    if status == "error" or report.get("ok") is False or (
        isinstance(kind, str) and kind in _KINDS and report.get("error")
    ):
        default = ErrorId.CHECK_FAILED if validation else ErrorId.FAILED
        return _KINDS.get(kind, default) if isinstance(kind, str) else default
    if status in {"fail", "failed", "gate_failed"} or (
        validation and (status in _CHECK_STATES or any(report.get(field) is False for field in _CHECK_FLAGS))
    ):
        return ErrorId.CHECK_FAILED if validation else ErrorId.FAILED
    return None


def _detail(value):
    return " ".join(value.split())[:500] if isinstance(value, str) else ""


def _result_error(name: str, result: types.CallToolResult, validation: bool) -> types.CallToolResult:
    candidates = [result.structured_content]
    for item in result.content:
        if isinstance(item, types.TextContent):
            candidates.append(item.text)
    for value in candidates:
        if isinstance(value, str):
            try:
                value = json.loads(value)
            except (ValueError, RecursionError):
                message = value.lstrip().lower()
                if message.startswith(("error:", "failed:", "failure:")):
                    bad_path = message.startswith(
                        ("error: file not found", "error: directory not found",
                         "error: not a python file", "error: cannot stat file")
                    )
                    return _failure(ErrorId.BAD_PATH if bad_path else ErrorId.FAILED, detail=_detail(value))
                continue
        if isinstance(value, dict):
            code = _report_error(value, validation)
            if name.endswith("_reload_code") and value.get("errors"):
                code = ErrorId.FAILED
            if code is not None:
                detail = next(
                    (text for key in ("message", "error", "reason")
                     if (text := _detail(value.get(key)))),
                    "",
                )
                return _failure(code, value if validation else None, detail=detail)
    return _failure(ErrorId.FAILED) if result.is_error else result


async def with_tool_errors(name: str, call: Awaitable, *, grouped_validation: bool = False):
    """Apply the operational error contract while preserving successful results."""
    validation = grouped_validation or name in VALIDATION_TOOLS
    if not (validation or name in RUN_TOOLS or name.endswith("_reload_code")):
        return await call
    try:
        result = await call
    except ToolArgumentError as exc:
        return _failure(ErrorId.INVALID_ARGUMENT, detail=str(exc))
    except Exception as exc:
        cause = exc
        while cause.__cause__ is not None:
            cause = cause.__cause__
        if isinstance(cause, (FileNotFoundError, NotADirectoryError, IsADirectoryError)):
            return _failure(ErrorId.BAD_PATH)
        if isinstance(cause, TimeoutError):
            return _failure(ErrorId.TIMEOUT)
        if isinstance(cause, ImportError):
            return _failure(ErrorId.UNAVAILABLE)
        if isinstance(cause, (ValidationError, ValueError)) or (
            isinstance(exc, ToolError) and not isinstance(exc, UnexpectedToolError)
        ):
            return _failure(ErrorId.INVALID_ARGUMENT)
        _LOG.exception("Operational MCP tool failed")
        return _failure(ErrorId.FAILED)
    if isinstance(result, types.CallToolResult):
        return _result_error(name, result, validation)
    return result
