"""CLI and MCP adapters for the ModelIR solve entry."""

import logging

from ..common.error_ids import ErrorId

_LOG = logging.getLogger(__name__)


def _code(error):
    if getattr(error, "error_id", None) == ErrorId.NOT_CONVERGED.value[0]:
        return ErrorId.NOT_CONVERGED
    if isinstance(error, (FileNotFoundError, NotADirectoryError, IsADirectoryError, PermissionError)):
        return ErrorId.BAD_PATH
    if isinstance(error, ImportError):
        return ErrorId.UNAVAILABLE
    if isinstance(error, (KeyError, TypeError, ValueError)):
        return ErrorId.INVALID_ARGUMENT
    _LOG.exception("ModelIR solve failed")
    return ErrorId.FAILED


def solve_cli(path, out_path):
    import sys

    try:
        from .solve import SolveModelIR

        SolveModelIR(path, out_path)
    except Exception as error:
        identifier, message = _code(error).value
        print(f"{identifier} {message}", file=sys.stderr)
        return 2
    return 0


def modelir_solve(path: str, out_path: str | None = None):
    """Solve a ModelIR USDA case and optionally write the versioned JSON result."""
    from ..common.mcp_sdk import types

    try:
        from .solve import SolveModelIR

        result = SolveModelIR(path, out_path)
    except Exception as error:
        identifier, message = _code(error).value
        return types.CallToolResult(
            is_error=True,
            content=[types.TextContent(type="text", text=f"{identifier} {message}")],
        )
    return types.CallToolResult(content=[], structured_content=result)
