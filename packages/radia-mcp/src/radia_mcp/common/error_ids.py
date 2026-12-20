"""Stable identifiers and messages for MCP tool execution failures."""

from enum import Enum


class ErrorId(Enum):
    INVALID_ARGUMENT = ("radia:input:invalid_argument", "The tool rejected its inputs.")
    BAD_PATH = ("radia:input:bad_path", "Check that the input path exists and has the required type.")
    UNAVAILABLE = ("radia:environment:unavailable", "A required runtime or dependency is unavailable.")
    TIMEOUT = ("radia:execution:timeout", "The operation exceeded its time limit.")
    FAILED = ("radia:execution:failed", "The operation failed. Check the local tool diagnostics.")
    CHECK_FAILED = ("radia:validation:failed", "One or more validation checks failed.")
    NOT_CONVERGED = ("radia:solve:not_converged", "The solve did not converge.")


ERROR_IDS = dict(item.value for item in ErrorId)
