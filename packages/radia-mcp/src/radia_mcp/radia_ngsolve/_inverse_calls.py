"""Identify explicit NGSolve inverse backend selections in Python source."""

import ast


def inverse_calls(source):
    """Yield attribute calls and their explicit backend expressions, if any."""
    try:
        tree = ast.parse(source)
    except SyntaxError:
        return
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            if node.func.attr == "Inverse":
                yield node, next(
                    (kw.value for kw in node.keywords if kw.arg == "inverse"), None
                )


def is_pardiso(backend):
    return (
        isinstance(backend, ast.Constant)
        and isinstance(backend.value, str)
        and backend.value.lower() == "pardiso"
    )
