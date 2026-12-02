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
                backend = next(
                    (kw.value for kw in node.keywords if kw.arg == "inverse"), None
                )
                if backend is None and len(node.args) >= 2 and not any(
                    isinstance(arg, ast.Starred) for arg in node.args[:2]
                ):
                    backend = node.args[1]
                if isinstance(backend, ast.Constant) and backend.value is None:
                    backend = None
                yield node, backend


def is_pardiso(backend):
    return (
        isinstance(backend, ast.Constant)
        and isinstance(backend.value, str)
        and backend.value.lower() == "pardiso"
    )
