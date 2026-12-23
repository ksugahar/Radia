"""Import dependencies of the CAD mesh extra on demand."""

from importlib import import_module


def optional(module):
    try:
        return import_module(module)
    except ModuleNotFoundError as exc:
        if exc.name != module.partition(".")[0]:
            raise
        raise ImportError("Install radia-mcp[cad-mesh] for this CAD mesh operation") from exc
