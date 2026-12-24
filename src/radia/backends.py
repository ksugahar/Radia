"""Load explicitly selected Radia backends."""

from importlib import import_module


def LoadGPUBackend(component):
    """Load the requested bundled GPU component on demand."""
    try:
        backend = import_module("radia._gpu")
    except ModuleNotFoundError as error:
        if error.name != "radia._gpu":
            raise
        raise RuntimeError("This Radia wheel does not contain GPU parts") from error
    return backend._load_component(component)
