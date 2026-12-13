"""Versioned extension interface for explicitly selected GPU operations."""

from importlib import metadata


def LoadGPUBackend(component):
    """Load a component from the exact-version GPU provider."""
    try:
        provider = metadata.distribution("radia-gpu")
    except metadata.PackageNotFoundError as error:
        raise RuntimeError("radia-gpu is not installed") from error
    version = metadata.version("radia")
    if provider.version != version:
        raise ImportError(f"radia-gpu {provider.version} requires radia {provider.version}; found {version}")
    hooks = provider.entry_points.select(group="radia.backends", name="gpu.v1")
    if len(hooks) != 1:
        raise ImportError("radia-gpu must provide one radia.backends gpu.v1 hook")
    return next(iter(hooks)).load()(component)
