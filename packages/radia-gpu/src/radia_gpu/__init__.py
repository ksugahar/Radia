"""CUDA companion to the exact matching Radia CPU distribution."""

from importlib import import_module, metadata


def _require_version():
    version = metadata.version("radia-gpu")
    cpu = metadata.version("radia")
    if version != cpu:
        raise ImportError(f"radia-gpu {version} requires radia {version}; found {cpu}")


def _load_component(component):
    if component not in {"gpu", "fem_gpu", "hdiv_gpu", "peec_bem_gpu"}:
        raise ImportError(f"radia-gpu does not provide {component!r}")
    return import_module(f".{component}", __name__)


_require_version()
