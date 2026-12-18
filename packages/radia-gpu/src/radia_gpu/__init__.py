"""CUDA companion to the exact matching Radia CPU distribution."""

from functools import cache
from importlib import import_module, metadata
import json
from pathlib import Path


def _require_version():
    version = metadata.version("radia-gpu")
    cpu = metadata.version("radia")
    if version != cpu:
        raise ImportError(f"radia-gpu {version} requires radia {version}; found {cpu}")


def _load_component(component):
    if component not in {"gpu", "fem_gpu", "hdiv_gpu", "peec_bem_gpu"}:
        raise ImportError(f"radia-gpu does not provide {component!r}")
    return import_module(f".{component}", __name__)


@cache
def _release_exclusions():
    manifest = Path(__file__).with_name("_release_exclusions.json")
    return json.loads(manifest.read_text(encoding="utf-8")) if manifest.is_file() else {}


def _require_release_route(route):
    if reason := _release_exclusions().get(route):
        raise NotImplementedError(f"Radia GPU route {route!r} is excluded: {reason}")


def Field(snapshot, selector, points, *, Backend="gpu", Precision="fp64"):
    '''Evaluate a Classic field-source snapshot on the CUDA companion.'''
    from .classic_field import Field as evaluate

    return evaluate(snapshot, selector, points, Backend=Backend, Precision=Precision)


_require_version()
