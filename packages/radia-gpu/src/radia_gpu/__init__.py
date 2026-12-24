"""Bundled CUDA backend for Radia."""

from functools import cache
from importlib import import_module, metadata
import json
from pathlib import Path
import sys


def _load_component(component):
    if component not in {"gpu", "fem_gpu", "hdiv_gpu", "peec_bem_gpu"}:
        raise ImportError(f"Radia GPU backend does not provide {component!r}")
    if sys.platform == "win32":
        from ._cuda_runtime import _pins

        for package in _pins():
            try:
                metadata.distribution(package)
            except metadata.PackageNotFoundError as error:
                raise RuntimeError("Install radia[gpu] for the exact CUDA runtime") from error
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
