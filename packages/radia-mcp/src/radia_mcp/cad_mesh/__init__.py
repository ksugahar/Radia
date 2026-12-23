"""One model for CAD and mesh, tied together by names that people and programs share.

    recipe (build_plan) or a CAD file  ->  names  ->  faces and regions of any mesh

- :func:`save`, :func:`load`: a folder with ``model.json``, ``mesh.npz`` and shape files.
- :func:`coils`: named coils (centre line, section, turns, current), also as Radia objects.
- :func:`check`: find every name again from the recipe or the shape, and compare volumes.
- :func:`inherit`: names for a shape that a person edited; unclear ones come back as questions.
Materials, boundary conditions and studies stay in ModelIR, which refers to the names.
"""
from importlib import import_module

_EXPORTS = {
    "Report": "_check",
    "check": "_check",
    "link": "_check",
    "mesh_faces": "_check",
    "name_mesh": "_check",
    "name_mesh_by_shape": "_check",
    "name_shape": "_check",
    "periodic_pairs": "_check",
    "shape_faces": "_check",
    "Coil": "_coils",
    "coils": "_coils",
    "CubitBuilder": "cubit",
    "cubit_journal": "cubit",
    "ASK": "edited",
    "CHANGED": "edited",
    "KEPT": "edited",
    "inherit": "edited",
    "inherit_bodies": "edited",
    "settle": "edited",
    "from_cubit": "meshes",
    "from_gmsh": "meshes",
    "from_netgen": "meshes",
    "to_modelir": "meshes",
    "FORMAT": "model",
    "Mesh": "model",
    "ModelError": "model",
    "load": "model",
    "save": "model",
    "sha256": "model",
    "unnamed": "model",
    "Recipe": "recipe",
    "RecipeError": "recipe",
    "Face": "shapes",
    "Shape": "shapes",
    "ShapeError": "shapes",
    "read": "shapes",
    "register": "shapes",
    "write_step": "step_out",
    "write_usd": "usd",
    "name_netgen": "vol",
}
__all__ = list(_EXPORTS)


def __getattr__(name):
    if name not in _EXPORTS:
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
    value = getattr(import_module(f".{_EXPORTS[name]}", __name__), name)
    globals()[name] = value
    return value


def __dir__():
    return sorted(set(globals()) | set(__all__))
