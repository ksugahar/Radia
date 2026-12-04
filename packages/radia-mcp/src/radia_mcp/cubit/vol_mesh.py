"""The ``export vol`` mesh in memory: Cubit to ``netgen.meshing.Mesh`` without a file.

:func:`mesh_from_cubit` runs the same export as the ``export vol`` command
(labels, Kelvin or named periodic pairs, curving with the geometric refit) on
the current Cubit model and returns the mesh instead of writing it.  The mesh
stays attached to the Cubit geometry, so :func:`curve` can curve it again at
another order, for a p-convergence study without exporting again:

    import ngsolve                     # the fork NGSolve the module was built against
    import cubit
    cubit.init(["cubit", "-nographics", "-nojournal", "-batch", "-noinitfile"])
    cubit.cmd('playback "model.jou"')
    from radia_mcp.cubit import vol_mesh
    ngmesh = vol_mesh.mesh_from_cubit(order=2)
    mesh = ngsolve.Mesh(ngmesh)
    for p in (2, 3, 4):
        vol_mesh.curve(mesh, p)
        ...

Runs only in an external CPython that imported ``cubit`` (the export worker's
environment), never inside the MCP server or Cubit's embedded Python.  The
geometry lives as long as that Cubit session: :func:`curve` refuses a mesh
whose Cubit model has changed since it was built: entity ids, vertex positions,
curve lengths and senses, surface areas and normals, volumes, node coordinates
and the block, sideset, nodeset, surface and volume labels are compared bit for
bit, before the mesh is touched.  A geometry edit that keeps every one of these
quantities is not detected.  If a curving throws, the mesh is marked failed and
every later :func:`curve` refuses it: build it again.  Do not call NGSolve's ``mesh.Curve(p)`` on it: that also queries the
Cubit geometry but skips the model check, the geometric refit (order >= 3) and
the periodic coefficient copy.  A saved ``.vol`` keeps the order it was saved at.

The worker uses the wheel's ``radia.cubit_to_netgen`` extension.
"""
from __future__ import annotations

import importlib
import os
import sys


def _native():
    """Load the converter after the worker has initialized Cubit."""
    if "cubit" not in sys.modules:
        raise RuntimeError("import cubit and call cubit.init(...) before building a mesh from Cubit")
    return importlib.import_module("radia.cubit_to_netgen")


def _build(order, kelvin, kelvin_match, periodic, *, metadata=False):
    from radia_mcp.cubit import kelvin as _kelvin
    from radia_mcp.cubit.vol_export import periodic_arguments

    if kelvin is not None and periodic:
        raise ValueError("one named periodic group per mesh: Kelvin and periodic cannot be combined")
    if kelvin is None and kelvin_match is not None:
        raise ValueError("kelvin_match needs kelvin")
    translation = match = contract = None
    native = _native()
    if kelvin is not None:
        translation, match = _kelvin.pair_fields(kelvin, kelvin_match)
    if periodic:
        periodic_arguments(periodic)
        if periodic["periodic_unit"] != "m" or periodic["periodic_name"] not in {"kt", "kelvin"}:
            raise ValueError("named periodic export requires group kt or kelvin and coordinate unit m")
        contract = native.PeriodicIdentification()
        contract.name = periodic["periodic_name"]
        contract.master_label = periodic["periodic_master"]
        contract.slave_label = periodic["periodic_slave"]
        contract.translation = tuple(float(periodic[f"periodic_t{axis}"]) for axis in "xyz")
        contract.matching_distance = float(periodic["periodic_match"])
        contract.boundary_pairs = [
            tuple(map(int, pair.split(":"))) for pair in str(periodic["periodic_patches"]).split(",")
        ]
    operation = native.build_with_metadata if metadata else native.build
    return operation(int(order), contract, translation, match)


def mesh_from_cubit(order: int = 2, *, kelvin: dict | None = None, kelvin_match: float | None = None,
                    periodic: dict | None = None,
                    plugin_dir: str | os.PathLike[str] | None = None):
    """The ``export vol`` mesh of the current Cubit model, as a ``netgen.meshing.Mesh``.

    ``kelvin`` is the dict ``add_kelvin_cubit`` returned (its ``R`` and
    ``center``), with the pairing distance ``kelvin_match`` (default 1e-6 R), as
    for :func:`radia_mcp.cubit.kelvin.export_arguments`.  ``periodic`` holds the
    nine named periodic fields of :func:`radia_mcp.cubit.vol_export.periodic_arguments`.
    ``plugin_dir`` is accepted for existing callers. The converter comes from the Radia wheel.
    """
    return _build(order, kelvin, kelvin_match, periodic)


def curve(mesh, order: int):
    """Curve a mesh from :func:`mesh_from_cubit` again at ``order`` (1-5); returns ``mesh``.

    ``mesh`` is the ``netgen.meshing.Mesh`` or an ``ngsolve.Mesh`` made from it.
    """
    ngmesh = getattr(mesh, "ngmesh", mesh)
    _native().curve(ngmesh, int(order))
    return mesh


def is_live(mesh) -> bool:
    """True when ``mesh`` still carries the Cubit geometry it was built on."""
    return bool(_native().is_live(getattr(mesh, "ngmesh", mesh)))
