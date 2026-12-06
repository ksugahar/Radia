"""Write a Cubit mesh as ASCII VTK XML UnstructuredGrid (.vtu) from an isolated worker.

Ported from cubit-mesh-export 2.x (``vtu.py`` and ``vtu_writer.py``, last at b247739),
which was retired; the writer now needs only the standard library.

Every block element is written as Cubit holds it: the block element type sets the order
(for example ``block 1 element type tetra10`` gives quadratic tetrahedra). Sideset faces
follow as cells with ``GroupType`` 1. Coordinates are in Cubit model units.

Every volume element must be in a block. Tri and quad elements must be in a block when the
model has no volume elements; with volume elements present, those outside blocks are taken as
volume skin and left out, so put a separate shell surface in a block to export it.

The MCP server never imports Cubit here: :func:`run_vtu_export` starts this module with an
explicit interpreter and ``-I -B``, the worker plays the journal in headless Cubit and writes
the file into a staging folder, and the runner publishes it only after checking the worker's
token and SHA-256. The module imports only the standard library (and ``cubit`` in the worker).
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import os
import sys
import traceback
import uuid
from pathlib import Path
from xml.sax.saxutils import quoteattr

WORKER_MODULE = "radia_mcp.cubit.vtu_export"

# (Exodus element family, node count) -> (VTK cell type, Exodus-to-VTK node order)
_ID = lambda n: tuple(range(n))  # noqa: E731
CELL_TYPES = {
    ("tet", 4): (10, _ID(4)),
    ("tet", 10): (24, _ID(10)),
    ("hex", 8): (12, _ID(8)),
    # Exodus HEX20 mid-edge order is bottom, vertical, top; VTK is bottom, top, vertical.
    ("hex", 20): (25, (*range(8), *range(8, 12), *range(16, 20), *range(12, 16))),
    # The VTK wedge base (0, 1, 2) faces away from the top; the Exodus base faces the top.
    # Swapping nodes 1 and 2 on both triangles reverses it, and the mid-edge nodes follow:
    # VTK edges 01 12 20 34 45 53 03 14 25 are Exodus 02 21 10 35 54 43 03 25 14.
    ("wedge", 6): (13, (0, 2, 1, 3, 5, 4)),
    ("wedge", 15): (26, (0, 2, 1, 3, 5, 4, 8, 7, 6, 14, 13, 12, 9, 11, 10)),
    ("pyramid", 5): (14, _ID(5)),
    ("pyramid", 13): (27, _ID(13)),
    ("tri", 3): (5, _ID(3)),
    ("tri", 6): (22, _ID(6)),
    ("quad", 4): (9, _ID(4)),
    ("quad", 8): (23, _ID(8)),
}
GROUP_BLOCK, GROUP_SIDESET = 0, 1


class VtuError(ValueError):
    pass


# --------------------------------------------------------------------------- writer

def vtk_cell(family: str, connectivity) -> tuple[int, tuple]:
    """Return the VTK cell type and the connectivity in VTK order."""
    conn = tuple(connectivity)
    key = (family, len(conn))
    if key not in CELL_TYPES:
        supported = ", ".join(f"{f}{n}" for f, n in sorted(CELL_TYPES))
        raise VtuError(f"{family} with {len(conn)} nodes is not supported (supported: {supported})")
    vtk_type, order = CELL_TYPES[key]
    return vtk_type, tuple(conn[i] for i in order)


def _ascii(values, fmt) -> str:
    return "\n".join(" ".join(fmt(v) for v in row) for row in values)


def write_vtu(path, nodes: dict, cells) -> dict:
    """Write ``nodes`` {id: (x, y, z)} and ``cells`` [(family, node ids, group id, group type)].

    Node ids may be any integers; only nodes that cells use are written, in ascending id order.
    """
    if not cells:
        raise VtuError("no cells to write")
    vtk = []
    for family, conn, group_id, group_type in cells:
        if group_type not in (GROUP_BLOCK, GROUP_SIDESET):
            raise VtuError(f"group type must be {GROUP_BLOCK} or {GROUP_SIDESET}, got {group_type!r}")
        vtk.append((*vtk_cell(family, conn), int(group_id), int(group_type)))
    used = sorted({n for _, conn, _, _ in vtk for n in conn})
    missing = [n for n in used if n not in nodes]
    if missing:
        raise VtuError(f"cells refer to missing nodes, e.g. {missing[:5]}")
    index = {n: i for i, n in enumerate(used)}
    xyz = []
    for n in used:
        point = [float(v) for v in nodes[n]]
        if len(point) != 3:
            raise VtuError(f"node {n} has {len(point)} coordinates; 3 are required")
        if not all(math.isfinite(v) for v in point):
            raise VtuError("node coordinates must be finite")
        xyz.append(point)
    connectivity = [[index[n] for n in conn] for _, conn, _, _ in vtk]
    offsets = list(itertools.accumulate(len(c) for c in connectivity))
    rec = lambda v: repr(float(v))  # noqa: E731  shortest round-trip text
    num = lambda v: str(int(v))  # noqa: E731
    text = (
        '<?xml version="1.0"?>\n'
        '<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">\n'
        "<UnstructuredGrid>\n"
        f'<Piece NumberOfPoints="{len(used)}" NumberOfCells="{len(vtk)}">\n'
        "<Points>\n"
        '<DataArray type="Float64" NumberOfComponents="3" format="ascii">\n'
        f"{_ascii(xyz, rec)}\n"
        "</DataArray>\n"
        "</Points>\n"
        "<Cells>\n"
        '<DataArray type="Int64" Name="connectivity" format="ascii">\n'
        f"{_ascii(connectivity, num)}\n"
        "</DataArray>\n"
        '<DataArray type="Int64" Name="offsets" format="ascii">\n'
        f"{_ascii([offsets], num)}\n"
        "</DataArray>\n"
        '<DataArray type="UInt8" Name="types" format="ascii">\n'
        f"{_ascii([[t for t, _, _, _ in vtk]], num)}\n"
        "</DataArray>\n"
        "</Cells>\n"
        f"<CellData Scalars={quoteattr('GroupID')}>\n"
        '<DataArray type="Int32" Name="GroupID" format="ascii">\n'
        f"{_ascii([[g for _, _, g, _ in vtk]], num)}\n"
        "</DataArray>\n"
        '<DataArray type="Int32" Name="GroupType" format="ascii">\n'
        f"{_ascii([[k for _, _, _, k in vtk]], num)}\n"
        "</DataArray>\n"
        "</CellData>\n"
        "</Piece>\n"
        "</UnstructuredGrid>\n"
        "</VTKFile>\n"
    )
    Path(path).write_text(text, encoding="ascii", newline="\n")
    types = {}
    for t, _, _, k in vtk:
        types[(t, k)] = types.get((t, k), 0) + 1
    return {"path": str(path), "points": len(used), "cells": len(vtk),
            "cell_types": {f"{t}/{'block' if k == GROUP_BLOCK else 'sideset'}": n
                           for (t, k), n in sorted(types.items())}}


# --------------------------------------------------------------------------- Cubit reader

_VOLUME_KINDS = ("hex", "tet", "wedge", "pyramid")
_FACE_KINDS = ("quad", "tri")
_PLURAL = {"hex": "hexes", "tet": "tets", "wedge": "wedges", "pyramid": "pyramids",
           "quad": "quads", "tri": "tris"}
_DIRECT = {("block", "quad"): "get_block_faces"}   # Cubit names block quads "faces"
_ENTITY = {"quad": "face"}   # and get_entities("quad") is empty; "face" lists the quads
_FREE_MESH = ("Cubit deletes mesh that no geometry owns (free mesh, e.g. from MeshImport) when "
              "a block or sideset is defined on it; keep the geometry that owns the mesh")


def _members(cubit, owner, owner_id, kind):
    """Elements of ``kind`` held by a block or sideset directly or through its geometry."""
    direct = _DIRECT.get((owner, kind), f"get_{owner}_{_PLURAL[kind]}")
    ids = set(getattr(cubit, direct)(owner_id))
    geometry = ("volume", "surface") if owner == "block" else ("surface",)
    for gkind in geometry:
        if gkind == "volume" and kind not in _VOLUME_KINDS:
            continue
        if gkind == "surface" and kind not in _FACE_KINDS:
            continue
        for gid in getattr(cubit, f"get_{owner}_{gkind}s")(owner_id):
            ids.update(getattr(cubit, f"get_{gkind}_{_PLURAL[kind]}")(gid))
    return ids


def read_active_cells(cubit, *, allow_empty_sidesets=False):
    """Return ``(nodes, cells)`` for :func:`write_vtu` from the active Cubit mesh.

    ``allow_empty_sidesets`` lets a caller that reports empty sidesets receive them as
    groups without faces; non-face members are rejected either way.
    """
    blocks = list(cubit.get_block_id_list())
    if not blocks:
        raise VtuError(f"the Cubit model has no blocks; {_FREE_MESH}")
    for owner, ids, members in (("block", blocks, ("curves", "edges", "nodes", "vertices")),
                                ("sideset", cubit.get_sideset_id_list(), ("curves", "edges"))):
        for i in ids:
            for member in members:
                if getattr(cubit, f"get_{owner}_{member}")(i):
                    raise VtuError(f"{owner} {i} holds {member}; only volume, tri and quad "
                                   "elements are written")
    # Faces must belong to a block unless they are only the skin of volume elements.
    surface_mesh = not any(cubit.get_entities(kind) for kind in _VOLUME_KINDS)
    cells = []
    for kind in (*_VOLUME_KINDS, *_FACE_KINDS):
        owner_of = {}
        for block in blocks:
            for element in sorted(_members(cubit, "block", block, kind)):
                if element in owner_of:
                    raise VtuError(f"Cubit {kind} {element} belongs to blocks "
                                   f"{owner_of[element]} and {block}")
                owner_of[element] = block
                cells.append((kind, cubit.get_expanded_connectivity(kind, element),
                              block, GROUP_BLOCK))
        if kind in _VOLUME_KINDS or surface_mesh:
            unassigned = set(cubit.get_entities(_ENTITY.get(kind, kind))) - set(owner_of)
            if unassigned:
                raise VtuError(f"Cubit {kind} {min(unassigned)} has no block assignment")
    if not cells:
        raise VtuError(f"the Cubit blocks hold no elements; {_FREE_MESH}")
    for sideset in cubit.get_sideset_id_list():
        faces = [(kind, f) for kind in _FACE_KINDS for f in sorted(_members(cubit, "sideset", sideset, kind))]
        if not faces and not allow_empty_sidesets:
            raise VtuError(f"sideset {sideset} has no tri or quad faces; {_FREE_MESH}")
        cells += [(kind, cubit.get_expanded_connectivity(kind, f), sideset, GROUP_SIDESET)
                  for kind, f in faces]
    node_ids = {n for _, conn, _, _ in cells for n in conn}
    nodes = {n: cubit.get_nodal_coordinates(n) for n in node_ids}
    return nodes, cells


# --------------------------------------------------------------------------- worker

def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _worker_run(args: argparse.Namespace) -> dict:
    cubit_bin = str(Path(args.cubit_bin).resolve())
    sys.path.append(cubit_bin)
    if os.name == "nt":
        os.add_dll_directory(cubit_bin)
    import cubit
    cubit.init(["cubit", "-nographics", "-nojournal", "-batch", "-noinitfile"])
    journal = Path(args.journal).resolve()
    # Cubit plays the journal itself, so continuation lines, comments and APREPRO
    # blocks keep their journal meaning.
    if not cubit.cmd(f'playback "{journal.as_posix()}"'):
        raise RuntimeError(f"Cubit journal playback failed: {journal}")
    out = Path(args.out).resolve()
    nodes, cells = read_active_cells(cubit)
    summary = write_vtu(out, nodes, cells)
    return {"status": "ok", **summary, "sha256": _sha256(out)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Cubit journal to ASCII .vtu")
    parser.add_argument("--cubit-bin", required=True)
    parser.add_argument("--journal", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--result", required=True)
    parser.add_argument("--token", required=True, help="run token echoed into the status file")
    args = parser.parse_args(argv)
    try:
        status = _worker_run(args)
        code = 0
    except Exception as exc:  # reported through the status file, never swallowed
        status = {"status": "error", "error_type": type(exc).__name__, "error": str(exc),
                  "traceback": traceback.format_exc()[-4000:]}
        code = 1
    status["token"] = args.token
    Path(args.result).write_text(json.dumps(status, indent=1, default=str), encoding="utf-8")
    return code


# --------------------------------------------------------------------------- runner

def run_vtu_export(journal, out_path, *, cubit_bin=None, python=None,
                   timeout_s: float = 600.0) -> dict:
    """Play ``journal`` in an isolated headless Cubit worker and publish ``out_path`` (.vtu).

    An existing output is never overwritten. The worker writes into a staging folder next to
    the output; the file is hard-linked into place only when the worker's token and SHA-256
    match. A failed export comes back as ``status == "error"`` with the worker's message.
    """
    import shutil
    import subprocess

    from radia_mcp.cubit import export_runner as er

    if not (isinstance(timeout_s, (int, float)) and math.isfinite(timeout_s) and timeout_s > 0):
        raise ValueError("timeout_s must be finite and positive")
    journal_path = Path(journal).resolve()
    if not journal_path.is_file():
        raise FileNotFoundError(f"journal not found: {journal_path}")
    out = Path(out_path).resolve()
    if out.suffix.lower() != ".vtu":
        raise ValueError(f"output must end in .vtu: {out}")
    if os.path.lexists(out):
        raise FileExistsError(f"refusing to overwrite an existing export output: {out}")
    bin_dir = er.resolve_cubit_bin(cubit_bin)
    exe = er.resolve_python(python)
    token = uuid.uuid4().hex
    stage = out.parent / f".{out.name}.{token}.stage"
    stage.mkdir()
    try:
        staged = stage / out.name
        status_path = stage / "status.json"
        boot = er._BOOT % (er.SOURCE_ROOT, WORKER_MODULE, WORKER_MODULE)
        command = [str(exe), *er.ISOLATED_FLAGS, "-c", boot, "--cubit-bin", str(bin_dir),
                   "--journal", str(journal_path), "--out", str(staged),
                   "--result", str(status_path), "--token", token]
        run = subprocess.run(command, stdin=subprocess.DEVNULL, capture_output=True,
                             cwd=str(out.parent), timeout=timeout_s,
                             creationflags=er._creationflags())
        if status_path.is_file():
            status = er._read_status(status_path, run.returncode)
        else:
            status = {"status": "error", "error_type": "WorkerCrash",
                      "error": f"worker exited with {run.returncode} and wrote no status file"}
        status.update({"returncode": run.returncode, "command": command,
                       "stdout_tail": run.stdout.decode(errors="replace")[-2000:],
                       "stderr_tail": run.stderr.decode(errors="replace")[-2000:]})
        if status.get("status") == "ok":
            problem = None
            if run.returncode != 0:
                problem = f"worker exited with {run.returncode} but reported ok"
            elif status.get("token") != token:
                problem = f"status token {status.get('token')!r} does not match this run {token!r}"
            elif not staged.is_file() or status.get("sha256") != _sha256(staged):
                problem = f"worker sha256 {status.get('sha256')!r} does not match {staged}"
            if problem is None:
                os.link(staged, out)  # fails if the destination appeared meanwhile
                status["path"] = str(out)
            else:
                status.update({"status": "error", "error_type": "WorkerOutputMismatch",
                               "error": problem})
    finally:
        shutil.rmtree(stage, ignore_errors=True)
    return status


if __name__ == "__main__":
    sys.exit(main())
