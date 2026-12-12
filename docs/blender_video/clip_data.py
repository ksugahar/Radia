"""Shared helpers for the field-line clip demos: per-frame datasets and the clip manifest.

A frame is a `radia.field-lines.v1` HDF5 file written by radia.field_lines.WriteFieldLinesHierarchicalDataFormat5; these helpers
add the optional parts that radia-mcp's blender_field_lines_video reads (body colours, scalar surface maps,
an E field instead of B) and write the `radia.field-lines-video.v1` manifest.  Text never goes into the
datasets or the frames: it is listed in the manifest and becomes Video Sequencer strips in the edit .blend.
"""
import json
from pathlib import Path

import numpy as np

MANIFEST_SCHEMA = "radia.field-lines-video.v1"


def body_look(path, name, rgb, alpha=1.0):
    """Colour of body `name` (rgb in 0..1, alpha in 0..1)."""
    import h5py
    with h5py.File(path, "a") as f:
        f[f"bodies/{name}"].attrs["rgb"] = np.asarray(rgb, float)
        f[f"bodies/{name}"].attrs["alpha"] = float(alpha)


def surface_map(path, name, vertices_m, triangles, values, unit, quantity):
    """A scalar map (per vertex, finite, >= 0) drawn on its own fixed colour scale for the whole clip."""
    import h5py
    values = np.asarray(values, float)
    if not np.all(np.isfinite(values)) or values.min() < 0:
        raise ValueError(f"surface {name!r}: values must be finite and >= 0")
    with h5py.File(path, "a") as f:
        g = f.create_group(f"surfaces/{name}")
        g["vertices_m"], g["triangles"], g["values"] = np.asarray(vertices_m, float), np.asarray(triangles), values
        g.attrs["unit"], g.attrs["quantity"] = unit, quantity


def as_electric(path):
    """The tracer stores the traced vector as points/B_T; an E-field dataset keeps it as points/E_V_per_m."""
    import h5py
    with h5py.File(path, "a") as f:
        f.move("points/B_T", "points/E_V_per_m")
        f.attrs["units"] = "m, V/m"


def grid_triangles(nu, nv):
    """Two triangles per cell of an nu x nv vertex grid (row-major, u fastest)."""
    i, j = np.meshgrid(np.arange(nu - 1), np.arange(nv - 1), indexing="xy")
    a = (j * nu + i).ravel()
    return np.concatenate([np.column_stack([a, a + 1, a + nu + 1]), np.column_stack([a, a + nu + 1, a + nu])])


def box_mesh(half, centre=(0, 0, 0), rot=np.eye(3)):
    """Closed triangulated box (half extents in its own frame, columns of rot are its axes)."""
    c = np.array([[sx, sy, sz] for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)], float) * half
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    tri = [t for a, b, cc, d in quads for t in ((a, b, cc), (a, cc, d))]
    return c @ np.asarray(rot).T + np.asarray(centre), np.array(tri)


def write_manifest(out_dir, frames, *, fps, camera, text=(), time_s=None, name="clip.json"):
    """frames: dataset paths; camera: {location_m, target_m, up, lens_mm}; text: Video Sequencer strips."""
    out = Path(out_dir)
    m = {"schema": MANIFEST_SCHEMA, "fps": fps, "frames": [Path(p).relative_to(out).as_posix() for p in frames],
         "camera": camera, "text": list(text)}
    if time_s is not None:
        m["time_s"] = [float(t) for t in time_s]
    path = out / name
    path.write_text(json.dumps(m, indent=1), encoding="utf-8")
    return path
