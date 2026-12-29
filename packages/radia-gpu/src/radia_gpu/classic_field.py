"""CUDA replay of a Classic field-source snapshot."""

from itertools import product

import numpy as np

from .gpu import _native


_SIGNS = np.array(list(product((-1., 1.), repeat=3)))


def _rectangular_axes(magnets):
    faces = magnets[:, 12:].reshape(-1, 6, 4, 3)
    anchor = faces[:, 0, 0]
    a = 0.5 * (faces[:, 0, 1] - anchor)
    b = 0.5 * (faces[:, 0, 3] - anchor)
    # Use the stored faces as the geometry source, including for the centre.
    vertices = faces.reshape(-1, 24, 3)
    normal = np.cross(a, b)
    normal_lengths = np.linalg.norm(normal, axis=1)
    if np.any(normal_lengths == 0.):
        raise ValueError("Classic GPU magnet blocks require a nondegenerate face")
    normal /= normal_lengths[:, None]
    heights = np.einsum("nvi,ni->nv", vertices - anchor[:, None, :], normal)
    extreme = np.argmax(np.abs(heights), axis=1)
    c = 0.5 * heights[np.arange(len(magnets)), extreme, None] * normal
    axes = np.stack((a, b, c), axis=1)
    center = anchor + (a + b + c)
    lengths = np.linalg.norm(axes, axis=2)
    if np.any(lengths <= 0):
        raise ValueError("Classic GPU magnet blocks require positive dimensions")
    directions = axes / lengths[:, :, None]
    if not np.allclose(directions @ directions.transpose(0, 2, 1), np.eye(3), atol=1e-12, rtol=0):
        raise ValueError("Classic GPU magnet blocks require rectangular geometry")
    corners = center[:, None, :] + _SIGNS @ axes
    distances = np.linalg.norm(vertices[:, :, None] - corners[:, None, :], axis=-1)
    tolerance = 1e-12 * lengths.max(axis=1)
    if np.any(distances.min(axis=2) > tolerance[:, None]) or np.any(distances.min(axis=1) > tolerance[:, None]):
        raise ValueError("Classic GPU magnet blocks require eight rectangular corners")
    return axes, center


def _snapshot_tables(snapshot):
    if snapshot.SchemaVersion != 1:
        raise ValueError("Classic GPU field requires a version 1 field-source snapshot")
    buffers = snapshot.Buffers
    nodes = buffers["nodes"][buffers["instance_nodes"][:, 0]]
    transforms = np.ascontiguousarray(buffers["instance_transforms"])
    if np.any((nodes[:, 0] != 1) & (nodes[:, 0] != 3)):
        raise ValueError("Classic GPU field supports rectangular magnet and current blocks")
    rows = np.zeros((len(nodes), 96))
    for kind, name, width in ((1, "hexahedra", 84), (3, "current_blocks", 9)):
        selection = nodes[:, 0] == kind
        source = buffers[name][nodes[selection, 1]]
        if not len(source):
            continue
        if kind == 1:
            if np.any(source[:, 6:12]):
                raise ValueError("Classic GPU magnets require uniform magnetization")
            axes, center = _rectangular_axes(source)
            rows[selection, 95] = 1
        else:
            if np.any(source[:, 3:6] <= 0):
                raise ValueError("Classic GPU current blocks require positive dimensions")
            axes = .5 * source[:, 3:6, None] * np.eye(3)
        lengths = np.linalg.norm(axes, axis=2)
        rows[selection, :width] = source
        if kind == 1:
            rows[selection, :3] = center
        rows[selection, 84:93] = axes.reshape(-1, 9)
        rows[selection, 93] = 8 * np.prod(lengths, axis=1)
        rows[selection, 94] = np.sum(lengths**2, axis=1)
    return rows, transforms, np.ascontiguousarray(buffers["length_repair"].ravel())


def Field(snapshot, selector, points, *, Backend="gpu", Precision="fp64"):
    """Evaluate Classic rectangular source snapshots on CUDA."""
    if Backend != "gpu":
        raise ValueError("Classic companion field requires Backend='gpu'")
    modes = {"fp64": 0, "mixed": 1, "fp32": 2}
    if Precision not in modes:
        raise ValueError("Precision must be fp64, mixed or fp32")
    fields = []
    selector = selector.lower()
    while selector:
        key, selector = selector[0], selector[1:]
        if key not in "hb":
            raise ValueError("Classic GPU field selectors require H or B")
        start = 0 if key == "h" else 3
        if selector and selector[0] in "xyz":
            fields.append(start + "xyz".index(selector[0]))
            selector = selector[1:]
        else:
            fields.extend(range(start, start + 3))
    if not fields:
        raise ValueError("Classic GPU field requires a nonempty selector")
    points = np.ascontiguousarray(points, dtype=np.float64)
    single = points.shape == (3,)
    if single:
        points = points.reshape(1, 3)
    tables = _snapshot_tables(snapshot)
    if Precision == "fp32":
        geometry = tables[0]
        dimensions = geometry[geometry[:, 95] == 0, 3:6]
        if np.any(dimensions.max(axis=1) >= 10 * dimensions.min(axis=1)):
            raise ValueError("Elongated Classic current blocks require fp64 or mixed precision")
    result = _native("_hdiv_cuda").classic_field(*tables, points, modes[Precision])[:, fields]
    if len(fields) == 1:
        result = result[:, 0]
    if single:
        result = result[0]
        if len(fields) == 1:
            return float(result)
    return result
