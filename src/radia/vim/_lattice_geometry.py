"""Canonical grid anchors for the order-one Cartesian HEX charge basis."""

from dataclasses import dataclass
from itertools import product

import numpy as np


@dataclass(frozen=True)
class LatticeGeometry:
    pitch: float
    shape: tuple[int, int, int]
    cells: np.ndarray
    faces: np.ndarray
    cell_axes: np.ndarray
    face_axes: np.ndarray
    cell_signs: np.ndarray
    face_signs: np.ndarray


def _classify_hosts(points, dimension, origin, pitch, tolerance):
    # Native staged Q2 tables have the first local coordinate varying fastest.
    reference = np.array(list(product(range(3), repeat=dimension)))[:, ::-1] / 2
    scaled = (points - origin) / pitch
    steps = scaled[:, [2, 6, 18][:dimension]] - scaled[:, :1]
    axes = np.argmax(np.abs(steps), axis=2)
    signs = np.sign(np.take_along_axis(steps, axes[..., None], axis=2)[..., 0])
    directions = signs[..., None] * np.eye(3)[axes]
    if np.any(np.abs(steps - directions) > tolerance):
        raise ValueError("Lattice HEX host edges must follow distinct Cartesian axes at one pitch")
    if np.any(np.diff(np.sort(axes, axis=1), axis=1) == 0):
        raise ValueError("Lattice HEX host has repeated Cartesian axes")
    if dimension == 3 and np.any(np.linalg.det(directions) <= 0):
        raise ValueError("Lattice HEX cell has nonpositive orientation")
    first = np.rint(scaled[:, 0])
    if np.any(first < 0) or np.any(first >= 2**52):
        raise ValueError("Lattice HEX anchor is outside the integer grid")
    expected = first[:, None] + reference @ directions
    if np.any(np.abs(scaled - expected) > tolerance):
        raise ValueError("Lattice HEX host has curved, warped, or off-grid nodes")
    anchor = expected.min(axis=1).astype(np.int64)
    return anchor, axes, signs


def ClassifyLatticeGeometry(cell_nodes, face_nodes, *, order, curved, internal_interfaces=False):
    """Check staged geometry and verify the expected charge-bearing facets."""
    if order != 1 or curved:
        raise ValueError("Lattice charge Gram requires straight order-one HEX HDiv")
    cells = np.asarray(cell_nodes, dtype=np.float64).reshape(-1, 27, 3)
    faces = np.asarray(face_nodes, dtype=np.float64).reshape(-1, 9, 3)
    if not len(cells) or not np.isfinite(cells).all() or not np.isfinite(faces).all():
        raise ValueError("Lattice charge geometry must be nonempty and finite")
    origin = cells.min(axis=(0, 1))
    pitch = float(np.max(np.abs(cells[0, 2] - cells[0, 0])))
    if not np.isfinite(pitch) or pitch <= 0:
        raise ValueError("Lattice pitch must be finite and positive")
    magnitude = float(np.max(np.abs(cells)))
    tolerance = 64 * np.finfo(np.float64).eps * max(1.0, magnitude / pitch)
    if tolerance > 1e-6:
        raise ValueError("Lattice pitch is too small to certify Cartesian anchors")

    anchors, cell_axes, cell_signs = _classify_hosts(cells, 3, origin, pitch, tolerance)
    face_anchors, face_axes, face_signs = _classify_hosts(faces, 2, origin, pitch, tolerance)
    occupied = {tuple(key) for key in anchors}
    if len(occupied) != len(anchors):
        raise ValueError("Lattice HEX cells have duplicate anchors")

    expected_faces = set()
    for key in occupied:
        for axis in range(3):
            for step in (-1, 1):
                neighbor = list(key)
                neighbor[axis] += step
                if internal_interfaces or tuple(neighbor) not in occupied:
                    face = tuple(neighbor) if step == 1 else key
                    expected_faces.add((axis, *face))

    normals = 3 - face_axes.sum(axis=1)
    face_keys = np.column_stack((normals, face_anchors))
    supplied = {tuple(key) for key in face_keys}
    if len(supplied) != len(face_keys) or supplied != expected_faces:
        raise ValueError("Lattice charge mask disagrees with cell adjacency")

    shape = tuple(int(value) + 1 for value in anchors.max(axis=0))
    return LatticeGeometry(
        pitch, shape, anchors, face_keys, cell_axes, face_axes, cell_signs, face_signs
    )
