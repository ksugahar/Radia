"""Private triangle-surface operations for STL export."""

from collections import deque
import struct

import numpy as np
from scipy.sparse import csr_matrix


def _edges(faces):
    directed = faces[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    undirected = np.sort(directed, axis=1)
    edges, inverse, counts = np.unique(
        undirected, axis=0, return_inverse=True, return_counts=True)
    return edges, inverse, counts, directed[:, 0] < directed[:, 1]


def _closed_surface(vertices, faces, height=1e-8):
    """Weld vertices and orient a closed boundary, preserving cavity winding."""
    vertices = np.asarray(vertices, dtype=float)
    faces = np.asarray(faces, dtype=np.int64)
    if not np.isfinite(vertices).all():
        raise RuntimeError("surface has non-finite vertices")

    _, first, inverse = np.unique(
        np.round(vertices, decimals=8), axis=0,
        return_index=True, return_inverse=True)
    order = np.argsort(first)
    vertices = vertices[first[order]]
    faces = np.argsort(order)[inverse][faces]

    triangles = vertices[faces]
    a = triangles[:, 1] - triangles[:, 0]
    b = triangles[:, 2] - triangles[:, 0]
    longest = np.maximum.reduce([np.linalg.norm(edge, axis=1)
                                 for edge in (a, b, b - a)])
    area_twice = np.linalg.norm(np.cross(a, b), axis=1)
    faces = faces[area_twice > height * longest]
    used, inverse = np.unique(faces, return_inverse=True)
    vertices = vertices[used]
    faces = inverse.reshape(-1, 3)

    _, inverse, counts, forward = _edges(faces)
    if not len(faces) or np.any(counts != 2):
        raise RuntimeError("surface is not watertight")
    pairs = np.argsort(inverse, kind="stable").reshape(-1, 2)
    same_direction = forward[pairs[:, 0]] == forward[pairs[:, 1]]
    if np.any(same_direction):
        neighbors = np.empty((len(faces), 3), dtype=np.int64)
        parity = np.empty((len(faces), 3), dtype=bool)
        neighbors.flat[pairs.ravel()] = (pairs[:, ::-1] // 3).ravel()
        parity.flat[pairs.ravel()] = np.repeat(same_direction, 2)
        flipped = np.full(len(faces), -1, dtype=np.int8)
        for root in range(len(faces)):
            if flipped[root] != -1:
                continue
            flipped[root] = 0
            pending = deque([root])
            while pending:
                face = pending.popleft()
                for neighbor, same in zip(neighbors[face], parity[face]):
                    required = flipped[face] ^ same
                    if flipped[neighbor] == -1:
                        flipped[neighbor] = required
                        pending.append(neighbor)
                    elif flipped[neighbor] != required:
                        raise RuntimeError("surface has inconsistent winding")
        reverse = flipped == 1
        faces[reverse] = faces[reverse, ::-1]

    if _signed_volume(vertices, faces) < 0:
        faces = faces[:, ::-1]
    return vertices, faces


def _signed_volume(vertices, faces):
    """Integrate the oriented triangle boundary using the divergence theorem."""
    if not len(faces):
        return 0.0
    a, b, c = (vertices[faces] - vertices[0]).transpose(1, 0, 2)
    return float(np.einsum("ij,ij->", a, np.cross(b, c)) / 6)


def _taubin(vertices, faces, iterations):
    edges, _, _, _ = _edges(faces)
    left, right = edges.T
    rows = np.concatenate((left, right))
    cols = np.concatenate((right, left))
    degree = np.bincount(rows, minlength=len(vertices))
    average = csr_matrix((1.0 / degree[rows], (rows, cols)),
                         shape=(len(vertices), len(vertices)))
    vertices = vertices.copy()
    for step in range(iterations):
        delta = average @ vertices - vertices
        vertices += (0.5 if step % 2 == 0 else -0.53) * delta
    return vertices


def _write_binary_stl(path, vertices, faces):
    triangles = vertices[faces]
    normals = np.cross(triangles[:, 1] - triangles[:, 0],
                       triangles[:, 2] - triangles[:, 0])
    normals /= np.linalg.norm(normals, axis=1)[:, None]
    records = np.zeros(len(faces), dtype=[
        ("normal", "<f4", (3,)), ("triangle", "<f4", (3, 3)), ("attribute", "<u2")])
    records["normal"] = normals
    records["triangle"] = triangles
    with open(path, "wb") as stream:
        stream.write(struct.pack("<80sI", b"Radia STL", len(faces)))
        stream.write(records.tobytes())
