"""Netgen surface mesh and contour correspondence for a sampled coil sweep."""

import json
from pathlib import Path

import numpy as np

from .section_impedance import CheckContourResolution


def _CheckStationFrames(frames):
    vectors = frames[:, 1:]
    if not np.allclose(vectors @ vectors.transpose(0, 2, 1), np.eye(2), atol=1e-10):
        raise ValueError("station basis must be orthonormal")
    tangent = np.cross(vectors[:, 0], vectors[:, 1])
    advance = np.diff(frames[:, 0], axis=0)
    chord_length = np.linalg.norm(advance, axis=1)
    if np.any(chord_length == 0):
        raise ValueError("adjacent stations must have distinct origins")
    chord = advance / chord_length[:, None]
    bisector = tangent[:-1] + tangent[1:]
    bisector_length = np.linalg.norm(bisector, axis=1)
    if np.any(bisector_length < 1e-10) or not np.allclose(
            chord, bisector / bisector_length[:, None], atol=1e-10, rtol=0):
        raise ValueError("station interval is not consistent with a line or circular arc")

    # Parallel transport on each interval is the minimal rotation taking
    # the first tangent to the second. A section twist is outside scope.
    axis = np.cross(tangent[:-1], tangent[1:])
    cosine = np.sum(tangent[:-1] * tangent[1:], axis=1)
    first_cross = np.cross(axis[:, None], vectors[:-1])
    transported = vectors[:-1] + first_cross + (
        np.cross(axis[:, None], first_cross) / (1 + cosine[:, None, None]))
    if not np.allclose(transported, vectors[1:], atol=1e-10, rtol=0):
        raise ValueError("section frames twist along the sweep")
    return vectors


def WriteSweptSurface(path, contour, stations, cap_triangles, *, omega, conductivity):
    """Write a closed surface and its station map.

    The contour is counterclockwise in the section plane. Each station is
    (origin, u, v), with orthonormal u and v and u cross v pointing forward.
    Cap triangles index the contour and are counterclockwise. The companion .vol.json file records the input frames and contour.
    """
    from netgen.meshing import Element2D, FaceDescriptor, Mesh, MeshPoint, Pnt

    path = Path(path)
    if path.suffix != ".vol":
        raise ValueError("surface path must end in .vol")

    contour = np.asarray(contour, dtype=float)
    frames = np.asarray(stations, dtype=float)
    caps = np.asarray(cap_triangles)
    if contour.ndim != 2 or contour.shape[1] != 2 or len(contour) < 3:
        raise ValueError("expected a planar polygon with at least three vertices")
    if frames.ndim != 3 or frames.shape[1:] != (3, 3) or len(frames) < 2:
        raise ValueError("expected at least two station frames")
    if not np.all(np.isfinite(contour)) or not np.all(np.isfinite(frames)):
        raise ValueError("contour and stations must be finite")
    n = len(contour)
    if (caps.shape != (n - 2, 3) or not np.issubdtype(caps.dtype, np.integer)
            or caps.min() < 0 or caps.max() >= n):
        raise ValueError("expected n-2 triangles indexing the contour")

    edges = np.roll(contour, -1, axis=0) - contour
    lengths = np.linalg.norm(edges, axis=1)
    depth = CheckContourResolution(lengths, omega, conductivity)
    vectors = _CheckStationFrames(frames)

    a, b, c = contour[caps].transpose(1, 0, 2)
    ab, ac = b - a, c - a
    if np.any(ab[:, 0] * ac[:, 1] - ab[:, 1] * ac[:, 0] <= 0):
        raise ValueError("cap triangles must have positive orientation")
    cap_edges = np.concatenate((caps[:, [0, 1]], caps[:, [1, 2]], caps[:, [2, 0]]))
    boundary = {(i, (i + 1) % n) for i in range(n)}
    directed = {tuple(edge) for edge in cap_edges}
    if len(directed) != len(cap_edges) or {
            (i, j) for i, j in directed if (j, i) not in directed} != boundary:
        raise ValueError("cap triangulation does not match the contour")

    points = frames[:, 0, None, :] + np.einsum("ij,sjk->sik", contour, vectors)
    mesh = Mesh(dim=3)
    ids = [[mesh.Add(MeshPoint(Pnt(*point))) for point in ring] for ring in points]
    groups = {}
    for i, name in enumerate(("side", "source", "sink"), start=1):
        groups[name] = mesh.Add(FaceDescriptor(bc=i, domin=1, domout=0))
        mesh.SetBCName(i - 1, name)
    for lo, hi in zip(ids[:-1], ids[1:]):
        for i in range(n):
            j = (i + 1) % n
            mesh.Add(Element2D(groups["side"], [lo[i], lo[j], hi[j]]))
            mesh.Add(Element2D(groups["side"], [lo[i], hi[j], hi[i]]))
    for i, j, k in caps:
        mesh.Add(Element2D(groups["source"], [ids[0][k], ids[0][j], ids[0][i]]))
        mesh.Add(Element2D(groups["sink"], [ids[-1][i], ids[-1][j], ids[-1][k]]))

    mesh.Save(str(path))
    metadata = dict(contour=contour.tolist(), stations=frames.tolist(),
                    skin_depth=depth, cap_triangles=caps.tolist())
    path.with_suffix(".vol.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8", newline="\n")


def ReadSweptSurface(path, *, omega, conductivity):
    """Read a swept surface and validate its station-to-vertex correspondence."""
    from ngsolve import BND, Mesh

    path = Path(path)
    metadata_path = path.with_suffix(".vol.json")
    if not metadata_path.is_file():
        raise ValueError("swept surface requires its station map")
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    contour = np.asarray(metadata["contour"], dtype=float)
    stations = np.asarray(metadata["stations"], dtype=float)
    if contour.ndim != 2 or contour.shape[1] != 2 or len(contour) < 3:
        raise ValueError("invalid station-map contour")
    if stations.ndim != 3 or stations.shape[1:] != (3, 3) or len(stations) < 2:
        raise ValueError("invalid station-map frames")
    lengths = np.linalg.norm(np.roll(contour, -1, axis=0) - contour, axis=1)
    CheckContourResolution(lengths, omega, conductivity)
    vectors = _CheckStationFrames(stations)
    expected = stations[:, 0, None, :] + np.einsum(
        "ij,sjk->sik", contour, vectors)
    mesh = Mesh(str(path))
    actual = np.asarray([tuple(vertex.point) for vertex in mesh.vertices])
    if actual.shape != (expected.size // 3, 3) or not np.allclose(
            actual, expected.reshape(-1, 3), rtol=1e-10, atol=1e-12):
        raise ValueError("surface vertices do not match the station map")
    n = len(contour)
    interval_count = len(stations) - 1
    expected_triangles = set()
    for station in range(interval_count):
        lo = station * n
        hi = lo + n
        for i in range(n):
            j = (i + 1) % n
            expected_triangles.add(("side", (lo + i, lo + j, hi + j)))
            expected_triangles.add(("side", (lo + i, hi + j, hi + i)))
    end = interval_count * n
    for i, j, k in metadata["cap_triangles"]:
        expected_triangles.add(("source", (k, j, i)))
        expected_triangles.add(("sink", (end + i, end + j, end + k)))

    def canonical(label, vertices):
        rotations = [vertices[i:] + vertices[:i] for i in range(3)]
        return label, min(rotations)

    expected_triangles = {canonical(label, vertices) for label, vertices in expected_triangles}
    for element in mesh.Elements(BND):
        if len(element.vertices) != 3:
            raise ValueError("expected triangular swept surface")
        key = canonical(element.mat, tuple(vertex.nr for vertex in element.vertices))
        if key not in expected_triangles:
            raise ValueError("surface connectivity or orientation differs from the station map")
        expected_triangles.remove(key)
    if expected_triangles:
        raise ValueError("surface is missing triangles from the station map")
    return mesh, metadata
