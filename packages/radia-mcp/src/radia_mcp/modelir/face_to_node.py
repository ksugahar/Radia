"""Lumped projection of piecewise constant boundary data to mesh nodes."""

from math import dist, hypot, isfinite


def _measure(vertices):
    if len(vertices) == 2:
        return dist(*vertices)

    origin = vertices[0]
    vectors = [tuple(p - q for p, q in zip(vertex, origin)) for vertex in vertices[1:]]
    area = 0.0
    for (ax, ay, az), (bx, by, bz) in zip(vectors, vectors[1:]):
        area += hypot(ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx) / 2
    return area


def project_face_constants(points, face_values):
    """Project (ordered node IDs, scalar) pairs using face measure per node.

    Points may be indexed by sequence or mapping. Edges use length and
    ordered 3D triangle and quadrilateral faces use triangulated area.
    Supply only prescribed faces, with one value per face.
    """
    accumulators = {}
    seen = set()
    for nodes, value in face_values:
        nodes = tuple(nodes)
        key = frozenset(nodes)
        if len(nodes) not in (2, 3, 4) or len(key) != len(nodes) or key in seen:
            raise ValueError("Expected unique edges, triangles or quadrilaterals")
        seen.add(key)
        weight = _measure([points[node] for node in nodes]) / len(nodes)
        if weight <= 0 or not isfinite(weight) or not isfinite(value):
            raise ValueError("Prescribed faces need positive finite measure and finite values")
        for node in nodes:
            reference, total, offset = accumulators.get(node, (value, 0.0, 0.0))
            accumulators[node] = reference, total + weight, offset + weight * (value - reference)
    return {node: reference + offset / total
            for node, (reference, total, offset) in accumulators.items()}
