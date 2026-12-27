"""Elementwise current density for a closed winding on linear tetrahedra."""

from itertools import combinations
from math import gcd


def projected_angle_gradient(points, tetrahedra, axis_point, axis_direction, ampere_turns):
    """Return one current-density vector per tetrahedron in model coordinates."""
    import numpy as np

    points, axis_point, axis_direction, ampere_turns = (
        np.asarray(value, dtype=float)
        for value in (points, axis_point, axis_direction, ampere_turns)
    )
    cells = np.asarray(tetrahedra)
    if (points.ndim != 2 or points.shape[1] != 3
            or cells.ndim != 2 or cells.shape[1] != 4 or not len(cells)
            or not np.issubdtype(cells.dtype, np.integer)
            or axis_point.shape != (3,) or axis_direction.shape != (3,)
            or ampere_turns.ndim != 0):
        raise ValueError("Invalid point, tetrahedron, axis or current shape or type")
    if not all(np.isfinite(value).all() for value in (points, axis_point, axis_direction, ampere_turns)):
        raise ValueError("Inputs must be finite")
    if np.any(cells < 0) or np.any(cells >= len(points)):
        raise ValueError("Tetrahedron node indices are out of range")
    scale = np.max(np.abs(axis_direction))
    if scale == 0:
        raise ValueError("Axis direction must be nonzero")
    axis = axis_direction / scale
    axis /= np.linalg.norm(axis)
    reference = np.eye(3)[np.argmin(np.abs(axis))]
    first = np.cross(axis, reference)
    first /= np.linalg.norm(first)
    second = np.cross(axis, first)
    relative = points - axis_point
    x, y = relative @ first, relative @ second
    vertices = points[cells]
    edges = vertices[:, 1:] - vertices[:, :1]
    volumes = np.abs(np.linalg.det(edges)) / 6
    if np.any(volumes == 0) or not np.isfinite(volumes).all():
        raise ValueError("Degenerate tetrahedron")

    # Work in turns. A tetrahedron avoids the axis exactly when its projected
    # vertices fit inside an open half-plane through the projected origin.
    angles = np.arctan2(y, x)[cells] / (2 * np.pi)
    ordered = np.sort(angles, axis=1)
    gaps = np.diff(ordered, axis=1, append=ordered[:, :1] + 1)
    largest = np.argmax(gaps, axis=1)
    if (np.any(gaps.max(axis=1) <= .5 + 8 * np.finfo(float).eps)
            or np.any((np.hypot(x, y)[cells] <= 8 * np.finfo(float).eps
                       * np.linalg.norm(relative[cells], axis=2)))):
        raise ValueError("Tetrahedron touches or encloses the axis")
    starts = ordered[np.arange(len(cells)), (largest + 1) % 4]
    offsets = (angles < starts[:, None]).astype(int)
    continued = angles + offsets
    try:
        initial = np.linalg.solve(edges, (continued[:, 1:] - continued[:, :1])[..., None])[..., 0]
    except np.linalg.LinAlgError as error:
        raise ValueError("Degenerate tetrahedron") from error

    # Across a shared face the local lifts differ by a constant integer.
    # The cycle sums generate the image of the mesh winding map into Z.
    faces = {}
    for element, nodes in enumerate(cells):
        for local in combinations(np.argsort(nodes), 3):
            face = tuple(nodes[list(local)])
            faces.setdefault(face, []).append((element, offsets[element, local[0]]))
    neighbors = [[] for _ in cells]
    constraints = np.zeros((len(faces), len(cells), 3))
    for row, (face, owners) in enumerate(faces.items()):
        if len(owners) > 2:
            raise ValueError("Face shared by more than two tetrahedra")
        a, b, c = points[list(face)]
        normal = np.cross(b - a, c - a)
        normal /= np.linalg.norm(normal)
        element, offset = owners[0]
        constraints[row, element] = normal
        if len(owners) == 2:
            other, other_offset = owners[1]
            constraints[row, other] = -normal
            step = int(offset - other_offset)
            neighbors[element].append((other, step))
            neighbors[other].append((element, -step))

    lifts = {0: 0}
    pending = [0]
    winding = 0
    while pending:
        element = pending.pop()
        for other, step in neighbors[element]:
            lift = lifts[element] + step
            if other in lifts:
                winding = gcd(winding, lift - lifts[other])
            else:
                lifts[other] = lift
                pending.append(other)
    if len(lifts) != len(cells):
        raise ValueError("Tetrahedra must be connected through faces")
    if winding != 1:
        raise ValueError(f"Coil must close once around the axis (winding {winding})")

    weights = np.sqrt(volumes)[:, None]
    operator = (constraints / weights).reshape(len(faces), -1)
    target = (initial * weights).ravel()
    _, singular, vectors = np.linalg.svd(operator, full_matrices=False)
    cutoff = np.finfo(float).eps * max(operator.shape) * singular[0]
    row_space = vectors[singular > cutoff]
    correction = row_space.T @ (row_space @ target)
    projected = target - correction
    tolerance = 32 * np.finfo(float).eps * max(operator.shape) * np.linalg.norm(target)
    if (np.linalg.norm(operator @ projected) > tolerance * singular[0]
            or np.linalg.norm(row_space @ projected) > tolerance
            or abs(correction @ projected) > tolerance * np.linalg.norm(correction)):
        raise ValueError("Current projection failed the constraint or orthogonality check")
    energy = projected @ projected
    if not np.isfinite(energy) or energy <= tolerance**2:
        raise ValueError("Current projection has no resolvable winding flux")
    return projected.reshape(-1, 3) / weights * (ampere_turns / energy)
