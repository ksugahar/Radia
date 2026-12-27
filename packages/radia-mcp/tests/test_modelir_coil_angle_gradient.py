import itertools

import numpy as np
import pytest

from radia_mcp.modelir.coil_angle_gradient import projected_angle_gradient


def ring(n, *, variable=False, winding=1):
    points = []
    for segment in range(n):
        angle = 2 * np.pi * winding * segment / n
        width = .25 * (1 + .35 * np.sin(angle)) if variable else .25
        radial_shift = .55 * np.cos(angle / 2) if winding == 2 else 0
        vertical_shift = .55 * np.sin(angle / 2) if winding == 2 else 0
        for radial, vertical in itertools.product((-1, 1), repeat=2):
            radius = 2 + radial_shift + radial * width
            points.append([radius * np.cos(angle), radius * np.sin(angle),
                           vertical * .3 + vertical_shift])
    cells = []
    for segment in range(n):
        nodes = [*range(4 * segment, 4 * segment + 4),
                 *range(4 * ((segment + 1) % n), 4 * ((segment + 1) % n) + 4)]
        for order in itertools.permutations((1, 2, 4)):
            a, b, _ = order
            cells.append([nodes[index] for index in (0, a, a + b, 7)])
    return np.array(points), np.array(cells)


def current(points, cells, origin=(0, 0, 0), direction=(0, 0, 1)):
    return projected_angle_gradient(points, cells, origin, direction, 7.0)


def face_data(points, cells):
    faces = {}
    for element, nodes in enumerate(cells):
        for face in itertools.combinations(sorted(nodes), 3):
            faces.setdefault(face, []).append(element)
    for face, owners in faces.items():
        a, b, c = points[list(face)]
        yield face, owners, np.cross(b - a, c - a) / 2


def test_flux_and_minimum():
    points, cells = ring(9, variable=True)
    result = current(points, cells)
    flux = np.zeros(9)
    rows = []
    for face, owners, area_normal in face_data(points, cells):
        row = np.zeros_like(result)
        row[owners[0]] = area_normal
        if len(owners) == 2:
            row[owners[1]] = -area_normal
        rows.append(row.ravel())
        assert np.sum(row * result) == pytest.approx(0, abs=2e-12)
        segment = face[0] // 4
        if all(node // 4 == segment for node in face):
            angle = 2 * np.pi * segment / 9
            forward = [-np.sin(angle), np.cos(angle), 0]
            flux[segment] += np.sign(area_normal @ forward) * (area_normal @ result[owners[0]])
    np.testing.assert_allclose(flux, 7, atol=2e-12, rtol=0)

    vertices = points[cells]
    matrix = np.concatenate((np.ones((len(cells), 4, 1)), vertices), axis=2)
    theta = np.unwrap(np.arctan2(vertices[..., 1], vertices[..., 0]), axis=1)
    initial = np.linalg.solve(matrix, theta[..., None] / (2 * np.pi))[:, 1:, 0]
    volumes = abs(np.linalg.det(matrix)) / 6
    projection = result / np.sum(volumes * np.sum(result**2, axis=1)) * 7
    _, singular, vectors = np.linalg.svd(rows, full_matrices=True)
    basis = vectors[np.count_nonzero(singular > 1e-12):]
    rng = np.random.default_rng(19)
    for admissible in rng.normal(size=(8, len(basis))) @ basis:
        residual = (volumes[:, None] * (projection - initial)).ravel() @ admissible
        assert residual == pytest.approx(0, abs=2e-12)


def test_coordinate_and_order_invariance():
    points, cells = ring(8, variable=True)
    expected = current(points, cells)
    rotation = np.array([[.8, 0, .6], [0, 1, 0], [-.6, 0, .8]])
    origin = np.array([3, -9, 4])
    rotated = points @ rotation.T + origin
    np.testing.assert_allclose(current(rotated, cells, origin, rotation[:, 2]),
                               expected @ rotation.T, atol=2e-12)
    np.testing.assert_allclose(current(points, cells, direction=(0, 0, -1)), -expected, atol=2e-12)
    rng = np.random.default_rng(32)
    nodes = rng.permutation(len(points))
    elements = rng.permutation(len(cells))
    renumbered = np.argsort(nodes)[cells[elements][:, [1, 0, 2, 3]]]
    np.testing.assert_allclose(current(points[nodes], renumbered), expected[elements], atol=2e-12)


def test_convergence():
    errors = []
    for n in (16, 48):
        points, cells = ring(n)
        centers = points[cells].mean(axis=1)
        radii_squared = np.sum(centers[:, :2]**2, axis=1)
        tangent = np.stack((-centers[:, 1], centers[:, 0], np.zeros(len(cells))), axis=1)
        exact = 7 * tangent / (radii_squared[:, None] * .6 * np.log(2.25 / 1.75))
        errors.append(np.linalg.norm(current(points, cells) - exact) / np.linalg.norm(exact))
    print(f"Relative errors at 16 and 48 segments: {errors[0]:.8f}, {errors[1]:.8f}")
    assert errors[1] < errors[0]
    assert errors[1] < .15


@pytest.mark.parametrize("case, message", [
    ("shape", "shape"), ("nonfinite", "finite"), ("index", "indices"),
    ("direction", "nonzero"), ("degenerate", "Degenerate"),
    ("nonmanifold", "more than two"), ("disconnected", "connected through faces"),
    ("touch", "touches or encloses"), ("enclose", "touches or encloses"),
    ("beside", "winding 0"), ("twice", "winding 2"),
])
def test_invalid_mesh(case, message):
    points, cells = ring(9)
    axis = [0, 0, 1]
    if case == "shape":
        points = points[:, :2]
    elif case == "nonfinite":
        points[0, 0] = np.nan
    elif case == "index":
        cells[0, 0] = len(points)
    elif case == "direction":
        axis = [0, 0, 0]
    elif case == "degenerate":
        cells[0, 0] = cells[0, 1]
    elif case == "nonmanifold":
        cells = np.vstack((cells, cells[0], cells[0]))
    elif case == "disconnected":
        cells = np.vstack((cells, cells + len(points)))
        points = np.vstack((points, points + [0, 0, 1]))
    elif case == "touch":
        points[0, :2] = 0
    elif case == "enclose":
        points[:, :2] -= points[cells[0], :2].mean(axis=0)
    elif case == "beside":
        points += [5, 0, 0]
    elif case == "twice":
        points, cells = ring(17, winding=2)
    with pytest.raises(ValueError, match=message):
        current(points, cells, direction=axis)


@pytest.mark.parametrize("basis, message", [
    ("zero", "constraint or orthogonality"),
    ("full", "no resolvable winding flux"),
])
def test_projection_checks_numerical_breakdown(monkeypatch, basis, message):
    points, cells = ring(8, variable=True)

    def invalid_svd(operator, *, full_matrices):
        size = operator.shape[1]
        vectors = np.eye(size) if basis == "full" else np.zeros((size, size))
        return None, np.ones(size), vectors

    monkeypatch.setattr(np.linalg, "svd", invalid_svd)
    with pytest.raises(ValueError, match=message):
        current(points, cells)
