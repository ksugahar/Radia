"""Guards: single and batched fields on internal tetrahedral interfaces.

Assumes: uniform magnetization in a cube has a unique interior B field.
"""

import numpy as np
import pytest

import radia


@pytest.mark.parametrize("apex", [[0., 0., 0.], [.0007, -.0004, .0011]])
@pytest.mark.parametrize("batch", [False, True])
def test_uniform_cube_tetrahedral_interfaces(apex, batch):
    half_width = .005
    magnetization = [0., 0., 1 / (4e-7 * np.pi)]
    reference = radia.MagnetBox([0.] * 3, [2 * half_width] * 3, magnetization)
    apex = np.asarray(apex)
    points = [apex.tolist()]
    cells = []
    for axis in range(3):
        other = [i for i in range(3) if i != axis]
        for side in (-1, 1):
            center = np.zeros(3)
            center[axis] = side * half_width
            corners = []
            for x, y in ((-1, -1), (1, -1), (1, 1), (-1, 1)):
                corner = center.copy()
                corner[other] = half_width * np.array([x, y])
                corners.append(corner)
            for i, start in enumerate(corners):
                end = corners[(i + 1) % 4]
                vertices = np.array([apex, center, start, end])
                if np.linalg.det(vertices[1:] - apex) < 0:
                    vertices[[2, 3]] = vertices[[3, 2]]
                cells.append(radia.Tetrahedron(vertices.tolist(), magnetization))
                points.extend([
                    (apex + .37 * (center - apex)).tolist(),
                    (apex + .41 * (start - apex)).tolist(),
                    ((apex + center + start) / 3).tolist(),
                ])
    obj = radia.Compound(cells)
    expected = np.asarray(radia.Field(reference, "b", points))
    actual = radia.Field(obj, "b", points) if batch else [
        radia.Field(obj, "b", point) for point in points
    ]
    error = np.linalg.norm(actual - expected, axis=1)
    worst = np.argmax(error)
    assert error[worst] <= 1e-6, (points[worst], actual[worst], expected[worst])


@pytest.mark.parametrize("kind", ["box", "hex"])
@pytest.mark.parametrize("batch", [False, True])
def test_translated_cube_octants(kind, batch):
    # The dyadic size makes the independently constructed box faces coincide.
    origin = np.array([16., -32., 64.])
    a = 2.**-8
    magnetization = [0., 0., 1 / (4e-7 * np.pi)]
    reference = radia.MagnetBox(origin.tolist(), [2*a]*3, magnetization)
    corners = np.array([
        [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
    ])
    cells = []
    for x in (-1, 0):
        for y in (-1, 0):
            for z in (-1, 0):
                base = np.array([x, y, z])
                if kind == "box":
                    center = origin + a*(base + .5)
                    cells.append(radia.MagnetBox(center.tolist(), [a]*3, magnetization))
                else:
                    vertices = origin + a*(base + corners)
                    cells.append(radia.Hexahedron(vertices.tolist(), magnetization))
    offsets = [[0., 0., 0.], [0., 0., a/4], [0., a/4, a/2], [a/4, a/8, a/2]]
    offsets.extend(a*scale*np.array([1., 2., -3.]) for scale in np.geomspace(1e-15, 1e-6, 10))
    points = (origin + offsets).tolist()
    obj = radia.Compound(cells)
    expected = np.asarray(radia.Field(reference, "b", points))
    actual = radia.Field(obj, "b", points) if batch else [
        radia.Field(obj, "b", point) for point in points
    ]
    error = np.linalg.norm(actual - expected, axis=1)
    worst = np.argmax(error)
    assert error[worst] <= 1e-6, (points[worst], actual[worst], expected[worst])
@pytest.mark.parametrize("kind", ["prism", "pyramid"])
@pytest.mark.parametrize("batch", [False, True])
def test_mixed_face_elements(kind, batch):
    a = .005
    magnetization = [0., 0., 1 / (4e-7 * np.pi)]
    reference = radia.MagnetBox([0.] * 3, [2 * a] * 3, magnetization)
    cells = []
    if kind == "prism":
        for lower, upper in ((-a, 0.), (0., a)):
            for triangle in (((-a, -a), (a, -a), (a, a)), ((-a, -a), (a, a), (-a, a))):
                cells.append(radia.Prism(
                    [[x, y, z] for z in (lower, upper) for x, y in triangle], magnetization
                ))
        points = [[0., 0., 0.], [0., 0., .002], [.001, -.001, 0.], [.001, -.002, .003]]
    else:
        apex = np.array([.0007, -.0004, .0011])
        points = [apex.tolist()]
        for axis in range(3):
            other = [i for i in range(3) if i != axis]
            for sign in (-1, 1):
                vertices = []
                for u, v in ((-a, -a), (a, -a), (a, a), (-a, a)):
                    point = np.zeros(3)
                    point[axis] = sign * a
                    point[other] = [u, v]
                    vertices.append(point)
                cells.append(radia.Pyramid(np.vstack([vertices, apex]).tolist(), magnetization))
                points.extend([
                    ((apex + vertices[0]) / 2).tolist(),
                    ((apex + vertices[0] + vertices[1]) / 3).tolist(),
                ])
    obj = radia.Compound(cells)
    expected = np.asarray(radia.Field(reference, "b", points))
    actual = radia.Field(obj, "b", points) if batch else [
        radia.Field(obj, "b", point) for point in points
    ]
    np.testing.assert_allclose(actual, expected, rtol=0., atol=1e-6)


@pytest.mark.parametrize("kind", ["Hexahedron", "Tetrahedron", "Prism", "Pyramid"])
@pytest.mark.parametrize("width", [1e-9, 1e-6, 1e-3, 1., 100.])
@pytest.mark.parametrize("seed", [718, 2317])
def test_rotated_translated_cube_interfaces(kind, width, seed):
    rng = np.random.default_rng(seed)
    rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    origin = rng.uniform(-40, 40, 3) * width
    corners = np.array([
        [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
        [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
    ])
    magnetization = (np.array([.48, -.36, .8]) / (4e-7 * np.pi)).tolist()

    def world(vertices):
        return (origin + width * (vertices @ rotation.T)).tolist()

    def element(vertices):
        return getattr(radia, kind)(world(vertices), magnetization)

    cells = []
    for octant in np.ndindex(2, 2, 2):
        v = corners + np.array(octant) - 1
        if kind == "Hexahedron":
            cells.append(element(v))
        elif kind == "Tetrahedron":
            for i, j in ((1, 2), (2, 3), (3, 7), (7, 4), (4, 5), (5, 1)):
                cells.append(element(v[[0, i, j, 6]]))
        elif kind == "Prism":
            cells.extend(element(v[indices]) for indices in ([0, 1, 2, 4, 5, 6], [0, 2, 3, 4, 6, 7]))
        else:
            for face in ([0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 5, 4],
                         [1, 2, 6, 5], [2, 3, 7, 6], [3, 0, 4, 7]):
                cells.append(element(np.vstack([v[face], v.mean(axis=0)])))
    reference = radia.Hexahedron(world(2 * corners - 1), magnetization)
    split = radia.Compound(cells)
    points = [[0., 0., 0.], [0., 0., .28], [0., .38, .62]]
    points.extend([sign * offset, .38, .62]
                  for offset in np.geomspace(1e-15, 1e-3, 13) for sign in (-1, 1))
    points = world(np.asarray(points))
    np.testing.assert_allclose(radia.Field(split, "b", points), radia.Field(reference, "b", points),
                               rtol=0., atol=1e-6)


@pytest.mark.parametrize("width", [1e-9, 1e-6, 1e-3, 1., 100.])
def test_mixed_magnetization_normal_b_and_tangential_h(width):
    mu0 = 4e-7 * np.pi
    boxes = [radia.MagnetBox([side * width / 2, 0., 0.], [width] * 3,
                            (np.array(m) / mu0).tolist())
             for side, m in ((-1, [.8, .3, .2]), (1, [-.48, .2, .3]))]
    obj = radia.Compound(boxes)
    offsets = np.r_[0., np.geomspace(1e-15, 1e-3, 13)]
    plus = [[width * offset, .11 * width, .19 * width] for offset in offsets]
    minus = [[-x, y, z] for x, y, z in plus]
    for component, indices in (("b", [0]), ("h", [1, 2])):
        values = np.asarray(radia.Field(obj, component, plus + minus))
        difference = (values[:len(plus)] - values[len(plus):])[:, indices]
        if component == "h":
            difference *= mu0
        # The two probes approach one trace linearly with their separation.
        assert np.all(np.abs(difference) <= (8 * offsets + 2e-13)[:, None])

@pytest.mark.parametrize("equal_diagonals", [False, True])
@pytest.mark.parametrize("width", [1e-6, .01, 10.])
def test_warped_face_representation_is_rigid_motion_invariant(equal_diagonals, width):
    """Guards: the warped-face surface is independent of its global axes."""
    mu0 = 4e-7 * np.pi
    magnetization = np.array([.31, -.22, .79]) / mu0
    vertices = np.array([
        [-1., -1., -1.], [1., -1., -1.], [1., 1., -1.], [-1., 1., -1.],
        [-1., -1., 1.], [1., -1., 1.], [1., 1., 1.125], [-1., 1., 1.],
    ])
    vertices[7, 2] = .875 if equal_diagonals else 1.
    points = np.array([[.12, -.07, .18], [.21, -.16, 1.02], [.16, -.27, 1.8]])
    body = radia.Hexahedron((width*vertices).tolist(), magnetization.tolist())
    top = vertices[4:]
    if equal_diagonals:
        triangles = [[top[i], top[(i+1) % 4], top.mean(axis=0)] for i in range(4)]
    else:
        triangles = [top[[1, 2, 3]], top[[1, 3, 0]]]
    for indices in ([0, 1, 2, 3], [0, 1, 5, 4], [1, 2, 6, 5],
                    [2, 3, 7, 6], [3, 0, 4, 7]):
        face = vertices[indices]
        triangles.extend([face[[0, 1, 2]], face[[0, 2, 3]]])
    reference = radia.Compound([
        radia.Tetrahedron((width*np.vstack([vertices.mean(axis=0), triangle])).tolist(),
                          magnetization.tolist())
        for triangle in triangles
    ])
    rng = np.random.default_rng(187)
    for key, factor in (("b", 1.), ("h", mu0), ("m", mu0)):
        expected = factor*np.asarray(radia.Field(reference, key, (width*points).tolist()))
        actual = factor*np.asarray(radia.Field(body, key, (width*points).tolist()))
        np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=0.)
        for _ in range(6):
            rotation, _ = np.linalg.qr(rng.normal(size=(3, 3)))
            shift = rng.uniform(-15, 15, 3)
            rotated = radia.Hexahedron((width*(vertices @ rotation + shift)).tolist(),
                                       (magnetization @ rotation).tolist())
            transformed = (width*(points @ rotation + shift)).tolist()
            result = factor*np.asarray(radia.Field(rotated, key, transformed))
            np.testing.assert_allclose(result @ rotation.T, expected, atol=2e-12, rtol=0.)


def test_polygonal_extrusion_occupancy_and_normal_flux():
    """Guards: a polygonal extrusion has the same trace rule as its neighbours."""
    from radia import _radia_pybind as native

    mu0 = 4e-7 * np.pi
    m = np.array([.31, -.22, .79])
    half_width = 2.**-7
    angles = np.arange(8)*np.pi/4
    polygon = (half_width*np.column_stack([np.cos(angles), np.sin(angles)])).tolist()
    radia.SetLengthRandomization(False)
    try:
        body = native._analytic_extrusion(0., 2*half_width, polygon, "x", (m/mu0).tolist())
    finally:
        radia.SetLengthRandomization(True)
    points = [[half_width*(1+offset), .001, .002]
              for offset in (-1e-9, -1e-14, 0., 1e-14, 1e-9)]
    expected = np.array([1., 1., .5, 0., 0.])[:, None]*m
    b = np.asarray(radia.Field(body, "b", points))
    h = mu0*np.asarray(radia.Field(body, "h", points))
    np.testing.assert_allclose(mu0*np.asarray(radia.Field(body, "m", points)),
                               expected, atol=2e-13, rtol=0.)
    np.testing.assert_allclose(b-h, expected, atol=2e-13, rtol=0.)
    np.testing.assert_allclose(b[:, 0], b[2, 0], atol=5e-9, rtol=0.)


@pytest.mark.parametrize("width", [2.**-10, 1., 2.**10])
@pytest.mark.parametrize("cycle", range(4))
def test_hexahedron_occupancy_near_face_diagonals(width, cycle):
    """Guards: solid angle retains its side limit next to an internal diagonal."""
    mu0 = 4e-7*np.pi
    base = np.array([[0., 0., 0.], [1., 0., 0.],
                     [1., 1., 0.], [0., 1., 0.]])
    base = np.roll(base, cycle, axis=0)
    vertices = width*np.vstack([base, base + [0., 0., 1.]])
    body = radia.Hexahedron(vertices.tolist(), [1./mu0, 0., 0.])
    magnitudes = np.array([1e-18, 1e-16, 1e-12, 1e-9, 1e-6, 1e-3])
    offsets = np.r_[-magnitudes, 0., magnitudes]
    occupancies = np.r_[np.zeros(len(magnitudes)), .5, np.ones(len(magnitudes))]
    for x, y in ((.375, .375), (.375, .625), (.375, .25)):
        points = (width*np.column_stack([np.full(len(offsets), x),
                                         np.full(len(offsets), y), offsets])).tolist()
        expected = occupancies[:, None]*np.array([1., 0., 0.])
        b = np.asarray(radia.Field(body, "b", points))
        h = mu0*np.asarray(radia.Field(body, "h", points))
        np.testing.assert_allclose(mu0*np.asarray(radia.Field(body, "m", points)),
                                   expected, atol=2e-13, rtol=0.)
        np.testing.assert_allclose(b-h, expected, atol=2e-13, rtol=0.)

@pytest.mark.parametrize("width", [2.**-10, 1., 2.**10])
@pytest.mark.parametrize("kind", ["mixed", "tetrahedron", "pyramid"])
def test_inclined_partition_has_one_trace(width, kind):
    """Guards: unlike triangulations of the same inclined plane agree on side."""
    mu0 = 4e-7*np.pi
    m = [1./mu0, 0., 0.]
    rng = np.random.default_rng(184)
    pairs = [(np.array([2016, 924, -3712]), np.array([1428, -1560, -104])),
             (np.array([3174,3507,-3236]),np.array([1294,1130,1095]))]
    for _ in range(4):
        pairs.append((np.r_[4096,rng.integers(-1024,1025,2)],
                      np.r_[rng.integers(-1024,1025),4096,rng.integers(-1024,1025)]))
    distances = np.r_[np.nextafter(0., 1.), 1e-300, 1e-61, 1e-59, 1e-20,
                      np.geomspace(1e-18, 1e-3, 16)]
    offsets = np.r_[0., distances, -distances]
    points = (width*np.column_stack([np.zeros(len(offsets)),
                                      np.zeros(len(offsets)),offsets])).tolist()
    for u, v in pairs:
        a,b,c,d = width*np.array([-u-v,u-v,u+v,v-u])/4096.
        quad = np.array([a,b,c,d])
        step = np.array([0.,0.,width])
        reference = radia.Hexahedron(np.vstack([quad-step,quad+step]).tolist(),m)
        if kind == "mixed":
            cells = [radia.Hexahedron(np.vstack([quad, quad + step]).tolist(), m)]
            for triangle in (np.array([b, c, d]), np.array([b, d, a])):
                cells.append(radia.Prism(np.vstack([triangle - step, triangle]).tolist(), m))
        else:
            cells = []
            for side in (-1, 1):
                outer = quad + side * step
                apex = quad.mean(axis=0) + side * step / 2
                faces = [quad, outer]
                for i in range(4):
                    j = (i + 1) % 4
                    faces.append(np.array([quad[i], quad[j], outer[j], outer[i]]))
                for face in faces:
                    if kind == "pyramid":
                        cells.append(radia.Pyramid(np.vstack([face, apex]).tolist(), m))
                    else:
                        # Pick opposite diagonals on the two halves.
                        face = np.roll(face, int(side > 0), axis=0)
                        for indices in ([0, 1, 2], [0, 2, 3]):
                            vertices = np.vstack([apex, face[indices]])
                            if np.linalg.det(vertices[1:] - apex) < 0:
                                vertices[[2, 3]] = vertices[[3, 2]]
                            cells.append(radia.Tetrahedron(vertices.tolist(), m))
        group = radia.Compound(cells)
        np.testing.assert_allclose(mu0*np.asarray(radia.Field(group,"m",points)),
                                   np.broadcast_to([1.,0.,0.],(len(points),3)),
                                   atol=2e-13,rtol=0.)
        np.testing.assert_allclose(radia.Field(group,"b",points),
                                   radia.Field(reference,"b",points),atol=2e-12,rtol=0.)
