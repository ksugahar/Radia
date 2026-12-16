"""Check classic FP64 fields against 40-digit rectangle surface potentials.

The magnetic surface potential is differentiated with respect to the observer.
The current volume integral is reduced to a difference of surface potentials by
the divergence theorem, then crossed with the current density.
"""

from itertools import product

import numpy as np
import pytest

import radia


VERTICES = np.array([
    [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
    [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
])
MAGNET = [2e5, -4e5, 8.5e5]
CURRENT = [3e6, -2e6, 5e6]


def rectangle_potential(mp, height, u_bounds, v_bounds):
    """Integrate 1/r over the rectangle with a corner primitive."""
    h = abs(height)
    total = mp.mpf(0)
    for i, j in product(range(2), repeat=2):
        u, v = u_bounds[i], v_bounds[j]
        radius = mp.sqrt(h*h + u*u + v*v)
        corner = u*mp.asinh(v/mp.sqrt(h*h + u*u)) + v*mp.asinh(u/mp.sqrt(h*h + v*v))
        if h:
            corner -= h*mp.atan(u*v/(h*radius))
        total += (-1)**(i+j)*corner
    return total


def oracle(mp, half_lengths, source, point, magnetic):
    half = tuple(map(mp.mpf, map(float, half_lengths)))
    point = tuple(map(mp.mpf, map(float, point)))
    source = tuple(map(mp.mpf, source))

    def faces(position):
        values = []
        for axis in range(3):
            i, j = (axis + 1) % 3, (axis + 2) % 3
            u = (-half[i]-position[i], half[i]-position[i])
            v = (-half[j]-position[j], half[j]-position[j])
            lo = rectangle_potential(mp, -half[axis]-position[axis], u, v)
            hi = rectangle_potential(mp, half[axis]-position[axis], u, v)
            values.append(hi-lo)
        return values

    if magnetic:
        def potential(*position):
            return mp.fdot(source, faces(position))

        field = [
            -mp.diff(potential, point, tuple(int(i == j) for j in range(3)))
            for i in range(3)
        ]
    else:
        f = faces(point)
        field = [source[(i+1)%3]*f[(i+2)%3] - source[(i+2)%3]*f[(i+1)%3]
                 for i in range(3)]
    return [float(x/(4*mp.pi)) for x in field]


def observations(half):
    near = []
    for gap in (1e-4, 1e-3, .01, .1, 1.):
        near.extend(half * np.array([[1+gap, 1+2*gap, -.23],
                                     [1+gap, 1+2*gap, 1+3*gap],
                                     [-1-gap, 1+gap, .31]]))
    direction = np.array([[.3,.5,.8], [-.81,.51,.29], [1.,.008,-.003]])
    direction /= np.linalg.norm(direction, axis=1)[:, None]
    # Include observers along an extended corner line to stress the current log.
    corner_line = [half + np.array([3*distance*half[0], 1e-4*half[1], 2e-4*half[2]])
                   for distance in (1, 10, 100)]
    far = np.vstack([distance*np.linalg.norm(half)*direction for distance in (3, 10, 100, 1000)]
                    + [corner_line])
    return np.array(near), far


@pytest.fixture
def exact_geometry():
    radia.SetLengthRandomization(False)
    try:
        yield
    finally:
        radia.SetLengthRandomization(True)


@pytest.mark.parametrize("case, dims, magnetic, limits", [
    ("cube magnet", [.01, .01, .01], True, (2e-12, 2e-8)),
    ("thin magnet", [.02, .02, .002], True, (2e-12, 2e-8)),
    ("rotated thin magnet", [.02, .02, .002], True, (2e-12, 2e-8)),
    ("prism pair", [.01, .01, .01], True, (2e-12, 2e-8)),
    ("current cube", [.01, .01, .01], False, (2e-12, 2e-6)),
    ("current bar", [.02, .002, .002], False, (2e-12, 1e-5)),
])
def test_classic_field_oracle(case, dims, magnetic, limits, exact_geometry):
    mp = pytest.importorskip("mpmath")
    half = .5*np.array(dims)
    source = MAGNET if magnetic else CURRENT
    rotation = np.eye(3)
    if case == "rotated thin magnet":
        rotation = np.array([[.6, -.8, 0.], [.8, .6, 0.], [0., 0., 1.]])
    if case == "prism pair":
        vertices = VERTICES*half
        prisms = ([0, 1, 2, 4, 5, 6], [0, 2, 3, 4, 6, 7])
        obj = radia.Compound([radia.Prism(vertices[index].tolist(), source) for index in prisms])
    elif magnetic:
        obj = radia.Hexahedron((VERTICES*half @ rotation.T).tolist(),
                              (rotation @ source).tolist())
    else:
        obj = radia.BoxCurrent([0, 0, 0], dims, source)
    failures = []
    for region, points, limit in zip(("near", "far"), observations(half), limits):
        with mp.workdps(40):
            expected = np.array([oracle(mp, half, source, p, magnetic) for p in points])
        expected = expected @ rotation.T
        actual = np.asarray(radia.Field(obj, "H", points @ rotation.T))
        error = np.linalg.norm(actual-expected, axis=1)/np.linalg.norm(expected, axis=1)
        worst = np.argmax(error)
        print(f"{case} {region}: {error[worst]:.8e} at {points[worst]}")
        if error[worst] > limit:
            failures.append((case, region, points[worst], actual[worst],
                             expected[worst], error[worst], limit))
    assert not failures, failures
