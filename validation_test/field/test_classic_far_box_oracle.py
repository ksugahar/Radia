"""Independent 40-digit reference and geometric far-route checks for boxes."""

import numpy as np
import pytest

import radia

from validation_test.field.test_classic_field_oracle import (
    CURRENT, MAGNET, VERTICES, exact_geometry, oracle,
)


TAU = 1e-10
BERNSTEIN_CONSTANT = 128.


def source_scale(source, half, radius, magnetic):
    """Leading-order magnitude with the angular factor excluded."""
    power = 3 if magnetic else 2
    return np.linalg.norm(source)*8*np.prod(half)/(4*np.pi*radius**power)


def equivalent_sources(half, source, point, magnetic):
    """Independent tensor Gauss evaluation using NumPy's nodes and weights."""
    radius = np.linalg.norm(point)
    n = np.ceil(np.log(3*BERNSTEIN_CONSTANT/TAU) /
                (2*np.arcsinh((radius-np.linalg.norm(half))/half))).astype(int)
    rules = [np.polynomial.legendre.leggauss(order) for order in n]
    x, y, z = np.meshgrid(*(rule[0] for rule in rules), indexing="ij")
    w = np.einsum("i,j,k->ijk", *(rule[1] for rule in rules)).ravel()
    r = point - np.column_stack((x.ravel(), y.ravel(), z.ravel()))*half
    r2 = np.einsum("ij,ij->i", r, r)
    if magnetic:
        integrand = 3*(r @ source)[:, None]*r/r2[:, None]-source
    else:
        integrand = np.cross(source, r)
    return (w/r2**1.5) @ integrand * np.prod(half)/(4*np.pi)


@pytest.mark.parametrize("half,magnetic", [
    ([.005,.005,.005], True),
    ([.005,.005,.0005], True),
    ([.005,.005,.005], False),
    ([.005,.0005,.0005], False),
])
def test_fixed_far_box_rule(half, magnetic, exact_geometry):
    mp = pytest.importorskip("mpmath")
    half = np.asarray(half)
    source = MAGNET if magnetic else CURRENT
    if magnetic:
        obj = radia.Hexahedron((VERTICES*half).tolist(), source)
    else:
        obj = radia.BoxCurrent([0.,0.,0.], (2*half).tolist(), source)
    rays = np.array([[.72,.51,.47],[-.89,.29,.35],[.03,.01,-1.],[-.44,-.82,.29]])
    rays /= np.linalg.norm(rays, axis=1)[:, None]
    radius = np.linalg.norm(half)
    if magnetic:
        switch_ratio = 32.
    elif min(half) == max(half):
        # The cube reaches the fixed 36-node budget when its orders become 3.
        switch_ratio = 1. + np.sinh(np.log(3*BERNSTEIN_CONSTANT/TAU)/6.)*max(half)/radius
    else:
        switch_ratio = 20.
    radii = radius*np.array([switch_ratio-.01, switch_ratio+.01, 100., 1000.])
    points = (radii[:, None, None]*rays).reshape(-1, 3)
    exact = radia.ExportFieldSources(obj)
    actual = np.asarray(radia.Field(obj, "H", points))
    np.testing.assert_array_equal(actual.view(np.uint64), exact.Evaluate("H", points).view(np.uint64))
    with mp.workdps(40):
        for i, (point, value) in enumerate(zip(points, actual)):
            radius = np.linalg.norm(point)
            scale = source_scale(source, half, radius, magnetic)
            ref = oracle(mp, half, source, point, magnetic)
            error = np.linalg.norm(value-ref)/scale
            assert error <= TAU, (point, value, ref, error)
            if i >= len(rays):
                quadrature = equivalent_sources(half, source, point, magnetic)
                assert np.linalg.norm(value-quadrature)/scale <= 2e-14, (
                    point, value, quadrature)


def test_far_block_near_its_own_field_null(exact_geometry):
    mp = pytest.importorskip("mpmath")
    half = np.array([.005,.004,.001])
    ray = np.array([.51,.33,.84])
    point = 100*np.linalg.norm(half)*ray/np.linalg.norm(ray)
    with mp.workdps(40):
        # J nearly parallel to the gradient of the volume potential.
        field_columns = np.array([oracle(mp, half, col, point, False) for col in np.eye(3)])
        gradient = np.array([field_columns[1,2],field_columns[2,0],field_columns[0,1]])
        current = gradient/np.linalg.norm(gradient) + np.array([1e-6,0.,0.])
        reference = np.array(oracle(mp, half, current, point, False))
    obj = radia.BoxCurrent([0.,0.,0.], (2*half).tolist(), current.tolist())
    actual = np.asarray(radia.Field(obj, "H", point))
    error = np.linalg.norm(actual-reference)
    scale = source_scale(current, half, np.linalg.norm(point), False)
    assert error <= TAU*scale, (actual, reference, error/scale)
    quadrature = equivalent_sources(half, current, point, False)
    assert np.linalg.norm(actual-quadrature) <= 2e-14*scale, (actual, quadrature)
