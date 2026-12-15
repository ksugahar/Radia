"""Native volume-current sources must agree in direct and NGSolve field paths."""

import os
import sys

import numpy as np
import pytest


sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../src"))

import radia


VERTICES = [
    [0.0, 0.0, 0.0],
    [0.1, 0.0, 0.0],
    [0.0, 0.1, 0.0],
    [0.0, 0.0, 0.1],
]
PROBE = [0.035, 0.025, 0.18]


@pytest.fixture(autouse=True)
def _clear_radia_objects():
    radia._test_reset_registry()
    yield
    radia._test_reset_registry()


def _field_for_current(current_density):
    source = radia.TetrahedronCurrent(VERTICES, current_density)
    return np.asarray(radia.Field(source, "b", PROBE), dtype=float)


def test_tetrahedron_current_is_nonzero_and_linear():
    field = _field_for_current([0.0, 0.0, 1.0e6])
    assert np.all(np.isfinite(field))
    assert np.linalg.norm(field) > 1.0e-8

    radia._test_reset_registry()
    doubled = _field_for_current([0.0, 0.0, 2.0e6])
    np.testing.assert_allclose(doubled, 2.0 * field, rtol=1.0e-11, atol=1.0e-13)


def test_tetrahedron_current_b_matches_curl_of_a():
    source = radia.TetrahedronCurrent(VERTICES, [0.0, 0.0, 1.0e6])
    point = np.asarray(PROBE, dtype=float)
    step = 1.0e-5

    def vector_potential(offset):
        return np.asarray(radia.Field(source, "a", (point + offset).tolist()), dtype=float)

    curl_a = np.asarray(
        [
            (vector_potential([0.0, step, 0.0])[2]
             - vector_potential([0.0, -step, 0.0])[2]) / (2.0 * step),
            -(vector_potential([step, 0.0, 0.0])[2]
              - vector_potential([-step, 0.0, 0.0])[2]) / (2.0 * step),
            0.0,
        ],
        dtype=float,
    )
    direct_b = np.asarray(radia.Field(source, "b", point.tolist()), dtype=float)
    np.testing.assert_allclose(direct_b, curl_a, rtol=1.0e-7, atol=1.0e-11)


def test_tetrahedron_current_b_and_h_use_the_public_si_contract():
    """Current-source internal H must receive mu_0 exactly once for B."""
    source = radia.TetrahedronCurrent(VERTICES, [0.0, 0.0, 1.0e6])
    field_b = np.asarray(radia.Field(source, "b", PROBE), dtype=float)
    field_h = np.asarray(radia.Field(source, "h", PROBE), dtype=float)
    mu_0 = 4.0e-7 * np.pi
    np.testing.assert_allclose(field_b, mu_0 * field_h, rtol=1.0e-11, atol=1.0e-13)


def test_tetrahedron_current_radiafield_matches_direct_field():
    ng = pytest.importorskip("ngsolve")
    from netgen.occ import Box, OCCGeometry, Pnt

    source = radia.TetrahedronCurrent(VERTICES, [0.0, 0.0, 1.0e6])
    with ng.TaskManager():
        mesh = ng.Mesh(
            OCCGeometry(Box(Pnt(-0.1, -0.1, -0.1), Pnt(0.3, 0.3, 0.3))).GenerateMesh(
                maxh=0.2
            )
        )
        coefficient = radia.FieldCoefficient(source, "h")
        from_coefficient = np.asarray(coefficient(mesh(*PROBE)), dtype=float)
    direct = np.asarray(radia.Field(source, "h", PROBE), dtype=float)
    np.testing.assert_allclose(from_coefficient, direct, rtol=1.0e-11, atol=1.0e-9)


def test_tetrahedron_current_at_face_vertex_projection():
    """Guards: the field stays continuous at projections onto face vertices.

    Assumes: the probe lies outside the unit tetrahedron and its prescribed
    uniform current is described by the volume Biot–Savart integral.
    """
    vertices = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    current = [0.0, 100.0, 0.0]
    point = np.array([1.0, 0.0, 2.0])
    source = radia.TetrahedronCurrent(vertices, current)
    actual = np.asarray(radia.Field(source, "h", point.tolist()))

    # Map the unit cube to the tetrahedron and integrate J × r / (4π |r|³).
    nodes, weights = np.polynomial.legendre.leggauss(16)
    nodes, weights = (nodes + 1.0) / 2.0, weights / 2.0
    u, v, w = np.meshgrid(nodes, nodes, nodes, indexing="ij")
    wu, wv, ww = np.meshgrid(weights, weights, weights, indexing="ij")
    source_points = np.stack((u, (1-u)*v, (1-u)*(1-v)*w), axis=-1)
    jacobian = (1-u)**2 * (1-v)
    displacement = point - source_points
    integrand = np.cross(current, displacement) / np.linalg.norm(
        displacement, axis=-1
    )[..., None]**3
    expected = np.einsum("ijk,ijkc->c", wu*wv*ww*jacobian, integrand) / (4*np.pi)
    np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-11)


@pytest.mark.parametrize("current_density", ([1.0, 2.0], [1.0, 2.0, 3.0, 4.0]))
def test_tetrahedron_current_requires_three_components(current_density):
    with pytest.raises(RuntimeError, match="current_density must have 3 elements"):
        radia.TetrahedronCurrent(VERTICES, np.asarray(current_density, dtype=float))
