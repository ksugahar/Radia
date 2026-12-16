"""Guards: mixed near/far routing and direct agreement on a small affine witness."""

import os

import numpy as np
import pytest


native = pytest.mark.skipif(os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1",
                            reason="requires the compiled Radia field evaluator")

_TETRAHEDRON = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
_PROBES = np.array([[.3, .3, -.2], [4.5, 2.7, 1.9], [4.8, 3., 1.7]])


@native
def test_affine_field_multipole_orders_match_direct():
    from radia._radia_pybind import _HDivFieldEvaluator

    volume = np.array([np.r_[_TETRAHEDRON.ravel(), 1., .3, -.2, .5]])
    evaluator = _HDivFieldEvaluator.from_tet(volume, np.empty((0, 22)), [], [])
    probes = _PROBES
    direct = evaluator.field(probes, "direct")
    field = evaluator.field(probes, "multipole")
    assert evaluator.field_pair_counts(probes) == {
        "field_rule": "multipole", "far_pairs": 2, "exact_pairs": 1,
    }
    assert evaluator.field_pair_counts(probes, "direct")["exact_pairs"] == 3
    np.testing.assert_array_equal(field[0], direct[0])
    np.testing.assert_array_less(
        np.linalg.norm(field-direct, axis=1)/np.linalg.norm(direct, axis=1), 1e-6)
    assert np.linalg.norm(field-direct)/np.linalg.norm(direct) <= 1e-7


@native
def test_cloud_uses_exact_pairs_under_multipole_rule():
    from radia._radia_pybind import _HDivFieldEvaluator

    cloud = _HDivFieldEvaluator.from_cloud(_TETRAHEDRON, np.array([1., .3, -.2, .5]), [], [])
    np.testing.assert_array_equal(cloud.field(_PROBES, "multipole"), cloud.field(_PROBES, "direct"))
    assert cloud.field_pair_counts(_PROBES) == {
        "field_rule": "multipole", "far_pairs": 0, "exact_pairs": 12,
    }


_TRIANGLE = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
_TARGET = np.array([.25, .25, 0.])
_SLOPE = np.array([.4, -.3, 0.])
_QUADRATIC = np.diag([.2, -.1, 0.])


def _triangle_field(points):
    from radia._radia_pybind import _HDivFieldEvaluator

    surface = np.array([np.r_[_TRIANGLE.ravel(), 1., _SLOPE, _QUADRATIC.ravel()]])
    evaluator = _HDivFieldEvaluator.from_tet(np.empty((0, 16)), surface)
    return evaluator.field(points, "direct")


def _triangle_principal_value():
    # Split the triangle into three fans around the target. Integrate the
    # polynomial along each ray outside a common circular exclusion. The
    # radius-dependent logarithm cancels over the full circle. Integrate
    # the remaining fan coordinate numerically.
    nodes, weights = np.polynomial.legendre.leggauss(48)
    t = (nodes + 1.) / 2.
    result = np.zeros(3)
    sigma = 1. + _SLOPE @ _TARGET + _TARGET @ _QUADRATIC @ _TARGET
    gradient = _SLOPE + 2. * _QUADRATIC @ _TARGET
    for a, b in zip(_TRIANGLE - _TARGET, np.roll(_TRIANGLE, -1, axis=0) - _TARGET):
        ray = a + t[:, None] * (b - a)
        length = np.linalg.norm(ray, axis=1)
        radial = (sigma * np.log(length) + ray @ gradient
                  + .5 * np.einsum("ni,ij,nj->n", ray, _QUADRATIC, ray))
        jacobian = np.linalg.norm(np.cross(a, b))
        result -= jacobian * ((weights * radial / (2. * length**3)) @ ray)
    return result


def _two_tet_field(points):
    import ngsolve as ng
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    from radia.vim._field_batch import field_from_solution
    from radia.vim._vim import build_charge_gram

    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "body")
    boundary = mesh.Add(FaceDescriptor(surfnr=1, domin=1, bc=1))
    vertices = [mesh.Add(MeshPoint(Pnt(*point))) for point in
                [*_TRIANGLE, (0., 0., 1.), (0., 0., -1.)]]
    for tet in [(0, 1, 2, 3), (0, 2, 1, 4)]:
        mesh.Add(Element3D(1, [vertices[i] for i in tet]))
    for face in [(0, 1, 3), (1, 2, 3), (2, 0, 3),
                 (0, 2, 4), (2, 1, 4), (1, 0, 4)]:
        mesh.Add(Element2D(boundary, [vertices[i] for i in face]))
    with ng.TaskManager():
        space = ng.HDiv(ng.Mesh(mesh), order=1, discontinuous=True)
        magnetization = ng.GridFunction(space)
        magnetization.Set(ng.CoefficientFunction((.3, -.7, 1.)))
        _, gram, _ = build_charge_gram(space, internal_interfaces=True)
        result = {"gfM": magnetization, "order": 1, "_charge_gram": gram,
                  "_m_coefficients": magnetization.vec.FV().NumPy()}
        return field_from_solution(result, points, algorithm="direct")


def _face_probes():
    offset = np.array([0., 0., 1.e-6])
    return np.array([_TARGET, _TARGET + offset, _TARGET - offset])


def test_quadratic_triangle_charge_on_face_matches_principal_value():
    """Guards: the coplanar field matches quadrature and the two-sided average.

    Assumes: a strictly interior target on an affine quadratic charge panel.
    """
    near_offset = np.array([0., 0., .5e-6])
    probes = np.vstack((_face_probes(), _TARGET + near_offset, _TARGET - near_offset))
    on_face, above, below, near_above, near_below = _triangle_field(probes)
    expected = _triangle_principal_value()
    np.testing.assert_allclose(on_face, expected, rtol=0, atol=5.e-12)
    # Remove the leading O(|h|) term in the two-sided average.
    averaged_limit = near_above + near_below - (above + below) / 2.
    np.testing.assert_allclose(on_face, averaged_limit, rtol=0, atol=1.e-10)
    sigma = 1. + _SLOPE @ _TARGET + _TARGET @ _QUADRATIC @ _TARGET
    np.testing.assert_allclose(above[2] - below[2], 4. * np.pi * sigma,
                               rtol=1.e-5, atol=0)


def test_two_tet_field_is_continuous_at_uncharged_shared_face():
    """Guards: a zero interior charge cannot poison the direct field sum.

    Assumes: two affine tetrahedra with matching normal magnetization.
    """
    on_face, above, below = _two_tet_field(_face_probes())
    # The same constant M on both sides means B/mu0 = H + M has the same
    # continuity as H. At a finite offset the smooth field changes by O(h).
    np.testing.assert_allclose(on_face, (above + below) / 2., rtol=0, atol=1.e-10)
    np.testing.assert_allclose(on_face, above, rtol=0, atol=3.e-6)
    np.testing.assert_allclose(on_face, below, rtol=0, atol=3.e-6)
