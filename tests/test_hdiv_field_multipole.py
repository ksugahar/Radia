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


def _triangle_source(vertices, constant, slope, quadratic):
    return np.r_[vertices.ravel(), constant, slope, quadratic.ravel()]


def _triangle_evaluator(sources):
    from radia._radia_pybind import _HDivFieldEvaluator

    return _HDivFieldEvaluator.from_tet(np.empty((0, 16)), np.array(sources))


def _triangle_principal_value(triangle, target, slope, quadratic):
    # Split the triangle into three fans around the target. Integrate the
    # polynomial along each ray outside a common circular exclusion. The
    # radius-dependent logarithm cancels over the full circle. Integrate
    # the remaining fan coordinate numerically.
    nodes, weights = np.polynomial.legendre.leggauss(48)
    t = (nodes + 1.) / 2.
    result = np.zeros(3)
    sigma = 1. + slope @ target + target @ quadratic @ target
    gradient = slope + 2. * quadratic @ target
    for a, b in zip(triangle - target, np.roll(triangle, -1, axis=0) - target):
        ray = a + t[:, None] * (b - a)
        length = np.linalg.norm(ray, axis=1)
        radial = (sigma * np.log(length) + ray @ gradient
                  + .5 * np.einsum("ni,ij,nj->n", ray, quadratic, ray))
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


@pytest.mark.parametrize("offset_plane", [False, True])
def test_quadratic_triangle_charge_on_face_matches_principal_value(offset_plane):
    """Guards: the coplanar field matches quadrature and the two-sided average.

    Assumes: a strictly interior target on an affine quadratic charge panel.
    """
    if offset_plane:
        triangle = _TRIANGLE[:, [0, 2, 1]] + [0., .3, 0.]
        target = np.array([.25, .3, .25])
        slope = np.array([.4, -.3, .6])
        quadratic = np.array([[.2, .13, -.07], [.13, -.1, .21], [-.07, .21, .31]])
        normal = np.array([0., 1., 0.])
    else:
        triangle, target, slope, quadratic = _TRIANGLE, _TARGET, _SLOPE, _QUADRATIC
        normal = np.array([0., 0., 1.])
    evaluator = _triangle_evaluator([_triangle_source(triangle, 1., slope, quadratic)])
    offset = normal * 1.e-6
    probes = np.array([target, target + offset, target - offset,
                       target + offset / 2., target - offset / 2.])
    on_face, above, below, near_above, near_below = evaluator.field(probes, "direct")
    expected = _triangle_principal_value(triangle, target, slope, quadratic)
    np.testing.assert_allclose(on_face, expected, rtol=0, atol=5.e-12)
    # Remove the leading O(|h|) term in the two-sided average.
    averaged_limit = near_above + near_below - (above + below) / 2.
    np.testing.assert_allclose(on_face, averaged_limit, rtol=0, atol=1.e-10)
    sigma = 1. + slope @ target + target @ quadratic @ target
    np.testing.assert_allclose((above - below) @ normal, 4. * np.pi * sigma,
                               rtol=1.e-5, atol=0)


def test_coplanar_charged_face_gradient_raises():
    """Guards: an undefined on-face gradient identifies its source and target.

    Assumes: nonzero charge at a strictly interior coplanar target.
    """
    evaluator = _triangle_evaluator([_triangle_source(_TRIANGLE, 1., _SLOPE, _QUADRATIC)])
    diagnostic = r"field_gradient: .*TRI source 0 at target \(0.25, 0.25, 0\)"
    with pytest.raises(RuntimeError, match=diagnostic):
        evaluator.field_gradient(_TARGET[None, :])


def _shared_edge_evaluator(neighbor_tip, neighbor_constant):
    neighbor = np.array([_TRIANGLE[1], _TRIANGLE[0], neighbor_tip])
    return _triangle_evaluator([
        _triangle_source(_TRIANGLE, 1., _SLOPE, _QUADRATIC),
        _triangle_source(neighbor, neighbor_constant, _SLOPE + [0., .7, 0.], _QUADRATIC),
    ])


def test_coplanar_continuous_charge_cancels_shared_edge():
    """Guards: an interior planar seam has the same field as its two-sided limit.

    Assumes: both quadratic charge traces agree along the shared edge.
    """
    evaluator = _shared_edge_evaluator([0., -1., 0.], 1.)
    target = np.array([.25, 0., 0.])
    on_edge = evaluator.field(target[None], "direct")[0]
    neighbor = np.array([_TRIANGLE[1], _TRIANGLE[0], [0., -1., 0.]])
    # In the two-fan sum the radial logarithms cancel over the full circle.
    quadrature = (
        _triangle_principal_value(_TRIANGLE, target, _SLOPE, _QUADRATIC)
        + _triangle_principal_value(neighbor, target, _SLOPE + [0., .7, 0.], _QUADRATIC)
    )
    np.testing.assert_allclose(on_edge, quadrature, rtol=0, atol=5.e-12)

    # Extrapolate from resolvable heights. At tiny offsets cancellation
    # between the two logarithmically growing panel terms loses precision.
    offsets = 2.**(-np.arange(5))[:, None] * [0., 0., .01]
    above, below = np.split(evaluator.field(
        np.vstack((target + offsets, target - offsets)), "direct"), 2)
    average = (above + below) / 2.
    for power in range(1, len(offsets)):
        ratio = 2**power
        average = (ratio*average[1:] - average[:-1]) / (ratio - 1.)
    np.testing.assert_allclose(on_edge, average[0], rtol=0, atol=1.e-10)


@pytest.mark.parametrize(("tip", "charge", "target"), [
    ([0., -1., 1.], 1., [.25, 0., 0.]),
    ([0., -1., 0.], 1.5, [.25, 0., 0.]),
    ([0., -1., 0.], 1., [0., 0., 0.]),
], ids=["fold", "charge-jump", "vertex"])
@pytest.mark.parametrize("threads", [1, 4])
def test_non_cancelling_charged_boundary_raises(tip, charge, target, threads):
    """Guards: folded seams, charge jumps and exposed vertices fail loudly.

    Assumes: nonzero charge on the target boundary.
    """
    import ngsolve as ng
    previous_threads = ng.GetNumThreads()
    try:
        ng.SetNumThreads(threads)
        evaluator = _shared_edge_evaluator(tip, charge)
        with pytest.raises(RuntimeError, match=r"undefined charged edge or vertex field for TRI source 0 at target"):
            evaluator.field(np.array([target]), "direct")
    finally:
        ng.SetNumThreads(previous_threads)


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


@native
def test_tilted_continuous_charge_cancels_shared_edge():
    """Guards: both panels take the finite-part limit on a tilted planar seam."""
    rotation = np.array([
        [-.6304697859807122, .75522373287209, -.17929016222922312],
        [.15265814816096263, -.10582764179459093, -.9825965601569453],
        [-.7610540971346916, -.646867547136925, -.04856992583438357],
    ])
    neighbor = np.array([[1., 0., 0.], [0., 0., 0.], [0., -1., 0.]])
    neighbor_slope = _SLOPE + [0., .7, 0.]
    target = np.array([.25, 0., 0.])
    quadratic = rotation.T @ _QUADRATIC @ rotation
    evaluator = _triangle_evaluator([
        _triangle_source(_TRIANGLE @ rotation, 1., _SLOPE @ rotation, quadratic),
        _triangle_source(neighbor @ rotation, 1., neighbor_slope @ rotation, quadratic),
    ])
    expected = (
        _triangle_principal_value(_TRIANGLE, target, _SLOPE, _QUADRATIC)
        + _triangle_principal_value(neighbor, target, neighbor_slope, _QUADRATIC)
    ) @ rotation
    actual = evaluator.field((target @ rotation)[None], "direct")[0]
    np.testing.assert_allclose(actual, expected, rtol=0, atol=5.e-12)


@native
def test_tilted_charged_face_touching_at_vertex_raises():
    """Guards: a rounded plane height cannot bypass the charged vertex check."""
    target = np.array([-.3964192512878424, .9129207611868112, -.09709511317507093])
    triangle = np.array([[4., 5., 4.], [5., 4., 4.], target])
    evaluator = _triangle_evaluator([_triangle_source(
        triangle, 1., np.zeros(3), np.zeros((3, 3)))])
    with pytest.raises(RuntimeError, match=r"undefined charged edge or vertex field for TRI source 0 at target"):
        evaluator.field(target[None], "direct")


@native
@pytest.mark.parametrize("target", [[0., 0., 0.], [.25, 0., 0.]], ids=["vertex", "edge"])
def test_broken_hdiv_roundoff_charge_at_interior_boundary(target):
    """Guards: roundoff in matching broken HDiv traces preserves a regular field."""
    from itertools import product
    import ngsolve as ng
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    from radia.vim._field_batch import field_from_solution
    from radia.vim._vim import build_charge_gram
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "body")
    boundary = mesh.Add(FaceDescriptor(surfnr=1, domin=1, bc=1))
    xyz = np.vstack((np.zeros(3), np.eye(3), -np.eye(3)))
    vertices = [mesh.Add(MeshPoint(Pnt(*point))) for point in xyz]
    for signs in product((0, 3), repeat=3):
        i, j, k = [axis + sign for axis, sign in zip((1, 2, 3), signs)]
        if sum(signs) % 2:
            j, k = k, j
        mesh.Add(Element3D(1, [vertices[n] for n in (0, i, j, k)]))
        mesh.Add(Element2D(boundary, [vertices[n] for n in (i, j, k)]))
    with ng.TaskManager():
        space = ng.HDiv(ng.Mesh(mesh), order=1, discontinuous=True)
        magnetization = ng.GridFunction(space)
        magnetization.Set(ng.CF((.3, -.7, 1.)))
        _, gram, _ = build_charge_gram(
            space, internal_interfaces=True, _build_hmatrix=False)
        result = {"gfM": magnetization, "order": 1, "_charge_gram": gram,
                  "_m_coefficients": magnetization.vec.FV().NumPy()}
        targets = np.array([target])
        offset = np.array([1., 2., 3.]) * 1.e-6
        above = field_from_solution(result, targets + offset, algorithm="direct")
        below = field_from_solution(result, targets - offset, algorithm="direct")
        actual = field_from_solution(result, targets, algorithm="direct")
    np.testing.assert_allclose(actual, (above + below) / 2., rtol=0, atol=1.e-10)


@native
@pytest.mark.parametrize("entry", ["rows", "values"])
def test_tet_shape_field_derivative_raises_at_charged_face(entry):
    """Guards: both shape derivative entry points identify undefined TRI terms."""
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.vim._vim import _charge_basis, build_charge_gram

    space = ng.HDiv(MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1), order=1)
    magnetization = ng.GridFunction(space)
    with ng.TaskManager():
        magnetization.Set(ng.CF((0., 0., 1.)))
        basis = _charge_basis(space, 4)
        _, gram, _ = build_charge_gram(space, _build_hmatrix=False)
        target = np.array([[.2, .3, 0.]])
        translation = [0., 0., 1.]
        cells = np.broadcast_to(translation, (1, *np.shape(basis["vV"]))).copy()
        faces = np.broadcast_to(translation, (1, *np.shape(basis["bV"]))).copy()
        state = magnetization.vec.FV().NumPy()
        diagnostic = r"non-finite directional field for TRI source [0-9]+ at target"
        with pytest.raises(RuntimeError, match=diagnostic):
            if entry == "rows":
                gram.configured_field_functional_rows_directional_derivative(
                    target, np.ones((1, 1, 3)), cells, faces)
            else:
                gram.configured_field_values_shape_derivative(
                    target, state, np.zeros_like(state)[None], cells, faces)


@native
@pytest.mark.parametrize("shape", ["straight-hex", "warped-hex", "prism", "tet"])
def test_field_and_gradient_tree_match_direct_with_few_exact_hosts(shape):
    """Guards: moments of every host family, their shift to clusters and the tree walk.

    Assumes: the direct sum of the same charges. A probe in the air leaves few hosts to integrate exactly.
    """
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.vim._field_batch import field_from_solution
    from radia.vim._vim import build_charge_gram

    def warp(x, y, z):
        return x*(1 + .1*y*z), y*(1 + .08*x), z*(1 + .06*x*y)

    mesh = MakeStructured3DMesh(hexes=shape.endswith("hex"), prism=shape == "prism", nx=4, ny=4, nz=4,
                                mapping=warp if shape in ("warped-hex", "prism") else None)
    rng = np.random.default_rng(5)
    plane, depth = rng.uniform(.05, .95, (12, 2)), rng.uniform(0., 1., 12)
    near = np.c_[plane, 1.2 + .1*depth]
    distant = np.c_[plane, 3. + depth]
    with ng.TaskManager():
        space = ng.HDiv(mesh, order=1, discontinuous=False)
        magnetization = ng.GridFunction(space)
        magnetization.Set(ng.CF((ng.y*ng.z, ng.sin(ng.x), 1 + ng.z*ng.x)))
        _, gram, _ = build_charge_gram(space, _build_hmatrix=False)
        result = {"gfM": magnetization, "order": 1, "_charge_gram": gram,
                  "_m_coefficients": magnetization.vec.FV().NumPy()}
        for probes, most in ((near, .2), (distant, 0.)):
            direct = field_from_solution(result, probes, "direct")
            field = field_from_solution(result, probes, "multipole")
            error = np.linalg.norm(field - direct, axis=1)/np.linalg.norm(direct, axis=1)
            assert error.max() <= 1e-7, error
            evaluator = result["_field_evaluator"]
            exact = np.asarray(evaluator.field_gradient(probes, "direct")).reshape(-1, 9)
            gradient = np.asarray(evaluator.field_gradient(probes)).reshape(-1, 9)
            error = np.linalg.norm(gradient - exact, axis=1)/np.linalg.norm(exact, axis=1)
            assert not np.array_equal(gradient, exact)
            assert error.max() <= 2e-7, error
            pairs = evaluator.field_pair_counts(probes)
            share = pairs["exact_pairs"]/(pairs["exact_pairs"] + pairs["far_pairs"])
            assert share <= most, pairs
        for unknown in ("tree", "auto", "octree"):
            with pytest.raises((ValueError, RuntimeError), match="algorithm"):
                evaluator.field_gradient(near, unknown)
