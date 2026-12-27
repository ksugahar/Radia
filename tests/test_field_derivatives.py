"""Derivatives of the field from the differentiated kernel (iron) and from sphere samples (other sources).

Guards: the derivative tensors, every host family and image of the kernel route, the sum over iron and other sources, and
the refusal of points in iron and of spheres that reach a source. Assumes: the closed-form cuboid field differentiated in
60 digits, independent of Radia.
"""
import numpy as np
import pytest

import radia as rad

_SIZE, _REMANENCE, _POINT = [0.04, 0.03, 0.02], 1.2, (0.011, 0.007, 0.030)
_DIRECTION = np.array([1.0, 2.0, 2.0])/3.0
# d^k B/ds^k in T/m^k along _DIRECTION at _POINT, k = 0..7 (mpmath, 60 digits).
_CUBOID = (
    (0.03167980276391188, 0.025681723648541484, 0.08410522568842191),
    (-1.23215276972572, 0.4434339262020626, -6.162649348509459),
    (-15.820984630116843, -246.2183135366452, 397.8336847309861),
    (13308.604954037368, 35644.23915702345, -6769.142836378848),
    (-1802903.167121525, -2228919.722571244, -3933301.4805736425),
    (11071459.46452793, -395343522.74432296, 631772660.185885),
    (54253246276.33772, 118373624531.8082, 59846349161.87057),
    (-11478320600703.857, 10298333841464.572, -48157261165217.78),
)


def _magnet():
    return rad.MagnetBox([0, 0, 0], _SIZE, [0, 0, _REMANENCE/(4e-7*np.pi)])


def test_derivatives_match_the_differentiated_cuboid_field():
    result = rad.FieldDerivatives(_magnet(), "b", [_POINT], 4, radius=0.008, degree=12)
    for k, exact in enumerate(_CUBOID[:5]):
        actual = result["derivatives"][k][0]
        assert actual.shape == (3,)*(k + 1)
        for _ in range(k):
            actual = actual @ _DIRECTION
        assert np.linalg.norm(actual - exact) <= 1e-5*np.linalg.norm(exact), (k, actual, exact)


def test_local_frames_rotate_components_and_axes():
    c, s = np.cos(0.7), np.sin(0.7)
    frame = np.array([[c, s, 0], [0, 0, 1], [s, -c, 0]])  # horizontal, vertical, tangent
    points = [_POINT, _POINT]
    world = rad.FieldDerivatives(_magnet(), "b", points, 2, radius=0.006, degree=12)["derivatives"]
    local = rad.FieldDerivatives(_magnet(), "b", points, 2, radius=0.006, degree=12,
                                 frames=[np.eye(3), frame])["derivatives"]
    exact = np.einsum("ia,jb,kc,abc", frame, frame, frame, world[2][1])
    assert np.linalg.norm(local[2][1] - exact) <= 1e-8*np.linalg.norm(exact), (local[2][1], exact)
    assert np.linalg.norm(local[2][0] - world[2][0]) <= 1e-12*np.linalg.norm(exact)
    with pytest.raises(ValueError, match="right-handed"):
        rad.FieldDerivatives(_magnet(), "b", points, 2, radius=0.006, frames=[np.eye(3), -frame])


def _uniform_body(shape, order=1, low=(-1, -1, -1), images=()):
    """Charges of the cuboid, or of its part above `low` with images, magnetized along z."""
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh
    from radia.vim._vim import build_charge_gram

    def place(x, y, z):
        if shape == "warped-hex":  # the outer faces stay plane
            x, y, z = x + .3*x*(1 - x)*(y - .4), y + .3*y*(1 - y)*z, z + .3*z*(1 - z)*(x - .3)
        return tuple(.5*size*(a + (1 - a)*u) for size, a, u in zip(_SIZE, low, (x, y, z)))

    mesh = MakeStructured3DMesh(hexes=shape.endswith("hex"), prism=shape == "prism", nx=2, ny=2, nz=2, mapping=place)
    space = ng.HDiv(mesh, order=order, discontinuous=False)
    magnetization = ng.GridFunction(space)
    magnetization.Set(ng.CF((0, 0, _REMANENCE/(4e-7*np.pi))))
    masks, signs, angles = zip(*images) if images else ((), (), ())
    _, gram, _ = build_charge_gram(space, _build_hmatrix=False, image_masks=list(masks), image_signs=list(signs),
                                   image_rot_angle=list(angles))
    return {"gfM": magnetization, "order": order, "_charge_gram": gram, "_m_coefficients": magnetization.vec.FV().NumPy()}


# The charges are given, not solved, so the warning about the accuracy of a solved magnetization does not apply.
@pytest.mark.filterwarnings("ignore:.*BDM1 HEX elements without a common node:RuntimeWarning")
@pytest.mark.parametrize("shape, order, low, images", [
    ("tet", 1, (-1, -1, -1), ()),
    ("tet", 2, (-1, -1, -1), ()),
    ("straight-hex", 1, (-1, -1, -1), ()),
    ("warped-hex", 1, (-1, -1, -1), ()),
    ("prism", 1, (-1, -1, -1), ()),
    ("tet", 1, (0, -1, 0), ((1, 1., 0.), (4, -1., 0.), (5, -1., 0.))),
    ("warped-hex", 1, (0, -1, -1), ((0, 1., np.pi),)),
])
def test_kernel_derivatives_of_a_uniform_body_match_the_cuboid(shape, order, low, images):
    import ngsolve as ng
    with ng.TaskManager():
        result = rad.FieldDerivatives(_uniform_body(shape, order, low, images), "b", [_POINT], 7)
    assert result["radius"] is None and np.all(result["residual"] == 0)
    for k, exact in enumerate(_CUBOID):
        actual = result["derivatives"][k][0]
        assert actual.shape == (3,)*(k + 1)
        for _ in range(k):
            actual = actual @ _DIRECTION
        assert np.linalg.norm(actual - exact) <= 1e-6*np.linalg.norm(exact), (k, actual, exact)


@pytest.mark.parametrize("shape, order", [("tet", 2), ("warped-hex", 1), ("prism", 1)])
def test_kernel_derivatives_of_varying_charges_match_differences_of_the_lower_order(shape, order):
    import ngsolve as ng
    points, step = np.array([[0.004, 0.003, 0.0125], [0.0225, 0.006, 0.002]]), 2e-5
    with ng.TaskManager():
        body = _uniform_body(shape, order)
        body["gfM"].Set(ng.CF((3e5*ng.sin(150*ng.x), 3e9*ng.x*ng.y, 1e6 + 3e7*ng.z)))  # with volume charge
        shifted = [rad.FieldDerivatives(body, "h", points + [s*step, 0, 0], 4)["derivatives"] for s in (-2, -1, 0, 1, 2)]
        frame = np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]])
        local = rad.FieldDerivatives(body, "h", points, 3, frames=[frame, np.eye(3)])["derivatives"][3]
        field = np.asarray(rad.Field(body, "h", points))
        native = np.asarray(body["_field_evaluator"].field_gradient(points)).reshape(-1, 3, 3)/(4*np.pi)
    assert np.linalg.norm(shifted[2][1] - native) <= 1e-6*np.linalg.norm(native)
    assert np.linalg.norm(shifted[2][0] - field) <= 1e-7*np.linalg.norm(field), (shifted[2][0], field)
    for k in range(4):
        a, b, _, c, d = (tensors[k] for tensors in shifted)
        exact, actual = (8*(c - b) - (d - a))/(12*step), shifted[2][k + 1][..., 0]
        assert np.linalg.norm(actual - exact) <= 1e-5*np.linalg.norm(exact), (k, actual, exact)
    world = shifted[2][3]
    turned = np.einsum("ia,jb,kc,ld,abcd", frame, frame, frame, frame, world[0])
    # Another order takes another acceptance ratio of the expansion.
    assert np.linalg.norm(local[0] - turned) <= 1e-5*np.linalg.norm(turned)
    assert np.linalg.norm(local[1] - world[1]) <= 1e-5*np.linalg.norm(world[1])


def test_solved_iron_and_coil_add_up_and_match_samples_of_both():
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh
    mesh = MakeStructured3DMesh(hexes=True, nx=2, ny=2, nz=2, mapping=lambda x, y, z: (.02*x, .02*y, .02*z))
    points = np.array([[0.01, 0.012, 0.035], [0.012, 0.008, 0.038]])
    with ng.TaskManager():
        coil = rad.RacetrackCoil([.01, .01, .01], [.03, .04], [.04, .05], .02, 4, "man", "z", 1e7)
        model = rad.SoftIron(mesh, mu_r=100.)
        model.Solve(coil)
        with pytest.raises(ValueError, match="radius is required"):
            rad.FieldDerivatives(model, "b", points, 2)
        kernel = rad.FieldDerivatives(model, "b", points, 3, radius=.007, degree=14)["derivatives"]
        sphere = rad.FieldDerivatives(model, "b", points, 3, radius=.007, degree=14, iron="sphere")["derivatives"]
        coil_only = rad.FieldDerivatives(coil, "b", points, 3, radius=.007, degree=14)["derivatives"]
    for k, (actual, expected, part) in enumerate(zip(kernel, sphere, coil_only)):
        assert np.linalg.norm(actual - expected) <= 1e-4*np.linalg.norm(expected), (k, actual, expected)
        assert np.linalg.norm(actual - part) >= 1e-2*np.linalg.norm(actual)


def test_points_in_or_on_iron_and_unavailable_orders_are_refused():
    import ngsolve as ng
    with ng.TaskManager():
        for shape in ("tet", "warped-hex"):
            body = _uniform_body(shape)
            for z in (0.003, 0.01):
                with pytest.raises(RuntimeError, match="must lie in the air"):
                    rad.FieldDerivatives(body, "h", [[0.003, 0.002, z]], 2)
        with pytest.raises(ValueError, match="through order 7"):
            rad.FieldDerivatives(body, "h", [_POINT], 8)


def test_uncertainty_bounds_the_error_of_small_spheres():
    """Guards: the error estimate of sampled derivatives, which grows as 1/radius**k. Assumes: the closed-form field."""
    previous = None
    for radius in (.0005, .001, .002):
        result = rad.FieldDerivatives(_magnet(), "b", [_POINT], 7, radius=radius)
        estimate = np.array([value[0] for value in result["uncertainty"]])
        for k, exact in enumerate(_CUBOID):
            actual = result["derivatives"][k][0]
            for _ in range(k):
                actual = actual @ _DIRECTION
            error = np.linalg.norm(actual - exact)
            # A direction couples at most 3**k components, each with the estimated deviation.
            assert error <= 10*3**(k/2)*estimate[k] + 1e-9*np.linalg.norm(exact), (radius, k, error, estimate[k])
            if radius == .0005 and k >= 4:   # only rounding is left here, so the estimate must not exceed it by much
                assert estimate[k] <= 100*error, (k, error, estimate[k])
        assert previous is None or estimate[6] < previous, (radius, estimate[6], previous)
        previous = estimate[6]


def test_sphere_that_reaches_the_source_is_refused():
    with pytest.raises(ValueError, match="not source-free"):
        rad.FieldDerivatives(_magnet(), "b", [[0, 0, 0.02]], 2, radius=0.015)


def _dipole_taylor(vertices, target, magnetization, degree):
    """Taylor coefficients of the potential of a magnetized TET from its dipole integral, on a cell bisected towards the target."""
    x, w = np.polynomial.legendre.leggauss(14)
    u, v, s = (a.ravel() for a in np.meshgrid(*[.5*(x + 1)]*3, indexing="ij"))
    weight = np.einsum("i,j,k->ijk", w/2, w/2, w/2).ravel()*(1 - u)**2*(1 - v)
    barycentric = np.stack([u, (1 - u)*v, (1 - u)*(1 - v)*s], 1)

    def bisect(cell):
        length, i, j = max((np.linalg.norm(cell[i] - cell[j]), i, j) for i in range(4) for j in range(i))
        if length < .6*np.linalg.norm(cell.mean(0) - target):
            return [cell]
        first, second = cell.copy(), cell.copy()
        first[i] = second[j] = .5*(cell[i] + cell[j])
        return bisect(first) + bisect(second)

    total = np.zeros((degree + 1)**2)
    for cell in bisect(np.array(vertices, float)):
        edges = cell[1:] - cell[0]
        points = cell[0] + barycentric @ edges
        moment = magnetization(points)*(weight*abs(np.linalg.det(edges)))[:, None]
        r = target - points
        square = (r*r).sum(1)
        kernel = {(0, 0, 0): square**-.5}  # Taylor coefficients of 1/|r + h|
        for n in range(1, degree + 2):
            for index in ((a, b, n - a - b) for a in range(n + 1) for b in range(n + 1 - a)):
                lower = lambda k, by: tuple(e - by*(i == k) for i, e in enumerate(index))
                one = sum(r[:, k]*kernel[lower(k, 1)] for k in range(3) if index[k] > 0)
                two = sum(kernel[lower(k, 2)] for k in range(3) if index[k] > 1)
                kernel[index] = (-(2*n - 1)*one - (n - 1)*two)/(n*square)
        for n in range(1, degree + 1):
            for z in (0, 1):
                for a in range(n - z + 1):
                    index = (a, n - z - a, z)
                    total[n*n + z*(n + 1) + a] -= sum(
                        (index[k] + 1)*(moment[:, k]*kernel[tuple(e + (i == k) for i, e in enumerate(index))]).sum() for k in range(3))
    return total


@pytest.mark.parametrize("vertices", [[[0, 0, 0], [1, 0, 0], [.5, .87, 0], [.5, .29, .8]], [[0, 0, 0], [1, .1, 0], [1.1, 1, .01], [0, .9, .02]]],
                         ids=["regular", "sliver"])
def test_one_tetrahedron_matches_its_dipole_integral(vertices):
    """Linear volume and quadratic surface charge, near an edge line, a face, and on both sides of the change of rule at six radii."""
    import ngsolve as ng
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    from radia.vim._field_batch import _materialize_field_evaluator
    from radia.vim._vim import build_charge_gram

    size, v = .02, np.array(vertices, float)
    mesh = Mesh(3)
    ids = [mesh.Add(MeshPoint(Pnt(*(size*p)))) for p in v]
    face = mesh.Add(FaceDescriptor(surfnr=1, domin=1, bc=1))
    mesh.SetMaterial(1, "iron")
    mesh.Add(Element3D(1, ids))
    for f in ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2)):
        mesh.Add(Element2D(face, [ids[i] for i in f]))
    space = ng.HDiv(ng.Mesh(mesh), order=2, discontinuous=False)
    x, y, z = ng.x/size, ng.y/size, ng.z/size
    field = ng.GridFunction(space)
    field.Set(ng.CF((1 + x*x - y, .3 + y*z + x, .7 - z*z + .5*x*y)), bonus_intorder=4)
    _, gram, _ = build_charge_gram(space, _build_hmatrix=False)
    evaluator = _materialize_field_evaluator({"gfM": field, "order": 2, "_charge_gram": gram, "_m_coefficients": field.vec.FV().NumPy()})

    def magnetization(points):
        a, b, c = points.T/size
        return np.stack([1 + a*a - b, .3 + b*c + a, .7 - c*c + .5*a*b], 1)

    centre = v.mean(0)
    radius = np.linalg.norm(v - centre, axis=1).max()
    edge = (v[1] - v[0])/np.linalg.norm(v[1] - v[0])
    normal = np.cross(v[1] - v[0], v[2] - v[0])
    normal /= np.linalg.norm(normal)
    direction = np.array([.36, .48, .8])
    for target in (v[1] + .1*edge + 1e-6*normal, v[:3].mean(0) - .1*normal, centre + 5*radius*direction, centre + 7*radius*direction):
        actual = np.asarray(evaluator.potential_taylor([size*target], 8, "direct"))[0]
        exact = _dipole_taylor(size*v, size*target, magnetization, 8)
        for n in range(1, 9):
            part = slice(n*n, (n + 1)**2)
            assert np.linalg.norm(actual[part] - exact[part]) <= 1e-6*np.linalg.norm(exact[part]), (target, n, actual[part], exact[part])


def test_a_radius_lost_in_the_rounding_of_the_coordinates_raises():
    """Guards: a sphere whose sample points round to other places is refused, not projected as if they were exact.
    Assumes: a point about 0.03 m from the origin, where doubles are about 3e-18 m apart."""
    fine = rad.FieldDerivatives(_magnet(), "b", [_POINT], 1, radius=1e-3)["derivatives"][0]
    near = rad.FieldDerivatives(_magnet(), "b", [_POINT], 1, radius=1e-9)["derivatives"][0]
    assert np.linalg.norm(near - fine) <= 1e-9*np.linalg.norm(fine), (near, fine)
    for radius in (1e-12, 1e-17):
        with pytest.raises(ValueError, match="too small for the coordinates"):
            rad.FieldDerivatives(_magnet(), "b", [_POINT], 1, radius=radius)
    with pytest.raises(ValueError, match="too small for the coordinates"):
        rad.FieldDerivatives(rad.MagnetBox([0, 0, -0.04], _SIZE, [0, 0, 1e6]), "b", [[0, 0, 0]], 1, radius=1e-320)


def test_no_points_give_empty_derivatives():
    """Guards: an empty batch keeps the tensor shapes."""
    result = rad.FieldDerivatives(_magnet(), "b", np.empty((0, 3)), 1, radius=0.001)["derivatives"]
    assert [tensor.shape for tensor in result] == [(0, 3), (0, 3, 3)]
