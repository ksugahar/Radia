"""Field of meshes of prisms only.

Guards: the charge density of prisms and their two kinds of faces, and the bisection of a prism towards a near target.  A fixed
quadrature once returned values wrong by tens of percent near and inside the iron, without an error.
Assumes: NGSolve's integral of -div M and M.n resolves targets half an edge away; the field of a pure HEX mesh is right.
"""

import numpy as np
import pytest

pytest.importorskip("ngsolve")

import ngsolve as ng  # noqa: E402
from netgen.meshing import Element2D, Element3D, FaceDescriptor, MeshPoint, Pnt  # noqa: E402
from netgen.meshing import Mesh as NetgenMesh  # noqa: E402
from netgen.occ import Cylinder, IdentificationType, OCCGeometry, Z  # noqa: E402
from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

import radia  # noqa: E402
from radia.vim._coupled import CoupledBody, solve_coupled  # noqa: E402
from radia.vim._vim import build_charge_gram  # noqa: E402

_SHAPES = {
    "tall": lambda x, y, z: (.1 * x, .1 * y, z),
    "thin": lambda x, y, z: (x, y, .05 * z),
    "slanted": lambda x, y, z: (x + .7 * z, y + .4 * z, z),
    "twisted": lambda x, y, z: (x - .5 * y * z, y + .5 * x * z, z),
}


def _given(order):
    linear = ng.CF((1e5 * (1 + ng.x), 2e5 * ng.y, 3e5 - 1e5 * ng.z))
    return linear if order == 1 else linear + 1e5 * ng.CF((ng.x * ng.z, 0, ng.y * ng.y + ng.z * ng.z))


def _mesh(prism, n=1, mapping=None):
    return MakeStructured3DMesh(hexes=not prism, prism=prism, nx=n, ny=n, nz=n, mapping=mapping)


def _relative(value, reference):
    return np.linalg.norm(np.asarray(value) - reference, axis=1) / np.linalg.norm(reference, axis=1)


def _charge_field(mesh, m, points, order):
    """Integral of the charges -div M and M.n by NGSolve."""
    normal = m * ng.specialcf.normal(3)
    out = []
    for q in points:
        r = ng.CF((q[0] - ng.x, q[1] - ng.y, q[2] - ng.z))
        kernel = r / (r * r) ** 1.5 / (4 * np.pi)
        out.append(np.array(ng.Integrate(normal * kernel, mesh, ng.BND, order=order))
                   - np.array(ng.Integrate(ng.div(m) * kernel, mesh, order=order)))
    return np.array(out)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("shape", [*_SHAPES, "curved"])
def test_outside_the_iron_the_field_is_that_of_the_charges(shape, order):
    options = {}
    if shape == "curved":
        cylinder = Cylinder((0, 0, 0), Z, r=1, h=1.0)
        cylinder.faces.Min(Z).Identify(cylinder.faces.Max(Z), "layer", IdentificationType.CLOSESURFACES)
        mesh = ng.Mesh(OCCGeometry(cylinder).GenerateMesh(maxh=1.5))
        mesh.Curve(2)
        assert {len(e.vertices) for e in mesh.Elements(ng.VOL)} == {6}
        options["curve_order"] = 2
        points = np.array([[1.5, .3, .4], [.2, .1, 1.5], [-.9, -1.1, .7], [3.0, 1.0, 2.0]])
    else:
        mesh = _mesh(True, mapping=_SHAPES[shape])
        size = np.ptp([v.point for v in mesh.vertices], axis=0)
        low = np.min([v.point for v in mesh.vertices], axis=0)
        points = low + size * [[.4, .3, 1], [1, .6, .5], [.5, 0, .3], [1, 1, 1]] + .5 * np.array([[0, 0, 1], [1, 0, 0], [0, -1, 0], [4, 4, 4]])
    with ng.TaskManager():
        source = radia.MagnetizationSource(mesh, _given(order), order=order, **options)
        reference = _charge_field(mesh, source.magnetization, points, 40)
        assert _relative(_charge_field(mesh, source.magnetization, points, 30), reference).max() < 1e-8
        for algorithm in ("direct", "multipole"):
            error = _relative(radia.Field(source, "h", points, algorithm=algorithm), reference)
            assert error.max() < 1e-7, (algorithm, error)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("algorithm", ["direct", "multipole", "tree"])
def test_near_and_inside_the_iron_the_cells_do_not_matter(algorithm, order):
    """The same magnetization on the same box, cut into HEX cells or prisms."""
    points = np.array([[1.02, .4, .3], [1.001, .4, .3], [.3, .6, 1.00001], [.4, .3, .6], [.31, .42, .2], [.45, .4, .85], [.9, .45, .4],
                       [.21, .29, .11], [.3, .2, .5], [.4, .4, .3]])
    with ng.TaskManager():
        reference, value = [np.asarray(radia.Field(radia.MagnetizationSource(_mesh(prism, 2), _given(order), order=order), "h", points,
                                                   algorithm=algorithm if prism else "direct")) for prism in (False, True)]
    error = _relative(value, reference)
    assert error.max() < 1e-6, error


@pytest.mark.parametrize("gap", [1e-12, 1e-10, 1e-8, 1e-6, 1e-4])
def test_the_middle_of_a_face_is_right_at_any_distance(gap):
    # By symmetry the rules of a whole face agree at its middle although they miss the jump of the field.
    probes = [[1 + gap, .5, .5], [-gap, .5, .5], [.5, .5, 1 + gap], [1 - gap, .5, .5]]
    fields = []
    with ng.TaskManager():
        for prism in (False, True):
            mesh = MakeStructured3DMesh(hexes=not prism, prism=prism, nx=1, ny=1, nz=1)
            source = radia.MagnetizationSource(mesh, ng.CF((1e5, 2e4, 3e4)), order=1)
            values = np.full((len(probes), 3), np.nan)
            for value, probe in zip(values, probes):
                try:
                    value[:] = radia.Field(source, "h", [probe], algorithm="direct")[0]
                except RuntimeError as error:   # roundoff hides a gap below about 1e-9
                    assert prism and gap < 1e-9 and "surface of a source host" in str(error), (gap, probe, error)
            fields.append(values)
    computed = np.isfinite(fields[1][:, 0])
    error = _relative(fields[1][computed], fields[0][computed])
    assert np.all(error < (1e-6 if gap < 1e-9 else 1e-7)), error   # a gap of 1e-10 keeps six digits of the coordinates


@pytest.mark.parametrize("prism", [True, False])
@pytest.mark.parametrize("gap", [1e-3, 1e-5, 1e-6])
@pytest.mark.parametrize("width", [1e-3, 1e-4])
def test_the_inside_of_a_thin_cell_is_computed(width, gap, prism):
    # Closed form for M = (1, 0, 0) in a box: the solid angles of its two charged rectangles.
    shear = 0 if prism else 1e-9   # keeps the HEX off the route of flat boxes
    mesh = MakeStructured3DMesh(hexes=not prism, prism=prism, nx=1, ny=1, nz=1,
                                mapping=lambda x, y, z: (x, width*y, z*(1 + shear*x*y)))
    angle = sum(4*np.arctan(width/4/(d*np.sqrt(width**2/4 + .25 + d*d))) for d in (gap, 1 - gap))
    with ng.TaskManager():
        source = radia.MagnetizationSource(mesh, ng.CF((1, 0, 0)), order=1)
        field = np.asarray(radia.Field(source, "h", [[1 - gap, width/2, .5]], algorithm="direct"))[0]
    assert abs(field[0] + angle/(4*np.pi)) < 1e-7, (field, angle/(4*np.pi))


def test_the_tree_uses_the_moments_of_far_prisms():
    # Two charged faces of radius 0.71, at 14.6 and 15.6: far enough each (ratio below 0.05), too near as a pair of radius 0.87.
    # Integrated leaves would agree with the direct sum to roundoff.
    with ng.TaskManager():
        source = radia.MagnetizationSource(_mesh(True, 1), ng.CF((1e5, 0, 0)), order=1)
        direct, tree = [np.asarray(radia.Field(source, "h", [[15.6, .7, .6]], algorithm=name)) for name in ("direct", "tree")]
    error = _relative(tree, direct)
    assert 1e-9 < error.max() < 1e-4, error


def test_flat_triangles_do_not_stop_the_bisection():
    """Prisms whose triangles are ten times longer than wide: such targets once needed too many boxes and raised."""
    def flat(x, y, z):
        return x, .1 * y, z

    points = np.array([flat(*q) for q in ((.38, .51, .83), (.75, .064, .21), (.48, -1e-6, .73))])
    with ng.TaskManager():
        reference, value = [np.asarray(radia.Field(radia.MagnetizationSource(_mesh(prism, 2, flat), _given(1), order=1), "h", points,
                                                   algorithm="direct")) for prism in (False, True)]
    error = _relative(value, reference)
    assert error.max() < 1e-6, error


def test_a_field_coefficient_is_right_inside_the_iron():
    values = []
    with ng.TaskManager():
        for prism in (False, True):
            mesh = _mesh(prism)
            field = radia.FieldCoefficient(radia.MagnetizationSource(mesh, _given(1), order=1), "h")
            values.append([field(mesh(*q)) for q in ((.3, .2, .4), (.6, .7, .8))])
    error = _relative(values[1], np.array(values[0]))
    assert error.max() < 1e-6, error


@pytest.mark.parametrize("image", ["mirror", "rotation"])
def test_images_of_prisms(image):
    """The box lies in 2 < x < 3; its images are beyond the plane x = 0 or turned about z by quarter turns."""
    if image == "mirror":
        options, near = dict(image_masks=[1], image_signs=[1.0]), [[-2.5, .4, .3], [-1.99, .4, .3]]
    else:
        options = dict(image_masks=[0] * 3, image_signs=[1.0] * 3, image_rot_angle=[k * np.pi / 2 for k in (1, 2, 3)])
        near = [[-.4, 2.5, .3], [-2.5, -.4, .3], [.4, -1.99, .3]]
    points, values = np.array([[0, 0, .3], [2.5, .4, .3], *near]), []
    with ng.TaskManager():
        for prism in (False, True):
            space = ng.HDiv(_mesh(prism, mapping=lambda x, y, z: (x + 2, y, z)), order=1)
            m = ng.GridFunction(space)
            m.Set(ng.CF((1e5 * (ng.x - 1), 2e5 * ng.y, 3e5 - 1e5 * ng.z)))
            _, gram, _ = build_charge_gram(space, _materialize_mass=False, _build_hmatrix=False, **options)
            evaluator = gram.create_field_evaluator(m.vec.FV().NumPy().copy(), 32, .05, 256, 500000000, 1e-5, 16)
            values.append(np.asarray(evaluator.field(points, "direct")))
    error = _relative(values[1], values[0])
    assert error.max() < 1e-6, error


def test_the_gradient_inside_and_outside():
    # The last three targets are near a side of the iron. The affine meshes hold the same magnetization.
    points = np.array([[1.3, .4, .6], [.3, .2, .4], [.62, .71, .83], [.37, .24, .9999], [-1e-4, .3, .2], [.41, .33, 1.001]])
    values, slanted = [], _SHAPES["slanted"]
    with ng.TaskManager():
        for prism in (False, True):
            source = radia.MagnetizationSource(_mesh(prism, 2, slanted), _given(2), order=2)
            values.append(np.asarray(source._field_evaluator.field_gradient(np.array([slanted(*q) for q in points]))))
    size = np.linalg.norm(values[0], axis=(1, 2))
    error = np.linalg.norm(values[1] - values[0], axis=(1, 2)) / size
    assert error.max() < 1e-6, error
    # Differences of the field, which take no gradient integral.
    step = 1e-4
    with ng.TaskManager():
        at = np.array([slanted(*q) for q in points[:3]])
        moved = np.array([[q + sign * step * axis for sign in (1, -1)] for q in at for axis in np.eye(3)]).reshape(-1, 3)
        field = 4 * np.pi * np.asarray(radia.Field(source, "h", moved, algorithm="direct")).reshape(3, 3, 2, 3)
    difference = np.swapaxes(field[:, :, 0] - field[:, :, 1], 1, 2) / (2 * step)
    error = np.linalg.norm(values[1][:3] - difference, axis=(1, 2)) / size[:3]
    assert error.max() < 1e-5, error
    # The field has no curl, and its divergence is -div M in the iron and zero outside.
    assert (np.abs(values[1] - values[1].transpose(0, 2, 1)).max(axis=(1, 2)) < 1e-9 * size).all()
    trace = np.trace(values[1], axis1=1, axis2=2)
    assert (np.abs(trace[[0, 4, 5]]) < 1e-6 * size[[0, 4, 5]]).all(), trace


@pytest.mark.parametrize("prism", [False, True])
@pytest.mark.filterwarnings("ignore:.*may be closer than:RuntimeWarning")
def test_a_face_near_a_mirror_plane_is_not_dropped(prism):
    # A face on the plane carries no field and is left out. This one is 4e-9 off it: the gap between the face and its image is too
    # narrow to resolve so far from the origin, so a target in it is refused; without the face a wrong value came back.
    shift = 2.0**23
    with ng.TaskManager():
        mesh = _mesh(prism, 1, lambda x, y, z: (2.0**-28 + x + .125 * x * y, y, z + shift))
        source = radia.MagnetizationSource(mesh, ng.CF((1e5, 0, 0)), order=1, image="-x")
        with pytest.raises(RuntimeError, match="surface of a source host"):
            radia.Field(source, "h", [[0, .5, .5 + shift]], algorithm="direct")


@pytest.mark.parametrize("prism", [False, True])
def test_vertices_and_edges_on_the_surface_are_refused(prism):
    # The coordinates are not exact here: a target at a vertex lies about one rounding error off the faces.
    mesh = _mesh(prism, 2, lambda x, y, z: (.02 * x, .02 * y - .01 + .002 * x * x, .02 * z - .01 + .05 * x * (z - .5)))
    at = np.array([v.point for v in mesh.vertices])
    ends = [[v.nr for v in edge.vertices] for face in mesh.Elements(ng.BND) for edge in [mesh[e] for e in face.edges]]
    middle = np.unique([(at[a] + at[b]) / 2 for a, b in ends], axis=0)
    inside = np.linalg.norm(at - at.mean(axis=0), axis=1) < 1e-3
    returned = []
    with ng.TaskManager():
        source = radia.MagnetizationSource(mesh, _given(1), order=1)
        for q in np.vstack((at[~inside], middle)):
            for name, call in (("field", lambda: radia.Field(source, "h", [q], algorithm="direct")),
                               ("gradient", lambda: source._field_evaluator.field_gradient(q[None]))):
                try:
                    returned.append((name, q.tolist(), np.linalg.norm(call())))
                except RuntimeError as error:
                    assert "surface of" in str(error), error
    assert not returned


def test_targets_on_the_surface_are_refused():
    with ng.TaskManager():
        source = radia.MagnetizationSource(_mesh(True), _given(1), order=1)
        for on_surface in ([.3, .2, 1.0], [0, .5, .5], [1, .5, .5], [.5, 0, .5], [1, 1, .5]):
            # At the middle of a face the rules agree by symmetry although the field jumps there.
            with pytest.raises(RuntimeError, match="surface of a source host"):
                radia.Field(source, "h", [on_surface], algorithm="direct")
            with pytest.raises(RuntimeError, match="no gradient at target"):
                source._field_evaluator.field_gradient(np.array([on_surface]))


@pytest.mark.parametrize("c, x", [
    ((-.16704115894514276, .6209292701233707, -.5800926258334232, .11823011148170467, -.362758194084197, -.32321010437032405), .71),
    ((0.26006318031371833, 0.2858942829781655, -0.6554501317595776, 0.6371290820735424, -0.09473303102316706, -0.07815952655406995), 1.06)], ids=("orders-6-8", "orders-4-6"))
def test_a_change_that_is_small_by_accident_is_not_convergence(c, x):
    # The charge of the lower face of the box makes two orders of the rule agree at the target although both are wrong.
    # The second cell is warped, so the box takes the rules too.
    vertices = [(a, b, z) for z in (0., 1.) for a, b in ((-.5, -.5), (.5, -.5), (.5, .5), (-.5, .5))]
    vertices += [(9 + a + .2 * a * b * z, b, z) for a, b, z in vertices]
    netgen = NetgenMesh(dim=3)
    points = [netgen.Add(MeshPoint(Pnt(*v))) for v in vertices]
    netgen.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    for cell in (points[:8], points[8:]):
        netgen.Add(Element3D(1, cell))
        for face in ((0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)):
            netgen.Add(Element2D(1, [cell[k] for k in face]))
    mesh = ng.Mesh(netgen)
    charge = c[0] + c[1] * ng.x + c[2] * ng.x ** 2 + c[3] * ng.y ** 2 + c[4] * ng.x * ng.y ** 2 + c[5] * ng.x ** 2 * ng.y ** 2
    m = ng.IfPos(ng.x - 5, 0, 1) * ng.CF((0, 0, -charge))
    target = np.array([[x, 0., -.002]])
    nodes, weights = np.polynomial.legendre.leggauss(96)
    u, v = np.meshgrid(nodes / 2, nodes / 2, indexing="ij")
    density = (c[0] + c[1] * u + c[2] * u * u + c[3] * v * v + c[4] * u * v * v + c[5] * u * u * v * v) * np.outer(weights, weights) / 4
    reference = np.zeros(3)
    for z, sign in ((0., 1.), (1., -1.)):
        r = target[0][:, None, None] - np.stack((u, v, np.full_like(u, z)))
        reference += sign * (density * r / (r * r).sum(axis=0) ** 1.5).sum(axis=(1, 2)) / (4 * np.pi)
    with ng.TaskManager():
        field = np.asarray(radia.Field(radia.MagnetizationSource(mesh, m, order=2), "h", target, algorithm="direct"))
    error = np.linalg.norm(field[0] - reference) / np.linalg.norm(reference)
    assert error < 1e-6, (error, field, reference)


def test_a_coupled_body_sees_the_field_of_the_prisms():
    average = []
    with ng.TaskManager():
        for prism in (False, True):
            beside = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=lambda x, y, z: (1.02 + x, y, z))
            result = solve_coupled([CoupledBody(name="box", mesh=_mesh(prism, 2), mu_r=5.0),
                                    CoupledBody(name="beside", mesh=beside, mu_r=5.0)], H_ext=ng.CF((1e5, 0, 3e4)), tol=1e-6)
            average.append(np.array(ng.Integrate(result["bodies"][1]["gfM"], beside)))
    error = _relative(average[1][None], average[0][None])
    assert error.max() < 1e-3, error   # the two discretizations differ by 2e-4
