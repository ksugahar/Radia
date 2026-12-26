"""Field of mixed meshes and field gradient of HEX, QUAD and pyramid hosts, inside and outside the iron.

Guards: the host types of a mixed mesh (every host was once read as a HEX), the gradient against differences of the field, its
trace, mirror images on the symmetry plane, rotated images, targets beside a face, and the refusal where no gradient exists.
Assumes: the reference integral of -div M and M.n by NGSolve is independent of the evaluator; its rule resolves targets one
element away.
"""

import numpy as np
import pytest

pytest.importorskip("ngsolve")

import ngsolve as ng  # noqa: E402
from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt  # noqa: E402
from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

import radia  # noqa: E402
from radia.vim._field_batch import _materialize_field_evaluator, field_from_solution  # noqa: E402

_H = (3e4, 1e4, 1e5)


def _mixed():
    """One HEX, a pyramid on its top and a TET beside the pyramid."""
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "iron")
    mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    mesh.SetBCName(0, "skin")
    p = [mesh.Add(MeshPoint(Pnt(*x))) for x in (
        (0, 0, 0), (1, 0, 0), (1, 1.1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1.1, 1), (0, 1, 1), (.5, .5, 1.6), (1.4, .5, 1.5))]
    for cell in (range(8), (4, 5, 6, 7, 8), (5, 6, 8, 9)):
        mesh.Add(Element3D(1, [p[i] for i in cell]))
    for face in ((0, 3, 2, 1), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7),
                 (4, 5, 8), (6, 7, 8), (7, 4, 8), (5, 9, 8), (6, 8, 9), (5, 6, 9)):
        mesh.Add(Element2D(1, [p[i] for i in face]))
    return ng.Mesh(mesh)


def _box(warp, cells=(2, 2, 1), low=0.0, high=1.0):
    def place(x, y, z):
        x, z = low + (high - low) * x, 0.6 * z
        return x * (1 + warp * y), y + warp * x * x * z, z * (1 + warp * y)
    return MakeStructured3DMesh(hexes=True, nx=cells[0], ny=cells[1], nz=cells[2], mapping=place)


def _solve(mesh, order, **options):
    with ng.TaskManager():
        return radia.Solve(mesh, order=order, mu_r=50.0, H_ext=ng.CF(options.pop("source", _H)), tol=1e-11, **options)


def _gradient(result, points):
    with ng.TaskManager():
        return np.asarray(_materialize_field_evaluator(result).field_gradient(np.atleast_2d(points))) / (4 * np.pi)


def _differences(result, points, step=2e-3):
    """Sixth-order central differences of the field."""
    weights = {1: 45 / 60, 2: -9 / 60, 3: 1 / 60}
    points = np.atleast_2d(points)
    out = np.zeros((len(points), 3, 3))
    for axis in range(3):
        for k, w in weights.items():
            for side in (-1, 1):
                moved = points.copy()
                moved[:, axis] += side * k * step
                out[:, :, axis] += side * w / step * np.asarray(field_from_solution(result, moved, algorithm="direct"))
    return out


def _relative(value, reference):
    axes = tuple(range(1, np.ndim(reference)))
    return np.sqrt(np.sum((value - reference) ** 2, axis=axes) / np.sum(np.square(reference), axis=axes))


@pytest.mark.parametrize("order", [1, 2])
def test_the_field_of_a_mixed_mesh_is_that_of_its_charges(order):
    mesh = _mixed()
    result = _solve(mesh, order)
    m = result["gfM"]
    normal = ng.BoundaryFromVolumeCF(m) * ng.specialcf.normal(3)
    probes = np.array([[3.0, 0.4, 0.7], [0.5, 0.5, 4.0], [-1.0, 0.1, 2.0]])
    reference = []
    for q in probes:
        r = ng.CF((q[0] - ng.x, q[1] - ng.y, q[2] - ng.z))
        kernel = r / (r * r) ** 1.5 / (4 * np.pi)
        with ng.TaskManager():
            reference.append([ng.Integrate(-ng.div(m) * kernel[k], mesh, order=14)
                              + ng.Integrate(normal * kernel[k], mesh, ng.BND, order=14) for k in range(3)])
    for algorithm in ("direct", "multipole", "tree"):
        error = _relative(np.asarray(field_from_solution(result, probes, algorithm=algorithm)), np.array(reference))
        assert error.max() < 1e-7, (algorithm, error)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("name", ["affine", "warped", "mixed"])
def test_the_gradient_is_the_derivative_of_the_field(name, order):
    mesh = _mixed() if name == "mixed" else _box(0.0 if name == "affine" else 0.15)
    result = _solve(mesh, order)
    probes = {"mixed": [[0.31, 0.42, 0.52], [0.5, 0.45, 1.2], [0.96, 0.5, 1.4], [1.6, 0.4, 0.3], [0.3, 0.4, -0.05]]}.get(
        name, [[0.23, 0.31, 0.2], [0.8, 0.75, 0.33], [1.3, 0.4, 0.2], [0.31, 0.42, 0.75], [0.5, -0.05, 0.3]])
    value = _gradient(result, probes)
    error = _relative(value, _differences(result, probes))
    assert error.max() < 1e-6, error
    inside = 3 if name == "mixed" else 2
    density = np.zeros(len(probes))
    density[:inside] = [-np.ravel(ng.div(result["gfM"])(mesh(*p)))[0] for p in probes[:inside]]
    trace = np.abs(np.trace(value, axis1=1, axis2=2) - density) / np.linalg.norm(value, axis=(1, 2))
    assert trace.max() < 1e-6, trace


@pytest.mark.parametrize("order", [1, 2])
def test_the_gradient_keeps_its_side_beside_a_face(order):
    """A target beside a face once took the gradient of the face itself.  Nearer than about 1e-9 the terms of the face cancel
    beyond double precision: the evaluator may refuse there, but never return another value."""
    result = _solve(_box(0.15), order)
    face = np.array([1.0 * (1 + 0.15 * 0.31), 0.31 + 0.15 * 0.2, 0.2 * (1 + 0.15 * 0.31)])
    sides = []
    for side in (-1.0, 1.0):
        far = _gradient(result, face + [side * 1e-7, 0, 0])
        assert _relative(_gradient(result, face + [side * 1e-9, 0, 0]), far).max() < 1e-5
        for distance in (1e-11, 1e-13):
            try:
                near = _gradient(result, face + [side * distance, 0, 0])
            except RuntimeError as error:
                assert "no gradient at target" in str(error)
            else:
                assert _relative(near, far).max() < 1e-5, (side, distance, near, far)
        sides.append(far[0])
    assert np.linalg.norm(sides[0] - sides[1]) > 1e-2 * np.linalg.norm(sides[0])


@pytest.mark.parametrize("name,points", [
    ("affine", [[1.0, 0.3, 0.2], [1.0, 1.0, 0.2], [1.0, 1.0, 0.6], [0.5, 0.31, 0.2]]),
    # outer face of the TET, TET-pyramid face, HEX-pyramid face
    ("mixed", [[2.9 / 3, 1.0 / 3, 4.1 / 3], [2.5 / 3, 1.6 / 3, 3.6 / 3], [0.4, 0.5, 1.0]])])
def test_no_gradient_on_the_surface_or_where_the_density_jumps(name, points):
    """The closed form of a TET once returned the mean of both sides on its face."""
    result = _solve(_mixed() if name == "mixed" else _box(0.0), 2)
    for point in points:
        with pytest.raises(RuntimeError, match="no gradient at target"):
            _gradient(result, point)


@pytest.mark.parametrize("order", [1, 2])
def test_a_tet_mesh_gives_no_gradient_on_its_surface_or_where_the_density_jumps(order):
    """The closed form once returned the mean of both sides at a target within roundoff of a face."""
    from netgen.csg import CSGeometry, Pnt, Sphere
    geometry = CSGeometry()
    geometry.Add(Sphere(Pnt(0, 0, 0), 1))
    with ng.TaskManager():
        mesh = ng.Mesh(geometry.GenerateMesh(maxh=0.9))
    result = _solve(mesh, order)
    vertex = np.array([v.point for v in mesh.vertices])
    outer = [np.array([0.31, 0.29, 0.4]) @ vertex[[v.nr for v in e.vertices]] for e in mesh.Elements(ng.BND)][:12]
    boundary = {frozenset(v.nr for v in e.vertices) for e in mesh.Elements(ng.BND)}
    inner = [np.array([0.31, 0.29, 0.4]) @ vertex[[v.nr for v in f.vertices]] for f in mesh.faces
             if frozenset(v.nr for v in f.vertices) not in boundary][:12]
    for point in outer:
        with pytest.raises(RuntimeError):
            _gradient(result, point)
        assert np.isfinite(_gradient(result, [0.999 * point, 1.001 * point])).all()
    for point in inner:
        # The two sides, or no value: never a mean of different gradients.
        try:
            value = _gradient(result, point)
        except RuntimeError:
            continue
        beside = _gradient(result, point + 1e-7 * np.vstack((np.eye(3), -np.eye(3))))
        assert _relative(np.broadcast_to(value, beside.shape), beside).max() < 1e-4


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("image,source", [("+x", (0.0, 3e4, 1e5)), ("-x", (1e5, 0.0, 0.0))])
def test_the_gradient_with_a_mirror_plane_is_that_of_the_whole_body(image, source, order):
    whole = _solve(_box(0.0, cells=(2, 2, 1), low=-1.0), order, source=source, gram_eps=1e-11)
    half = _solve(_box(0.0, cells=(1, 2, 1)), order, source=source, image=image, gram_eps=1e-11)
    probes = [[0.4, 0.3, 0.2], [0.7, 0.4, 0.9], [-0.3, 0.6, -0.4], [0.0, 0.3, 0.9]]
    error = _relative(_gradient(half, probes), _gradient(whole, probes))
    assert error.max() < 1e-6, error


@pytest.mark.parametrize("order", [1, 2])
def test_rotated_images_are_the_rotated_copies(order):
    """The field and gradient of one sector of three against the sum over turned copies of that sector without images."""
    sector = _solve(_box(0.2, low=1.0, high=2.0), order, source=(0.0, 0.0, 1e5), image_cyclic=3)
    alone = radia.MagnetizationSource(sector["gfM"].space.mesh, sector["gfM"], order=order)
    probes = np.array([[1.3, 0.4, 0.2], [0.2, 0.1, 0.4], [-0.9, 0.8, 0.5], [2.5, 0.3, 0.9]])
    field, gradient = 0.0, 0.0
    for angle in 2 * np.pi / 3 * np.arange(3):
        turn = np.array([[np.cos(angle), -np.sin(angle), 0], [np.sin(angle), np.cos(angle), 0], [0, 0, 1]])
        field = field + np.asarray(radia.Field(alone, "h", probes @ turn, algorithm="direct")) @ turn.T
        gradient = gradient + turn @ np.asarray(alone._field_evaluator.field_gradient(probes @ turn)) @ turn.T / (4 * np.pi)
    actual = np.asarray(radia.Field(sector, "h", probes, algorithm="direct"))
    assert _relative(actual, field).max() < 1e-6, _relative(actual, field)
    error = _relative(_gradient(sector, probes), gradient)
    assert error.max() < 1e-6, error
