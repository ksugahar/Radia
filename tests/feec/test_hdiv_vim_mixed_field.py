"""Field of meshes that mix HEX, pyramid and TET cells.

Guards: the charge density of each host type in the field evaluator.  Every host was once read as a HEX, so the field was wrong by
19 % to 7 times without an error, and so were coupled bodies.  Routes without mixed hosts must refuse them.
Assumes: NGSolve's integral of -div M and M.n resolves targets one element away; the field of a pure HEX mesh is right.
"""

import numpy as np
import pytest

pytest.importorskip("ngsolve")

import ngsolve as ng  # noqa: E402
from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt  # noqa: E402

import radia  # noqa: E402
from radia.vim._coupled import CoupledBody, solve_coupled  # noqa: E402
from radia.vim._vim import build_charge_gram  # noqa: E402

_BOTTOM = ((0, 3, 2, 1), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7))


def _mesh(points, cells, faces):
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "iron")
    mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    mesh.SetBCName(0, "skin")
    p = [mesh.Add(MeshPoint(Pnt(*x))) for x in points]
    for cell in cells:
        mesh.Add(Element3D(1, [p[i] for i in cell]))
    for face in faces:
        mesh.Add(Element2D(1, [p[i] for i in face]))
    return ng.Mesh(mesh)


def _skew(with_tet):
    """A HEX with a pyramid on its top, whose triangles are outside, and a TET beside the pyramid."""
    points = [(0, 0, 0), (1, 0, 0), (1, 1.1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1.1, 1), (0, 1, 1), (.5, .5, 1.6)]
    cells, faces = [range(8), (4, 5, 6, 7, 8)], [*_BOTTOM, (4, 5, 8), (6, 7, 8), (7, 4, 8)]
    if with_tet:
        points.append((1.4, .5, 1.5))
        cells.append((5, 6, 8, 9))
        faces += [(5, 9, 8), (6, 8, 9), (5, 6, 9)]
    else:
        faces.append((5, 6, 8))
    return _mesh(points, cells, faces)


def _cuboid(split):
    """[0,1] x [0,1] x [0,2]: two HEX cells, or one HEX, five pyramids and two TETs."""
    points = [(x, y, z) for z in (0, 1, 2) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))]
    sides = ((4, 5, 9, 8), (5, 6, 10, 9), (6, 7, 11, 10), (7, 4, 8, 11))
    if not split:
        return _mesh(points, [range(8), range(4, 12)], [*_BOTTOM, *sides, (8, 9, 10, 11)])
    points.append((.5, .5, 1.5))
    pyramids = [(*face[::-1], 12) for face in sides] + [(4, 5, 6, 7, 12)]
    top = [(8, 9, 10), (8, 10, 11)]
    return _mesh(points, [range(8), *pyramids, *((a, c, b, 12) for a, b, c in top)], [*_BOTTOM, *sides, *top])


def _relative(value, reference):
    return np.linalg.norm(np.asarray(value) - reference, axis=1) / np.linalg.norm(reference, axis=1)


def _charge_field(mesh, m, points):
    """Integral of the charges -div M and M.n by NGSolve."""
    normal = m * ng.specialcf.normal(3)
    out = []
    for q in points:
        r = ng.CF((q[0] - ng.x, q[1] - ng.y, q[2] - ng.z))
        kernel = r / (r * r) ** 1.5 / (4 * np.pi)
        out.append(np.array(ng.Integrate(normal * kernel, mesh, ng.BND, order=16))
                   - np.array(ng.Integrate(ng.div(m) * kernel, mesh, order=16)))
    return np.array(out)


@pytest.mark.parametrize("order", [1, 2])
@pytest.mark.parametrize("with_tet", [False, True])
@pytest.mark.parametrize("source", ["solved", "given"])
def test_the_field_is_that_of_the_charges(source, with_tet, order):
    mesh = _skew(with_tet)
    points = np.array([[3.0, 0.4, 0.7], [0.5, 0.5, 4.0], [-1.0, 0.1, 2.0], [0.4, -1.2, 0.5]])
    with ng.TaskManager():
        if source == "solved":
            result = radia.Solve(mesh, order=order, mu_r=50.0, H_ext=ng.CF((3e4, 1e4, 1e5)), tol=1e-11)
            m = result["gfM"]
        else:
            result = radia.MagnetizationSource(mesh, ng.CF((1e5 * (1 + ng.x), 2e5 * ng.y, 3e5 - 1e5 * ng.z * ng.x)), order=order)
            m = result.magnetization
        reference = _charge_field(mesh, m, points)
        assert ng.Integrate(ng.div(m) ** 2, mesh) > 0.0
        for algorithm in ("direct", "multipole", "tree"):
            error = _relative(radia.Field(result, "h", points, algorithm=algorithm), reference)
            assert error.max() < 1e-7, (algorithm, error)
        coefficient = radia.FieldCoefficient(result, "h")
        air = ng.Mesh(_box_mesh(points[0]))
        error = _relative(np.array([coefficient(air(*points[0]))]), reference[:1])
        assert error.max() < 1e-7, ("coefficient", error)


def _box_mesh(centre):
    from netgen.csg import CSGeometry, OrthoBrick
    geometry = CSGeometry()
    geometry.Add(OrthoBrick(Pnt(*(centre - 0.1)), Pnt(*(centre + 0.1))))
    return geometry.GenerateMesh(maxh=1.0)


@pytest.mark.parametrize("order", [1, 2])
def test_near_and_inside_the_iron_the_cells_do_not_matter(order):
    """The same magnetization on the same cuboid, cut into different cells."""
    points = np.array([[1.02, 0.4, 1.3], [0.3, 0.6, 2.01], [0.4, 0.3, 0.6], [0.31, 0.42, 1.2], [0.45, 0.4, 1.85], [0.9, 0.45, 1.4]])
    given = ng.CF((1e5 * (1 + ng.x), 2e5 * ng.y, 3e5 - 1e5 * ng.z))
    if order == 2:
        given = given + 1e5 * ng.CF((ng.x * ng.z, 0, ng.y * ng.y + ng.z * ng.z))
    with ng.TaskManager():
        values = [np.asarray(radia.Field(radia.MagnetizationSource(_cuboid(split), given, order=order), "h", points, algorithm="direct"))
                  for split in (False, True)]
    error = _relative(values[1], values[0])
    assert error.max() < 1e-6, error


def test_a_coupled_body_sees_the_field_of_the_mixed_body():
    """The iron beside the cuboid is magnetized by the cuboid's field: with the fault its magnetization was wrong."""
    from ngsolve.meshes import MakeStructured3DMesh
    average = []
    with ng.TaskManager():
        for split in (False, True):
            beside = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=2, mapping=lambda x, y, z: (1.6 + x, y, 2 * z))
            result = solve_coupled([CoupledBody(name="cuboid", mesh=_cuboid(split), mu_r=50.0),
                                    CoupledBody(name="beside", mesh=beside, mu_r=50.0)], H_ext=ng.CF((1e5, 0, 3e4)), tol=1e-5)
            average.append(np.array(ng.Integrate(result["bodies"][1]["gfM"], beside)) / 2)
    error = _relative(average[1][None], average[0][None])
    assert error.max() < 1e-3, error


def test_routes_without_mixed_hosts_refuse_them():
    with ng.TaskManager():
        _, gram, _ = build_charge_gram(ng.HDiv(_skew(True), order=1))
        for call in (lambda: gram.hex_volume_self_block_directional_derivative(1, np.zeros((27, 3))),
                     lambda: gram.hex_face_self_block_directional_derivative(8, np.zeros((9, 3)))):
            with pytest.raises(ValueError, match="mixed mesh"):
                call()
