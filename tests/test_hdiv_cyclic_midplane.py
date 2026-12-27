"""A sector with mirrors and rotations reproduces the whole ring, on the CPU route.

Guards: the vector potential of solved iron with images. `image="-z"` together with `image_cyclic` and the azimuthal periodic trace, and `image="+y-z"` with `image_cyclic`
for separate poles, of which a quarter is meshed.
Assumes: an annular HEX yoke or separate HEX poles, a field with the symmetry of the ring, a mesh that is the mirror of its
upper half. Not independent validation: the ring is the same route with every image removed.
"""
import math

import numpy as np
import pytest

import ngsolve as ng
import radia
from radia import vim
from radia.vim import _image

SEAM = ("sector_low", "sector_high")
MU_R = 10.0
FOLD = 8
LIMIT = 1e-6


def _yoke(path, cells, fold, levels, *, ring=False, inner=0.03, outer=0.05):
    """Annular HEX yoke with its height split at `levels`: the closed ring, or one sector with identified seam faces."""
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, IdentificationType, Mesh, MeshPoint, Pnt
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "yoke")
    skin = mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    mesh.SetBCName(0, "skin")
    if not ring:
        low, high = mesh.Add(FaceDescriptor(surfnr=2, domin=1, domout=0, bc=2)), mesh.Add(FaceDescriptor(surfnr=3, domin=1, domout=0, bc=3))
        mesh.SetBCName(1, SEAM[0])
        mesh.SetBCName(2, SEAM[1])
    total = cells*fold if ring else cells
    stations = total if ring else total + 1
    step = 2.0*math.pi/(cells*fold)
    point = {}
    for it, ir, iz in np.ndindex(stations, 2, len(levels)):
        radius = (inner, outer)[ir]
        point[it, ir, iz] = mesh.Add(MeshPoint(Pnt(radius*math.cos(it*step), radius*math.sin(it*step), levels[iz])))
    for it, iz in np.ndindex(total, len(levels) - 1):
        following = (it + 1) % stations
        corners = [point[it, 0, iz], point[it, 1, iz], point[following, 1, iz], point[following, 0, iz],
                   point[it, 0, iz + 1], point[it, 1, iz + 1], point[following, 1, iz + 1], point[following, 0, iz + 1]]
        mesh.Add(Element3D(1, corners))
        quads = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4), (2, 3, 7, 6), (0, 4, 7, 3), (1, 2, 6, 5)]
        for index, quad in enumerate(quads):
            if index == 0 and iz != 0 or index == 1 and iz != len(levels) - 2:
                continue
            if index in (2, 3) and not ring and (index == 2 and it == 0 or index == 3 and it == total - 1):
                mesh.Add(Element2D(low if index == 2 else high, [corners[k] for k in quad]))
            elif index < 2 or index > 3:
                mesh.Add(Element2D(skin, [corners[k] for k in quad]))
    if not ring:
        for ir, iz in np.ndindex(2, len(levels)):
            mesh.AddPointIdentification(point[0, ir, iz], point[total, ir, iz], identnr=1, type=IdentificationType.PERIODIC)
    mesh.Save(str(path))
    return ng.Mesh(str(path))


def _solve(mesh, order, **images):
    with ng.TaskManager():
        return radia.Solve(mesh, mu_r=MU_R, H_ext=ng.CoefficientFunction((0, 0, 1e5)), order=order, tol=1e-10, **images)


@pytest.fixture(scope="module")
def solved(tmp_path_factory):
    folder = tmp_path_factory.mktemp("cyclic_midplane")
    results = {}
    for order in (1, 2):
        ring = _yoke(folder/f"ring{order}.vol", 2, FOLD, (-0.004, 0.0, 0.004), ring=True)
        half = _yoke(folder/f"half{order}.vol", 2, FOLD, (0.0, 0.004))
        full = _yoke(folder/f"full{order}.vol", 2, FOLD, (-0.004, 0.0, 0.004))
        results[order] = dict(ring=_solve(ring, order), half=_solve(half, order, image="-z", image_cyclic=FOLD, cyclic_periodic_boundaries=SEAM),
                              full=_solve(full, order, image_cyclic=FOLD, cyclic_periodic_boundaries=SEAM),
                              lone=_solve(half, order))
    return results


@pytest.mark.parametrize("order", (1, 2))
def test_the_half_sector_reproduces_the_ring_and_the_full_height_sector(solved, order):
    ring, half, full, lone = (solved[order][name] for name in ("ring", "half", "full", "lone"))
    reference = ring["M_avg"][2]
    for name, value in (("half", half["M_avg"][2]), ("full", full["M_avg"][2])):
        assert abs(value - reference) <= LIMIT*abs(reference), f"order={order} {name} Mz={value!r} ring Mz={reference!r} limit={LIMIT:.0e}"
    assert np.max(np.abs(half["M_avg"][:2])) <= LIMIT*abs(reference), f"order={order} in-plane mean {half['M_avg']!r} of the full domain"
    assert abs(lone["M_avg"][2] - reference) > 1e3*LIMIT*abs(reference), f"a half sector without images passes: {lone['M_avg']!r} ring {reference!r}"


def test_a_plus_midplane_or_another_mirror_with_rotations_refuses():
    assert _image.cyclic_image_terms([(2, -1)], 2)[0] == [0, 4, 4]
    for planes in ([(2, 1)], [(0, -1)], [(2, -1), (0, -1)], [(0, 1), (1, 1)]):
        with pytest.raises(NotImplementedError, match="midplane"):
            _image.cyclic_image_terms(planes, 4)


def poles(path, fold, *, quarter):
    """Separate HEX poles about the axis, reaching across y=0 and z=0: all of them, or y>=0, z>=0 of the first."""
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "iron")
    skin = mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    radii, half, levels = (0.04, 0.05, 0.06), 0.6*math.pi/fold, (0.0, 0.01)
    angles = (0.0, half) if quarter else (-half, 0.0, half)
    levels = levels if quarter else (-0.01, 0.0, 0.01)
    for pole in range(1 if quarter else fold):
        turn = 2.0*math.pi*pole/fold
        shape = (len(radii), len(angles), len(levels))
        point = {(i, j, k): mesh.Add(MeshPoint(Pnt(radii[i]*math.cos(turn + angles[j]), radii[i]*math.sin(turn + angles[j]), levels[k])))
                 for i, j, k in np.ndindex(shape)}
        cells = [size - 1 for size in shape]
        for cell in np.ndindex(*cells):
            corner = [point[tuple(np.add(cell, step))] for step in
                      ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))]
            mesh.Add(Element3D(1, corner))
            for axis, low, high in ((2, (0, 3, 2, 1), (4, 5, 6, 7)), (1, (0, 1, 5, 4), (2, 3, 7, 6)), (0, (0, 4, 7, 3), (1, 2, 6, 5))):
                for quad, outside in ((low, cell[axis] == 0), (high, cell[axis] == cells[axis] - 1)):
                    if outside:
                        mesh.Add(Element2D(skin, [corner[k] for k in quad]))
    mesh.Save(str(path))
    return ng.Mesh(str(path))


POLES = dict(image="+y-z", image_cyclic=6)
POLE_FIELD = ng.CoefficientFunction((3e6*ng.x*ng.z, 3e6*ng.y*ng.z, 1e5 + 2e6*ng.sqrt(ng.x*ng.x + ng.y*ng.y)))
INSIDE = ((0.043, 0.004, 0.003), (0.056, 0.011, 0.008))
OUTSIDE = np.array([[0.05, 0.002, 0.013], [0.031, -0.004, 0.0], [-0.02, 0.05, -0.014], [0.0, 0.0, 0.001]])


def test_a_quarter_pole_with_two_mirrors_and_rotations_reproduces_all_poles(tmp_path):
    whole, quarter = poles(tmp_path/"whole.vol", 6, quarter=False), poles(tmp_path/"quarter.vol", 6, quarter=True)
    with ng.TaskManager():
        reference = radia.Solve(whole, mu_r=MU_R, H_ext=POLE_FIELD, order=1, tol=1e-11)
        reduced = radia.Solve(quarter, mu_r=MU_R, H_ext=POLE_FIELD, order=1, tol=1e-11, **POLES)
        without_mirror = radia.Solve(quarter, mu_r=MU_R, H_ext=POLE_FIELD, order=1, tol=1e-11, image="-z", image_cyclic=6)
        def values(result, mesh):
            return dict(M=np.array([result["gfM"](mesh(*point)) for point in INSIDE]), H=np.asarray(radia.Field(result, "h", OUTSIDE)),
                        gradient=radia.FieldDerivatives(result, "h", OUTSIDE, 1)["derivatives"][1])
        expected, actual, wrong = values(reference, whole), values(reduced, quarter), values(without_mirror, quarter)
    for name in expected:
        size = np.linalg.norm(expected[name])
        error = np.linalg.norm(actual[name] - expected[name])/size
        assert error <= LIMIT, f"{name}: relative difference {error:.3e} limit {LIMIT:.0e}"
        assert np.linalg.norm(wrong[name] - expected[name])/size > 1e3*LIMIT, f"{name} does not see the y mirror"
    assert np.max(np.abs(reduced["M_avg"] - reference["M_avg"])) <= LIMIT*abs(reference["M_avg"][2]), (reduced["M_avg"], reference["M_avg"])


def test_iron_at_the_next_mirror_plane_of_the_ring_raises(tmp_path):
    planes = _image.parse_image_string("+y-z")
    mesh = poles(tmp_path/"quarter.vol", 6, quarter=True)   # up to 18 degrees
    _image.check_half_sector(mesh, planes, 9)
    with pytest.raises(ValueError, match="next mirror plane"):
        _image.check_half_sector(mesh, planes, 10)
    whole = poles(tmp_path/"whole.vol", 6, quarter=False)
    with pytest.raises(ValueError, match="next mirror plane"):
        _image.check_half_sector(whole, planes, 6)


def test_a_deformed_face_that_reaches_the_next_mirror_plane_raises(tmp_path):
    mesh = poles(tmp_path/"quarter.vol", 6, quarter=True)
    planes = _image.parse_image_string("+y-z")
    bulge = ng.GridFunction(ng.VectorH1(mesh, order=2))
    # Zero at every vertex: the outer side moves only between z=0 and z=0.01.
    bulge.Set(ng.CoefficientFunction((0, 0.02*ng.y/(ng.x*math.tan(0.1*math.pi))*4*ng.z*(0.01 - ng.z)/1e-4, 0)), definedon=mesh.Materials(".*"))
    mesh.SetDeformation(bulge)
    assert max(abs(bulge(mesh(*vertex.point))[1]) for vertex in mesh.vertices) < 1e-9
    with pytest.raises(ValueError, match="next mirror plane"):
        _image.check_half_sector(mesh, planes, 6)
    mesh.UnsetDeformation()
    _image.check_half_sector(mesh, planes, 6)


@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("top, inside, peak", [(0.201, False, 0.4375), (0.199, True, 0.4375), (0.2, False, 0.46875), (0.1999, True, 0.46875)])
def test_a_face_that_crosses_the_next_mirror_plane_between_sampled_points_raises(axis, top, inside, peak):
    """Guards: the check bounds the whole curved face. The highest point of this one lies between the points of a regular grid.
    Assumes: a hex [1, 2] x [0, 0.8] x [0, 1] with four poles, whose side rises to 0.8 + top - 1 over the 45 degree plane."""
    from ngsolve.meshes import MakeStructured3DMesh
    swap = (lambda x, y, z: (0.8*(1 - y), 1 + x, z)) if axis == 0 else (lambda x, y, z: (1 + x, 0.8*y, z))
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=swap)
    shape = ng.GridFunction(ng.VectorH1(mesh, order=2))
    rise = (ng.x, ng.y)[axis]/0.8*(top - 0.5*(ng.z - peak)**2)
    shape.Set(ng.CoefficientFunction((rise, 0, 0) if axis == 0 else (0, rise, 0)), definedon=mesh.Materials(".*"))
    mesh.SetDeformation(shape)
    planes = [(axis, 1)]
    if inside:
        _image.check_half_sector(mesh, planes, 4)
    else:
        with pytest.raises(ValueError, match="next mirror plane"):
            _image.check_half_sector(mesh, planes, 4)


@pytest.mark.parametrize("axis", [0, 1])
@pytest.mark.parametrize("n_fold, start, height", [(2, -5e-13, 0.0), (4, -1.0, 0.0), (4, -1.0, 2e12)])
def test_a_body_on_both_sides_of_the_axis_raises(axis, n_fold, start, height):
    """Guards: every point is held to the wedge on one side, whatever the size of z."""
    from ngsolve.meshes import MakeStructured3DMesh
    def body(low):
        along = lambda x: low + (1 - low if low < -0.5 else 1)*x
        return MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=lambda x, y, z: (
            (0.5*(1 - y), along(x), z + height) if axis == 0 else (along(x), 0.5*y, z + height)))
    _image.check_half_sector(body(0.6 if n_fold == 4 else 1e-5), [(axis, 1)], n_fold)
    with pytest.raises(ValueError, match="next mirror plane"):
        _image.check_half_sector(body(start), [(axis, 1)], n_fold)


@pytest.mark.parametrize("arguments", [dict(image_cyclic=4.9), dict(image_cyclic=True), dict(image_cyclic_alternating=True),
                                       dict(image_cyclic=3, image_cyclic_alternating=True)])
def test_the_cpu_solve_refuses_a_rotation_it_would_have_to_change(tmp_path, arguments):
    mesh = poles(tmp_path/"quarter.vol", 6, quarter=True)
    with pytest.raises(ValueError, match="image_cyclic"):
        radia.Solve(mesh, mu_r=MU_R, H_ext=POLE_FIELD, order=1, **arguments)


def _around(points):
    """A mesh that contains the points, to evaluate a coefficient at them."""
    from netgen.occ import Box, OCCGeometry, Pnt
    size = 2.0*np.abs(points).max()
    return ng.Mesh(OCCGeometry(Box(Pnt(-size, -size, -size), Pnt(size, size, size))).GenerateMesh(maxh=size))


def _curl(coefficient, points, step=2e-5):
    around, eye = _around(points), np.eye(3)
    value = lambda point: np.array(coefficient(around(*point)))
    slope = np.array([[(value(point + step*axis) - value(point - step*axis))/(2.0*step) for axis in eye] for point in points])
    return np.column_stack((slope[:, 1, 2] - slope[:, 2, 1], slope[:, 2, 0] - slope[:, 0, 2], slope[:, 0, 1] - slope[:, 1, 0]))


def test_the_vector_potential_of_a_quarter_pole_equals_that_of_all_poles(tmp_path):
    points = np.array([[0.05, 0.002, 0.02], [-0.02, 0.05, -0.02], [0.02, 0.0, 0.004]])
    whole, quarter = poles(tmp_path/"whole.vol", 6, quarter=False), poles(tmp_path/"quarter.vol", 6, quarter=True)
    around = _around(points)
    with ng.TaskManager():
        potential = [np.array([radia.FieldCoefficient(radia.Solve(mesh, mu_r=MU_R, H_ext=POLE_FIELD, order=1, tol=1e-11, **images), "a",
                                                      integration_order=8)(around(*point)) for point in points])
                     for mesh, images in ((whole, {}), (quarter, POLES))]
    error = np.linalg.norm(potential[1] - potential[0])/np.linalg.norm(potential[0])
    assert error <= LIMIT, f"relative difference {error:.3e} limit {LIMIT:.0e}: {potential}"


@pytest.mark.parametrize("images", (dict(image="-x"), dict(image="+y-z", image_cyclic=6), dict(image_cyclic=6, image_cyclic_alternating=True),
                                    dict(image="-x+y")), ids=("mirror", "quarter", "alternating", "two-mirrors"))
def test_the_exact_vector_potential_with_images_has_the_field_as_its_curl(images):
    """The field takes the images in the charge kernel, the potential as copies of its currents."""
    from netgen.occ import Box, OCCGeometry, Pnt
    points = np.array([[0.03, -0.012, 0.02], [-0.02, 0.05, -0.02], [0.05, 0.004, 0.025]])
    mesh = ng.Mesh(OCCGeometry(Box(Pnt(0.04, 0, 0), Pnt(0.06, 0.012, 0.01))).GenerateMesh(maxh=0.012))
    with ng.TaskManager():
        solved = radia.Solve(mesh, mu_r=MU_R, H_ext=ng.CoefficientFunction((2e4, 3e4, 1e5)), order=1, tol=1e-11, **images)
        expected = 4e-7*math.pi*np.asarray(radia.Field(solved, "h", points))
        curls = {name: _curl(radia.FieldCoefficient(solved, "a", construction=name, integration_order=8), points)
                 for name in ("exact", "quadrature")}
        near = radia.FieldCoefficient(solved, "a", construction="quadrature", integration_order=2, maximum_integration_order=8,
                                      target_points_m=points)
        near = near(_around(points)(*points[1])), radia.FieldCoefficient(solved, "a")(_around(points)(*points[1]))
    for name, value in curls.items():
        error = np.linalg.norm(value - expected)/np.linalg.norm(expected)
        assert error <= 1e-4, f"{name}: curl A {value!r} field {expected!r} relative {error:.3e}"
    assert np.linalg.norm(np.subtract(*near)) <= 1e-4*np.linalg.norm(near[1]), near


@pytest.mark.parametrize("image,fold,alternating", (("-z", 4, False), ("-z", 6, True), ("+y-z", 12, False), ("+x", 5, False)))
def test_the_term_list_is_closed_under_inversion_with_matching_signs(image, fold, alternating):
    masks, signs, angles = _image.cyclic_image_terms(_image.parse_image_string(image), fold, alternating)
    assert len(masks) == fold*2**(len(image)//2) - 1, (len(masks), fold)
    assert angles[0] != 0.0, f"the seam pairing reads the first angle: {angles!r}"
    rows = {(mask, round(math.remainder(angle, 2.0*math.pi), 12)): sign for mask, sign, angle in zip(masks, signs, angles)}
    for (mask, angle), sign in rows.items():
        if mask & 3:
            continue   # a mirror through the axis after a rotation is its own inverse
        partner = (mask, round(math.remainder(-angle, 2.0*math.pi), 12))
        partner = partner if partner in rows else (mask, -partner[1])
        assert rows[partner] == sign, (mask, angle, sign, rows[partner])
