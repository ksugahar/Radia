"""Sum-factorized BDM2 HEX pair kernel: exact constants, routing of flat pairs, invariance.

Guards: the touching rule and the separated rules of the shared pair kernel, its
statistics, the division of long curved and thin flat hosts, and the closed form
that serves a flat mesh too thin to divide.
Assumes: straight boxes, where closed forms exist, and one ring sector.
"""

import numpy as np
import pytest

pytest.importorskip("ngsolve")

import ngsolve as ng  # noqa: E402
from ngsolve.meshes import MakeStructured3DMesh  # noqa: E402

from radia.vim import _vim as V  # noqa: E402
from tests.feec.test_hdiv_hex_nonconforming_touching_pair import _box_box  # noqa: E402

CUBE_SELF = 1.88231264438961
SQUARE_SELF = 2.9732095982
FOUR_PI = 4.0 * np.pi


def _gram(nx, mapping=None):
    mesh = MakeStructured3DMesh(hexes=True, nx=nx, ny=1, nz=1, mapping=mapping)
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=2)
        gram = V._build_charge_gram_hex(fes, eps=1e-10, build_hmatrix=False)[1]
        basis = V._charge_basis_hex(fes, cob_quad=3, materialize_mass=False)
    kind = np.asarray(basis["kind"], int)
    constant = np.asarray(basis["expo"], int).reshape(-1, 3).sum(axis=1) == 0
    return gram, np.flatnonzero((kind == 0) & constant), np.flatnonzero((kind == 1) & constant), basis


def test_unit_cube_constants_and_symmetry():
    """Guards: the touching rule on whole and shared entities. Assumes: one unit cube."""
    gram, cells, faces, basis = _gram(1)
    n = len(basis["kind"])
    dense = np.array([[gram.entry(i, j) for j in range(n)] for i in range(n)])
    stats = gram.stats()
    assert stats["hex_line_blocks"] > 0 and stats["hex_line_declined_blocks"] == 0
    cell, face = dense[cells[0], cells[0]] * FOUR_PI, dense[faces[0], faces[0]] * FOUR_PI
    assert cell == pytest.approx(CUBE_SELF, rel=1e-10), (cell, CUBE_SELF)
    assert face == pytest.approx(SQUARE_SELF, rel=1e-10), (face, SQUARE_SELF)
    asymmetry = np.abs(dense - dense.T).max() / np.abs(dense).max()
    assert asymmetry < 1e-14, asymmetry


def test_every_separation_class_matches_the_box_interaction():
    """Guards: the point count of each distance class. Assumes: twelve unit cubes and one box of height 1/1.2."""
    gram, cells, _, _ = _gram(12, lambda x, y, z: (12.0 * x, y, z))
    first = np.array([[0.0, 0.0, 0.0], [1.0, 1.0, 1.0]])
    error = {}
    for step in (1, 2, 4, 7, 11):
        reference = _box_box(first, first + np.array([step, 0.0, 0.0]))
        error[f"cells {step}"] = abs(gram.entry(int(cells[0]), int(cells[step])) * FOUR_PI / reference - 1.0)
    assert gram.stats()["hex_line_declined_blocks"] == 0
    height = 1.0 / 1.2
    gram, _, faces, basis = _gram(1, lambda x, y, z: (x, y, z * height))
    nodes = np.asarray(basis["face_nodes"], float).reshape(-1, 9, 3)
    flat = [int(f) for f in faces if np.ptp(nodes[basis["host"][f]][:, 2]) < 1e-12]
    g, w = np.polynomial.legendre.leggauss(60)
    x, w = 0.5 * (g + 1.0), 0.5 * w
    reference = 4.0 * np.einsum("i,j,ij->", w * (1.0 - x), w * (1.0 - x),
                                1.0 / np.sqrt(x[:, None]**2 + x[None, :]**2 + height**2))
    error["opposite faces"] = abs(gram.entry(*flat) * FOUR_PI / reference - 1.0)
    assert max(error.values()) < 1e-7, error


def _facing_cubes(gap, shift):
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "iron")
    outer = mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    for height, offset in ((0.0, 0.0), (1.0 + gap, shift)):
        v = [mesh.Add(MeshPoint(Pnt(x + offset, y + offset, z + height)))
             for z in (0, 1) for x, y in ((0, 0), (1, 0), (1, 1), (0, 1))]
        mesh.Add(Element3D(1, v))
        for quad in ((3, 2, 1, 0), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)):
            mesh.Add(Element2D(outer, [v[k] for k in quad]))
    return ng.Mesh(mesh)


@pytest.mark.parametrize("order,limit", [(1, 0.02), (2, 1e-6)])
@pytest.mark.filterwarnings("ignore:.*BDM1 HEX elements:RuntimeWarning")
def test_facing_hosts_across_a_narrow_gap_with_shifted_nodes(order, limit):
    """Guards: the gap of a host pair is bounded by the hosts, not by their lattice nodes, which are ten times farther
    apart here. Assumes: two unit cubes, gap 0.03, shift 0.247; the reference integrates the overlap function."""
    from scipy.integrate import dblquad
    gap, shift = 0.03, 0.247
    with ng.TaskManager():
        fes = ng.HDiv(_facing_cubes(gap, shift), order=order)
        gram = V._build_charge_gram_hex(fes, eps=1e-10, build_hmatrix=False)[1]
        basis = V._charge_basis_hex(fes, cob_quad=3, materialize_mass=False)
    constant = np.asarray(basis["expo"], int).reshape(-1, 3).sum(axis=1) == 0
    faces = np.flatnonzero((np.asarray(basis["kind"], int) == 1) & constant)
    height = np.asarray(basis["face_nodes"], float).reshape(-1, 9, 3)[np.asarray(basis["host"])[faces], 4, 2]
    lower, upper = (int(faces[np.argmin(np.abs(height - z))]) for z in (1.0, 1.0 + gap))
    cuts = [shift - 1.0, 0.0, shift, shift + 1.0]
    reference = sum(dblquad(lambda v, u: (1 - abs(u - shift)) * (1 - abs(v - shift)) / np.sqrt(u*u + v*v + gap*gap),
                            a, b, c, d, epsabs=1e-9, epsrel=1e-9)[0]
                    for a, b in zip(cuts, cuts[1:]) for c, d in zip(cuts, cuts[1:]))
    value = gram.entry(lower, upper) * FOUR_PI
    assert abs(value / reference - 1.0) < limit, (value, reference)


@pytest.mark.parametrize("order,narrow,wide", [(1, 0.1, 0.2), (2, 0.01, 0.05)])
def test_an_unresolved_gap_is_reported(order, narrow, wide):
    """Guards: a gap that the pair rules do not resolve is not integrated silently. Assumes: two unit cubes."""
    import warnings
    with ng.TaskManager():
        with pytest.warns(RuntimeWarning, match="gap"):
            V.build_charge_gram(ng.HDiv(_facing_cubes(narrow, 0.247), order=order))
        with warnings.catch_warnings():
            warnings.simplefilter("error", RuntimeWarning)
            V.build_charge_gram(ng.HDiv(_facing_cubes(wide, 0.247), order=order))


def _plate(aspect):
    return MakeStructured3DMesh(hexes=True, nx=2, ny=2, nz=1, mapping=lambda x, y, z: (x, y, z / (2 * aspect)))


def test_a_narrow_gap_to_a_mirror_image_is_reported():
    """Guards: the BDM1 check includes images. Assumes: one unit cube 0.05 above its mirror plane."""
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=lambda x, y, z: (x, y, z + 0.05))
    with ng.TaskManager(), pytest.warns(RuntimeWarning, match="BDM1 HEX"):
        V.build_charge_gram(ng.HDiv(mesh, order=1), image_masks=[4], image_signs=[1.0])


@pytest.mark.parametrize("aspect,reference", [(10, 117008.5685), (25, 107648.25)])
def test_thin_flat_elements_are_divided(aspect, reference):
    """Guards: thin flat hosts take the pair kernel like their neighbours; mixed with the closed form the magnetization
    was 0.27 % high at aspect 10 and the equation indefinite at 25. Assumes: the reference divides without a limit."""
    import radia
    result = radia.Solve(_plate(aspect), order=2, mu_r=1000.0, H_ext=ng.CF((0, 0, 1e5)), tol=1e-10, gram_eps=1e-10)
    value = float(np.asarray(result["M_avg"])[2])
    assert abs(value / reference - 1.0) < 1e-6, value


def test_a_mesh_too_thin_to_divide_takes_one_rule_and_warns():
    """Guards: no mixture of rules when the division gives up; that equation was indefinite.
    Assumes: aspect 100; the bound is the accuracy of the closed form, seen at aspects that divide."""
    import radia
    with pytest.warns(RuntimeWarning, match="very thin flat"):
        result = radia.Solve(_plate(100), order=2, mu_r=1000.0, H_ext=ng.CF((0, 0, 1e5)), tol=1e-10, gram_eps=1e-10)
    value = float(np.asarray(result["M_avg"])[2])
    assert abs(value / 102013.5448 - 1.0) < 2e-3, value


def _ring_sectors(angle, thickness, radius=16.0):
    """Self and end-to-end terms of a uniform azimuthal unit current in square-section ring sectors.

    Reduced to the azimuthal lag p, the difference u and mean m of the radii, and the
    axial difference z. Every integral uses Gauss panels graded towards equal points.
    """
    g, w = np.polynomial.legendre.leggauss(12)
    g, w = 0.5 * (g + 1.0), 0.5 * w
    cuts = np.r_[0.0, 2.0 ** np.arange(-14.0, 1.0)]
    t = np.concatenate([a + (b - a) * g for a, b in zip(cuts[:-1], cuts[1:])])
    v = np.concatenate([(b - a) * w for a, b in zip(cuts[:-1], cuts[1:])])
    d, dd = thickness * t, thickness * v
    middle = radius - 0.5 * thickness

    def lag(p):
        # r and r' by their difference u and mean m; the mean runs over a shorter interval for larger u
        u, z = d[:, None, None], d[None, :, None]
        m = middle + (thickness - u) * (g[None, None, :] - 0.5)
        rr = m * m - 0.25 * u * u
        distance = np.sqrt(u * u + z * z + 4.0 * rr * np.sin(0.5 * p) ** 2)
        return 4.0 * np.cos(p) * np.einsum("ijk,i,j,k->", rr * (thickness - u) * (thickness - z) / distance, dd, dd, w)

    near = [(angle * x, angle * y, lag(angle * x)) for x, y in zip(t, v)]
    beyond = [(angle * x, angle * y, lag(angle * (1.0 + x))) for x, y in zip(g, w)]
    own = sum(2.0 * wp * (angle - p) * f for p, wp, f in near)
    neighbour = sum(wp * p * f for p, wp, f in near) + sum(wp * (angle - p) * f for p, wp, f in beyond)
    return own, neighbour


def _ring_gram(sectors, pieces, on_circle=False, thickness=0.287, radius=16.0):
    """The same two terms from the charge Gram; each sector is handed over as `pieces` hosts.

    The pieces keep the Q2 map of the whole sector, or (on_circle) have their own nodes on the circle.
    """
    angle, line = 2.0 * np.pi / sectors, np.array([0.0, 0.5, 1.0])
    expo = np.array([(i, j, k) for k in range(3) for j in range(3) for i in range(3)], np.int32)
    g, _ = V._g01(4)
    points = np.array([(x, y, z) for z in g for y in g for x in g])
    powers = np.prod(points[:, None, :] ** expo[None], axis=2)
    slope = np.stack([4 * points[:, 1] - 3, 4 - 8 * points[:, 1], 4 * points[:, 1] - 1], 1)
    nodes, density = [], []
    for sector in range(2):
        azimuth = angle * (sector + line)
        arc = np.stack([np.cos(azimuth), np.sin(azimuth)], 1)
        for piece in range(pieces):
            y = (piece + line) / pieces
            if on_circle:
                ring = np.stack([np.cos(angle * (sector + y)), np.sin(angle * (sector + y))], 1)
            else:
                ring = np.stack([(2 * y - 1) * (y - 1), 4 * y * (1 - y), y * (2 * y - 1)], 1) @ arc
            nodes.append([[*((radius - thickness * (1.0 - x)) * ring[k]), thickness * z] for z in line for k in range(3) for x in line])
            # Piola density of the current along the Q2 arc: the tangent of the element map times the section
            tangent = (radius - thickness * (1.0 - points[:, 0]))[:, None] * (slope @ ring) * thickness**2
            density.append(np.linalg.lstsq(powers, tangent, rcond=None)[0])
    hosts, density = 2 * pieces, np.concatenate(density)
    tet, tri = (np.asarray(rule[0]).ravel().tolist() for rule in (V._SYM5_TET, V._SYM5_TRI))
    tet_w, tri_w = list(V._SYM5_TET[1]), list(V._SYM5_TRI[1])
    out, inner = V._g01(5), V._g01(7)
    gram = V._rp._ChargeGramHMatrix(
        hex_cell_nodes=np.ravel(nodes).tolist(), quad_face_nodes=[], n_el=hosts, n_bf=0,
        charge_host=np.repeat(np.arange(hosts), 27).tolist(), charge_kind=[0] * (27 * hosts),
        charge_expo=np.tile(expo, (hosts, 1)).ravel().tolist(), sym_tet_pts=tet, sym_tet_w=tet_w, sym_tri_pts=tri, sym_tri_w=tri_w,
        gl_out=list(out[0]), gw_out=list(out[1]), gl_in=list(inner[0]), gw_in=list(inner[1]),
        far_tet_pts=tet, far_tet_w=tet_w, far_tri_pts=tri, far_tri_w=tri_w, near_grade=0.5, far_inner_factor=1.0,
        image_masks=[], image_signs=[], eps=1e-10, leaf=64, eta=2.0, build=False)
    half = 27 * pieces

    def term(first):
        matrix = np.array([[gram.entry(i, j) for j in range(first, first + half)] for i in range(half)]) * FOUR_PI
        return float(np.einsum("ic,ij,jc->", density[:half], matrix, density[first:first + half]))

    return term(0), term(half)


@pytest.mark.parametrize("sectors, pieces, tolerance", [(32, 1, 1e-5), (8, 1, 6e-4), (8, 4, 1e-5)])
def test_long_curved_hosts_match_the_ring_integrals(sectors, pieces, tolerance):
    """Guards: the division of long curved hosts (length ratio 11 and 43), alone and against the host at their end.

    Undivided rules were 1.7 % and 13.5 % high in the self term and up to 1.2 % low in the end-to-end term.
    Assumes: a uniform azimuthal current. The tolerance is the difference of the
    Q2 arc from the circle, which falls with the fourth power of the arc: 5.1e-4 at 45 degrees, 2.0e-6 in four pieces.
    """
    actual = np.array(_ring_gram(sectors, pieces, on_circle=True))
    reference = np.array(_ring_sectors(2.0 * np.pi / sectors, 0.287))
    assert np.all(abs(actual / reference - 1.0) < tolerance), (actual, reference, actual / reference - 1.0)


def test_divided_curved_host_does_not_depend_on_the_division():
    """Guards: a converged value, not a cancellation of rule errors, at length ratio 43.

    Assumes: cutting the host beforehand keeps its Q2 map, so every row has the same exact value.
    """
    whole, cut = (np.array(_ring_gram(8, pieces)) for pieces in (1, 3))
    assert np.all(abs(cut / whole - 1.0) < 1e-6), (whole, cut, cut / whole - 1.0)


@pytest.mark.parametrize("images", ["none", "mirror", "rotation"])
def test_two_stage_leaves_reach_the_requested_tolerance(images):
    """Guards: far leaves from 1/r between quadrature points, their images and tolerance.

    Assumes: a bar off the axis, whose entries are the reference.
    """
    from radia.vim._image import cyclic_image_terms

    masks, signs, angles = {
        "none": ([], [], []), "mirror": ([4], [-1.0], [0.0]), "rotation": cyclic_image_terms([], 3)}[images]
    mesh = MakeStructured3DMesh(hexes=True, nx=16, ny=1, nz=1, mapping=lambda x, y, z: (3.0 + 16.0 * x, y, z + 1.0))
    kw = dict(image_masks=masks, image_signs=signs, image_rot_angle=angles) if masks else {}
    error = {}
    with ng.TaskManager():
        fes = ng.HDiv(mesh, order=2)
        for eps in (1e-4, 1e-8):
            gram = V._build_charge_gram_hex(fes, eps=eps, leafsize=32, eta=2.0, **kw)[1]
            stats = gram.stats()
            assert stats["two_stage_blocks"] > 0, stats
            n = int(stats["n_dof"])
            vector = np.random.default_rng(7).normal(size=n)
            rows = range(0, n, 37)
            exact = np.array([sum(gram.entry(i, j) * vector[j] for j in range(n)) for i in rows])
            actual = np.asarray(gram.ApplySymmetric(vector))[list(rows)]
            error[eps] = np.linalg.norm(actual - exact) / np.linalg.norm(exact)
    assert error[1e-8] < 1e-6 and error[1e-4] < 1e-2 and error[1e-4] > error[1e-8], error
