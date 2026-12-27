"""Mirror and cyclic images on the affine and curved TET device routes.

Guards: on tets touching a mirror plane or set off from it and in the corner of two planes, RT0, BDM1 and BDM2, affine and
curved P2, the device entries, the energy operator on the dense and the compressed routes and the linear and nonlinear
solves with images agree with the CPU route on identical inputs. On a sector whose rotated copies touch it at the seam they
agree with the sum over the explicitly meshed ring. The direct field of one state, with and without images, at probes off,
near and inside the sources, agrees with the CPU field. Dropping the image sum, a sign, the graded rule of a touching P1
image, the Duffy rule of a touching curved image, the inverse point map or a far test shared by the two directions of a
pair moves them far beyond the detectors.
Assumes: the CPU TET route is the reference on identical NGSolve inputs and, on a rotated image, on the explicit ring: its
image route takes the low far rule from the far test of one direction, also when the other direction is coincident at the
seam. A curved pair touches by vertex number on the CPU route, so the curved reference at the seam is the connected ring, whose
copies share their seam vertices and hold no seam face; the seam faces themselves have no CPU reference and are held to the
direct device route on the ring with its coincident vertices numbered alike. This is parity of one discretization, not
independent accuracy. The REL values are PROPOSED detectors, not adopted
criteria. The checked-mesh receipt gate is not under test and is bypassed for scratch meshes. Optional GPU lane: skips
visibly unless RADIA_HDIV_NATIVE_TEST_DIR is set; a configured lane loads the binding through the provenance-checked loader.
"""

import radia
import contextlib
import math
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

pytestmark = pytest.mark.skipif(
    os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1",
    reason="requires native mesh and field dependencies",
)

ENTRY_REL = 1e-10
SECTOR_ENTRY_REL = 1e-7
OPERATOR_REL = 1e-9
SECTOR_OPERATOR_REL = 1e-6
ACA_OPERATOR_REL = 1e-5
SOLVE_REL = 1e-7
# The CPU Newton stops on its residual: at 1e-9 it stands 1.6e-7 from its own converged state on the HEX -x cut, and two
# runs on one input can take different paths there. At 1e-11 it is converged, so the reference is that state.
REFERENCE_NL_TOL = 1e-11
SECTOR_SOLVE_REL = 1e-6
ACA_SOLVE_REL = 1e-5
FIELD_REL = 1e-9
FOLD = 8
RING_PAIR_SAMPLE = 1500
INV_CHI = 1.0/499.0
# Off, near (0.5 mm above a top face of the boxes, 0.6 mm above the sector) and inside the sources; no image lands on a face.
_PROBES = np.array([[0.03, 0.015, 0.012], [0.02, 0.031, 0.0173], [0.0137, 0.0031, 0.0105], [-0.04, 0.01, 0.02], [0.0404, 0.0011, 0.0046]])
PAIR_SAMPLE = 20000
_BH = [[0.0, 0.0], [200.0, 0.8], [1000.0, 1.4], [5000.0, 1.7], [50000.0, 1.95], [500000.0, 2.6]]
_KEYS = ("cell_vertices", "face_vertices", "charge_host", "charge_kind", "charge_exponents", "tet_rule", "tri_rule",
         "tet_low_rule", "tri_low_rule", "far_factor", "family")
_CURVED_KEYS = ("cell_numbers", "face_numbers", "curve_gl", "curve_gw")
# Kuhn tets of a hex around its diagonal 0-6, in the order of a generated mesh, and the triangles of its faces on the same
# diagonals: bottom, top, outer, inner, then the two azimuthal faces.
_KUHN = ((0, 2, 1, 6), (0, 3, 2, 6), (0, 7, 3, 6), (0, 4, 7, 6), (0, 5, 4, 6), (0, 1, 5, 6))
_FACES = (((0, 3, 2), (0, 2, 1)), ((4, 5, 6), (4, 6, 7)), ((1, 2, 6), (1, 6, 5)), ((0, 4, 7), (0, 7, 3)),
          ((0, 1, 5), (0, 5, 4)), ((3, 7, 6), (3, 6, 2)))


def _occ(path, shape, maxh, *, curve=1):
    """An OCC mesh saved with its CAD; ``curve=2`` curves it where the CAD lives, before saving."""
    import ngsolve as ng
    from netgen.occ import OCCGeometry
    mesh = ng.Mesh(OCCGeometry(shape).GenerateMesh(maxh=maxh))
    if curve > 1:
        with ng.TaskManager():
            mesh.Curve(curve)
    mesh.ngmesh.Save(str(path))
    return path


def _tet_sector(path, cells, fold, inner=0.03, outer=0.05, half=0.004, span=1.0):
    """Kuhn tets of a polar sector over span*[-alpha/2, alpha/2]; at span 1 rotated copies touch at the seam vertices. Every face is skin."""
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    alpha = 2.0*math.pi/fold
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "yoke")
    skin = mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    mesh.SetBCName(0, "skin")
    point = {}
    for it, ir, iz in np.ndindex(cells + 1, 2, 2):
        theta, radius = span*(-0.5*alpha + it*alpha/cells), (inner, outer)[ir]
        point[ir, it, iz] = mesh.Add(MeshPoint(Pnt(radius*math.cos(theta), radius*math.sin(theta), (-half, half)[iz])))
    for it in range(cells):
        corners = [point[0, it, 0], point[1, it, 0], point[1, it + 1, 0], point[0, it + 1, 0],
                   point[0, it, 1], point[1, it, 1], point[1, it + 1, 1], point[0, it + 1, 1]]
        for tet in _KUHN:
            mesh.Add(Element3D(1, [corners[k] for k in tet]))
        for index, triangles in enumerate(_FACES):
            if index < 4 or (index == 4 and it == 0) or (index == 5 and it == cells - 1):
                for triangle in triangles:
                    mesh.Add(Element2D(skin, [corners[k] for k in triangle]))
    mesh.Save(str(path))
    return path


def _tet_ring(path, cells, fold, inner=0.03, outer=0.05, half=0.004):
    """The same sector and its rotated copies, disjoint in numbering: a copy touches its neighbour on bitwise equal vertices."""
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    alpha = 2.0*math.pi/fold
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "yoke")
    skin = mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    mesh.SetBCName(0, "skin")
    elements, boundary = [], []
    for copy in range(fold):
        point = {}
        for it, ir, iz in np.ndindex(cells + 1, 2, 2):
            theta, radius = -0.5*alpha + ((copy*cells + it) % (fold*cells))*alpha/cells, (inner, outer)[ir]
            point[ir, it, iz] = mesh.Add(MeshPoint(Pnt(radius*math.cos(theta), radius*math.sin(theta), (-half, half)[iz])))
        for it in range(cells):
            corners = [point[0, it, 0], point[1, it, 0], point[1, it + 1, 0], point[0, it + 1, 0],
                       point[0, it, 1], point[1, it, 1], point[1, it + 1, 1], point[0, it + 1, 1]]
            elements += [[corners[k] for k in tet] for tet in _KUHN]
            for index, triangles in enumerate(_FACES):
                if index < 4 or (index == 4 and it == 0) or (index == 5 and it == cells - 1):
                    boundary += [[corners[k] for k in triangle] for triangle in triangles]
    for element in elements:
        mesh.Add(Element3D(1, element))
    for element in boundary:
        mesh.Add(Element2D(skin, element))
    mesh.Save(str(path))
    return path


def _tet_connected_ring(path, cells, fold, inner=0.03, outer=0.05, half=0.004):
    """The same ring with one number per seam vertex: the seam faces are interior and carry no charge."""
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    alpha = 2.0*math.pi/fold
    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "yoke")
    skin = mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    mesh.SetBCName(0, "skin")
    point, elements, boundary = {}, [], []
    for copy in range(fold):
        for it, ir, iz in np.ndindex(cells + 1, 2, 2):
            station = (copy*cells + it) % (fold*cells)
            if (ir, station, iz) not in point:
                theta, radius = -0.5*alpha + station*alpha/cells, (inner, outer)[ir]
                point[ir, station, iz] = mesh.Add(MeshPoint(Pnt(radius*math.cos(theta), radius*math.sin(theta), (-half, half)[iz])))
        for it in range(cells):
            low, high = (copy*cells + it) % (fold*cells), (copy*cells + it + 1) % (fold*cells)
            corners = [point[0, low, 0], point[1, low, 0], point[1, high, 0], point[0, high, 0],
                       point[0, low, 1], point[1, low, 1], point[1, high, 1], point[0, high, 1]]
            elements += [[corners[k] for k in tet] for tet in _KUHN]
            for triangles in _FACES[:4]:
                boundary += [[corners[k] for k in triangle] for triangle in triangles]
    for element in elements:
        mesh.Add(Element3D(1, element))
    for element in boundary:
        mesh.Add(Element2D(skin, element))
    mesh.Save(str(path))
    return path


_STORED_P2 = """
import sys
import ngsolve as ng
from radia.mesh_curve import LoadNetgenVolumeMesh, StraightCurveOrder
for source, target in zip(sys.argv[1::2], sys.argv[2::2]):
    mesh = LoadNetgenVolumeMesh(source)
    StraightCurveOrder(mesh, 2)
    mesh.ngmesh.Save(target)
"""


def _stored_p2(paths):
    """P2 copies of hand-made meshes, written by a fresh process and left alone when loaded.

    Curve(2) of a loaded mesh with no geometry projects its boundary edges onto the last OCC geometry of the process, here
    moving a straight midpoint at radius 40 mm to radius 15 mm.
    """
    copies = {name: path.with_name(path.stem + "-p2.vol") for name, path in paths.items()}
    subprocess.run([sys.executable, "-c", _STORED_P2] + [str(item) for name in paths for item in (paths[name], copies[name])], check=True)
    return copies


@pytest.fixture(scope="module")
def cuda():
    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")
    from radia._gpu.gpu import _native
    return _native("_hdiv_cuda")


@pytest.fixture(scope="module")
def meshes(tmp_path_factory):
    from netgen.occ import Box, Pnt, Sphere
    root = tmp_path_factory.mktemp("tet-images")
    half_ball = Sphere(Pnt(0.0, 0.0, 0.0), 0.02)*Box(Pnt(0.0, -0.05, -0.05), Pnt(0.05, 0.05, 0.05))
    stored = _stored_p2(dict(sector2=_tet_sector(root/"curved-sector2.vol", 2, FOLD), ring2=_tet_ring(root/"curved-ring2.vol", 2, FOLD),
                             connected2=_tet_connected_ring(root/"curved-connected2.vol", 2, FOLD),
                             apart=_tet_sector(root/"curved-apart.vol", 2, FOLD, span=0.8)))
    return dict(curved_sector2=stored["sector2"], curved_ring2=stored["ring2"], curved_connected2=stored["connected2"], curved_apart=stored["apart"],
                cut=_occ(root/"cut.vol", Box(Pnt(0.0, -0.01, -0.01), Pnt(0.02, 0.01, 0.01)), 0.012),
                corner=_occ(root/"corner.vol", Box(Pnt(0.0, 0.0, -0.01), Pnt(0.02, 0.02, 0.01)), 0.014),
                gap=_occ(root/"gap.vol", Box(Pnt(0.004, -0.01, -0.01), Pnt(0.024, 0.01, 0.01)), 0.012),
                far=_occ(root/"far.vol", Box(Pnt(0.2, -0.01, -0.01), Pnt(0.22, 0.01, 0.01)), 0.012),
                half_ball=_occ(root/"half_ball.vol", half_ball, 0.016, curve=2),
                sector=_tet_sector(root/"sector.vol", 1, FOLD),
                sector2=_tet_sector(root/"sector2.vol", 2, FOLD),
                apart=_tet_sector(root/"apart.vol", 2, FOLD, span=0.8),
                ring=_tet_ring(root/"ring.vol", 1, FOLD),
                ring2=_tet_ring(root/"ring2.vol", 2, FOLD),
                thin=_tet_sector(root/"thin.vol", 32, FOLD, inner=0.2, outer=0.205, half=0.0025))


def _terms(image=None, cyclic=None):
    from radia._gpu import hdiv_gpu
    return hdiv_gpu._device_image_terms(image, cyclic)


def _cpu_gram(fes, terms, curve_order):
    from radia.vim._vim import build_charge_gram
    kw = dict(image_masks=terms["image_masks"].tolist(), image_signs=terms["image_signs"].tolist())
    if "image_rotations" in terms:
        kw["image_rot_angle"] = terms["image_rotations"].tolist()
    return build_charge_gram(fes, eps=1e-10, curve_order=curve_order, _materialize_mass=False, _build_hmatrix=False, **kw)


def _case(path, order, curve_order, terms, cuda):
    """CPU charge map and Gram, and the device arguments of the same mesh; the images are added to the geometry."""
    import ngsolve as ng
    from radia._gpu import hdiv_gpu
    from radia.mesh_curve import LoadNetgenVolumeMesh
    with ng.TaskManager():
        setup = hdiv_gpu._prepare_device_components(path, order, cuda, aca=None, compression="dense", curve_order=curve_order)
        mesh = LoadNetgenVolumeMesh(path)
        fes = ng.HDiv(mesh, order=order)
        B, gram, _ = _cpu_gram(fes, terms, 2 if curve_order == 2 else None)
    keys = _KEYS + (_CURVED_KEYS if curve_order == 2 else ())
    arguments = {key: setup["charge_gram"][key] for key in keys}
    arguments.update(terms)
    return arguments, B, gram, setup


def _entries(cuda, arguments, rows, cols):
    rows, cols = np.ascontiguousarray(rows, dtype=np.uint64), np.ascontiguousarray(cols, dtype=np.uint64)
    return np.concatenate([cuda._diagnostic_flat_charge_entries(**arguments, rows=rows[s:s + 65536], cols=cols[s:s + 65536],
                                                                backend="gpu") for s in range(0, len(rows), 65536)])


_ENTRY_CASES = [("cut", 0, 1, "-x", None), ("cut", 1, 1, "-x", None), ("cut", 2, 1, "-x", None), ("cut", 1, 1, "+x", None),
                ("cut", 2, 1, "+x", None), ("corner", 1, 1, "-x-y", None), ("corner", 2, 1, "+x-y", None),
                ("gap", 2, 1, "-x", None), ("far", 2, 1, "-x", None),
                ("half_ball", 1, 2, "-x", None), ("half_ball", 2, 2, "-x", None), ("half_ball", 2, 2, "+x", None)]


@pytest.mark.parametrize("name,order,curve_order,image,cyclic", _ENTRY_CASES)
def test_image_entries_match_cpu_charge_gram(meshes, request, cuda, name, order, curve_order, image, cyclic):
    arguments, _, gram, _ = _case(meshes[name], order, curve_order, _terms(image, cyclic), cuda)
    n = arguments["charge_host"].size
    rng = np.random.default_rng(20261105)
    upper = np.c_[np.triu_indices(n)]
    pairs = upper if len(upper) <= PAIR_SAMPLE else np.unique(np.r_[np.c_[np.arange(n), np.arange(n)],
                                                                    upper[rng.integers(0, len(upper), PAIR_SAMPLE)]], axis=0)
    rows, cols = pairs[:, 0], pairs[:, 1]
    actual = _entries(cuda, arguments, rows, cols)
    expected = np.array([gram.entry(int(i), int(j)) for i, j in pairs])
    diagonal = np.array([gram.entry(i, i) for i in range(n)])
    bare = {key: value for key, value in arguments.items() if not key.startswith("image_")}
    plain = _entries(cuda, bare, rows, cols)
    # A charge an image of opposite sign cancels has a roundoff diagonal: it is measured at the largest scale, and a
    # cancelled entry keeps the roundoff of its terms, the bound the CPU charge scale itself uses.
    scale = np.sqrt(np.maximum(np.abs(diagonal), 1e-6*np.abs(diagonal).max()))
    direct = np.abs(_entries(cuda, bare, np.arange(n), np.arange(n)))
    roundoff = 64*np.finfo(float).eps*(1 + arguments["image_masks"].size)*np.sqrt(direct[rows]*direct[cols])
    relative = np.maximum(np.abs(actual - expected) - roundoff, 0.0)/(scale[rows]*scale[cols])
    worst = int(np.argmax(relative))
    request.node.user_properties += [("charges", int(n)), ("pairs", len(pairs)), ("max_relative", float(relative.max()))]
    assert relative.max() <= ENTRY_REL, (
        f"{name} {image or cyclic} order={order} curve={curve_order} pair=({rows[worst]},{cols[worst]}) actual={actual[worst]!r} "
        f"expected={expected[worst]!r} relative={relative[worst]:.3e} limit={ENTRY_REL:.0e}")
    # Without the images the same pairs differ: a no-op image route cannot pass.
    moved = np.abs(plain - expected)/(scale[rows]*scale[cols])
    assert moved.max() > 1e4*max(ENTRY_REL, float(relative.max())), (
        f"{name} images are a no-op: moved={moved.max():.3e} relative={relative.max():.3e}")


def _plain(path, order, curve_order, cuda):
    """Device tables, CPU charge map and direct CPU Gram of a mesh, no image."""
    import ngsolve as ng
    from radia._gpu import hdiv_gpu
    from radia.mesh_curve import LoadNetgenVolumeMesh
    from radia.vim._vim import build_charge_gram
    with ng.TaskManager():
        setup = hdiv_gpu._prepare_device_components(path, order, cuda, aca=None, compression="dense", curve_order=curve_order)
        mesh = LoadNetgenVolumeMesh(path)
        B, gram, _ = build_charge_gram(ng.HDiv(mesh, order=order), eps=1e-10, curve_order=2 if curve_order == 2 else None,
                                       _materialize_mass=False, _build_hmatrix=False)
    return setup["charge_gram"], B, gram


def _ring_index(table, ring, fold):
    """Ring charge of each sector charge in each copy, after checking that copy k holds the rotated sector hosts."""
    rows = lambda t: zip(t["charge_kind"].tolist(), t["charge_host"].tolist(), t["charge_exponents"].reshape(t["charge_host"].size, -1).tolist())
    lookup = {(kind, host, tuple(exponents)): index for index, (kind, host, exponents) in enumerate(rows(ring))}
    counts = {kind: int(table["charge_host"][table["charge_kind"] == kind].max()) + 1 for kind in (0, 1)}
    for kind, name in ((0, "cell_vertices"), (1, "face_vertices")):
        lattice = table[name].reshape(counts[kind], -1, 3)
        copies = ring[name].reshape(fold*counts[kind], -1, 3)
        for k in range(fold):
            c, s = math.cos(2.0*math.pi*k/fold), math.sin(2.0*math.pi*k/fold)
            moved = np.stack((c*lattice[..., 0] - s*lattice[..., 1], s*lattice[..., 0] + c*lattice[..., 1], lattice[..., 2]), axis=-1)
            gap = np.abs(moved - copies[k*counts[kind]:(k + 1)*counts[kind]]).max()
            assert gap <= 1e-10, f"copy {k} of kind {kind} is not the rotated sector: {gap:.3e}"
    return np.array([[lookup[kind, host + k*counts[kind], tuple(exponents)] for kind, host, exponents in rows(table)] for k in range(fold)])


def _rotated(lattice, k, fold):
    c, s = math.cos(2.0*math.pi*k/fold), math.sin(2.0*math.pi*k/fold)
    return np.stack((c*lattice[..., 0] - s*lattice[..., 1], s*lattice[..., 0] + c*lattice[..., 1], lattice[..., 2]), axis=-1)


def _connected_ring_index(table, ring, fold):
    """Sector charges with a host in every copy of the connected ring, and their ring charges; only seam faces have none."""
    rows = lambda t: list(zip(t["charge_kind"].tolist(), t["charge_host"].tolist(), t["charge_exponents"].reshape(t["charge_host"].size, -1).tolist()))
    lookup = {(kind, host, tuple(exponents)): index for index, (kind, host, exponents) in enumerate(rows(ring))}
    hosts = {}
    for kind, name in ((0, "cell_vertices"), (1, "face_vertices")):
        lattice = table[name].reshape(int(table["charge_host"][table["charge_kind"] == kind].max()) + 1, -1, 3)
        copies = ring[name].reshape(-1, lattice.shape[1], 3)
        for k in range(fold):
            gap = np.abs(_rotated(lattice, k, fold)[:, None] - copies[None]).max(axis=(2, 3))
            found = gap.argmin(axis=1)
            hosts[kind, k] = np.where(gap[np.arange(found.size), found] <= 1e-10, found, -1)
        assert kind == 1 or min(hosts[kind, k].min() for k in range(fold)) >= 0, "a cell of the sector has no copy in the connected ring"
    sector = rows(table)
    kept = [a for a, (kind, host, _) in enumerate(sector) if all(hosts[kind, k][host] >= 0 for k in range(fold))]
    index = np.array([[lookup[sector[a][0], int(hosts[sector[a][0], k][sector[a][1]]), tuple(sector[a][2])] for a in kept] for k in range(fold)])
    return np.array(kept), index


_SECTOR_ENTRY_CASES = [(1, 0, 1), (1, 1, 1), (1, 2, 1), (2, 1, 1), (2, 2, 1)]


@pytest.mark.parametrize("cells,order,curve_order", _SECTOR_ENTRY_CASES)
def test_sector_entries_equal_the_sum_over_the_explicit_ring(meshes, request, cuda, cells, order, curve_order):
    table, _, _ = _plain(meshes["sector2" if cells == 2 else "sector"], order, curve_order, cuda)
    ring_table, _, gram = _plain(meshes["ring2" if cells == 2 else "ring"], order, curve_order, cuda)
    index = _ring_index(table, ring_table, FOLD)
    keys = _KEYS + (_CURVED_KEYS if curve_order == 2 else ())
    bare = {key: table[key] for key in keys}
    n = table["charge_host"].size
    rng = np.random.default_rng(20261105)
    upper = np.c_[np.triu_indices(n)]
    pairs = upper if len(upper) <= RING_PAIR_SAMPLE else np.unique(np.r_[np.c_[np.arange(n), np.arange(n)],
                                                                         upper[rng.integers(0, len(upper), RING_PAIR_SAMPLE)]], axis=0)
    rows, cols = pairs[:, 0], pairs[:, 1]
    # The ring integrates a curved near pair from one side; the two sums of one pair fold into what a sector can hold.
    expected = np.array([0.5*sum(gram.entry(int(index[0, a]), int(index[k, b])) + gram.entry(int(index[0, b]), int(index[k, a])) for k in range(FOLD))
                         for a, b in pairs])
    actual = _entries(cuda, {**bare, **_terms(None, FOLD)}, rows, cols)
    plain = _entries(cuda, bare, rows, cols)
    direct = np.abs(_entries(cuda, bare, np.arange(n), np.arange(n)))
    scale = np.sqrt(direct[rows]*direct[cols])
    relative = np.abs(actual - expected)/scale
    moved = np.abs(plain - expected)/scale
    worst = int(np.argmax(relative))
    # The CPU image route on the same pairs is recorded, not asserted: its one-direction far test shows here.
    _, _, cpu, _ = _case(meshes["sector2" if cells == 2 else "sector"], order, curve_order, _terms(None, FOLD), cuda)
    cpu_values = np.array([cpu.entry(int(a), int(b)) for a, b in pairs])
    request.node.user_properties += [("charges", int(n)), ("pairs", len(pairs)), ("max_relative", float(relative.max())), ("moved", float(moved.max())),
                                     ("cpu_vs_ring", float((np.abs(cpu_values - expected)/scale).max()))]
    assert relative.max() <= SECTOR_ENTRY_REL, (f"cells={cells} order={order} curve={curve_order} pair=({rows[worst]},{cols[worst]}) "
                                                f"actual={actual[worst]!r} expected={expected[worst]!r} relative={relative[worst]:.3e} limit={SECTOR_ENTRY_REL:.0e}")
    assert moved.max() > 1e3*max(SECTOR_ENTRY_REL, float(relative.max())), f"images are a no-op: moved={moved.max():.3e} relative={relative.max():.3e}"


def _sampled_pairs(n, count=RING_PAIR_SAMPLE):
    rng = np.random.default_rng(20261105)
    upper = np.c_[np.triu_indices(n)]
    return upper if len(upper) <= count else np.unique(np.r_[np.c_[np.arange(n), np.arange(n)], upper[rng.integers(0, len(upper), count)]], axis=0)


@pytest.mark.parametrize("order", [1, 2])
def test_curved_sector_entries_equal_the_connected_ring_at_the_seam(meshes, request, cuda, order):
    table, _, _ = _plain(meshes["curved_sector2"], order, 2, cuda)
    ring_table, _, gram = _plain(meshes["curved_connected2"], order, 2, cuda)
    kept, index = _connected_ring_index(table, ring_table, FOLD)
    n = table["charge_host"].size
    assert 0 < kept.size < n, f"expected seam faces to drop out of the connected ring: kept={kept.size} charges={n}"
    bare = {key: table[key] for key in _KEYS + _CURVED_KEYS}
    pairs = _sampled_pairs(kept.size)
    rows, cols = kept[pairs[:, 0]], kept[pairs[:, 1]]
    expected = np.array([0.5*sum(gram.entry(int(index[0, a]), int(index[k, b])) + gram.entry(int(index[0, b]), int(index[k, a])) for k in range(FOLD))
                         for a, b in pairs])
    actual = _entries(cuda, {**bare, **_terms(None, FOLD)}, rows, cols)
    plain = _entries(cuda, bare, rows, cols)
    direct = np.abs(_entries(cuda, bare, np.arange(n), np.arange(n)))
    scale = np.sqrt(direct[rows]*direct[cols])
    relative = np.abs(actual - expected)/scale
    moved = np.abs(plain - expected)/scale
    worst = int(np.argmax(relative))
    request.node.user_properties += [("charges", int(kept.size)), ("pairs", len(pairs)), ("max_relative", float(relative.max())), ("moved", float(moved.max()))]
    assert relative.max() <= SECTOR_ENTRY_REL, (f"order={order} pair=({rows[worst]},{cols[worst]}) actual={actual[worst]!r} "
                                                f"expected={expected[worst]!r} relative={relative[worst]:.3e} limit={SECTOR_ENTRY_REL:.0e}")
    assert moved.max() > 1e3*max(SECTOR_ENTRY_REL, float(relative.max())), f"images are a no-op: moved={moved.max():.3e} relative={relative.max():.3e}"


def _one_number_per_vertex(ring):
    """Host numbers of a ring with every coincident vertex numbered alike, as a connected mesh numbers them."""
    # The curved lattices hold the corners of a host first, then its edge nodes.
    cells = ring["cell_vertices"].reshape(ring["cell_numbers"].size//4, -1, 3)[:, :4].reshape(-1, 3)
    faces = ring["face_vertices"].reshape(ring["face_numbers"].size//3, -1, 3)[:, :3].reshape(-1, 3)
    _, numbers = np.unique(np.r_[cells, faces], axis=0, return_inverse=True)
    numbers = numbers.ravel()
    return dict(cell_numbers=numbers[:cells.shape[0]].astype(ring["cell_numbers"].dtype).reshape(ring["cell_numbers"].shape),
                face_numbers=numbers[cells.shape[0]:].astype(ring["face_numbers"].dtype).reshape(ring["face_numbers"].shape))


def test_curved_seam_faces_equal_the_direct_device_ring(meshes, request, cuda):
    order = 1
    table, _, _ = _plain(meshes["curved_sector2"], order, 2, cuda)
    ring_table, _, _ = _plain(meshes["curved_ring2"], order, 2, cuda)
    kept, _ = _connected_ring_index(table, _plain(meshes["curved_connected2"], order, 2, cuda)[0], FOLD)
    index = _ring_index(table, ring_table, FOLD)
    seam = np.setdiff1d(np.arange(table["charge_host"].size), kept)
    assert seam.size, "the sector has no seam-face charge"
    bare = {key: table[key] for key in _KEYS + _CURVED_KEYS}
    ring = {**{key: ring_table[key] for key in _KEYS + _CURVED_KEYS}, **_one_number_per_vertex(ring_table)}
    n = table["charge_host"].size
    pairs = np.array([(a, b) for a in seam for b in range(n)])
    rows, cols = pairs[:, 0], pairs[:, 1]
    expected = 0.5*sum(_entries(cuda, ring, index[0, rows], index[k, cols]) + _entries(cuda, ring, index[0, cols], index[k, rows]) for k in range(FOLD))
    actual = _entries(cuda, {**bare, **_terms(None, FOLD)}, rows, cols)
    direct = np.abs(_entries(cuda, bare, np.arange(n), np.arange(n)))
    scale = np.sqrt(direct[rows]*direct[cols])
    relative = np.abs(actual - expected)/scale
    worst = int(np.argmax(relative))
    request.node.user_properties += [("seam_charges", int(seam.size)), ("pairs", len(pairs)), ("max_relative", float(relative.max()))]
    assert relative.max() <= SECTOR_ENTRY_REL, (f"pair=({rows[worst]},{cols[worst]}) actual={actual[worst]!r} expected={expected[worst]!r} "
                                                f"relative={relative[worst]:.3e} limit={SECTOR_ENTRY_REL:.0e}")


@pytest.mark.parametrize("cells,order,compression", [(1, 2, "dense"), (2, 2, "dense"), (2, 1, "aca")])
def test_sector_operator_matches_the_explicit_ring(meshes, request, cuda, cells, order, compression):
    import ngsolve as ng
    from radia._gpu import hdiv_gpu
    sector, ring = meshes["sector2" if cells == 2 else "sector"], meshes["ring2" if cells == 2 else "ring"]
    with ng.TaskManager():
        setup = hdiv_gpu._prepare_device_components(sector, order, cuda, aca=None, compression=compression, images=hdiv_gpu._DeviceImages(None, FOLD))
    table, B, _ = _plain(sector, order, 1, cuda)
    ring_table, _, gram = _plain(ring, order, 1, cuda)
    index = _ring_index(table, ring_table, FOLD)
    gram.build_exact_dense_normalized_gram(maximum_memory_mb=2048)
    nd = setup["dofs"]
    assert nd == B.shape[1] and table["charge_host"].size == B.shape[0]
    n = table["charge_host"].size
    folded = np.zeros((n, n))
    for b in range(n):
        ring_charges = np.zeros(ring_table["charge_host"].size)
        ring_charges[index[:, b]] = 1.0
        folded[:, b] = np.asarray(gram.ApplySymmetric(np.ascontiguousarray(ring_charges)))[index[0]]
    folded = 0.5*(folded + folded.T)
    operator = cuda._ResidentHDiv.from_flat_charges(**setup["charge_gram"], dofs=nd, backend="gpu")
    try:
        hdiv_gpu._checked_device_assembly(operator.assembly(), setup["charge_gram"])
        rng = np.random.default_rng(order)
        worst = 0.0
        for _ in range(4):
            x = rng.standard_normal(nd)
            expected = B.T @ (folded @ (B @ x))
            worst = max(worst, float(np.linalg.norm(operator.apply(np.ascontiguousarray(x)) - expected)/np.linalg.norm(expected)))
    finally:
        operator.close()
    limit = SECTOR_OPERATOR_REL if compression == "dense" else ACA_OPERATOR_REL
    request.node.user_properties += [("dofs", nd), ("max_relative", worst)]
    assert worst <= limit, f"cells={cells} order={order} {compression} relative={worst:.3e} limit={limit:.0e}"


@contextlib.contextmanager
def _unchecked_snapshot(path, *_):
    yield Path(path), "0"*64, "0"*64


_RECEIPT = dict(label_contract="unused.json", mesh_check_receipt="unused.receipt", mesh_check_receipt_sha256="0"*64,
                mesh_check_provenance={})
_FP64 = dict(**_RECEIPT, Precision="fp64")   # the tests against the CPU at its own precision


@pytest.fixture
def prepared(monkeypatch):
    from radia._gpu import hdiv_gpu
    monkeypatch.setattr(hdiv_gpu, "_checked_mesh_snapshot", _unchecked_snapshot)
    return hdiv_gpu


@pytest.mark.parametrize("name,order,curve_order,compression,images", [
    ("cut", 2, 1, "dense", dict(image="-x")), ("cut", 1, 1, "aca", dict(image="-x")), ("corner", 2, 1, "dense", dict(image="-x-y")),
    ("gap", 2, 1, "aca", dict(image="-x")), ("half_ball", 2, 2, "dense", dict(image="-x")), ("half_ball", 1, 2, "aca", dict(image="-x"))])
def test_image_operator_matches_cpu(meshes, request, cuda, name, order, curve_order, compression, images):
    from radia._gpu import hdiv_gpu
    terms = _terms(images.get("image"), images.get("image_cyclic"))
    import ngsolve as ng
    with ng.TaskManager():
        setup = hdiv_gpu._prepare_device_components(meshes[name], order, cuda, aca=None, compression=compression, curve_order=curve_order,
                                                    images=hdiv_gpu._DeviceImages(images.get("image"), images.get("image_cyclic")))
    _, B, gram, _ = _case(meshes[name], order, curve_order, terms, cuda)
    gram.build_exact_dense_normalized_gram(maximum_memory_mb=2048)
    nd = setup["dofs"]
    assert nd == B.shape[1] and len(setup["charge_gram"]["charge_host"]) == B.shape[0]
    operator = cuda._ResidentHDiv.from_flat_charges(**setup["charge_gram"], dofs=nd, backend="gpu")
    try:
        assembly = hdiv_gpu._checked_device_assembly(operator.assembly(), setup["charge_gram"])
        rng = np.random.default_rng(order)
        worst = 0.0
        for _ in range(4):
            x = rng.standard_normal(nd)
            expected = B.T @ np.asarray(gram.ApplySymmetric(np.ascontiguousarray(B @ x)))
            actual = operator.apply(np.ascontiguousarray(x))
            worst = max(worst, float(np.linalg.norm(actual - expected)/np.linalg.norm(expected)))
    finally:
        operator.close()
    limit = OPERATOR_REL if compression == "dense" else ACA_OPERATOR_REL
    rows = {(row["payload"], row["direction"]): row["bytes"] for row in assembly["transfer_ledger"]}
    request.node.user_properties += [("dofs", nd), ("max_relative", worst)]
    assert rows[("image_transforms", "H2D")] == 72*terms["image_masks"].size
    assert worst <= limit, f"{name} order={order} {compression} {images} relative={worst:.3e} limit={limit:.0e}"


def test_compressed_thin_sector_keeps_its_eps_where_an_image_is_near(meshes, request, cuda):
    """Guards: a block whose clusters are apart directly and near under a rotation stays dense.

    Assumes: the dense device operator is the reference, held by the entry and operator tests. On a thin sector the two ends are
    apart and touch under one rotation; compressing that block moves the operator past the requested eps. The limit is PROPOSED.
    """
    from radia._gpu import hdiv_gpu
    import ngsolve as ng
    aca = dict(eps=1e-3, eta=2.0, leaf_size=8, max_rank=200, rank_cap="dense")
    images = hdiv_gpu._DeviceImages(None, FOLD)
    with ng.TaskManager():
        dense = hdiv_gpu._prepare_device_components(meshes["thin"], 1, cuda, aca=None, compression="dense", images=images)
        compressed = hdiv_gpu._prepare_device_components(meshes["thin"], 1, cuda, aca=aca, compression="aca", images=images)
    nd = dense["dofs"]
    operators = [cuda._ResidentHDiv.from_flat_charges(**setup["charge_gram"], dofs=nd, backend="gpu") for setup in (dense, compressed)]
    try:
        rng = np.random.default_rng(1)
        worst = 0.0
        for _ in range(4):
            x = np.ascontiguousarray(rng.standard_normal(nd))
            reference = operators[0].apply(x)
            worst = max(worst, float(np.linalg.norm(operators[1].apply(x) - reference)/np.linalg.norm(reference)))
    finally:
        for operator in operators:
            operator.close()
    request.node.user_properties += [("dofs", nd), ("max_relative", worst)]
    assert 1e-8 < worst <= aca["eps"], f"relative={worst:.3e} eps={aca['eps']:.0e}: above eps the block was compressed, far below it nothing was"


def _cpu_equation(path, order, curve_order, terms, rhs):
    """The dense CPU equation of one image list on the device's mass rule E^T W E, IntegrationRule(TET, 2*max(6, 2p+2))."""
    import ngsolve as ng
    from scipy.sparse import coo_matrix, csr_matrix
    from radia.mesh_curve import LoadNetgenVolumeMesh
    with ng.TaskManager():
        mesh = LoadNetgenVolumeMesh(path)
        fes = ng.HDiv(mesh, order=order)
        B, gram, _ = _cpu_gram(fes, terms, 2 if curve_order == 2 else None)
        u, v = fes.TnT()
        mass = ng.BilinearForm(fes)
        mass += u*v*ng.dx(intrules={ng.TET: ng.IntegrationRule(ng.TET, 2*max(6, 2*order + 2))})
        mass.Assemble()
    gram.build_exact_dense_normalized_gram(maximum_memory_mb=2048)
    B = csr_matrix(B)
    columns = [B.T @ np.asarray(gram.ApplySymmetric(np.ascontiguousarray(B[:, k].toarray().ravel()))) for k in range(fes.ndof)]
    rows, cols, values = mass.mat.COO()
    M = coo_matrix((values, (rows, cols)), shape=(fes.ndof, fes.ndof)).toarray()
    return np.linalg.solve(np.column_stack(columns) + INV_CHI*M, rhs)


def _cpu_solve(path, order, curve_order, **kw):
    import ngsolve as ng
    import radia
    from radia import vim
    radia._test_reset_registry()
    from radia.mesh_curve import LoadNetgenVolumeMesh
    with ng.TaskManager():
        mesh = LoadNetgenVolumeMesh(path)
        extra = dict(curve_order=2) if curve_order == 2 else {}
        result = radia.Solve(mesh, H_ext=ng.CF((0.0, 0.0, 1e5)), order=order, gram_eps=1e-10, tol=1e-11, **extra, **kw)
    return np.asarray(result["_m_coefficients"], dtype=np.float64), result


@pytest.mark.parametrize("name,order,curve_order,compression,images", [
    ("gap", 1, 1, "dense", dict(image="-x")), ("cut", 2, 1, "dense", dict(image="-x")), ("cut", 2, 1, "aca", dict(image="-x")),
    ("half_ball", 1, 2, "dense", dict(image="-x")), ("curved_apart", 1, 2, "dense", dict(image_cyclic=FOLD))])
def test_linear_solve_matches_cpu(meshes, request, prepared, cuda, name, order, curve_order, compression, images):
    import ngsolve as ng
    with prepared.PreparedHDivLinear(meshes[name], backend="gpu", order=order, gram_compression=compression, curve_order=curve_order,
                                     **_FP64, **images) as device:
        solved = device.Solve((0.0, 0.0, 1e5), INV_CHI, tolerance=1e-10, max_iterations=4000)
    if curve_order == 2:
        # On a curved host the two routes integrate the mass on different rules: the CPU equation of the device's.
        with ng.TaskManager():
            setup = prepared._prepare_device_components(meshes[name], order, cuda, aca=None, compression=compression, curve_order=curve_order,
                                                        images=prepared._DeviceImages(images.get("image"), images.get("image_cyclic")))
        x_cpu = _cpu_equation(meshes[name], order, curve_order, _terms(images.get("image"), images.get("image_cyclic")),
                              setup["rhs_operator"] @ np.array([0.0, 0.0, 1e5]))
    else:
        x_cpu, _ = _cpu_solve(meshes[name], order, curve_order, mu_r=500.0, **images)
    relative = np.linalg.norm(solved["x"] - x_cpu)/np.linalg.norm(x_cpu)
    request.node.user_properties += [("solve_relative", float(relative)), ("iterations", int(solved["iterations"]))]
    limit = SOLVE_REL if compression == "dense" else ACA_SOLVE_REL
    assert relative <= limit, f"{name} order={order} curve={curve_order} {compression} {images} relative={relative:.3e} limit={limit:.0e}"


def _element_means(field, mesh):
    import ngsolve as ng
    return np.column_stack([np.asarray(ng.Integrate(field[k], mesh, order=8, element_wise=True)) for k in range(3)])


def _device_means(device, state):
    import ngsolve as ng
    field = ng.GridFunction(device.fespace)
    field.vec.FV().NumPy()[:] = state
    with ng.TaskManager():
        return _element_means(field, device.fespace.mesh)


def _ring_means(path, count, order, **kw):
    """The mean over the rotated copies of one CPU solve of the explicit ring, and the largest distance of a copy from that mean."""
    import ngsolve as ng
    import radia
    from radia.vim import _solve
    radia._test_reset_registry()
    with ng.TaskManager():
        mesh = ng.Mesh(str(path))
        result = _solve.hdiv_demag_solve(mesh, H_ext=ng.CF((0.0, 0.0, 1e5)), order=order, gram_eps=1e-10, tol=1e-11, **kw)
        means = _element_means(result["gfM"], mesh)
    frames = []
    for k in range(FOLD):
        c, s = math.cos(2.0*math.pi*k/FOLD), math.sin(2.0*math.pi*k/FOLD)
        block = means[k*count:(k + 1)*count]
        frames.append(np.column_stack((c*block[:, 0] + s*block[:, 1], -s*block[:, 0] + c*block[:, 1], block[:, 2])))
    mean = np.mean(frames, axis=0)
    return mean, max(float(np.linalg.norm(frame - mean)/np.linalg.norm(mean)) for frame in frames)


@pytest.mark.parametrize("cells,order,compression", [(1, 2, "dense"), (2, 2, "dense"), (2, 1, "aca")])
def test_sector_linear_solve_matches_the_explicit_ring(meshes, request, prepared, cuda, cells, order, compression):
    sector, ring = meshes["sector2" if cells == 2 else "sector"], meshes["ring2" if cells == 2 else "ring"]
    with prepared.PreparedHDivLinear(sector, backend="gpu", order=order, gram_compression=compression, **_FP64, image_cyclic=FOLD) as device:
        solved = device.Solve((0.0, 0.0, 1e5), INV_CHI, tolerance=1e-10, max_iterations=4000)
        means = _device_means(device, solved["x"])
    reference, spread = _ring_means(ring, len(means), order, mu_r=500.0)
    relative = np.linalg.norm(means - reference)/np.linalg.norm(reference)
    request.node.user_properties += [("solve_relative", float(relative)), ("reference_spread", spread), ("iterations", int(solved["iterations"]))]
    limit = SECTOR_SOLVE_REL if compression == "dense" else ACA_SOLVE_REL
    assert relative <= limit, f"cells={cells} order={order} {compression} relative={relative:.3e} limit={limit:.0e}"


def test_sector_nonlinear_solve_matches_the_explicit_ring(meshes, request, prepared, cuda):
    with prepared.PreparedHDivNonlinear.FromBHTable(meshes["sector2"], _BH, backend="gpu", order=1, **_FP64, image_cyclic=FOLD) as device:
        solved = device.Solve((0.0, 0.0, 1e5), tolerance=1e-9, linear_tolerance=1e-10)
        means = _device_means(device, solved["x"])
    reference, spread = _ring_means(meshes["ring2"], len(means), 1, bh_table=_BH, nl_tol=REFERENCE_NL_TOL)
    relative = np.linalg.norm(means - reference)/np.linalg.norm(reference)
    request.node.user_properties += [("solve_relative", float(relative)), ("reference_spread", spread), ("newton", int(solved["newton_iterations"]))]
    assert relative <= SECTOR_SOLVE_REL, f"relative={relative:.3e} limit={SECTOR_SOLVE_REL:.0e}"


@pytest.mark.parametrize("name,order,images", [("cut", 2, dict(image="-x"))])
def test_nonlinear_solve_matches_cpu(meshes, request, prepared, cuda, name, order, images):
    x_cpu, _ = _cpu_solve(meshes[name], order, 1, bh_table=_BH, nl_tol=REFERENCE_NL_TOL, **images)
    with prepared.PreparedHDivNonlinear.FromBHTable(meshes[name], _BH, backend="gpu", order=order, **_FP64, **images) as device:
        solved = device.Solve((0.0, 0.0, 1e5), tolerance=1e-9, linear_tolerance=1e-10)
    relative = np.linalg.norm(solved["x"] - x_cpu)/np.linalg.norm(x_cpu)
    request.node.user_properties += [("solve_relative", float(relative)), ("newton", int(solved["newton_iterations"]))]
    assert relative <= SOLVE_REL, f"{name} order={order} {images} relative={relative:.3e} limit={SOLVE_REL:.0e}"


@pytest.mark.parametrize("name,order,curve_order,images", [
    ("gap", 1, 1, dict(image="-x")), ("gap", 2, 1, {}), ("cut", 2, 1, dict(image="-x")), ("corner", 1, 1, dict(image="-x-y")),
    ("apart", 1, 1, dict(image_cyclic=8)), ("apart", 2, 1, dict(image_cyclic=8)), ("half_ball", 1, 2, dict(image="-x")),
    ("half_ball", 2, 2, dict(image="-x")), ("half_ball", 1, 2, {}), ("half_ball", 2, 2, {})])
def test_field_of_the_cpu_state_matches_cpu(meshes, request, prepared, cuda, name, order, curve_order, images):
    from radia import vim
    x_cpu, cpu = _cpu_solve(meshes[name], order, curve_order, mu_r=500.0, **images)
    # Curved hosts: also 0.2 mm outside the sphere, off its symmetry planes.
    probes = np.vstack((_PROBES, [[0.0147, 0.0091, 0.0104]])) if curve_order == 2 else _PROBES
    field_cpu = np.asarray(radia.Field(cpu, "h", probes, algorithm="direct"), float)
    with prepared.PreparedHDivLinear(meshes[name], backend="gpu", order=order, gram_compression="dense", curve_order=curve_order,
                                     **_FP64, **images) as device:
        same_state = device.Field(x_cpu, probes, algorithm="direct")
    relative = np.linalg.norm(same_state["field"] - field_cpu)/np.linalg.norm(field_cpu)
    request.node.user_properties += [("field_relative", float(relative)), ("field_route", same_state["route"])]
    assert relative <= FIELD_REL, (f"{name} order={order} curve={curve_order} {images} field relative={relative:.3e} "
                                   f"actual={same_state['field'].tolist()} expected={field_cpu.tolist()}")


def test_device_affine_field_mixes_exact_and_far_pairs(tmp_path, request, cuda, prepared):
    from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
    from .test_hdiv_field_multipole import _PROBES, _TETRAHEDRON

    mesh = Mesh(dim=3)
    mesh.SetMaterial(1, "yoke")
    skin = mesh.Add(FaceDescriptor(surfnr=1, domin=1, domout=0, bc=1))
    mesh.SetBCName(0, "skin")
    vertices = [mesh.Add(MeshPoint(Pnt(*point))) for point in _TETRAHEDRON]
    mesh.Add(Element3D(1, vertices))
    for face in ((0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)):
        mesh.Add(Element2D(skin, [vertices[index] for index in face]))
    path = tmp_path / "unit-tetrahedron.vol"
    mesh.Save(str(path))

    with prepared.PreparedHDivLinear(path, backend="gpu", order=1, gram_compression="dense",
                                     **_FP64) as device:
        state = np.linspace(0.1, 0.9, device.dofs)
        direct = device.Field(state, _PROBES, algorithm="direct")
        default = device.Field(state, _PROBES)

    assert default["field_rule"] == "multipole"
    assert default["far_pairs"] > 0 and default["exact_pairs"] > 0, default
    assert direct["far_pairs"] == 0
    assert default["far_pairs"] + default["exact_pairs"] == direct["exact_pairs"]
    delta = default["field"] - direct["field"]
    reference = np.linalg.norm(direct["field"], axis=1)
    error = np.linalg.norm(delta, axis=1)
    relative_rms = np.linalg.norm(error) / np.linalg.norm(reference)
    relative_max = float(np.max(error[reference != 0] / reference[reference != 0]))
    zero_absolute = float(np.max(error[reference == 0], initial=0))
    for label, value in (
        ("field_rule", default["field_rule"]), ("far_pairs", default["far_pairs"]),
        ("exact_pairs", default["exact_pairs"]), ("relative_rms", float(relative_rms)),
        ("relative_max", relative_max), ("zero_reference_absolute_error", zero_absolute),
    ):
        request.node.user_properties.append((label, value))
    assert relative_rms <= 1e-7, relative_rms
    assert relative_max <= 1e-6, relative_max

@pytest.mark.parametrize("geometry,algorithm,message", [
    ("hex", "multipole", "requires affine TET"),
    ("curved", "multipole", "requires affine TET"),
    ("tet", "direct", "requires multipole"),
])
def test_fp32_field_refuses_unsupported_routes(tmp_path, meshes, prepared, cuda,
                                               geometry, algorithm, message):
    if geometry == "hex":
        from .test_hdiv_gpu_images_device import _box
        path = _box(tmp_path / "fp32-hex.vol", (0., 0., 0.), (.02, .02, .02), (1, 1, 1))
    else:
        path = meshes["half_ball" if geometry == "curved" else "gap"]
    curve_order = 2 if geometry == "curved" else 1
    with prepared.PreparedHDivLinear(path, backend="gpu", order=1, gram_compression="dense",
                                     curve_order=curve_order, **_FP64) as device:
        with pytest.raises(ValueError, match=message):
            device.Field(np.ones(device.dofs), _PROBES[:1], algorithm=algorithm, Precision="fp32")


@pytest.mark.parametrize("name,nonlinear", [("thin", False), ("sector2", True)])
def test_fp32_sector_pair_products_match_cpu_m_and_b(meshes, request, prepared, cuda, name, nonlinear):
    import json

    path = meshes[name]
    material = {"bh_table": _BH, "nl_tol": REFERENCE_NL_TOL} if nonlinear else {"mu_r": 500.0}
    x_cpu, cpu = _cpu_solve(path, 1, 1, image_cyclic=FOLD, **material)
    applied = np.array([0., 0., 1e5])
    h_cpu = np.asarray(radia.Field(cpu, "h", _PROBES, algorithm="direct"), dtype=float)
    options = dict(backend="gpu", order=1, image_cyclic=FOLD, **_RECEIPT)
    if nonlinear:
        context = prepared.PreparedHDivNonlinear.FromBHTable(path, _BH, **options)
    else:
        context = prepared.PreparedHDivLinear(path, gram_compression="aca", **options)
    with context as device:
        if nonlinear:
            solved = device.Solve(applied, tolerance=1e-9, linear_tolerance=1e-10)
        else:
            solved = device.Solve(applied, INV_CHI, tolerance=1e-10, max_iterations=4000)
        reference_mean = device._mean @ x_cpu
        field = device.Field(solved["x"], _PROBES, algorithm="direct")["field"]
        assert device.assembly["compression"] == "aca"

    # Both values include the same applied field. The tesla conversion cancels in the relative norm.
    actual_b, reference_b = np.asarray(field) + applied, h_cpu + applied
    metrics = [
        ("nonlinear_M" if nonlinear else "linear_M", solved["mean_magnetization"], reference_mean,
         1e-3 if nonlinear else 1e-4),
        ("B", actual_b, reference_b, 1e-5),
    ]
    comparisons = []
    for quantity, actual, reference, limit in metrics:
        relative = float(np.linalg.norm(actual - reference) / np.linalg.norm(reference))
        assert relative <= limit, f"FP32 {name} {quantity} relative error {relative:.9g}, limit {limit:.9g}"
        comparisons.append({"quantity": quantity, "relative": relative, "limit": limit})
    request.node.user_properties.append(("agreement_comparisons", json.dumps(comparisons)))


@pytest.mark.parametrize("name,order,curve_order,images,nonlinear", [
    ("cut", 2, 1, dict(image="-x"), False), ("gap", 2, 1, {}, True), ("half_ball", 2, 2, dict(image="-x"), False),
    ("half_ball", 2, 2, dict(image="-x"), True), ("curved_apart", 1, 2, dict(image_cyclic=FOLD), True)])
def test_the_default_precision_matches_cpu_magnetization(meshes, request, prepared, cuda, name, order, curve_order, images, nonlinear):
    """Guards: solves without `Precision` on affine and curved TET, which take FP32 for the pair products. Limits: linear 1e-4, nonlinear 1e-3."""
    options = dict(backend="gpu", order=order, curve_order=curve_order, **_RECEIPT, **images)
    material = dict(bh_table=_BH, nl_tol=REFERENCE_NL_TOL) if nonlinear else dict(mu_r=500.0)
    x_cpu, _ = _cpu_solve(meshes[name], order, curve_order, **material, **images)
    with (prepared.PreparedHDivNonlinear.FromBHTable(meshes[name], _BH, **options) if nonlinear
          else prepared.PreparedHDivLinear(meshes[name], **options)) as device:
        solved = (device.Solve((0.0, 0.0, 1e5), tolerance=1e-9, linear_tolerance=1e-10) if nonlinear
                  else device.Solve((0.0, 0.0, 1e5), INV_CHI, tolerance=1e-10, max_iterations=4000))
        expected, pairs = device._mean @ x_cpu, device.assembly["pair_precision_counts"]
    assert pairs["fp32_pairs"] > 0, pairs
    relative, limit = float(np.linalg.norm(solved["mean_magnetization"] - expected)/np.linalg.norm(expected)), 1e-3 if nonlinear else 1e-4
    request.node.user_properties.append(("mean_relative", relative))
    assert relative <= limit, f"{name} order={order} curve={curve_order} {images} M {solved['mean_magnetization']} CPU {expected} relative={relative:.3e}"


def test_the_default_precision_of_order_zero_matches_the_cpu_equation(meshes, request, prepared):
    """`radia.Solve` has no order 0, so the reference is the dense CPU equation in FP64. Limit: linear 1e-4."""
    with prepared.PreparedHDivLinear(meshes["gap"], backend="gpu", order=0, image="-x", **_RECEIPT) as device:
        solved = device.Solve((0.0, 0.0, 1e5), INV_CHI, tolerance=1e-10, max_iterations=4000)
        expected = device._mean @ _cpu_equation(meshes["gap"], 0, 1, _terms("-x"), _cpu_load(meshes["gap"], 0))
        pairs = device.assembly["pair_precision_counts"]
    assert pairs["fp32_pairs"] > 0, pairs
    relative = float(np.linalg.norm(solved["mean_magnetization"] - expected)/np.linalg.norm(expected))
    request.node.user_properties.append(("mean_relative", relative))
    assert relative <= 1e-4, f"M {solved['mean_magnetization']} CPU {expected} relative={relative:.3e}"


def _cpu_load(path, order):
    """The moments of the shape functions in the uniform field (0, 0, 1e5)."""
    import ngsolve as ng
    from radia.mesh_curve import LoadNetgenVolumeMesh
    with ng.TaskManager():
        fes = ng.HDiv(LoadNetgenVolumeMesh(path), order=order)
        load = ng.LinearForm(1e5*fes.TestFunction()[2]*ng.dx).Assemble()
    return load.vec.FV().NumPy().copy()
