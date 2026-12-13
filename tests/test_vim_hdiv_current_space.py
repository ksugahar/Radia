"""Guards: conservation, linked flux, and the true mixed current residual."""

from itertools import combinations, permutations, product

import ngsolve as ng
import numpy as np
import pytest
from netgen.meshing import Element3D, Mesh, MeshPoint, Pnt
from scipy.linalg import null_space

from radia.vim._eddy_current import CurrentStepOperator, TetrahedralCurrentSpace
from radia.vim._eddy_hybrid import (
    MagnetizationBasis,
    MagnetizationCurrentCoupling,
    VolumeCurrentBasis,
)


pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def _mesh(size=3, copies=1, levels=1, hole=True):
    raw = Mesh(dim=3)
    raw.SetMaterial(1, "inner")
    raw.SetMaterial(2, "outer")
    lattice = {}
    points = {}
    for copy in range(copies):
        for x, y, z in product(range(size), range(size), range(levels)):
            if hole and size//3 <= x < size-size//3 and size//3 <= y < size-size//3:
                continue
            for axes in permutations(range(3)):
                point = np.array([x + copy*(size+2), y, z])
                vertices = [tuple(point)]
                for axis in axes:
                    point = point.copy()
                    point[axis] += 1
                    vertices.append(tuple(point))
                if np.linalg.det(np.diff(np.asarray(vertices), axis=0)) < 0:
                    vertices[1], vertices[2] = vertices[2], vertices[1]
                for v in vertices:
                    if v not in points:
                        number = raw.Add(MeshPoint(Pnt(*map(float, v))))
                        points[v] = number
                        lattice[number.nr - 1] = v
                raw.Add(Element3D(1 if x < size//2 else 2, [points[v] for v in vertices]))
    return ng.Mesh(raw), lattice


def _relative_curl(mesh, lattice, space):
    # Stokes incidence of the lowest-order HCurl space with zero tangential wall trace.
    # Assemble in actual RT0 coordinates by comparing integral normal fluxes.
    owners = {}
    for element in mesh.Elements():
        for face in element.faces:
            owners.setdefault(face.nr, []).append(element.nr)
    wall_edges = {tuple(sorted(edge)) for face, cells in owners.items() if len(cells) == 1
                  for edge in combinations([v.nr for v in mesh.faces[face].vertices], 2)}
    edges = {}
    columns = []
    cut = []
    active_rows = {dof: i for i, dof in enumerate(space.ActiveDofs)}
    for face, cells in owners.items():
        if len(cells) != 2:
            continue
        node = mesh.faces[face]
        vertices = sorted(v.nr for v in node.vertices)
        coords = np.asarray([lattice[v] for v in vertices])
        normal = np.cross(coords[1]-coords[0], coords[2]-coords[0])
        a = cells[0]
        columns.append((face, vertices, normal, coords, a))
    elements = list(mesh.Elements())
    curl_entries = []
    for face, vertices, normal, coords, a in columns:
        opposite, = {v.nr for v in elements[a].vertices} - set(vertices)
        outward = -np.sign(normal @ (np.asarray(lattice[opposite])-coords[0]))
        dof, = space.Space.GetDofNrs(ng.NodeId(ng.FACE, face))
        i = active_rows[dof]
        factor = outward / space.Incidence[a, i]
        for left, right in zip(vertices, vertices[1:] + vertices[:1]):
            key = tuple(sorted((left, right)))
            if key not in wall_edges:
                j = edges.setdefault(key, len(edges))
                curl_entries.append((i, j, factor * (1 if left < right else -1)))
        # An axial cross-section of one arm of each square ring.
        if np.all(coords[:, 0] % 5 == 1) and coords[:, 1].max() <= 1:
            cut.append((coords[0, 0]//5, i, np.sign(normal[0]) / factor))
    curl = np.zeros((len(space.ActiveDofs), len(edges)))
    for row, col, value in curl_entries:
        curl[row, col] = value
    cuts = np.zeros((2, len(space.ActiveDofs)))
    for component, row, value in cut:
        cuts[component, row] = value
    return curl, cuts


def test_disconnected_handles_require_linked_current_modes():
    mesh, lattice = _mesh(copies=2)
    space = TetrahedralCurrentSpace(mesh, {"inner": 4e6, "outer": 8e6})
    loops = null_space(space.Incidence.toarray())
    curl, cut = _relative_curl(mesh, lattice, space)
    assert space.Components == 2
    assert loops.shape[1] == space.Dimension
    assert np.linalg.norm(space.Incidence @ curl) < 1e-12
    assert np.linalg.matrix_rank(curl) == space.Dimension - 2
    assert np.linalg.norm(cut @ curl) < 1e-12
    assert np.linalg.matrix_rank(cut @ loops, tol=1e-10) == 2


def test_insulating_cells_exclude_current_and_resistance_uses_local_sigma():
    mesh, _ = _mesh(size=6, levels=2)
    currents = TetrahedralCurrentSpace(mesh, {"inner": 4e6, "outer": 0.0})
    active = set(currents.ActiveDofs)
    for element in mesh.Elements(ng.VOL):
        if element.mat == "outer":
            assert active.isdisjoint(currents.Space.GetDofNrs(element))
    state = np.random.default_rng(201).standard_normal(len(active))
    j = ng.GridFunction(currents.Space)
    j.vec.FV().NumPy()[currents.ActiveDofs] = state
    expected = ng.Integrate(ng.InnerProduct(j, j), mesh,
                            definedon=mesh.Materials("inner"), order=4)/4e6
    np.testing.assert_allclose(state @ currents.Resistance @ state, expected, rtol=1e-12)


def test_current_step_matches_independent_null_space_solve():
    mesh, _ = _mesh()
    space = TetrahedralCurrentSpace(mesh, {"inner": 4e6, "outer": 8e6})
    inductance = space.Inductance(Backend="cpu", Compression="dense")
    compressed = space.Inductance(Backend="cpu", Compression="hmatrix")
    h = 0.02
    reference = space.Resistance.toarray() + inductance/h
    loops = null_space(space.Incidence.toarray())
    rng = np.random.default_rng(83)
    rhs, probe = rng.standard_normal((2, reference.shape[0]))
    wanted = loops @ np.linalg.solve(loops.T @ reference @ loops, loops.T @ rhs)
    operator = CurrentStepOperator(space, compressed, h)
    actual, stats = operator.Solve(rhs)
    assert stats["true_relative_residual"] <= 1e-6
    assert stats["divergence_residual"] <= 1e-6
    np.testing.assert_allclose(actual, wanted, rtol=1e-6, atol=1e-7*np.linalg.norm(wanted))
    np.testing.assert_allclose(operator.Apply(probe), reference @ probe,
                               rtol=1e-6, atol=1e-12)
    np.testing.assert_allclose(rhs @ operator.Apply(probe), probe @ operator.Apply(rhs),
                               rtol=1e-12)


def test_sampled_mutual_energy_matches_reciprocal_dipole_potential():
    # Separate points isolate the Green sign and units from singular quadrature.
    targets = np.array([[0.5, 0.8, 1.2], [1.1, 0.3, -0.7]])
    sources = np.array([[0.2, 0.1, 0.0], [-0.4, 0.2, 0.1], [0.1, -0.5, 0.3]])
    weights_m = np.array([0.13, 0.6])
    weights_j = np.array([0.3, 0.1, 0.8])
    m = np.array([[2., 3., -1.], [1., 4., -2.]])
    j = np.array([[3., -1., 2.], [5., 2., -3.], [-1., 1., 4.]])
    coupling = MagnetizationCurrentCoupling(
        MagnetizationBasis(targets, weights_m, m[None, :, :]),
        VolumeCurrentBasis(sources, weights_j, j[None, :, :]),
        mu=1.0,
    )
    energy = 0.0
    for target, magnetization, weight_m in zip(targets, m, weights_m):
        for source, current, weight_j in zip(sources, j, weights_j):
            displacement = source - target
            potential = np.cross(magnetization, displacement)
            potential /= 4*np.pi*np.linalg.norm(displacement)**3
            energy += weight_m * weight_j * np.dot(current, potential)
    np.testing.assert_allclose(coupling[0, 0], energy, rtol=1e-12, atol=0)

def test_native_overlap_coupling_matches_independent_duffy_integral():
    from radia._radia_pybind import _HDivCurrentCoupling

    vertices = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    targets = np.array([[0.21, 0.19, 0.18], [0.32, 0.13, 0.17]])
    weighted_shapes = np.array([[0.2, -0.4, 0.1], [-0.3, 0.5, 0.2]])
    coupling = _HDivCurrentCoupling(
        [0, 1, 2], targets.ravel(), weighted_shapes.ravel(), vertices.ravel(),
        [0, 1, 2, 3], [1., 1., 0., 0.], [0, 1, -1, -1], 2,
    )
    nodes, weights = np.polynomial.legendre.leggauss(36)
    q = (nodes+1)/2
    w = weights/2
    u, v, r = np.meshgrid(q, q, q, indexing="ij")
    uvw = (w[:, None, None] * w[None, :, None] * w[None, None, :]).ravel()
    radial = u.ravel()[:, None]
    v, r = v.ravel()[:, None], r.ravel()[:, None]
    oracle = np.zeros((2, 2))
    for i, (x, m) in enumerate(zip(targets, weighted_shapes)):
        for face in combinations(vertices, 3):
            a, b, c = np.asarray(face) - x
            ray = (1-v)*a + v*(1-r)*b + v*r*c
            y = x + radial*ray
            # r^2 from the radial Jacobian cancels the field's 1/r^2.
            jacobian = abs(np.linalg.det(np.array([a, b, c]))) * v[:, 0]
            scale = uvw * jacobian / (4*np.pi*np.linalg.norm(ray, axis=1)**3)
            for j in range(2):
                field = np.cross(y - vertices[j], -ray)
                oracle[i, j] += np.dot(field @ m, scale)
    actual = np.array([[coupling.GetEntry(i, j) for j in range(2)] for i in range(2)])
    np.testing.assert_allclose(actual, oracle, rtol=3e-7, atol=1e-10)
    shifted = _HDivCurrentCoupling(
        [0, 1, 2], targets.ravel(), weighted_shapes.ravel(),
        (vertices + [0.05, 0.1, 0.02]).ravel(),
        [0, 1, 2, 3], [1., 1., 0., 0.], [0, 1, -1, -1], 2,
    )
    assert abs(shifted.GetEntry(1, 1) - actual[1, 1]) > 1e-4
    np.testing.assert_allclose(coupling.GetEntry(1, 1), actual[1, 1], rtol=1e-12)
    coupling.Build()
    x = np.array([1., -2.])
    y = np.array([-1., 0.5])
    np.testing.assert_allclose(coupling.Apply(x), actual @ x, rtol=1e-12)
    np.testing.assert_allclose(coupling.Apply(y, transpose=True), actual.T @ y, rtol=1e-12)

def test_mapped_bdm_current_coupling_uses_one_reciprocal_operator():
    mesh, _ = _mesh()
    currents = TetrahedralCurrentSpace(mesh, {"inner": 4e6, "outer": 8e6})
    magnetization = ng.HDiv(mesh, order=1)
    inductance = currents.Inductance(Backend="cpu", Compression="hmatrix")
    step = CurrentStepOperator(currents, inductance, 0.02)
    coupling = currents.MagnetizationCoupling(magnetization, Backend="cpu", quadrature_order=2)
    rng = np.random.default_rng(53)
    m = rng.standard_normal(magnetization.ndof)
    j = rng.standard_normal(len(currents.ActiveDofs))
    reference_row = np.array([coupling.GetEntry(0, k) for k in range(len(j))])
    applied = coupling.Apply(j)
    np.testing.assert_allclose(applied[0], reference_row @ j, rtol=1e-7, atol=1e-12)
    load = coupling.Apply(m, transpose=True)
    np.testing.assert_allclose(m @ applied, j @ load, rtol=1e-12, atol=1e-12)
    current, diagnostics = step.Solve(load)
    assert diagnostics["true_relative_residual"] <= 1e-6
    assert m @ coupling.Apply(current) > 0


def test_mapped_bdm_coupling_preserves_physical_orientation():
    from radia._radia_pybind import _HDivCurrentCoupling

    mesh, _ = _mesh()
    currents = TetrahedralCurrentSpace(mesh, {"inner": 4e6, "outer": 8e6})
    magnetic = ng.HDiv(mesh, order=1)
    coupling = currents.MagnetizationCoupling(magnetic, Backend="cpu", quadrature_order=2)
    physical_m = np.array([0.3, -0.7, 1.1])
    field = ng.GridFunction(magnetic)
    field.Set(ng.CoefficientFunction(tuple(physical_m)))
    points, weighted = [], []
    rule = ng.IntegrationRule(ng.ET.TET, 2)
    for cell in mesh.Elements(ng.VOL):
        trafo = mesh.GetTrafo(cell)
        for ip in rule:
            mapped = trafo(*ip.point)
            points.extend(mapped.point)
            weighted.extend(physical_m*(mapped.measure*ip.weight))
    vertices, tets, coefficients, dofs, size = currents._geometry
    direct = _HDivCurrentCoupling(
        [0, len(points)//3], points, weighted, vertices.ravel(), tets.ravel(),
        coefficients.ravel(), dofs.ravel(), size,
    )
    expected = np.array([direct.GetEntry(0, j) for j in range(size)])
    actual = coupling.Apply(field.vec.FV().NumPy(), transpose=True)
    np.testing.assert_allclose(actual, expected, rtol=1e-7, atol=1e-12)

def test_rectangular_aca_uses_both_coordinate_permutations():
    from radia._radia_pybind import _HDivCurrentCoupling

    nm, nj = 32, 24
    rng = np.random.default_rng(159)
    clean_tet = 0.03*np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    vertices = (clean_tet[None, :, :] + rng.random((nj, 1, 3))*0.2).reshape(-1, 3)
    targets = rng.random((nm, 3))*0.4 + np.array([3., 0.7, 0.3])
    coeff = np.zeros((nj, 4))
    coeff[:, 0] = 1.
    dofs = -np.ones((nj, 4), dtype=int)
    dofs[:, 0] = np.arange(nj)
    kernel = _HDivCurrentCoupling(
        list(range(nm+1)), targets.ravel(), np.tile([0.2, -0.4, 1.], nm),
        vertices.ravel(), np.arange(4*nj), coeff.ravel(), dofs.ravel(), nj,
    )
    entries = np.array([[kernel.GetEntry(i, j) for j in range(nj)] for i in range(nm)])
    kernel.Build(tolerance=1e-8, leaf_size=4)
    stats = kernel.GetStatistics()
    assert stats["n_lowrank"] > 0, stats
    x, y = rng.standard_normal(nj), rng.standard_normal(nm)
    for actual, expected in ((kernel.Apply(x), entries @ x),
                             (kernel.Apply(y, transpose=True), entries.T @ y)):
        relative = np.linalg.norm(actual-expected)/np.linalg.norm(expected)
        assert relative <= 1e-6, relative
