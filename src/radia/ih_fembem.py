"""Volume FEM-BEM geometry for induction-heated workpieces."""

from collections import Counter
from operator import index

import ngsolve as ng
import numpy as np
from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt
from scipy.spatial import Delaunay


def _cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def _area(polygon):
    return 0.5 * _cross(polygon, np.roll(polygon, -1, axis=0)).sum()


def _inside(polygon, points):
    inside = np.zeros(len(points), dtype=bool)
    for a, b in zip(polygon, np.roll(polygon, -1, axis=0)):
        if a[1] != b[1]:
            x = a[0] + (b[0] - a[0]) * (points[:, 1] - a[1]) / (b[1] - a[1])
            inside ^= ((a[1] > points[:, 1]) != (b[1] > points[:, 1])) & (points[:, 0] < x)
    return inside


def _check_rings(rings, tolerance):
    """Reject nonadjacent intersections, including contacts between rings."""
    count = len(rings[0])
    starts = np.vstack(rings)
    ends = np.vstack([np.roll(r, -1, axis=0) for r in rings])
    ids = np.arange(len(starts))
    for i, (a, b) in enumerate(zip(starts, ends)):
        local = i % count
        following = i - local + (local + 1) % count
        previous = i - local + (local - 1) % count
        candidates = (ids > i) & (ids != following) & (ids != previous)
        candidates &= np.all(
            (np.minimum(a, b) <= np.maximum(starts, ends) + tolerance)
            & (np.maximum(a, b) >= np.minimum(starts, ends) - tolerance),
            axis=1,
        )
        c, d = starts[candidates], ends[candidates]
        ab, cd = b - a, d - c
        eps_ab = tolerance * np.linalg.norm(ab)
        eps_cd = tolerance * np.linalg.norm(cd, axis=1)
        u, v = _cross(ab, c - a), _cross(ab, d - a)
        w, x = _cross(cd, a - c), _cross(cd, b - c)
        same_ab = ((u > eps_ab) & (v > eps_ab)) | ((u < -eps_ab) & (v < -eps_ab))
        same_cd = ((w > eps_cd) & (x > eps_cd)) | ((w < -eps_cd) & (x < -eps_cd))
        if np.any(~same_ab & ~same_cd):
            raise ValueError("Meridian layer rings intersect or touch")


def _meridian_cells(polygon, thicknesses, spacing):
    scale = max(np.ptp(polygon, axis=0))
    tolerance = 64 * np.finfo(float).eps * scale
    edges = np.roll(polygon, -1, axis=0) - polygon
    lengths = np.linalg.norm(edges, axis=1)
    if np.any(lengths <= tolerance) or abs(_area(polygon)) <= tolerance * scale:
        raise ValueError("Degenerate meridian polygon")
    if _area(polygon) < 0:
        polygon = polygon[::-1]
        edges = np.roll(polygon, -1, axis=0) - polygon
        lengths = np.linalg.norm(edges, axis=1)
    directions = edges / lengths[:, None]
    normals = np.column_stack((-directions[:, 1], directions[:, 0]))
    previous = np.roll(normals, 1, axis=0)
    denominator = 1 + np.sum(previous * normals, axis=1)
    if np.any(denominator <= 64 * np.finfo(float).eps):
        raise ValueError("Meridian has a reversing edge")
    miters = (previous + normals) / denominator[:, None]

    depth = thicknesses.sum()
    offsets = miters.copy()
    targets = np.minimum(0.4 * lengths, 0.45)
    for _ in range(3000):
        inner = polygon + depth * offsets
        bad = np.sum((np.roll(inner, -1, axis=0) - inner) * directions, axis=1) < targets
        if not bad.any():
            break
        nearby = bad | np.roll(bad, 1) | np.roll(bad, -1) | np.roll(bad, 2) | np.roll(bad, -2)
        move = (nearby | np.roll(nearby, 1))[:, None] * 0.5
        average = 0.5 * (np.roll(inner, 1, axis=0) + np.roll(inner, -1, axis=0))
        adjusted = (1 - move) * inner + move * average
        adjusted = np.where(move > 0, 0.9 * adjusted + 0.1 * (polygon + depth * miters), adjusted)
        offsets = (adjusted - polygon) / depth
    else:
        raise ValueError("Meridian layer smoothing did not converge")

    rings = [polygon + d * offsets for d in np.r_[0, np.cumsum(thicknesses)]]
    inner = rings[-1]
    if any(np.any(ring[:, 0] <= 0) for ring in rings):
        raise ValueError("Meridian layers must stay off the rotation axis")
    count = len(polygon)
    quads = np.array([
        [layer * count + i, layer * count + (i + 1) % count,
         (layer + 1) * count + (i + 1) % count, (layer + 1) * count + i]
        for layer in range(len(thicknesses)) for i in range(count)
    ])
    ring_points = np.vstack(rings)
    sides = np.roll(ring_points[quads], -1, axis=1) - ring_points[quads]
    if np.any(_cross(sides, np.roll(sides, -1, axis=1)) <= tolerance * scale):
        raise ValueError("Meridian layer cell has a non-positive corner Jacobian")
    _check_rings(rings, tolerance)

    lower, upper = inner.min(axis=0), inner.max(axis=0)
    grid = np.array([
        (r + (row % 2) * spacing / 2, z)
        for row, z in enumerate(np.arange(lower[1], upper[1], spacing * 0.866))
        for r in np.arange(lower[0], upper[0], spacing)
    ])
    grid = grid[_inside(inner, grid)]
    samples = np.vstack((inner, 0.5 * (inner + np.roll(inner, -1, axis=0))))
    distances = np.array([np.linalg.norm(samples - point, axis=1).min() for point in grid])
    core = np.vstack((inner, grid[distances > 0.6 * spacing]))

    def triangulate():
        cells = Delaunay(core).simplices
        return cells[_inside(inner, core[cells].mean(axis=1))]

    triangles = triangulate()
    for step in range(60):
        neighbors = [set() for _ in core]
        for cell in triangles:
            for i in range(3):
                neighbors[cell[i]].update((cell[i - 1], cell[i - 2]))
        for i in range(count, len(core)):
            if not neighbors[i]:
                raise ValueError("Meridian core contains an isolated point")
            core[i] = core[list(neighbors[i])].mean(axis=0)
        if step % 20 == 19:
            triangles = triangulate()

    areas = np.array([_area(core[cell]) for cell in triangles])
    triangles[areas < 0] = triangles[areas < 0, ::-1]
    triangles = triangles[np.abs(areas) > tolerance * scale]
    edges = Counter(
        tuple(sorted((a, b)))
        for cell in triangles for a, b in zip(cell, np.roll(cell, -1))
    )
    boundary = {tuple(sorted((i, (i + 1) % count))) for i in range(count)}
    if {edge for edge, n in edges.items() if n == 1} != boundary or max(edges.values(), default=0) > 2:
        raise ValueError("Meridian core does not preserve the inner layer edges")
    if abs(abs(areas).sum() - _area(inner)) > 1e-10 * _area(inner):
        raise ValueError("Meridian core triangles do not cover the inner ring")
    return np.vstack((*rings[:-1], core)), quads, triangles + len(thicknesses) * count


def RevolveLayeredMesh(meridian, thicknesses, spacing, planes, *, curve_order=3):
    """Mesh a closed (radius, axial position) polygon in metres, with an open bore.

    Supply each polygon vertex once, in boundary order. Layer thicknesses are
    increments going inward. Two adjacent azimuthal sectors form one rotation
    period. The first period has boundary name 'rotation_section'.
    """
    planes = index(planes)
    curve_order = index(curve_order)
    if planes < 6 or planes % 2 or curve_order < 1:
        raise ValueError("Use an even number of planes >= 6 and a positive curve order")
    polygon = np.asarray(meridian, dtype=float)
    thicknesses = np.asarray(thicknesses, dtype=float)
    if (polygon.ndim != 2 or polygon.shape[1] != 2 or len(polygon) < 3
            or not np.isfinite(polygon).all() or np.any(polygon[:, 0] <= 0)):
        raise ValueError("Meridian must be a finite polygon at positive radius")
    if (thicknesses.ndim != 1 or not len(thicknesses)
            or not np.isfinite(thicknesses).all() or np.any(thicknesses <= 0)
            or not np.isfinite(spacing) or spacing <= 0):
        raise ValueError("Layer thicknesses and core spacing must be positive and finite")
    # Retain the reference mesher's millimetre scale for Delaunay tie-breaking.
    points, quads, triangles = _meridian_cells(
        polygon / 0.001, thicknesses / 0.001, spacing / 0.001)
    points *= 0.001
    raw = Mesh(dim=3)
    raw.SetMaterial(1, "workpiece")
    for i, name in enumerate(("rotation_section", "surface"), start=1):
        raw.Add(FaceDescriptor(bc=i, domin=1, surfnr=i))
        raw.SetBCName(i - 1, name)
    nodes = {}
    angle = 2 * np.pi / planes
    for sector in (*range(0, planes, 2), *range(1, planes, 2)):
        cosine, sine = np.cos(sector * angle), np.sin(sector * angle)
        nodes[sector] = [raw.Add(MeshPoint(Pnt(r * cosine, r * sine, z))) for r, z in points]
    cells = [*quads, *triangles]
    for sector in range(planes):
        first = nodes[sector]
        second = nodes[(sector + 1) % planes]
        for cell in cells:
            raw.Add(Element3D(1, [second[i] for i in cell] + [first[i] for i in cell]))
        for i in range(len(polygon)):
            j = (i + 1) % len(polygon)
            raw.Add(Element2D(1 if sector < 2 else 2, [first[i], second[i], second[j], first[j]]))

    mesh = ng.Mesh(raw)
    midpoint = ng.GridFunction(ng.L2(mesh, order=0))
    midpoint.vec.FV().NumPy()[:] = np.repeat((np.arange(planes) + 0.5) * angle, len(cells))
    x, y = ng.x, ng.y
    factor = (x * ng.cos(midpoint) + y * ng.sin(midpoint)) / (ng.sqrt(x*x + y*y) * np.cos(angle / 2))
    deformation = ng.GridFunction(ng.VectorH1(mesh, order=curve_order))
    deformation.Set(ng.CF(((factor - 1) * x, (factor - 1) * y, 0)), dual=False)
    mesh.SetDeformation(deformation)
    jacobian = ng.Det(ng.specialcf.JacobianMatrix(3))
    if ng.Integrate(ng.IfPos(jacobian, 0, 1), mesh, order=6 * curve_order) != 0:
        raise ValueError("Revolved mesh has a non-positive sampled volume Jacobian")
    return mesh



def _csr(matrix):
    from scipy.sparse import csr_matrix

    i, j, values = matrix.COO()
    return csr_matrix((np.asarray(values), (np.asarray(i), np.asarray(j))),
                      shape=(matrix.height, matrix.width))


def _rotation_orbits(space, region, periods):
    elements = [element.dofs for element in space.Elements(region)]
    if not elements or len(elements) % periods:
        raise ValueError("Space does not have matching rotation periods")
    width = len(elements) // periods
    occurrences = np.array([
        [dof for dofs in elements[k * width:(k + 1) * width] for dof in dofs]
        for k in range(periods)
    ])
    values, first = np.unique(occurrences[0], return_index=True)
    first = first[(values >= 0) & ~np.isin(values, occurrences[1])]
    orbits = occurrences[:, first]
    used = np.unique(occurrences[occurrences >= 0])
    if np.any(orbits < 0) or orbits.size != len(used) or len(np.unique(orbits)) != orbits.size:
        raise ValueError("DOF rotation does not form disjoint cyclic orbits")
    return orbits


def _rotation_blocks(matrix, rows, cols, name):
    """Read the first block row and verify every signed offset against it."""
    periods = len(rows)
    reference = matrix[rows[0]][:, cols.ravel()]
    blocks = [reference[:, k * cols.shape[1]:(k + 1) * cols.shape[1]]
              for k in range(periods)]
    scale = abs(matrix).max()
    # A whole block row contains the expected offsets in cyclic order.
    for k, row in enumerate(rows[1:], start=1):
        delta = matrix[row][:, np.roll(cols, -k, axis=0).ravel()] - reference
        if abs(delta).max() > 1e-9 * scale:
            raise ValueError(f"{name} fails signed rotation symmetry in period {k}")
    return blocks


def _check_revolved_boundary(mesh, planes):
    elements = list(mesh.Elements(ng.VOL))
    if not elements or len(elements) % planes:
        raise ValueError("Volume element count does not match the rotation plane count")
    per_sector = len(elements) // planes
    owners = {}
    counts = Counter()
    for i, element in enumerate(elements):
        for face in element.faces:
            counts[face.nr] += 1
            owners[face.nr] = i // per_sector
    if max(counts.values()) > 2:
        raise ValueError("Revolved volume has a non-manifold face")
    exterior = {face for face, count in counts.items() if count == 1}
    labelled = set()
    sectors = Counter()
    for element in mesh.Elements(ng.BND):
        face, = element.faces
        if face.nr not in exterior or face.nr in labelled:
            raise ValueError("Revolved boundary face is duplicated or is not exterior")
        sector = owners[face.nr]
        expected = "rotation_section" if sector < 2 else "surface"
        if element.mat != expected:
            raise ValueError("Boundary labels must select exactly one rotation period")
        sectors[sector] += 1
        labelled.add(face.nr)
    if labelled != exterior or len(sectors) != planes or len(set(sectors.values())) != 1:
        raise ValueError("Revolved mesh is missing exterior faces or rotation sectors")


class _RevolvedBoundary:
    """Geometry-only Neumann-to-Dirichlet map in volume DOF rotation orbits."""

    def __init__(self, mesh, order, planes, *, dense_bytes_limit):
        from scipy.linalg import solve
        from scipy.sparse import csr_matrix

        from ngsolve.bem import LaplaceDL, LaplaceSL

        _check_revolved_boundary(mesh, planes)
        self.mesh = mesh
        periods = planes // 2
        surface = mesh.Boundaries("rotation_section|surface")
        self.volume = volume = ng.HCurl(mesh, order=order)
        self.flux = flux = ng.Compress(ng.SurfaceL2(
            mesh, order=order - 1, dual_mapping=True, definedon=surface))
        potential = ng.H1(mesh, order=order, definedon=surface)
        self.flux_orbits = flux_orbits = _rotation_orbits(flux, ng.BND, periods)
        potential_orbits = _rotation_orbits(potential, ng.BND, periods)
        n_flux, n_potential = flux_orbits.shape[1], potential_orbits.shape[1]
        estimated_bytes = 64 * periods * (n_flux + n_potential)**2
        if estimated_bytes > dense_bytes_limit:
            raise ValueError(
                f"Revolved dense boundary estimate {estimated_bytes:,} bytes exceeds "
                f"the limit {dense_bytes_limit:,} for {flux.ndof:,} flux DOFs "
                f"and {potential_orbits.size:,} potential DOFs"
            )
        u, _ = volume.TnT()
        l, w = flux.TnT()
        f, g = potential.TnT()
        normal = ng.specialcf.normal(3)
        boundary = ng.ds("rotation_section|surface", bonus_intorder=2)
        mass_rule = ng.ds("rotation_section|surface", bonus_intorder=4)
        section = ng.ds("rotation_section", bonus_intorder=2)

        def mixed(trial, test, integrand):
            form = ng.BilinearForm(trialspace=trial, testspace=test)
            form += integrand
            return _csr(form.Assemble().mat)

        mass_form = ng.BilinearForm(l.Trace() * w.Trace() * mass_rule).Assemble()
        mass = _csr(mass_form.mat)
        # SurfaceL2 is discontinuous, so invert only the individual face blocks.
        face_dofs = [np.asarray(el.dofs) for el in flux.Elements(ng.BND)]
        rows, cols, values = [], [], []
        for dofs in face_dofs:
            block = mass[dofs][:, dofs].toarray()
            rows.extend(np.repeat(dofs, len(dofs)))
            cols.extend(np.tile(dofs, len(dofs)))
            values.extend(solve(block, np.eye(len(dofs)), assume_a="pos").ravel())
        self.inverse_flux_mass = csr_matrix((values, (rows, cols)), shape=mass.shape)
        trace = (self.inverse_flux_mass @ mixed(
            volume, flux, ng.curl(u).Trace() * normal * w.Trace() * mass_rule)).tocsr()
        trace.data[abs(trace.data) < 1e-12 * abs(trace.data).max()] = 0
        trace.eliminate_zeros()
        self.trace = trace
        self.volume_orbits = _rotation_orbits(volume, ng.VOL, periods)
        self.trace_blocks = _rotation_blocks(trace, flux_orbits, self.volume_orbits, "Normal curl trace")

        def surface_curl(field):
            return ng.Cross(ng.grad(field).Trace(), normal)

        single = _csr((LaplaceSL(l * boundary, use_fmm=False) * w * section).mat)[flux_orbits[0]]
        double = _csr((LaplaceDL(f * boundary, use_fmm=False) * w * section).mat)[flux_orbits[0]]
        coupling = double + 0.5 * mixed(potential, flux, f.Trace() * w.Trace() * mass_rule)[flux_orbits[0]]
        hyper = _csr((LaplaceSL(surface_curl(f) * boundary, use_fmm=False)
                      * surface_curl(g) * section).mat)
        active = [k for k, row in enumerate(potential_orbits) if hyper[row].nnz]
        hyper_blocks = [
            sum(hyper[potential_orbits[r]][:, potential_orbits[(k + r) % periods]]
                for r in active).toarray()
            for k in range(periods)
        ]
        measure = np.asarray(ng.LinearForm(g.Trace() * boundary).Assemble().vec)[potential_orbits[0]]
        single_blocks = [single[:, col].toarray() for col in flux_orbits]
        coupling_blocks = [coupling[:, col].toarray() for col in potential_orbits]
        singles = np.fft.ifft(single_blocks, axis=0) * periods
        couplings = np.fft.ifft(coupling_blocks, axis=0) * periods
        hypers = np.fft.ifft(hyper_blocks, axis=0) * periods
        hypers[0] += np.outer(measure, measure) / measure.sum()
        self.symbols = np.empty_like(singles)
        for k, (v, t, w) in enumerate(zip(singles, couplings, hypers)):
            w = (w + w.conj().T) / 2
            symbol = v + t @ solve(w, t.conj().T, assume_a="her")
            self.symbols[k] = (symbol + symbol.conj().T) / 2

    def Apply(self, flux):
        values = np.fft.fft(flux[self.flux_orbits], axis=0)
        values = np.fft.ifft(np.einsum("mij,mj->mi", self.symbols, values), axis=0)
        result = np.empty_like(flux)
        result[self.flux_orbits] = values if np.iscomplexobj(flux) else values.real
        return result



def _drive_vector(boundary, impressed_h, impressed_a, loop_h, loop_a):
    """Return the incident load and eliminated circulation update.

    A coefficients are in T m, and H coefficients in A/m.
    """
    mesh, volume, flux = boundary.mesh, boundary.volume, boundary.flux
    region = mesh.Boundaries("rotation_section|surface")
    normal = ng.specialcf.normal(3)
    test = volume.TestFunction()
    flux_test = flux.TestFunction()
    order = 2 * volume.globalorder + 2
    rule = ng.comp.IntegrationRuleSpaceSurface(mesh, order=order, definedon=region)
    flux_rules = rule.GetIntegrationRules()

    def load(space, coefficient):
        def assemble(part):
            form = ng.LinearForm(space)
            integral = ng.SymbolicLFI(part, ng.BND, simd_evaluate=False, definedon=region)
            for kind, quadrature in flux_rules.items():
                integral.SetIntegrationRule(kind, quadrature)
            form += integral
            return form.Assemble().vec.FV().NumPy().copy()

        result = assemble(coefficient.real)
        return result + 1j * assemble(coefficient.imag) if coefficient.is_complex else result

    def normal_flux(field):
        rhs = load(flux, (field * normal) * flux_test.Trace())
        return boundary.inverse_flux_mass @ rhs

    def tangential_load(field):
        return load(volume, -ng.Cross(normal, field) * test.Trace())

    def surface_pair(a, h):
        return -ng.Integrate(ng.Cross(a, h) * normal * ng.ds(
            "rotation_section|surface", intrules=flux_rules), mesh)

    mu0 = 4e-7 * np.pi
    incident_flux, loop_flux = map(normal_flux, (impressed_h, loop_h))
    loop_air = boundary.Apply(loop_flux)
    incident_air = boundary.Apply(incident_flux)
    self_flux = surface_pair(loop_a / mu0, loop_h) - loop_flux @ loop_air
    if not np.isfinite(self_flux) or np.real(self_flux) <= 0 or np.imag(self_flux) != 0:
        raise ValueError("Auxiliary loop must have positive real flux")
    cross_flux = surface_pair(impressed_a / mu0, loop_h) - loop_flux @ incident_air
    loop_load = tangential_load(loop_h) + boundary.trace.T @ loop_air
    rhs = tangential_load(impressed_h) + boundary.trace.T @ incident_air
    return rhs - loop_load * (cross_flux / self_flux), loop_load / np.sqrt(mu0 * self_flux)



class _HarmonicFactor:
    """Complex volume factor used only inside the rotation preconditioner."""

    def __init__(self, stiffness, mass):
        from scipy.sparse.linalg import splu

        self.factor = splu((stiffness + 1j * mass).tocsc(),
                           permc_spec="MMD_AT_PLUS_A",
                           options={"SymmetricMode": True}, diag_pivot_thresh=0.)

    def Solve(self, rhs, *, transpose=False):
        return self.factor.solve(rhs, trans="T" if transpose else "N")

def _symbol(blocks, harmonic):
    periods = len(blocks)
    return sum(block * np.exp(2j * np.pi * harmonic * k / periods)
               for k, block in enumerate(blocks) if block.nnz)


class _RotationInverse:
    def __init__(self, boundary, stiffness, mass, loop):
        from scipy.linalg import block_diag
        from scipy.sparse import csr_matrix, vstack

        self.orbits = orbits = boundary.volume_orbits
        self.size = stiffness.shape[0]
        periods = len(orbits)
        stiffness_blocks = _rotation_blocks(stiffness, orbits, orbits, "Curl stiffness")
        mass_blocks = _rotation_blocks(mass, orbits, orbits, "Conductive mass")
        if not np.allclose(loop[orbits], loop[orbits[0]], rtol=1e-9, atol=1e-9 * abs(loop).max()):
            raise ValueError("Auxiliary loop violates signed rotation symmetry")
        self.factors = []
        mu0 = 4e-7 * np.pi
        for harmonic in range(periods // 2 + 1):
            k, m = (_symbol(blocks, harmonic) for blocks in (stiffness_blocks, mass_blocks))
            if harmonic == 0 or 2 * harmonic == periods:
                k, m = k.real, m.real
            factor = _HarmonicFactor(k, m)
            trace = _symbol(boundary.trace_blocks, harmonic)
            air = boundary.symbols[harmonic] / mu0
            if harmonic == 0:
                trace = vstack([trace, csr_matrix(loop[orbits[0]] * np.sqrt(periods))]).tocsr()
                air = block_diag(air, 1)
            response = np.column_stack([
                trace @ factor.Solve(trace[i:i + 64].conjugate().T.toarray())
                for i in range(0, trace.shape[0], 64)
            ])
            correction = np.linalg.solve(np.eye(len(air)) + air @ response, air)
            self.factors.append((factor, trace, correction))

    def __call__(self, rhs):
        values = np.fft.fft(rhs[self.orbits], axis=0)
        periods = len(values)
        for harmonic in range(periods):
            transpose = harmonic > periods // 2
            factor, trace, correction = self.factors[periods - harmonic if transpose else harmonic]
            if transpose:
                trace, correction = trace.conjugate(), correction.T
            z = factor.Solve(values[harmonic], transpose=transpose)
            values[harmonic] = z - factor.Solve(
                trace.conj().T @ (correction @ (trace @ z)), transpose=transpose)
        result = np.zeros(self.size, dtype=complex)
        result[self.orbits] = np.fft.ifft(values, axis=0)
        return result



class VolumeFEMBEMSource:
    """Induction heat source for a layered, revolved conducting workpiece.

    The mesh must retain the element order from RevolveLayeredMesh. Incident
    and auxiliary-loop fields are supplied as NGSolve coefficient functions.
    The temperature-dependent material supplies Conductivity and Reluctivity.
    """

    def __init__(self, mesh, material, frequency, impressed_h, impressed_a, *,
                 loop_h, loop_a, planes, order=2, dense_bytes_limit=2**30,
                 nonlinear_tolerance=1e-3):
        if not np.isfinite(frequency) or frequency <= 0:
            raise ValueError("Frequency must be positive and finite")
        if planes < 6 or planes % 2 or order < 1:
            raise ValueError("Invalid rotation plane count or finite element order")
        if not 0 < nonlinear_tolerance < 1:
            raise ValueError("Nonlinear tolerance must be between zero and one")
        self.mesh = mesh
        self.material = material
        self.frequency = frequency
        self.order = order
        self.nonlinear_tolerance = nonlinear_tolerance
        self.boundary = _RevolvedBoundary(mesh, order, planes, dense_bytes_limit=dense_bytes_limit)
        self.UpdateDrive(impressed_h, impressed_a, loop_h=loop_h, loop_a=loop_a)
        self.gf = None
        self.loss = None
        self.power = None
        self.update_work = None

    def UpdateDrive(self, impressed_h, impressed_a, *, loop_h, loop_a):
        self.gf = self.loss = self.power = self.update_work = None
        self._rhs = self._loop = None
        self._rhs, self._loop = _drive_vector(
            self.boundary, impressed_h, impressed_a, loop_h, loop_a)
        if not np.isfinite(self._rhs).all() or not np.isfinite(self._loop).all():
            self._rhs = self._loop = None
            raise ValueError("Workpiece drive must be finite")

    def Update(self, temperature, *, initial_relative_permeability=None):
        """Solve at the prescribed temperature and publish the accepted state."""
        self.gf = self.loss = self.power = self.update_work = None
        if self._rhs is None:
            raise RuntimeError("A valid workpiece drive is required")
        from scipy.sparse.linalg import LinearOperator, gmres

        mesh, boundary = self.mesh, self.boundary
        volume = boundary.volume
        size = volume.ndof
        omega = 2 * np.pi * self.frequency
        mu0 = 4e-7 * np.pi
        pair = volume * volume
        field = ng.GridFunction(pair)
        real, imag = field.components
        field_values = field.vec.FV().NumPy()
        rule = ng.comp.IntegrationRuleSpace(mesh, order=2 * self.order)
        rules = rule.GetIntegrationRules()
        temp, sigma, nu, slope = (ng.GridFunction(rule) for _ in range(4))
        flux = ng.GridFunction(ng.VectorValued(rule, dim=6))
        temp.Interpolate(temperature if isinstance(temperature, ng.CF) else ng.CF(temperature))
        temperatures = temp.vec.FV().NumPy()
        sigma.vec.FV().NumPy()[:] = self.material.Conductivity(temperatures)
        if not np.all(np.isfinite(sigma.vec.FV().NumPy()) & (sigma.vec.FV().NumPy() > 0)):
            raise ValueError("Workpiece conductivity must be positive and finite")

        def integrator(kind, expression):
            result = kind(expression, simd_evaluate=False)
            for element, quadrature in rules.items():
                result.SetIntegrationRule(element, quadrature)
            return result

        def material_integrator(kind, expression):
            # Point-value coefficients have verified SIMD ordering through
            # quadrature order four. Higher rules require scalar evaluation.
            if self.order <= 2:
                return expression * ng.dx(intrules=rules)
            return integrator(kind, expression)

        def split(z):
            return np.r_[z.real, z.imag]

        def combined(y):
            return y[:size] + 1j * y[size:]

        def air(y):
            trace = boundary.trace
            z = combined(y)
            return split(trace.T @ boundary.Apply(trace @ z) / mu0 + self._loop * (self._loop @ z))

        curl_field = ng.CF((ng.curl(real), ng.curl(imag)))
        (ur, ui), (vr, vi) = pair.TnT()
        trial_curl = ng.CF((ng.curl(ur), ng.curl(ui)))
        test_curl = ng.CF((ng.curl(vr), ng.curl(vi)))
        dot = ng.InnerProduct
        residual_form = ng.LinearForm(pair)
        residual_form += material_integrator(ng.SymbolicLFI,
            nu * dot(curl_field, test_curl) + omega * sigma * (real * vi - imag * vr))
        tangent = ng.BilinearForm(pair)
        tangent += material_integrator(ng.SymbolicBFI, nu * dot(trial_curl, test_curl)
            + slope * dot(flux, trial_curl) * dot(flux, test_curl)
            + omega * sigma * (ur * vi - ui * vr))
        u, v = volume.TnT()
        stiff_form, mass_form = ng.BilinearForm(volume), ng.BilinearForm(volume)
        stiff_form += integrator(ng.SymbolicBFI, nu * ng.curl(u) * ng.curl(v))
        mass_form += integrator(ng.SymbolicBFI, omega * sigma * u * v)
        rhs = split(self._rhs)
        rhs_norm = np.linalg.norm(rhs)
        if not np.isfinite(rhs_norm) or not np.isfinite(temperatures).all():
            raise ValueError("Workpiece RHS norm and temperature must be finite")
        loss = 0.5 * sigma * omega**2 * (real**2 + imag**2)
        loss_integral = loss * ng.dx(intrules=rules)

        def evaluate(x):
            if not np.isfinite(x).all():
                raise RuntimeError("Nonfinite workpiece field")
            field_values[:] = x
            flux.Interpolate(curl_field)
            amplitude = np.linalg.norm(flux.vec.FV().NumPy().reshape(6, -1), axis=0)
            secant, differential = self.material.Reluctivity(temperatures, amplitude)
            if (not np.isfinite(amplitude).all() or
                    not np.all(np.isfinite(secant) & (secant > 0)) or
                    not np.all(np.isfinite(differential) & (differential > 0))):
                raise ValueError("Workpiece flux and reluctivity must be finite, with positive reluctivity")
            nu.vec.FV().NumPy()[:] = secant
            slope.vec.FV().NumPy()[:] = np.divide(
                differential - secant, amplitude**2, out=np.zeros_like(amplitude), where=amplitude > 0)
            return residual_form.Assemble().vec.FV().NumPy() + air(x) - rhs

        def averaged_matrix(form, coefficient):
            values = coefficient.vec.FV().NumPy()
            saved = values.copy()
            sectors = len(boundary.volume_orbits)
            values[:] = np.tile(saved.reshape(sectors, -1).mean(axis=0), sectors)
            try:
                return _csr(form.Assemble().mat)
            finally:
                values[:] = saved

        x = np.zeros(2 * size)
        if initial_relative_permeability is not None:
            if not np.isfinite(initial_relative_permeability) or initial_relative_permeability <= 0:
                raise ValueError("Initial relative permeability must be positive and finite")
            nu.vec.FV().NumPy()[:] = 1 / (mu0 * initial_relative_permeability)
            initial = _RotationInverse(
                boundary, averaged_matrix(stiff_form, nu), averaged_matrix(mass_form, sigma), self._loop)
            x = split(initial(self._rhs))
            del initial
        r = evaluate(x)
        steps, powers, residuals = [], [], []
        preconditioner = None
        direction, image = field.vec.CreateVector(), field.vec.CreateVector()
        for step in range(31):
            error = np.linalg.norm(r)
            powers.append(float(ng.Integrate(loss_integral, mesh)))
            if not np.isfinite([error, powers[-1]]).all():
                raise RuntimeError("Nonfinite workpiece residual or loss")
            residuals.append(error / rhs_norm if rhs_norm else error)
            linear = not np.any(slope.vec.FV().NumPy())
            tolerance = 1e-6 if linear else self.nonlinear_tolerance
            if error <= tolerance * rhs_norm:
                break
            if step == 30:
                raise RuntimeError(f"Workpiece Newton solve did not converge ({residuals[-1]:.3g})")
            if step == 0 or steps[-1] > 10:
                preconditioner = None
                preconditioner = _RotationInverse(
                    boundary, averaged_matrix(stiff_form, nu), averaged_matrix(mass_form, sigma), self._loop)
            tangent.Assemble()

            def apply(y):
                direction.FV().NumPy()[:] = y
                image.data = tangent.mat * direction
                return image.FV().NumPy() + air(y)

            def precondition(y):
                return split(preconditioner(combined(y)))

            history = []
            op = LinearOperator((len(x), len(x)), matvec=lambda y: apply(precondition(y)), dtype=float)
            target = 1e-7 if linear else max(1e-6, min(1e-2, 0.1 * error / rhs_norm))
            y, info = gmres(op, r, rtol=target, restart=150, maxiter=3,
                            callback=history.append, callback_type="pr_norm")
            correction = precondition(y)
            linear_error = np.linalg.norm(apply(correction) - r)
            if info or not np.isfinite(linear_error) or linear_error > target * error:
                raise RuntimeError("Workpiece linearized solve failed the true residual check")
            steps.append(len(history))
            for backtrack in range(20):
                fraction = 0.5**backtrack
                candidate = x - fraction * correction
                trial = evaluate(candidate)
                trial_error = np.linalg.norm(trial)
                if not np.isfinite(trial_error):
                    raise RuntimeError("Nonfinite workpiece trial residual")
                if trial_error < error * (1 - 1e-4 * fraction):
                    x, r = candidate, trial
                    break
            else:
                raise RuntimeError("Workpiece Newton line search did not converge")
        self.gf, self.loss, self.power = field, loss, powers[-1]
        self._loss_rules = rules
        self.update_work = {"krylov_steps": steps, "loss_history": powers, "relative_residuals": residuals}

    def heat_load(self, test):
        """Build the weak heat load with the accepted electromagnetic loss."""
        if self.loss is None:
            raise RuntimeError("Update must succeed before requesting heat load")
        return self.loss * test * ng.dx(intrules=self._loss_rules)
