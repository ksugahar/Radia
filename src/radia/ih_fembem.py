"""Volume FEM-BEM geometry for induction-heated workpieces."""

from collections import Counter, defaultdict
from operator import index

import ngsolve as ng

import numpy as np
from netgen.meshing import Element2D, Element3D, FaceDescriptor, Mesh, MeshPoint, Pnt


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

    from scipy.spatial import Delaunay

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


def _check_outward_normal(mesh, face, owner):
    """Test the boundary normal against an inward direction of the volume map."""
    triangle = [(1, 0), (0, 1), (0, 0)]
    square = [(0, 0), (1, 0), (1, 1), (0, 1)]
    references = {
        ng.ET.TET: [(1, 0, 0), (0, 1, 0), (0, 0, 1), (0, 0, 0)],
        ng.ET.PRISM: [(x, y, z) for z in (0, 1) for x, y in triangle],
        ng.ET.HEX: [(x, y, z) for z in (0, 1) for x, y in square],
        ng.ET.PYRAMID: [(x, y, 0) for x, y in square] + [(0, 0, 1)],
    }
    vertices = references[owner.type]
    local = dict(zip((v.nr for v in owner.vertices), vertices, strict=True))
    reference_face = np.mean([local[v.nr] for v in face.vertices], axis=0)
    inward = np.mean(vertices, axis=0) - reference_face
    points = np.array([reference_face, reference_face + 1e-5 * inward])
    position = ng.CF((ng.x, ng.y, ng.z))
    mapped = mesh.GetTrafo(owner)(ng.IntegrationRule(points.tolist(), [1., 1.]))
    origin, inside = np.asarray(position(mapped))
    center = (1 / 3, 1 / 3) if face.type == ng.ET.TRIG else (.5, .5)
    mapped_face = mesh.GetTrafo(face)(ng.IntegrationRule([center], [1.]))
    surface, = np.asarray(position(mapped_face))
    normal, = np.asarray(ng.specialcf.normal(3)(mapped_face))
    scale = np.linalg.norm(inside - origin)
    if not (scale > 0 and np.linalg.norm(origin - surface) <= .01 * scale
            and normal @ (inside - origin) < 0):
        raise ValueError("Workpiece boundary normal must point out of the adjacent steel cell")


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
            owners[face.nr] = i // per_sector, element
    if max(counts.values()) > 2:
        raise ValueError("Revolved volume has a non-manifold face")
    exterior = {face for face, count in counts.items() if count == 1}
    labelled = set()
    sectors = Counter()
    for element in mesh.Elements(ng.BND):
        face, = element.faces
        if face.nr not in exterior or face.nr in labelled:
            raise ValueError("Revolved boundary face is duplicated or is not exterior")
        sector, _ = owners[face.nr]
        expected = "rotation_section" if sector < 2 else "surface"
        if element.mat != expected:
            raise ValueError("Boundary labels must select exactly one rotation period")
        sectors[sector] += 1
        labelled.add(face.nr)
    if labelled != exterior or len(sectors) != planes or len(set(sectors.values())) != 1:
        raise ValueError("Revolved mesh is missing exterior faces or rotation sectors")
    for element in mesh.Elements(ng.BND):
        face, = element.faces
        _check_outward_normal(mesh, element, owners[face.nr][1])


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
        if not np.array_equal(np.sort(self.volume_orbits.ravel()), np.arange(volume.ndof)):
            raise ValueError("Volume rotation orbits must cover every workpiece DOF")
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



def _check_component_flux(mesh, h, components):
    """Check net normal flux relative to the integrated field magnitude."""
    faces = list(mesh.Elements(ng.BND))
    normal_flux = h * ng.specialcf.normal(3)
    magnitude = ng.sqrt(h.real * h.real + h.imag * h.imag)
    flux = np.asarray(ng.Integrate(normal_flux, mesh, ng.BND, order=10, element_wise=True))
    scale = np.asarray(ng.Integrate(magnitude, mesh, ng.BND, order=10, element_wise=True))
    for _, vertices in components:
        indices = [face.nr for face in faces
                   if all(vertex.nr in vertices for vertex in face.vertices)]
        total = np.sum(flux[indices])
        reference = np.sum(scale[indices])
        if not (np.isfinite(reference) and np.isfinite(total)):
            raise ValueError("H and A must be evaluable anywhere on the workpiece boundary; "
                             "values defined only on an integration rule are insufficient")
        if not abs(total) <= 1e-5 * reference:
            raise ValueError("Impressed or auxiliary H has nonzero net flux through a closed component")


def _check_surface_fields(mesh, h, a):
    """Check face circulation and Stokes' law, and return the edge periods."""
    mu0 = 4e-7 * np.pi
    position = ng.CF((ng.x, ng.y, ng.z))
    normal = ng.specialcf.normal(3)
    nodes, weights = np.polynomial.legendre.leggauss(12)
    weights *= .5
    edges = {}
    fluxes = np.asarray(ng.Integrate(h * normal, mesh, ng.BND, order=10, element_wise=True))
    h_scale = 0.
    for face in mesh.Elements(ng.BND):
        trafo = mesh.GetTrafo(face)
        triangle = face.type == ng.ET.TRIG
        corners = np.array([(1, 0), (0, 1), (0, 0)] if triangle else
                           [(0, 0), (1, 0), (1, 1), (0, 1)])
        vertices = [v.nr for v in face.vertices]
        integrals = []
        for i, u in enumerate(vertices):
            j = (i + 1) % len(vertices)
            v = vertices[j]
            direction = corners[j] - corners[i]
            points = corners[i] + .5 * (nodes[:, None] + 1) * direction
            def mapped(points):
                return trafo(ng.IntegrationRule(points.tolist(), weights.tolist()))
            samples = mapped(points)
            step = .01
            forward = np.asarray(position(mapped(points + step * direction)))
            backward = np.asarray(position(mapped(points - step * direction)))
            forward2 = np.asarray(position(mapped(points + 2 * step * direction)))
            backward2 = np.asarray(position(mapped(points - 2 * step * direction)))
            tangent = (8 * (forward - backward) - (forward2 - backward2)) / (12 * step)
            h_values = np.asarray(h(samples))
            a_values = np.asarray(a(samples)) / mu0
            hc = (h_values * tangent).sum(axis=1) * weights
            ac = (a_values * tangent).sum(axis=1) * weights
            integrals.append((sum(hc), sum(ac), sum(abs(hc)), sum(abs(ac))))
            edge = min(u, v), max(u, v)
            edges[edge] = sum(hc) if u < v else -sum(hc)

        samples = trafo(ng.IntegrationRule(face.type, 10))
        flux = fluxes[face.nr]
        physical = np.asarray(position(trafo(ng.IntegrationRule(
            corners.tolist(), [1.] * len(corners)))))
        outward = np.asarray(normal(samples))[0]
        sign = np.sign(np.cross(physical[1] - physical[0],
                                physical[-1] - physical[0]) @ outward)
        hc, ac, hs, av = np.sum(integrals, axis=0)
        h_scale = max(h_scale, hs.real)
        # Scales bound cancellation in the edge sums. The small floor covers
        # roundoff on a face where the incident field is tangent to every edge.
        if not (abs(hc) <= 1e-4 * hs.real + 1e-10
                and abs(sign * ac - flux) <= 1e-4 * (av.real + abs(flux)) + 1e-10):
            raise ValueError(
                f"Surface H circulation or H/A Stokes consistency failed on face {face.nr}: "
                f"circulation {abs(hc):.3g} (scale {hs.real:.3g}), "
                f"Stokes defect {abs(sign * ac - flux):.3g} (scale {av.real + abs(flux):.3g})"
            )
    return edges, h_scale


def _check_loop_periods(fields):
    if not fields:
        return
    adjacency = defaultdict(list)
    for u, v in fields[0][0]:
        adjacency[u].append(v)
        adjacency[v].append(u)
    columns = []
    for edges, scale in fields:
        potential = {}
        for root in adjacency:
            if root in potential:
                continue
            potential[root] = 0.
            pending = [root]
            while pending:
                u = pending.pop()
                for v in adjacency[u]:
                    if v not in potential:
                        edge = min(u, v), max(u, v)
                        potential[v] = potential[u] + edges[edge] * (1 if u < v else -1)
                        pending.append(v)
        periods = np.array([value - (potential[v] - potential[u])
                            for (u, v), value in edges.items()])
        columns.append(periods / max(scale, np.finfo(float).tiny))
    if np.linalg.svd(np.column_stack(columns), compute_uv=False)[-1] <= 1e-3:
        raise ValueError("Auxiliary loops must link independent workpiece handles")


def _drive_vector(boundary, impressed_h, impressed_a, loop_h, loop_a):
    """Return the incident load and eliminated circulation update.

    A coefficients are in T m, and H coefficients in A/m.
    """
    mesh, volume, flux = boundary.mesh, boundary.volume, boundary.flux
    components = ClosedSurfaceComponents(mesh)
    _check_component_flux(mesh, impressed_h, components)
    _check_component_flux(mesh, loop_h, components)
    _check_surface_fields(mesh, impressed_h, impressed_a)
    periods, scale = _check_surface_fields(mesh, loop_h, loop_a)
    _check_loop_periods([(periods, scale)])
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



class _PeriodCurl:
    """Element curl at material points, expressed in the first period's frame."""

    def __init__(self, volume, rule, rules, orbits):
        from scipy.sparse import csr_matrix

        self.orbits = orbits
        self.periods, self.width = orbits.shape
        mesh = volume.mesh
        if mesh.ne % self.periods or rule.ndof % self.periods:
            raise ValueError("Workpiece material points do not form complete periods")
        self.points = rule.ndof // self.periods
        elements_per_period = mesh.ne // self.periods
        first_period = ng.BitArray(mesh.ne)
        first_period.Clear()
        for number in range(elements_per_period):
            first_period.Set(number)
        weight = ng.LinearForm(rule)
        weight_integrator = ng.SymbolicLFI(rule.TestFunction(), simd_evaluate=False)
        for kind, quadrature in rules.items():
            weight_integrator.SetIntegrationRule(kind, quadrature)
        weight += weight_integrator
        weights = weight.Assemble().vec.FV().NumPy().reshape(self.periods, self.points)
        self.weight = weights[0].copy()
        if (not np.all(np.isfinite(weights) & (weights != 0)) or
                not np.allclose(weights / self.weight, 1, rtol=0, atol=1e-9)):
            raise ValueError("Workpiece material weights must be finite, nonzero and periodic")

        vector = ng.VectorValued(rule, dim=3)
        form = ng.BilinearForm(trialspace=volume, testspace=vector)
        curl_integrator = ng.SymbolicBFI(ng.curl(volume.TrialFunction()) * vector.TestFunction(),
                                          simd_evaluate=False, definedonelements=first_period)
        for kind, quadrature in rules.items():
            curl_integrator.SetIntegrationRule(kind, quadrature)
        form += curl_integrator
        matrix = _csr(form.Assemble().mat)
        where_period = np.empty(volume.ndof, dtype=int)
        where_local = np.empty(volume.ndof, dtype=int)
        where_period[orbits] = np.arange(self.periods)[:, None]
        where_local[orbits] = np.arange(self.width)

        points_by_shape = {}
        start = 0
        for number in range(elements_per_period):
            points = np.asarray(rule.GetDofNrs(ng.ElementId(ng.VOL, number)))
            if not len(points) or not np.array_equal(points, start + np.arange(len(points))):
                raise ValueError("Workpiece material points must be consecutive within each element")
            dofs_per_element = matrix.indptr[start + 1] - matrix.indptr[start]
            points_by_shape.setdefault((len(points), dofs_per_element), []).append(points)
            start += len(points)
        if start != self.points:
            raise ValueError("First rotation period has an unexpected number of material points")

        self._sector_of_dof = where_period
        self._local_dof = where_local
        self.groups = []
        for (_, dofs_per_element), point_sets in points_by_shape.items():
            point_sets = np.asarray(point_sets)
            for first in range(0, len(point_sets), 64):
                points = point_sets[first:first + 64]
                rows = points[:, None, :] + np.arange(3)[None, :, None] * rule.ndof
                if np.any(matrix.indptr[rows + 1] - matrix.indptr[rows] != dofs_per_element):
                    raise ValueError("Element curl rows have inconsistent trial support")
                entries = matrix.indptr[rows][..., None] + np.arange(dofs_per_element)
                columns = matrix.indices[entries]
                dofs = columns[:, 0, 0]
                if np.any(columns != dofs[:, None, None, :]):
                    raise ValueError("Element curl rows do not share the same trial DOFs")
                values = (matrix.data[entries] / self.weight[points][:, None, :, None])
                values = values.reshape(len(points), -1, dofs_per_element)
                sectors, local = where_period[dofs], where_local[dofs]
                rotated = orbits[(sectors[..., None] + np.arange(self.periods)) % self.periods,
                                 local[..., None]]
                destinations, inverse = np.unique((sectors * self.width + local).ravel(), return_inverse=True)
                scatter = csr_matrix((np.ones(dofs.size), (inverse, np.arange(dofs.size))),
                                     shape=(len(destinations), dofs.size))
                self.groups.append((points, values, rotated, sectors, local, destinations, scatter))
        self._CheckCurl(volume, vector)

    def _CheckCurl(self, volume, vector):
        random = np.random.default_rng(1043)
        complex_field = random.standard_normal(volume.ndof) + 1j * random.standard_normal(volume.ndof)
        calculated = self.Curl(complex_field)
        field = ng.GridFunction(volume)
        reference = ng.GridFunction(vector)
        for offset, coefficients in ((0, complex_field.real), (self.periods, complex_field.imag)):
            field.vec.FV().NumPy()[:] = coefficients
            reference.Interpolate(ng.curl(field))
            expected = reference.vec.FV().NumPy().reshape(3, self.periods, self.points)
            for period in range(self.periods):
                angle = 2 * np.pi * period / self.periods
                c, s = np.cos(angle), np.sin(angle)
                rotation = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
                error = np.linalg.norm(rotation @ calculated[..., offset + period] - expected[:, period])
                scale = np.linalg.norm(expected[:, period])
                if not np.isfinite(error) or error > 1e-9 * scale:
                    raise ValueError(f"Workpiece curl does not match NGSolve in period {period}")

    @staticmethod
    def _local_curl(values, rotated, field):
        local = field[rotated]
        return values @ np.concatenate((local.real, local.imag), axis=2)

    def Curl(self, field, map_groups=map):
        """Return curl[component, point, real and imaginary periods]."""
        result = np.empty((3, self.points, 2 * self.periods))

        def apply(group):
            points, values, rotated, _, _, _, _ = group
            curl = self._local_curl(values, rotated, field)
            result[:, points] = curl.reshape(len(points), 3, points.shape[1], -1).transpose(1, 0, 2, 3)

        list(map_groups(apply, self.groups))
        return result

    def _collect(self, contributions):
        periods = self.periods
        rows = np.zeros((self.orbits.size, 2 * periods))
        for destinations, contribution in contributions:
            rows[destinations] += contribution
        complex_rows = rows[:, :periods] + 1j * rows[:, periods:]
        result = np.zeros_like(self.orbits, dtype=complex)
        for shift, block in enumerate(complex_rows.reshape(-1, self.width, periods)):
            result += np.roll(block.T, shift, axis=0)
        vector = np.empty(self.orbits.size, dtype=complex)
        vector[self.orbits] = result
        return vector

    def Transpose(self, weighted_flux, map_groups=map):
        """Apply the transpose to flux already multiplied by quadrature weights."""
        def apply(group):
            points, values, _, _, _, destinations, scatter = group
            flux = weighted_flux[:, points].transpose(1, 0, 2, 3).reshape(len(points), values.shape[1], -1)
            contribution = values.transpose(0, 2, 1) @ flux
            return destinations, scatter @ contribution.reshape(-1, 2 * self.periods)

        return self._collect(map_groups(apply, self.groups))

    def PrepareTangent(self, unit_flux, reluctivity, radial_increment):
        weight = self.weight[:, None]
        weighted_reluctivity = reluctivity * weight
        weighted_increment = radial_increment * weight
        return [(unit_flux[:, points].transpose(1, 0, 2, 3),
                 np.tile(weighted_reluctivity[points], 2)[:, None],
                 weighted_increment[points][:, None])
                for points, *_ in self.groups]

    def Tangent(self, field, material, map_groups=map):
        periods = self.periods

        def apply(item):
            (points, values, rotated, _, _, destinations, scatter), (unit_flux, reluctivity, radial) = item
            direction = self._local_curl(values, rotated, field).reshape(unit_flux.shape)
            product = np.einsum("ecqp,ecqp->eqp", unit_flux, direction)
            projection = (product[..., :periods] + product[..., periods:])[:, None] * radial
            direction *= reluctivity
            direction[..., :periods] += unit_flux[..., :periods] * projection
            direction[..., periods:] += unit_flux[..., periods:] * projection
            contribution = values.transpose(0, 2, 1) @ direction.reshape(len(points), values.shape[1], -1)
            return destinations, scatter @ contribution.reshape(-1, 2 * periods)

        return self._collect(map_groups(apply, zip(self.groups, material)))

    def Blocks(self, coefficient, map_groups=map):
        from scipy.sparse import csr_matrix

        def assemble(group):
            points, values, _, sectors, local, _, _ = group
            scale = np.tile((coefficient * self.weight)[points], 3)[..., None]
            stiffness = values.transpose(0, 2, 1) @ (values * scale)
            shift = (sectors[:, None, :] - sectors[:, :, None]) % self.periods
            row, col = np.broadcast_arrays(local[:, :, None], local[:, None, :])
            return shift.ravel(), row.ravel(), col.ravel(), stiffness.ravel()

        shift, row, col, stiffness = (np.concatenate(parts) for parts in zip(*map_groups(assemble, self.groups)))
        blocks = []
        for period in range(self.periods):
            selected = shift == period
            blocks.append(csr_matrix((stiffness[selected], (row[selected], col[selected])),
                                     shape=(self.width, self.width)))
        return blocks

    def AverageMassBlocks(self, mass):
        """Project the assembled mass onto matrices invariant under rotation."""
        from scipy.sparse import csr_matrix

        entries = mass.tocoo()
        sectors, local = self._sector_of_dof, self._local_dof
        shifts = (sectors[entries.col] - sectors[entries.row]) % self.periods
        return [csr_matrix((entries.data[shifts == offset] / self.periods,
                            (local[entries.row[shifts == offset]], local[entries.col[shifts == offset]])),
                           shape=(self.width, self.width))
                for offset in range(self.periods)]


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


class _HarmonicOwners:
    """Keep factor creation, solves and release on the same worker."""

    def __init__(self, stack, workers):
        from concurrent.futures import ThreadPoolExecutor

        self.pools = [stack.enter_context(ThreadPoolExecutor(1)) for _ in range(workers)]
        self.factors = [{} for _ in self.pools]
        stack.callback(self.Clear)

    def Run(self, action, harmonics):
        futures = []
        for harmonic in harmonics:
            owner = harmonic % len(self.pools)
            futures.append(self.pools[owner].submit(action, self.factors[owner], harmonic))
        from concurrent.futures import wait

        wait(futures)
        for future in futures:
            future.result()

    def Clear(self):
        for pool, factors in zip(self.pools, self.factors):
            pool.submit(factors.clear).result()


class _RotationInverse:
    def __init__(self, boundary, stiffness_blocks, mass_blocks, loop, map_groups=map, owners=None):
        from scipy.sparse import csr_matrix

        self.orbits = orbits = boundary.volume_orbits
        self.size = orbits.size
        self.map_groups = map_groups
        self.owners = owners
        periods = len(orbits)
        if not np.allclose(loop[orbits], loop[orbits[0]], rtol=1e-9, atol=1e-9 * abs(loop).max()):
            raise ValueError("Auxiliary loop violates signed rotation symmetry")
        mu0 = 4e-7 * np.pi

        def factorize(harmonic):
            k, m = (_symbol(blocks, harmonic) for blocks in (stiffness_blocks, mass_blocks))
            trace = _symbol(boundary.trace_blocks, harmonic)
            air = boundary.symbols[harmonic] / mu0
            # Only columns participating in the trace or loop can fill in.
            loop_row = loop[orbits[0]] if harmonic == 0 else None
            columns = np.unique(trace.indices if loop_row is None else
                                np.concatenate((trace.indices, np.flatnonzero(loop_row))))
            local_trace = trace[:, columns].toarray()
            surface = local_trace.conj().T @ (air @ local_trace)
            if loop_row is not None:
                local_loop = loop_row[columns]
                surface += periods * np.outer(local_loop, local_loop)
            rows, cols = np.nonzero(surface)
            k = k + csr_matrix((surface[rows, cols], (columns[rows], columns[cols])), shape=k.shape)
            if harmonic == 0 or 2 * harmonic == periods:
                k, m = k.real, m.real
            return _HarmonicFactor(k, m)

        # SciPy releases SuperLU storage only in the thread that created it.
        self.harmonics = range(periods // 2 + 1)
        if owners is None:
            self.factors = [factorize(harmonic) for harmonic in self.harmonics]
        else:
            owners.Clear()

            def build(factors, harmonic):
                factors[harmonic] = factorize(harmonic)

            owners.Run(build, self.harmonics)

    def __call__(self, rhs):
        values = np.fft.fft(rhs[self.orbits], axis=0)
        periods = len(values)

        # Opposite harmonics share a SuperLU factor. Use it serially within each pair.
        def solve_pair(factors, harmonic):
            factor = factors[harmonic]
            values[harmonic] = factor.Solve(values[harmonic])
            opposite = (-harmonic) % periods
            if opposite != harmonic:
                values[opposite] = factor.Solve(values[opposite], transpose=True)

        if self.owners is None:
            list(self.map_groups(lambda harmonic: solve_pair(self.factors, harmonic), self.harmonics))
        else:
            self.owners.Run(solve_pair, self.harmonics)
        result = np.zeros(self.size, dtype=complex)
        result[self.orbits] = np.fft.ifft(values, axis=0)
        return result



def ClosedSurfaceComponents(mesh):
    """Return each closed boundary's genus and vertex IDs."""
    volume_faces = defaultdict(int)
    owners = {}
    for element in mesh.Elements(ng.VOL):
        for face in element.faces:
            volume_faces[face.nr] += 1
            owners[face.nr] = element
    if not volume_faces or max(volume_faces.values()) > 2:
        raise ValueError("Workpiece volume has missing or non-manifold faces")
    exterior = {index for index, count in volume_faces.items() if count == 1}
    boundary = list(mesh.Elements(ng.BND))
    covered = [face.nr for element in boundary for face in element.faces]
    if len(covered) != len(exterior) or set(covered) != exterior:
        raise ValueError("Workpiece boundary must cover each exterior face once")
    for element, index in zip(boundary, covered, strict=True):
        _check_outward_normal(mesh, element, owners[index])
    faces = [tuple(vertex.nr for vertex in element.vertices) for element in boundary]
    if not faces:
        raise ValueError("Workpiece has no boundary faces")
    edge_faces = defaultdict(list)
    vertex_faces = defaultdict(set)
    for index, face in enumerate(faces):
        if len(face) < 3 or len(set(face)) != len(face):
            raise ValueError("Degenerate workpiece boundary face")
        for start, end in zip(face, face[1:] + face[:1]):
            edge_faces[tuple(sorted((start, end)))].append((index, start < end))
            vertex_faces[start].add(index)

    neighbors = [[] for _ in faces]
    vertex_neighbors = defaultdict(lambda: defaultdict(set))
    face_edges = [[] for _ in faces]
    for edge, adjacent in edge_faces.items():
        if len(adjacent) != 2:
            raise ValueError("Workpiece surface is open or has a non-manifold edge")
        (a, forward_a), (b, forward_b) = adjacent
        flip = forward_a == forward_b
        neighbors[a].append((b, flip))
        neighbors[b].append((a, flip))
        face_edges[a].append(edge)
        face_edges[b].append(edge)
        for vertex in edge:
            vertex_neighbors[vertex][a].add(b)
            vertex_neighbors[vertex][b].add(a)

    for vertex, incident in vertex_faces.items():
        seen = set()
        frontier = [next(iter(incident))]
        while frontier:
            face = frontier.pop()
            if face in seen:
                continue
            seen.add(face)
            frontier.extend(vertex_neighbors[vertex][face] - seen)
        if seen != incident:
            raise ValueError("Workpiece surface has a non-manifold vertex")

    orientations = {}
    components = []
    for root in range(len(faces)):
        if root in orientations:
            continue
        orientations[root] = False
        frontier = [root]
        vertex_ids, edges = set(), set()
        count = 0
        while frontier:
            face = frontier.pop()
            count += 1
            vertex_ids.update(faces[face])
            edges.update(face_edges[face])
            for neighbor, flip in neighbors[face]:
                orientation = orientations[face] ^ flip
                if neighbor not in orientations:
                    orientations[neighbor] = orientation
                    frontier.append(neighbor)
                elif orientations[neighbor] != orientation:
                    raise ValueError("Workpiece surface is non-orientable")
        twice_genus = 2 - len(vertex_ids) + len(edges) - count
        if twice_genus < 0 or twice_genus % 2:
            raise ValueError("Invalid Euler characteristic for a closed workpiece surface")
        components.append((twice_genus // 2, frozenset(vertex_ids)))
    return components

def _dense_ng_matrix(matrix):
    values, columns, offsets = matrix.CSR()
    values, columns, offsets = map(np.asarray, (values, columns, offsets))
    result = np.zeros((matrix.height, matrix.width))
    for row, (start, stop) in enumerate(zip(offsets[:-1], offsets[1:])):
        result[row, columns[start:stop]] = values[start:stop]
    return result


def _projected_layers(mesh, flux, potential, order, dense_bytes_limit):
    from ngsolve.bem import LaplaceDL, LaplaceSL

    surface = mesh.Boundaries(".*")
    high = ng.Compress(ng.SurfaceL2(mesh, order=order + 1, dual_mapping=True,
                                  definedon=surface))
    # Allow for the native layer, dense conversion and projection mass,
    # rectangular lifting and its product, and the low-order boundary blocks.
    estimated = (32 * high.ndof**2 + 24 * high.ndof * max(flux.ndof, potential.ndof)
                 + 16 * (flux.ndof + potential.ndof)**2)
    if estimated > dense_bytes_limit:
        raise ValueError(f"Projected boundary estimate {estimated:,} bytes exceeds the limit")

    trial, test = high.TnT()
    vx = _dense_ng_matrix((LaplaceSL(trial * ng.ds, use_fmm=False) * test * ng.ds).mat)
    rule = ng.ds(bonus_intorder=6)

    def mixed(space, field):
        form = ng.BilinearForm(trialspace=space, testspace=high)
        form += field * test.Trace() * rule
        return _dense_ng_matrix(form.Assemble().mat)

    mass = mixed(high, trial.Trace())
    f = potential.TrialFunction()
    w = flux.TestFunction()
    rot = ng.Cross(ng.grad(f).Trace(), ng.specialcf.normal(3))

    def project(rhs):
        for face in high.Elements(ng.BND):
            dofs = np.asarray(face.dofs)
            rhs[dofs] = np.linalg.solve(mass[np.ix_(dofs, dofs)], rhs[dofs])
        return rhs

    lifting = project(mixed(flux, flux.TrialFunction().Trace()))
    single = lifting.T @ (vx @ lifting)
    hyper = np.zeros((potential.ndof, potential.ndof))
    for dim in range(3):
        lifting = project(mixed(potential, rot[dim]))
        hyper += lifting.T @ (vx @ lifting)
    double_rule = ng.ds(bonus_intorder=1)
    double = _dense_ng_matrix((LaplaceDL(f * double_rule, use_fmm=False) * w * double_rule).mat)
    return single, double, hyper


class _NativeMatrixAction:
    """Apply real NGSolve matrices to real or complex coefficient arrays."""

    def __init__(self, matrix):
        self.matrix = matrix

    @property
    def T(self):
        return _NativeMatrixAction(self.matrix.T)

    def __matmul__(self, values):
        source = ng.CreateVVector(self.matrix.width)
        target = ng.CreateVVector(self.matrix.height)

        def apply(part):
            source.FV().NumPy()[:] = part
            target.data = self.matrix * source
            return target.FV().NumPy().copy()

        result = apply(values.real)
        return result + 1j * apply(values.imag) if np.iscomplexobj(values) else result


class _ClosedBoundary:
    """Dense boundary map and loop correction for a general closed workpiece."""

    def __init__(self, mesh, order, loops, *, dense_bytes_limit):

        components = ClosedSurfaceComponents(mesh)
        self.components = components
        genus = sum(count for count, _ in components)
        if len(loops) != genus:
            raise ValueError(f"Workpiece requires {genus} auxiliary loop pairs, got {len(loops)}")
        if any(h.is_complex or a.is_complex for h, a in loops):
            raise ValueError("Auxiliary loop fields must be real")
        for h, _ in loops:
            _check_component_flux(mesh, h, components)
        _check_loop_periods([_check_surface_fields(mesh, h, a) for h, a in loops])
        self.mesh = mesh
        self.volume = volume = ng.HCurl(mesh, order=order)
        surface = mesh.Boundaries(".*")
        self.flux = flux = ng.Compress(ng.SurfaceL2(
            mesh, order=order - 1, dual_mapping=True, definedon=surface))
        potential = ng.Compress(ng.H1(mesh, order=order, definedon=surface))
        estimated_bytes = 64 * (flux.ndof + potential.ndof)**2
        if estimated_bytes > dense_bytes_limit:
            raise ValueError(
                f"Dense workpiece boundary estimate {estimated_bytes:,} bytes exceeds "
                f"the limit {dense_bytes_limit:,} for {flux.ndof:,} flux DOFs "
                f"and {potential.ndof:,} potential DOFs")

        u, _ = volume.TnT()
        l, w = flux.TnT()
        f, g = potential.TnT()
        normal = ng.specialcf.normal(3)
        mass_rule = ng.ds(bonus_intorder=4)

        def mixed(trial, test, integrand):
            form = ng.BilinearForm(trialspace=trial, testspace=test)
            form += integrand
            return form.Assemble().mat

        mass = ng.BilinearForm(l.Trace() * w.Trace() * mass_rule).Assemble().mat
        inverse_mass = mass.Inverse(flux.FreeDofs(), inverse="sparsecholesky")
        self.inverse_flux_mass = _NativeMatrixAction(inverse_mass)
        trace = mixed(volume, flux, ng.curl(u).Trace() * normal * w.Trace() * mass_rule)
        self.trace = _NativeMatrixAction(inverse_mass @ trace)
        self.flux_mass = _NativeMatrixAction(mass)
        single, double, hyper = _projected_layers(mesh, flux, potential, order, dense_bytes_limit)
        coupling = double + 0.5 * _dense_ng_matrix(
            mixed(potential, flux, f.Trace() * w.Trace() * mass_rule))

        indicator_space = ng.H1(mesh, order=1)
        for _, vertices in components:
            indicator = ng.GridFunction(indicator_space)
            for vertex in vertices:
                dof, = indicator_space.GetDofNrs(ng.NodeId(ng.VERTEX, vertex))
                indicator.vec[dof] = 1
            gauge = np.asarray(ng.LinearForm(indicator * g.Trace() * ng.ds()).Assemble().vec)
            hyper += np.outer(gauge, gauge) / gauge.sum()
        hyper = (hyper + hyper.T) / 2
        lifted = np.linalg.solve(np.linalg.cholesky(hyper), coupling.T)
        air = single + lifted.T @ lifted
        self.air = (air + air.T) / 2
        self._SetLoops(loops)

    def Apply(self, flux):
        if not np.iscomplexobj(flux):
            return self.air @ flux
        potential = self.air @ np.column_stack((flux.real, flux.imag))
        return potential[:, 0] + 1j * potential[:, 1]

    def _SetLoops(self, loops):
        self.loop_h = [h for h, _ in loops]
        self.loop_flux = [self.NormalFlux(h) for h in self.loop_h]
        self.loop_columns = np.empty((self.volume.ndof, len(loops)))
        if not loops:
            self.loop_factor = np.empty((0, 0))
            return

        loop_incident = [self.IncidentLoad(h, flux) for h, flux in zip(self.loop_h, self.loop_flux)]
        self.loop_columns[:] = np.column_stack(loop_incident)
        gram = np.array([[self.FluxLinkage(a / (4e-7 * np.pi), h, flux_a, flux_h)
                          for h, flux_h in zip(self.loop_h, self.loop_flux)]
                         for (_, a), flux_a in zip(loops, self.loop_flux)])
        if not np.isfinite(gram).all():
            raise ValueError("Auxiliary loop Gram matrix must be finite")
        scale = abs(gram).max()
        if abs(gram - gram.T).max() > 1e-9 * scale:
            raise ValueError(f"Auxiliary loop Gram matrix is not symmetric: {abs(gram - gram.T).max() / scale:.3g} relative defect")
        gram = (gram + gram.T) / 2
        if np.linalg.eigvalsh(gram)[0] <= 1e-10 * scale:
            raise ValueError("Auxiliary loops do not form an independent positive basis")
        self.loop_factor = np.linalg.cholesky(gram)
        self.loop_columns = np.linalg.solve(self.loop_factor, self.loop_columns.T).T

    def _LinearLoad(self, space, coefficient):
        def assemble(part):
            form = ng.LinearForm(space)
            form += ng.SymbolicLFI(part, ng.BND, bonus_intorder=6, simd_evaluate=False)
            return form.Assemble().vec.FV().NumPy().copy()

        result = assemble(coefficient.real)
        return result + 1j * assemble(coefficient.imag) if coefficient.is_complex else result

    def NormalFlux(self, h):
        w = self.flux.TestFunction().Trace()
        normal = ng.specialcf.normal(3)
        return self.inverse_flux_mass @ self._LinearLoad(self.flux, (h * normal) * w)

    def IncidentLoad(self, h, flux):
        normal = ng.specialcf.normal(3)
        v = self.volume.TestFunction().Trace()
        return (self._LinearLoad(self.volume, -ng.Cross(normal, h) * v)
                + self.trace.T @ self.Apply(flux))

    def FluxLinkage(self, a, loop_h, flux, loop_flux):
        normal = ng.specialcf.normal(3)
        integrand = -ng.Cross(a, loop_h) * normal
        return ng.Integrate(integrand, self.mesh, ng.BND, order=24) - loop_flux @ self.Apply(flux)

    def Drive(self, h, a):
        _check_component_flux(self.mesh, h, self.components)
        _check_surface_fields(self.mesh, h, a)
        flux = self.NormalFlux(h)
        incident = self.IncidentLoad(h, flux)
        if not self.loop_h:
            return incident
        links = np.array([self.FluxLinkage(a / (4e-7 * np.pi), loop_h, flux, loop_flux)
                          for loop_h, loop_flux in zip(self.loop_h, self.loop_flux)])
        return incident - self.loop_columns @ np.linalg.solve(self.loop_factor, links)

class _RealKrylovOperator(ng.BaseMatrix):
    def __init__(self, size, apply):
        super().__init__()
        self.size = size
        self.apply = apply

    def Height(self):
        return self.size

    def Width(self):
        return self.size

    def IsComplex(self):
        return False

    def CreateRowVector(self):
        return ng.CreateVVector(self.size)

    def CreateColVector(self):
        return self.CreateRowVector()

    def Mult(self, source, target):
        target.FV().NumPy()[:] = self.apply(source.FV().NumPy())


class _NativeVolume:
    def __init__(self, field, rule, rules, sigma, omega):
        self.points = rule.ndof
        self.periods = 1
        self.weight = ng.LinearForm(rule.TestFunction() * ng.dx(intrules=rules)).Assemble().vec.FV().NumPy().copy()
        self.nu = ng.GridFunction(rule)
        self.increment = ng.GridFunction(rule)
        self.amplitude_squared = ng.GridFunction(rule)
        pair = field.space
        real, imag = field.components
        br, bi = ng.curl(real), ng.curl(imag)
        self.flux_squared = (br * br + bi * bi).Compile()
        (ur, ui), (vr, vi) = pair.TnT()
        test_flux = br * ng.curl(vr) + bi * ng.curl(vi)
        trial_flux = br * ng.curl(ur) + bi * ng.curl(ui)
        self.residual = ng.LinearForm(pair)
        residual = ng.SymbolicLFI(self.nu * test_flux + omega * sigma * (real * vi - imag * vr),
                                  simd_evaluate=False)
        self.tangent = ng.BilinearForm(pair)
        tangent = ng.SymbolicBFI(
            self.nu * (ng.curl(ur) * ng.curl(vr) + ng.curl(ui) * ng.curl(vi))
            + self.increment * trial_flux * test_flux + omega * sigma * (ur * vi - ui * vr),
            simd_evaluate=False)
        for kind, quadrature in rules.items():
            residual.SetIntegrationRule(kind, quadrature)
            tangent.SetIntegrationRule(kind, quadrature)
        self.residual += residual
        self.tangent += tangent

    def Amplitude(self):
        self.amplitude_squared.Interpolate(self.flux_squared)
        return np.sqrt(self.amplitude_squared.vec.FV().NumPy())

    def Residual(self, secant, differential, amplitude):
        self.nu.vec.FV().NumPy()[:] = secant
        self.increment.vec.FV().NumPy()[:] = np.divide(
            differential - secant, amplitude**2, out=np.zeros_like(secant),
            where=amplitude > np.sqrt(np.finfo(float).tiny))
        if not np.isfinite(self.increment.vec.FV().NumPy()).all():
            raise ValueError("Workpiece radial reluctivity increment must be finite")
        return self.residual.Assemble().vec.FV().NumPy().copy()


class _ClosedVolumeInverse:
    """Volume-only BDDC preconditioner for the general boundary route."""

    def __init__(self, volume, rule, rules, conductivity, omega, reluctivity, surface_coefficient):
        space = ng.HCurl(volume.mesh, order=volume.globalorder, complex=True)
        u, v = space.TnT()
        nu = ng.GridFunction(rule)
        nu.vec.FV().NumPy()[:] = reluctivity
        expression = nu * ng.curl(u) * ng.curl(v) + 1j * omega * conductivity * u * v
        form = ng.BilinearForm(space, symmetric=True)
        integrator = ng.SymbolicBFI(expression, simd_evaluate=False)
        for kind, quadrature in rules.items():
            integrator.SetIntegrationRule(kind, quadrature)
        form += integrator
        normal = ng.specialcf.normal(3)
        if volume.globalorder == 1:
            # Evaluate the same boundary integral using volume-side facet
            # shapes. The facet rule needs two fewer bonus orders here.
            form += (surface_coefficient * (ng.curl(u) * normal)
                     * (ng.curl(v) * normal)) * ng.ds(skeleton=True, bonus_intorder=2)
        else:
            form += (surface_coefficient * (ng.curl(u).Trace() * normal)
                     * (ng.curl(v).Trace() * normal)) * ng.ds(bonus_intorder=4)
        self.preconditioner = ng.Preconditioner(form, "bddc", inverse="sparsecholesky")
        self.form = form.Assemble()
        self.factor = self.preconditioner.mat
        self.source = self.form.mat.CreateColVector()
        self.result = self.form.mat.CreateRowVector()

    def __call__(self, rhs):
        self.source.FV().NumPy()[:] = rhs
        self.result.data = self.factor * self.source
        return self.result.FV().NumPy().copy()


class _ReactionExpansion:
    """Evaluate reaction multipoles outside the source clusters."""

    def __init__(self, locations, currents, moments):
        self.locations = np.ascontiguousarray(locations, dtype=float)
        self.currents = np.asarray(currents, dtype=complex)
        self.moments = np.asarray(moments, dtype=complex)
        self.root = self._Cluster(np.arange(len(locations)))
        self.scale = self.root[2]

    def _Cluster(self, indices):
        locations = self.locations[indices]
        minimum, maximum = locations.min(axis=0), locations.max(axis=0)
        center = (minimum + maximum) / 2
        radius = np.linalg.norm(locations - center, axis=1).max()
        return indices, center, radius, None, None

    def _Split(self, cluster):
        indices = cluster[0]
        locations = self.locations[indices]
        axis = np.argmax(np.ptp(locations, axis=0))
        midpoint = len(indices) // 2
        order = np.argpartition(locations[:, axis], midpoint)
        return self._Cluster(indices[order[:midpoint]]), self._Cluster(indices[order[midpoint:]])

    def _Build(self, cluster):
        from ngsolve.bla import Vec3D
        from ngsolve.fmm import SingularMLExpansion

        indices, center, radius, _, _ = cluster
        locations = self.locations[indices]
        current = self.currents[indices]
        moment = self.moments[indices]
        expansions = []
        for axis in range(3):
            j, k = (axis + 1) % 3, (axis + 2) % 3
            # NGSolve dipoles carry the opposite sign to the kernel derivative.
            dipoles = np.zeros_like(moment)
            dipoles[:, j], dipoles[:, k] = moment[:, k], -moment[:, j]
            expansion = SingularMLExpansion(
                Vec3D(*map(float, center)), max(1.001 * radius, self.scale * 1e-10), 1e-12)
            expansion.AddCharges(locations, np.ascontiguousarray(current[:, axis]))
            expansion.AddDipoles(locations, dipoles.real.copy(), 1.)
            expansion.AddDipoles(locations, dipoles.imag.copy(), 1j)
            expansion.Calc()
            expansions.append(expansion)
        return expansions

    def _Potential(self, points, clearance=None):
        potential = np.zeros((len(points), 3), dtype=complex)
        stack = [(self.root, np.arange(len(points)))]
        while stack:
            cluster, targets = stack.pop()
            indices, center, radius, expansions, children = cluster
            distance = np.linalg.norm(points[targets] - center, axis=1)
            far = distance > 1.15 * radius
            if np.any(far):
                if expansions is None:
                    expansions = self._Build(cluster)
                selected = targets[far]
                if clearance is not None:
                    clearance[selected] = np.minimum(clearance[selected], distance[far] - radius)
                for component, expansion in enumerate(expansions):
                    potential[selected, component] += np.asarray(expansion.Evaluate(points[selected]))
            if not np.all(far):
                if len(indices) == 1 or radius == 0:
                    raise ValueError("Reaction observation coincides with a source point")
                if children is None:
                    children = self._Split(cluster)
                stack.extend((child, targets[~far]) for child in children)
            if cluster is self.root:
                self.root = indices, center, radius, expansions, children
        return potential

    def Evaluate(self, points):
        points = np.asarray(points, dtype=float)
        if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
            raise ValueError("Reaction points must be a finite array of shape (n, 3)")
        if not len(points):
            return np.empty((0, 3), complex), np.empty((0, 3), complex)
        mu0 = 4e-7 * np.pi
        clearance = np.full(len(points), np.inf)
        potential = mu0 * self._Potential(points, clearance)
        # Each accepted cluster bounds the distance to its quadrature sources.
        step = 5e-4 * np.minimum(self.scale, clearance)
        if np.any(step <= 4 * np.spacing(np.max(np.abs(points), axis=1))):
            raise ValueError("Reaction observation is too close to resolve the field derivative")
        stencil = np.concatenate([points + multiple * step[:, None] * axis
                                  for axis in np.eye(3) for multiple in (1, -1, 2, -2)])
        shifted = self._Potential(stencil).reshape(3, 4, len(points), 3)
        derivative = (8 * (shifted[:, 0] - shifted[:, 1])
                      - shifted[:, 2] + shifted[:, 3]) / (12 * step[:, None])
        magnetic_field = np.column_stack((
            derivative[1, :, 2] - derivative[2, :, 1],
            derivative[2, :, 0] - derivative[0, :, 2],
            derivative[0, :, 1] - derivative[1, :, 0],
        ))
        return potential, magnetic_field


class VolumeFEMBEMSource:
    """Induction heat source for a closed conducting workpiece.

    Impressed and auxiliary H and A must be evaluable anywhere on the
    workpiece boundary, including on its edges and between quadrature points.

    Supply auxiliary (H, A) pairs for the handles of a general closed mesh.
    For a mesh from RevolveLayeredMesh, supply its plane count and loop fields.
    All drive and auxiliary fields are NGSolve coefficient functions in SI.
    The temperature-dependent material supplies Conductivity and Reluctivity.
    """

    def __init__(self, mesh, material, frequency, impressed_h, impressed_a, *,
                 loop_h=None, loop_a=None, planes=None, loops=(), order=2, dense_bytes_limit=2**30,
                 nonlinear_tolerance=1e-3):
        if not np.isfinite(frequency) or frequency <= 0:
            raise ValueError("Frequency must be positive and finite")
        if order < 1 or (planes is not None and (planes < 6 or planes % 2)):
            raise ValueError("Invalid rotation plane count or finite element order")
        if not 0 < nonlinear_tolerance < 1:
            raise ValueError("Nonlinear tolerance must be between zero and one")
        self.mesh = mesh
        self.material = material
        self.frequency = frequency
        self.order = order
        self.nonlinear_tolerance = nonlinear_tolerance
        if planes is None:
            if loop_h is not None or loop_a is not None:
                raise ValueError("Supply general workpiece loop fields with loops")
            self.boundary = _ClosedBoundary(mesh, order, tuple(loops), dense_bytes_limit=dense_bytes_limit)
        else:
            if loops or loop_h is None or loop_a is None:
                raise ValueError("A revolved workpiece requires one auxiliary loop pair")
            self.boundary = _RevolvedBoundary(mesh, order, planes, dense_bytes_limit=dense_bytes_limit)
        self.UpdateDrive(impressed_h, impressed_a, loop_h=loop_h, loop_a=loop_a)
        self.gf = None
        self.loss = None
        self.power = None
        self.update_work = None

    def UpdateDrive(self, impressed_h, impressed_a, *, loop_h=None, loop_a=None):
        self.gf = self.loss = self.power = self.update_work = None
        self._rhs = self._loop = None
        if isinstance(self.boundary, _ClosedBoundary):
            if loop_h is not None or loop_a is not None:
                raise ValueError("General workpiece loop fields belong to the boundary")
            self._rhs = self.boundary.Drive(impressed_h, impressed_a)
            self._loop = self.boundary.loop_columns / np.sqrt(4e-7 * np.pi)
        else:
            if loop_h is None or loop_a is None:
                raise ValueError("A revolved workpiece requires one auxiliary loop pair")
            self._rhs, self._loop = _drive_vector(
                self.boundary, impressed_h, impressed_a, loop_h, loop_a,
            )
        if not np.isfinite(self._rhs).all() or not np.isfinite(self._loop).all():
            self._rhs = self._loop = None
            raise ValueError("Workpiece drive must be finite")

    def Update(self, temperature, *, initial_relative_permeability=None):
        """Solve at the prescribed temperature and publish the accepted state."""
        self.gf = self.loss = self.power = self.update_work = None
        if self._rhs is None:
            raise RuntimeError("A valid workpiece drive is required")
        from concurrent.futures import ThreadPoolExecutor
        from threadpoolctl import threadpool_limits

        if isinstance(self.boundary, _ClosedBoundary):
            self._SolveUpdate(temperature, initial_relative_permeability, map)
            return
        workers = max(1, min(ng.GetNumThreads(), len(self.boundary.volume_orbits)))
        if workers > 1:
            from contextlib import ExitStack

            with threadpool_limits(limits=1, user_api="blas"), ExitStack() as stack:
                pool = stack.enter_context(ThreadPoolExecutor(workers))
                owners = _HarmonicOwners(stack, workers)
                self._SolveUpdate(temperature, initial_relative_permeability, pool.map, owners)
        else:
            self._SolveUpdate(temperature, initial_relative_permeability, map)

    def _SolveUpdate(self, temperature, initial_relative_permeability, map_groups, owners=None):
        mesh, boundary = self.mesh, self.boundary
        volume = boundary.volume
        general = isinstance(boundary, _ClosedBoundary)
        if not general:
            from scipy.sparse.linalg import LinearOperator, gmres
        size = volume.ndof
        omega = 2 * np.pi * self.frequency
        mu0 = 4e-7 * np.pi
        pair = volume * volume
        field = ng.GridFunction(pair)
        real, imag = field.components
        field_values = field.vec.FV().NumPy()
        if not hasattr(boundary, "material_rule"):
            rule = ng.comp.IntegrationRuleSpace(mesh, order=2 * self.order)
            rules = rule.GetIntegrationRules()
            if not general:
                boundary.period_curl = _PeriodCurl(volume, rule, rules, boundary.volume_orbits)
            boundary.material_rule = rule, rules
        rule, rules = boundary.material_rule
        temp, sigma = (ng.GridFunction(rule) for _ in range(2))
        temp.Interpolate(temperature if isinstance(temperature, ng.CF) else ng.CF(temperature))
        temperatures = temp.vec.FV().NumPy()
        conductivity = sigma.vec.FV().NumPy()
        conductivity[:] = self.material.Conductivity(temperatures)
        if not np.all(np.isfinite(conductivity) & (conductivity > 0)):
            raise ValueError("Workpiece conductivity must be positive and finite")

        curl = _NativeVolume(field, rule, rules, sigma, omega) if general else boundary.period_curl
        u, v = volume.TnT()
        mass_form = ng.BilinearForm(volume)
        mass_integrator = ng.SymbolicBFI(omega * sigma * u * v, simd_evaluate=False)
        for element, quadrature in rules.items():
            mass_integrator.SetIntegrationRule(element, quadrature)
        mass_form += mass_integrator
        assembled_mass = mass_form.Assemble().mat
        mass = _NativeMatrixAction(assembled_mass)
        mass_blocks = None
        if not general:
            sparse_mass = _csr(assembled_mass)
            sparse_mass.eliminate_zeros()
            mass_blocks = curl.AverageMassBlocks(sparse_mass)
        del mass_form
        periods, points = curl.periods, curl.points

        def split(z):
            return np.r_[z.real, z.imag]

        def combined(y):
            return y[:size] + 1j * y[size:]

        trace, transpose_trace = boundary.trace, boundary.trace.T
        if owners is not None:
            def row_blocks(matrix):
                matrix = matrix.tocsr()
                ends = np.linspace(0, matrix.shape[0], len(owners.pools) + 1, dtype=int)
                return [matrix[first:last] for first, last in zip(ends[:-1], ends[1:])]

            trace_blocks = row_blocks(trace)
            transpose_blocks = row_blocks(transpose_trace)

            def air_trace(z):
                flux = np.concatenate(list(map_groups(lambda block: block @ z, trace_blocks)))
                potential = boundary.Apply(flux)
                return np.concatenate(list(map_groups(
                    lambda block: block @ potential, transpose_blocks)))
        else:
            def air_trace(z):
                return transpose_trace @ boundary.Apply(trace @ z)

        def air(y):
            z = combined(y)
            if general:
                correction = self._loop @ (self._loop.T @ z)
            else:
                correction = self._loop * (self._loop @ z)
            return split(air_trace(z) / mu0 + correction)

        rhs = split(self._rhs)
        rhs_norm = np.linalg.norm(rhs)
        if not np.isfinite(rhs_norm) or not np.isfinite(temperatures).all():
            raise ValueError("Workpiece RHS norm and temperature must be finite")
        loss = 0.5 * sigma * omega**2 * (real**2 + imag**2)

        def evaluate(x):
            if not np.isfinite(x).all():
                raise RuntimeError("Nonfinite workpiece field")
            field_values[:] = x
            z = combined(x)
            if general:
                amplitude = curl.Amplitude()
            else:
                flux = curl.Curl(z, map_groups)
                amplitude_squared = np.sum(flux[..., :periods]**2 + flux[..., periods:]**2, axis=0)
                amplitude = np.sqrt(amplitude_squared.T.ravel())
            if owners is None:
                secant, differential = self.material.Reluctivity(temperatures, amplitude)
            else:
                def reluctivity(block):
                    return self.material.Reluctivity(*block)

                workers = len(owners.pools)
                blocks = zip(np.array_split(temperatures, workers), np.array_split(amplitude, workers))
                secant, differential = (np.concatenate(parts) for parts in zip(
                    *map_groups(reluctivity, blocks)))
            if (not np.isfinite(amplitude).all() or
                    not np.all(np.isfinite(secant) & (secant > 0)) or
                    not np.all(np.isfinite(differential) & (differential > 0))):
                raise ValueError("Workpiece flux and reluctivity must be finite, with positive reluctivity")
            reluctivity = secant.reshape(periods, points).T
            if general:
                residual = curl.Residual(secant, differential, amplitude)
                power = 0.5 * omega * np.vdot(z, mass @ z).real
                return residual + air(x) - rhs, power, None, reluctivity, differential - secant
            local_amplitude = amplitude.reshape(periods, points).T
            active = local_amplitude > np.sqrt(np.finfo(float).tiny)
            denominator = np.tile(local_amplitude, 2)
            unit_flux = np.divide(flux, denominator, out=np.zeros_like(flux), where=np.tile(active, 2))
            radial_increment = np.where(active, (differential - secant).reshape(periods, points).T, 0)
            if not np.isfinite(radial_increment).all():
                raise ValueError("Workpiece radial reluctivity increment must be finite")
            flux_weight = np.tile(reluctivity * curl.weight[:, None], 2)
            conductive = mass @ z
            residual = split(curl.Transpose(flux * flux_weight, map_groups) + 1j * conductive)
            power = 0.5 * omega * np.vdot(z, conductive).real
            return residual + air(x) - rhs, power, unit_flux, reluctivity, radial_increment

        surface_coefficient = 0.
        if general:
            vector = np.random.default_rng(0).standard_normal(boundary.flux.ndof)
            for _ in range(12):
                image = boundary.inverse_flux_mass @ boundary.Apply(vector)
                vector = image / np.linalg.norm(image)
            surface_coefficient = 0.3 * (vector @ boundary.Apply(vector)) / (
                mu0 * (vector @ (boundary.flux_mass @ vector)))

        def preconditioner_for(reluctivity):
            averaged = reluctivity[:, 0] if general else reluctivity.mean(axis=1)
            if general:
                return _ClosedVolumeInverse(volume, rule, rules, sigma, omega, averaged, surface_coefficient)
            stiffness = curl.Blocks(averaged, map_groups)
            return _RotationInverse(boundary, stiffness, mass_blocks, self._loop, map_groups, owners)

        x = np.zeros(2 * size)
        if general and initial_relative_permeability is None:
            initial_relative_permeability = 20.
        if initial_relative_permeability is not None:
            if not np.isfinite(initial_relative_permeability) or initial_relative_permeability <= 0:
                raise ValueError("Initial relative permeability must be positive and finite")
            initial = preconditioner_for(np.full((points, periods), 1 / (mu0 * initial_relative_permeability)))
            x = split(initial(self._rhs))
            del initial
            if owners is not None:
                owners.Clear()
        r, power, unit_flux, reluctivity, radial_increment = evaluate(x)
        steps, powers, residuals = [], [], []
        preconditioner = None
        for step in range(31):
            error = np.linalg.norm(r)
            powers.append(float(power))
            if not np.isfinite([error, powers[-1]]).all():
                raise RuntimeError("Nonfinite workpiece residual or loss")
            residuals.append(error / rhs_norm if rhs_norm else error)
            linear = not np.any(radial_increment)
            tolerance = 1e-6 if linear else self.nonlinear_tolerance
            if error <= tolerance * rhs_norm:
                break
            if step == 30:
                raise RuntimeError(f"Workpiece Newton solve did not converge ({residuals[-1]:.3g})")
            if step == 0 or steps[-1] > (40 if general else 10):
                preconditioner = None
                preconditioner = preconditioner_for(reluctivity)
            if general:
                tangent = _NativeMatrixAction(curl.tangent.Assemble().mat)
            else:
                material_tangent = curl.PrepareTangent(unit_flux, reluctivity, radial_increment)

            def apply(y):
                if general:
                    return tangent @ y + air(y)
                z = combined(y)
                return split(curl.Tangent(z, material_tangent, map_groups) + 1j * (mass @ z)) + air(y)

            def precondition(y):
                return split(preconditioner(combined(y)))

            target = 1e-7 if linear else max(1e-6, min(1e-2, 0.1 * error / rhs_norm))
            if not linear:  # Solve no further than half of the remaining Newton tolerance.
                target = max(target, min(.5, .5 * tolerance * rhs_norm / error))
            if general:
                solver = ng.krylovspace.GMRESSolver(
                    mat=_RealKrylovOperator(len(x), lambda y: apply(precondition(y))),
                    pre=_RealKrylovOperator(len(x), lambda y: y),
                    tol=target * 0.3, restart=150, maxiter=450)
                load = ng.CreateVVector(len(x))
                load.FV().NumPy()[:] = r
                result = load.CreateVector()
                result.data = solver * load
                correction = precondition(result.FV().NumPy())
                iterations, info = solver.iterations, 0
            else:
                history = []
                op = LinearOperator((len(x), len(x)), matvec=lambda y: apply(precondition(y)), dtype=float)
                y, info = gmres(op, r, rtol=target, restart=150, maxiter=3,
                                callback=history.append, callback_type="pr_norm")
                correction, iterations = precondition(y), len(history)
            linear_error = np.linalg.norm(apply(correction) - r)
            if info or not np.isfinite(linear_error) or linear_error > target * error:
                raise RuntimeError(
                    f"Workpiece linearized solve failed the true residual check "
                    f"({linear_error:.3g} > {target * error:.3g}; iterations={iterations})")
            steps.append(iterations)
            for backtrack in range(20):
                fraction = 0.5**backtrack
                candidate = x - fraction * correction
                trial = evaluate(candidate)
                trial_error = np.linalg.norm(trial[0])
                if not np.isfinite(trial_error):
                    raise RuntimeError("Nonfinite workpiece trial residual")
                if trial_error < error * (1 - 1e-4 * fraction):
                    x = candidate
                    r, power, unit_flux, reluctivity, radial_increment = trial
                    break
            else:
                raise RuntimeError("Workpiece Newton line search did not converge")
        del preconditioner
        self.gf, self.loss, self.power = field, loss, powers[-1]
        self._loss_rules = rules
        self._reaction_weights = np.tile(curl.weight, curl.periods)
        self._reaction_material = conductivity.copy(), reluctivity.T.ravel().copy()
        self._reaction_expansion = None
        self.update_work = {"krylov_steps": steps, "loss_history": powers, "relative_residuals": residuals}

    def Reaction(self, points):
        """Return reaction A (T m) and H (A/m) at exterior points."""
        if self.gf is None:
            raise RuntimeError("Update must succeed before requesting reaction fields")
        points = np.asarray(points, dtype=float)
        if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
            raise ValueError("Reaction points must be a finite array of shape (n, 3)")
        if any(self.mesh(*point).nr >= 0 for point in points):
            raise ValueError("Reaction observation points must be outside the steel")
        if self._reaction_expansion is None:
            rule, _ = self.boundary.material_rule
            vector = ng.GridFunction(ng.VectorValued(rule, dim=3))

            def sample(coefficient):
                vector.Interpolate(coefficient)
                return vector.vec.FV().NumPy().reshape(3, rule.ndof).T.copy()

            conductivity, reluctivity = self._reaction_material
            real, imag = self.gf.components
            locations = sample(ng.CF((ng.x, ng.y, ng.z)))
            field = sample(real) + 1j * sample(imag)
            flux = sample(ng.curl(real)) + 1j * sample(ng.curl(imag))
            weights = self._reaction_weights[:, None]
            currents = (-2j * np.pi * self.frequency * conductivity[:, None]) * field * weights
            moments = (1 / (4e-7 * np.pi) - reluctivity[:, None]) * flux * weights
            self._reaction_expansion = _ReactionExpansion(locations, currents, moments)
        return self._reaction_expansion.Evaluate(points)

    def heat_load(self, test):
        """Build the weak heat load with the accepted electromagnetic loss."""
        if self.loss is None:
            raise RuntimeError("Update must succeed before requesting heat load")
        return self.loss * test * ng.dx(intrules=self._loss_rules)
