"""Analytic source-triangle moments for the static magnetic trace."""

import numpy as np


def TriangleGradient(points, triangles):
    """Integrate (x-y)/|x-y|**3 over paired oriented source triangles.

    This evaluates the principal value in the source plane. Evaluation
    points must avoid source edges and vertices.
    """
    vertices = triangles - points[..., None, :]
    edges = np.roll(triangles, -1, axis=-2) - triangles
    normal = np.cross(edges[..., 0, :], -edges[..., 2, :])
    normal /= np.linalg.norm(normal, axis=-1)[..., None]
    height = np.sum(-vertices[..., 0, :] * normal, axis=-1)
    norms = np.linalg.norm(vertices, axis=-1)
    successors = np.roll(vertices, -1, axis=-2)
    denominator = np.prod(norms, axis=-1) + np.sum(
        np.sum(vertices * successors, axis=-1) * np.roll(norms, 1, axis=-1), axis=-1)
    numerator = np.abs(np.sum(vertices[..., 0, :] * np.cross(
        vertices[..., 1, :], vertices[..., 2, :]), axis=-1))
    angle = 2 * np.arctan2(numerator, denominator)
    gradient = (np.sign(height) * angle)[..., None] * normal
    tangent = edges / np.linalg.norm(edges, axis=-1)[..., None]
    offset = np.linalg.norm(np.cross(vertices, tangent), axis=-1)
    if np.any(offset == 0):
        raise ValueError("source edge line coincides with a quadrature point")
    along = np.sum(vertices * tangent, axis=-1)
    endpoint = np.sum(successors * tangent, axis=-1)
    edge_integrals = np.arcsinh(endpoint / offset) - np.arcsinh(along / offset)
    gradient += np.sum(
        np.cross(tangent, normal[..., None, :]) * edge_integrals[..., None], axis=-2)
    return gradient


def NearTrianglePairs(triangles, radius_factor=4):
    """Return target/source index pairs within a scaled centroid radius."""
    from scipy.spatial import cKDTree

    centers = triangles.mean(axis=1)
    radii = np.linalg.norm(triangles - centers[:, None], axis=2).max(axis=1)
    pairs = cKDTree(centers).query_pairs(2 * radius_factor * radii.max(), output_type="ndarray")
    target, source = pairs.T
    keep = np.linalg.norm(centers[target] - centers[source], axis=1) <= (
        radius_factor * (radii[target] + radii[source]))
    target, source = target[keep], source[keep]
    return np.concatenate((target, source)), np.concatenate((source, target))


def IntegrateRT0TracePairs(target, source, target_sign, source_sign, *, order=12):
    """Return principal-value local RT0 blocks for paired triangles.

    Local basis functions are indexed by their opposite vertices and
    normalized to unit edge flux. Signs convert the local basis to a
    consistent global edge orientation. Coincident panels have zero
    principal value. The half jump belongs in the global mass term.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    nodes = (nodes + 1) / 2
    u, v = np.meshgrid(nodes, nodes, indexing="ij")
    weights = (np.outer(weights, weights) * (1 - u) / 4).ravel()
    shape = np.stack(((1-u)*(1-v), u, (1-u)*v), axis=-1).reshape(-1, 3)
    target_cross = np.cross(target[:, 1]-target[:, 0], target[:, 2]-target[:, 0])
    target_area2 = np.linalg.norm(target_cross, axis=1)
    source_area2 = np.linalg.norm(
        np.cross(source[:, 1]-source[:, 0], source[:, 2]-source[:, 0]), axis=1)
    coplanar = np.all(np.abs(np.einsum(
        "pti,pi->pt", source-target[:, :1], target_cross / target_area2[:, None]))
        <= 32*np.finfo(float).eps*np.sqrt(target_area2)[:, None], axis=1)
    result = np.zeros((len(target), 3, 3))
    active = ~coplanar
    points = np.einsum("qt,pti->pqi", shape, target[active])
    gradient = TriangleGradient(points, source[active, None]) / (4*np.pi)
    # For an affine RT0 source J(y), J(y)-J(x) is parallel to
    # y-x and drops out of the cross product with the kernel gradient.
    source_basis = (points[:, :, None]-source[active, None]) / source_area2[active, None, None, None]
    target_basis = (points[:, :, None]-target[active, None]) / target_area2[active, None, None, None]
    applied = np.cross(target_cross[active, None, None],
                       np.cross(source_basis, gradient[:, :, None]))
    result[active] = np.einsum("q,pqti,pqsi->pts", weights, target_basis, applied)
    return result * target_sign[:, :, None] * source_sign[:, None, :]


def AssembleCorrectedPrincipalValue(space, *, order=10, batch_size=1024, far_coords=None, aca_eps=None, progress=None):
    """Assemble a dense far baseline and sparse analytic near replacement.

    Interaction batches bound scratch memory. Only the FE topology setup
    iterates over individual elements. The half jump is assembled separately.
    """
    from itertools import islice
    from scipy.sparse import coo_matrix

    triangles, dofs, signs = _RT0PanelData(space)
    i, j = NearTrianglePairs(triangles)
    count = len(triangles)
    near = np.sort(np.concatenate((i * count + j, np.arange(count) * (count + 1))))
    matrix_shape = (space.ndof, space.ndof)
    centers = triangles.mean(axis=1)
    radii = np.linalg.norm(triangles - centers[:, None], axis=2).max(axis=1)
    correction = []
    # Reuse rigidly translated/rotated panel pairs along repeated sweep
    # spans. Quantization is 0.1 pm absolute in the target's local frame.
    cache = {}
    unit_sign = np.ones((batch_size, 3))
    if progress is not None:
        progress("near pairs", 0, len(i))
    for start in range(0, len(i), batch_size):
        t, s = i[start:start+batch_size], j[start:start+batch_size]
        target, source = triangles[t], triangles[s]
        first = target[:, 1] - target[:, 0]
        normal = np.cross(first, target[:, 2] - target[:, 0])
        first /= np.linalg.norm(first, axis=1)[:, None]
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        axes = np.stack((first, np.cross(normal, first), normal), axis=2)
        shape = np.concatenate((target[:, 1:], source), axis=1) - target[:, :1]
        keys = np.rint((shape @ axes).reshape(-1, 15) * 1e13).astype(np.int64)
        descriptors, representative, inverse = np.unique(
            keys, axis=0, return_index=True, return_inverse=True)
        key_bytes = [row.tobytes() for row in descriptors]
        absent = np.asarray([k not in cache for k in key_bytes])
        excess = len(cache) + np.count_nonzero(absent) - 100000
        if excess > 0:
            # Keep entries needed by the current batch while evicting old ones.
            needed = set(key_bytes)
            stale = list(islice((k for k in cache if k not in needed), max(excess, 4096)))
            for k in stale:
                del cache[k]
        selected = representative[absent]
        if len(selected):
            # Use low-order target quadrature only where the analytic
            # source moment varies smoothly over the target panel.
            a, b = t[selected], s[selected]
            separated = np.linalg.norm(centers[a] - centers[b], axis=1) >= 2 * (radii[a] + radii[b])
            fresh = np.empty((len(selected), 3, 3))
            for mask, target_order in ((separated, min(order, 6)), (~separated, order)):
                subset = selected[mask]
                count_subset = len(subset)
                fresh[mask] = IntegrateRT0TracePairs(
                    target[subset], source[subset], unit_sign[:count_subset],
                    unit_sign[:count_subset], order=target_order)
            cache.update(zip((k for k, missing in zip(key_bytes, absent) if missing), fresh))
        blocks = np.stack([cache[k] for k in key_bytes])[inverse]
        correction.append(blocks * signs[t, :, None] * signs[s, None, :])
        if progress is not None and (start % (batch_size * 128) == 0 or start + batch_size >= len(i)):
            progress("near quadrature", min(start + batch_size, len(i)), len(i))
    if correction:
        blocks = np.concatenate(correction)
        shape = blocks.shape
        sparse_near = coo_matrix((blocks.ravel(), (
            np.broadcast_to(dofs[i, :, None], shape).ravel(),
            np.broadcast_to(dofs[j, None, :], shape).ravel())), shape=matrix_shape).tocsr()
    else:
        sparse_near = coo_matrix(matrix_shape).tocsr()

    if far_coords is not None:
        from radia import _radia_pybind

        panel, opposite = np.indices(dofs.shape)
        by_dof = np.argsort(dofs.ravel(), kind="stable")
        if not np.array_equal(dofs.ravel()[by_dof], np.repeat(np.arange(space.ndof), 2)):
            raise ValueError("static RT0 trace requires a closed two-panel edge manifold")
        support = np.stack((panel, signs * (opposite + 1)), axis=-1)
        support = np.asarray(support.reshape(-1, 2)[by_dof].reshape(-1, 4), dtype=np.int32)
        manager = _radia_pybind.HACApKBEMManager._from_static_trace_far(
            np.ascontiguousarray(far_coords), np.ascontiguousarray(triangles.reshape(-1, 9)),
            support,
        )
        if progress is not None:
            progress("far compression", 0, 1)
        if not manager.BuildHMatrix(aca_eps=aca_eps):
            raise RuntimeError("failed to compress the static RT0 far trace")
        return manager, sparse_near, len(i)

    result = np.zeros(matrix_shape)
    # Degree-two triangle rule for well-separated pairs only.
    barycentric = (np.ones((3, 3)) + 3*np.eye(3)) / 6
    points = barycentric @ triangles
    axes = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    area2 = np.linalg.norm(axes, axis=1)
    basis = ((points[:, :, None]-triangles[:, None])
             * signs[:, None, :, None] / area2[:, None, None, None])
    for start in range(0, count * count, batch_size):
        stop = min(start + batch_size, count * count)
        bounds = np.searchsorted(near, (start, stop))
        keep = np.ones(stop - start, dtype=bool)
        keep[near[bounds[0]:bounds[1]] - start] = False
        pairs = start + np.flatnonzero(keep)
        t, s = np.divmod(pairs, count)
        delta = points[t, :, None]-points[s, None, :]
        kernel = delta / np.linalg.norm(delta, axis=-1)[..., None]**3
        field = np.cross(basis[s, None], kernel[..., None, :])
        traced = np.cross(axes[t, None, None, None], field)
        block = np.einsum("patk,pabsk->pts", basis[t], traced)
        block *= area2[s, None, None] / (144*np.pi)
        np.add.at(result, (dofs[t, :, None], dofs[s, None, :]), block)
    return result, sparse_near, len(i)


def _RT0PanelData(space):
    from ngsolve import BND

    mesh = space.mesh
    elements = list(mesh.Elements(BND))
    coordinates = np.asarray([tuple(vertex.point) for vertex in mesh.vertices])
    indices = np.asarray([[vertex.nr for vertex in element.vertices] for element in elements])
    triangles = coordinates[indices]
    dofs = np.asarray([space.GetDofNrs(element) for element in elements])
    # NGSolve's reference triangle numbers vertices (1,0), (0,1), (0,0).
    ref_vertices = np.asarray([[1, 0], [0, 1], [0, 0]])
    probe = np.asarray([.21, .32])
    shapes = np.asarray([np.array(space.GetFE(element).CalcShape(*probe))
                         for element in elements])
    template = probe - ref_vertices
    cross = (shapes[:, :, None, 0] * template[None, None, :, 1]
             - shapes[:, :, None, 1] * template[None, None, :, 0])
    opposite = np.argmin(abs(cross), axis=2)
    chosen = template[opposite]
    signs = np.sign(np.sum(shapes * chosen, axis=2))
    permutation = np.argsort(opposite, axis=1)
    dofs = np.take_along_axis(dofs, permutation, axis=1)
    signs = np.take_along_axis(signs, permutation, axis=1)
    return triangles, dofs, signs


def CheckFarAction(space, manager, current, *, samples=24):
    """Compare the compressed far action with direct quadrature on sampled rows."""
    triangles, dofs, signs = _RT0PanelData(space)
    rows = np.unique(np.linspace(0, space.ndof - 1, min(samples, space.ndof), dtype=int))
    barycentric = (np.ones((3, 3)) + 3*np.eye(3)) / 6
    points = barycentric @ triangles
    axes = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    area2 = np.linalg.norm(axes, axis=1)
    basis = (points[:, :, None]-triangles[:, None]) * signs[:, None, :, None]
    source = np.einsum("ps,pask->pak", current[dofs], basis, optimize=True)
    centers = triangles.mean(axis=1)
    radii = np.linalg.norm(triangles-centers[:, None], axis=2).max(axis=1)
    reference = np.zeros(len(rows), dtype=complex)
    for i, row in enumerate(rows):
        for t, opposite in zip(*np.where(dofs == row)):
            far = np.linalg.norm(centers-centers[t], axis=1) > 4*(radii+radii[t])
            delta = points[t, :, None, None]-points[None, far]
            kernel = delta / np.linalg.norm(delta, axis=-1)[..., None]**3
            field = np.cross(source[None, far], kernel)
            traced = np.cross(axes[t], field)
            reference[i] += np.einsum("ak,ajbk->", basis[t, :, opposite], traced) / (
                144*np.pi*area2[t])
    actual = (manager.MatVec(np.ascontiguousarray(current.real))
              + 1j*manager.MatVec(np.ascontiguousarray(current.imag)))[rows]
    scale = np.linalg.norm(reference)
    error = np.linalg.norm(actual-reference)
    return float(error / scale if scale else error)
