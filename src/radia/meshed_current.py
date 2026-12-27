"""Impressed coil currents that fit a curl-curl right-hand side.

:func:`CorrectCoilCurrent` corrects a given current density, also in a coil cut
by symmetry planes, in curved or mixed elements, or not resolved by the mesh.

Two discretisations give the resistive (minimum-dissipation) current of a
connected closed conductor:

* :func:`SolveClosedCoilCurrent` -- mixed RT0/P0, exactly divergence-free.
* :func:`SolveClosedCoilCurrentPhi` -- A-phi primal form: an electric scalar
  potential in H1 with one thick cut across the loop. Its piecewise-constant J
  is weakly divergence-free against every P1 function, i.e. orthogonal to the
  gradients inside lowest-order Nedelec spaces, which keeps a curl-curl
  right-hand side compatible without projection.
"""
from __future__ import annotations

import math
import re
import warnings
import time

import numpy as np
import ngsolve as ng


def _solve_rt0_saddle(matrix, rhs, free, velocity_dofs):
    """Solve the unchanged mixed equations through an SPD pressure Schur CG.

    SparseCholesky factors the velocity mass and a diagonal-mass Schur
    preconditioner. The exact Schur operator uses the full mass inverse;
    neither a pressure penalty nor a lumped physical mass is introduced.
    """
    from radia.ngsolve_sparse import RealSparseMatrixType
    from scipy.sparse import coo_matrix, diags
    from scipy.sparse.linalg import LinearOperator, cg

    rows, cols, values = matrix.COO()
    full = coo_matrix((np.asarray(values), (rows, cols)),
                      shape=(matrix.height, matrix.width)).tocsr()
    if isinstance(matrix, RealSparseMatrixType(symmetric=True)):
        full = full + full.T - diags(full.diagonal())
    active = np.flatnonzero(np.array(list(free), dtype=bool))
    velocity = active[active < velocity_dofs]
    pressure = active[active >= velocity_dofs]
    if not len(velocity):
        raise ValueError("drive does not excite a resolved closed current path")
    mass = full[velocity][:, velocity]
    divergence = full[pressure][:, velocity]

    def factor_apply(sparse):
        data = sparse.tocoo()
        native = RealSparseMatrixType().CreateFromCOO(
            data.row.tolist(), data.col.tolist(), data.data.tolist(), *data.shape)
        inverse = native.Inverse(inverse="sparsecholesky")

        def apply(values):
            source = native.CreateColVector()
            source.FV().NumPy()[:] = values
            answer = native.CreateRowVector()
            answer.data = inverse * source
            return answer.FV().NumPy().copy()
        return apply

    mass_solve = factor_apply(mass)
    schur_pre = factor_apply(divergence @ diags(1 / mass.diagonal()) @ divergence.T)
    schur = LinearOperator((len(pressure), len(pressure)), dtype=float,
                           matvec=lambda x: divergence @ mass_solve(divergence.T @ x))
    pre = LinearOperator(schur.shape, dtype=float, matvec=schur_pre)
    load = rhs.FV().NumPy()
    schur_rhs = divergence @ mass_solve(load[velocity]) - load[pressure]
    iterations = 0

    def counted(_):
        nonlocal iterations
        iterations += 1

    p, info = cg(schur, schur_rhs, M=pre, rtol=1e-13, atol=0,
                 maxiter=max(100, 2 * len(pressure)), callback=counted)
    if info != 0:
        raise RuntimeError(f"RT0 pressure Schur CG did not converge (info={info})")
    result = rhs.CreateVector()
    result[:] = 0
    result.FV().NumPy()[pressure] = p
    result.FV().NumPy()[velocity] = mass_solve(load[velocity] - divergence.T @ p)
    residual = rhs.CreateVector()
    residual.data = rhs - matrix * result
    relative = float(np.linalg.norm(residual.FV().NumPy()[active]) /
                     max(np.linalg.norm(load[active]), 1e-300))
    from radia._residual_gate import RELATIVE_LIMIT
    if not np.isfinite(relative) or relative > RELATIVE_LIMIT:
        raise RuntimeError(f"RT0 mixed true relative residual {relative:.3e} exceeds {RELATIVE_LIMIT:g}")
    return result, relative, iterations


def SolveClosedCoilCurrent(mesh, drive, *, current_A, drive_length_m,
                              materials=("coil",), inverse="sparsecholesky"):
    """Solve the RT0/P0 minimum-energy current with insulating conductor walls.

    ``drive`` must describe a unit tangential drive along a complete straight
    leg of length ``drive_length_m``. Its volume pairing with a conservative
    current is then length times section current. Geometry/source identity is
    the caller's responsibility. Only one connected, straight-tet conductor
    is supported. Use a caller-owned TaskManager for parallel assembly.

    The field minimizes integral |J|^2 with zero discrete divergence, in
    contrast to a continuous scalar-potential gradient whose normal component
    can jump between cells. No reference-solver field enters this solve.

    The mixed saddle system is solved by pressure Schur CG with exact mass
    application and SparseCholesky subsolves, checked on the original mixed
    equations. ``inverse`` selects these subsolves and must be sparsecholesky.
    """
    if inverse != "sparsecholesky":
        raise ValueError("closed-coil direct subsolves require inverse='sparsecholesky'")
    current_A, length = float(current_A), float(drive_length_m)
    if not math.isfinite(current_A) or not math.isfinite(length) or length <= 0:
        raise ValueError("finite current and positive finite drive length required")
    names = tuple(materials)
    if not names or not set(names) <= set(mesh.GetMaterials()):
        raise ValueError("conductor material labels are missing")
    if mesh.GetCurveOrder() != 1:
        raise ValueError("closed-coil current currently requires straight tet4 geometry")
    if drive.dim != 3:
        raise ValueError("drive must be a three-component coefficient function")
    region = mesh.Materials("|".join(re.escape(name) for name in names))
    cells = [el for el in mesh.Elements() if el.mat in names]
    if not cells or any(el.type != ng.ET.TET for el in cells):
        raise ValueError("nonempty tetrahedral conductor required")
    started = time.perf_counter()
    owners = {}
    adjacent = {el.nr: [] for el in cells}
    for el in cells:
        for face in el.faces:
            owners.setdefault(face.nr, []).append(el.nr)
    for sharing in owners.values():
        if len(sharing) > 2:
            raise ValueError("nonmanifold conductor face")
        if len(sharing) == 2:
            a, b = sharing
            adjacent[a].append(b)
            adjacent[b].append(a)
    visited, pending = set(), [cells[0].nr]
    while pending:
        cell = pending.pop()
        if cell not in visited:
            visited.add(cell)
            pending.extend(adjacent[cell])
    if len(visited) != len(cells):
        raise ValueError("conductor must be face-connected; split independent coils")
    V = ng.Compress(ng.HDiv(mesh, order=0, RT=True, definedon=region))
    Q = ng.Compress(ng.L2(mesh, order=0, definedon=region))
    X = V * Q
    (u, p), (v, q) = X.TnT()
    a = ng.BilinearForm(X, symmetric=True)
    a += (ng.InnerProduct(u, v) + ng.div(u)*q + ng.div(v)*p)*ng.dx(definedon=region)
    f = ng.LinearForm(X)
    f += ng.InnerProduct(drive, v)*ng.dx(definedon=region)
    free = X.FreeDofs()
    for face, sharing in owners.items():
        if len(sharing) == 1:
            dofs = V.GetDofNrs(ng.NodeId(ng.FACE, face))
            if len(dofs) != 1 or dofs[0] < 0:
                raise RuntimeError("unexpected RT0 wall DOF layout")
            free[dofs[0]] = False
    free[V.ndof] = False  # One pressure gauge for the connected conductor.
    solution = ng.GridFunction(X)
    a.Assemble()
    f.Assemble()
    solved, linear_residual, schur_iterations = _solve_rt0_saddle(
        a.mat, f.vec, free, V.ndof)
    solution.vec.data = solved
    flux = solution.components[0]
    pairing = float(ng.Integrate(ng.InnerProduct(flux, drive), mesh, definedon=region))
    drive_energy = float(ng.Integrate(ng.InnerProduct(drive, drive), mesh, definedon=region))
    if (not math.isfinite(pairing) or not math.isfinite(drive_energy)
            or pairing <= 1e-12*max(drive_energy, 1e-300)):
        raise ValueError("drive does not excite a resolved closed current path")
    current = ng.GridFunction(V, name="conservative_current_density")
    current.vec.data = (current_A*length/pairing)*flux.vec
    div2 = float(ng.Integrate(ng.div(current)**2, mesh, definedon=region))
    energy = float(ng.Integrate(ng.InnerProduct(current, current), mesh, definedon=region))
    relative_divergence = length*math.sqrt(max(div2, 0)/max(energy, 1e-300))
    if not math.isfinite(relative_divergence) or relative_divergence > 1e-8:
        raise RuntimeError("current divergence gate failed")
    return {"current": current, "space": V,
            "stats": {"current_A": current_A, "drive_length_m": length,
                      "conductor_cells": len(cells), "ndof": X.ndof,
                      "linear_solver": "pressure_schur_cg",
                      "inverse": inverse,
                      "linear_relative_residual": linear_residual,
                      "schur_iterations": schur_iterations,
                      "relative_divergence": relative_divergence,
                      "section_current_A": float(ng.Integrate(ng.InnerProduct(current, drive),
                                                  mesh, definedon=region))/length,
                      "runtime_s": time.perf_counter()-started}}


class _CoilCurrentResult(dict):
    """Result dict whose ``"phi"`` GridFunction is built on first access."""

    def __init__(self, build_phi, values):
        super().__init__(values)
        self._build_phi = build_phi

    def __missing__(self, key):
        if key != "phi":
            raise KeyError(key)
        self["phi"] = value = self._build_phi()
        return value


def SolveClosedCoilCurrentPhi(mesh, *, current_A, cut_origin, cut_normal,
                                  cut_radius_m, inverse, materials=("coil",)):
    """A-phi DC current of a closed coil: J = -sigma (grad phi + h), phi in H1.

    ``h`` is the gradient of a function that jumps by one across a thick cut:
    the conductor faces crossing the plane through ``cut_origin`` with normal
    ``cut_normal``, restricted to cells whose centroid lies within
    ``cut_radius_m`` of the origin in that plane (so a plane crossing the loop
    twice cuts it once, as a current condition with a direction and an origin
    does). The cut must span the conductor cross-section completely; its
    border must lie on the conductor surface, otherwise this fails loudly.
    Conductor walls are insulating (natural J.n = 0). ``current_A`` is the net
    current through the cut in the direction of ``cut_normal``. Uniform
    conductivity; straight tets; one face-connected conductor.

    The computation is one native pass over the conductor only
    (``radia.ams.ClosedCoilCurrentPhi``): its tets, faces and
    connectivity, the cut and its completeness, the jump function, the P1
    Laplacian on the conductor vertices (one vertex gauged; ``inverse="cg_amg"`` uses CG + AMG to a true relative residual of 1e-12 and
    fails if it does not converge, any NGSolve inverse type such as
    ``"sparsecholesky"`` solves directly), the current, the weak-divergence
    gate and the cut-face flux. Parallel under a caller-owned TaskManager.

    Returns ``current`` (piecewise-constant GridFunction components in A/m^2
    on the conductor, as a vector CoefficientFunction), ``components``,
    ``phi`` and ``stats`` with the weak-divergence residual, the face-averaged
    flux through the cut and the timing. ``phi`` (a GridFunction on an H1
    space over the mesh, restricted to the conductor) is built on first access.
    """
    import radia.ams as ams

    current_A = float(current_A)
    origin = np.asarray(cut_origin, dtype=float).reshape(3)
    normal = np.asarray(cut_normal, dtype=float).reshape(3)
    radius = float(cut_radius_m)
    if not (math.isfinite(current_A) and np.all(np.isfinite(origin))
            and np.all(np.isfinite(normal)) and math.isfinite(radius) and radius > 0):
        raise ValueError("finite current, cut origin, cut normal and positive cut radius required")
    if np.linalg.norm(normal) < 1e-12:
        raise ValueError("cut normal must be nonzero")
    normal = normal / np.linalg.norm(normal)
    names = tuple(materials)
    if not names or not set(names) <= set(mesh.GetMaterials()):
        raise ValueError("conductor material labels are missing")
    if mesh.GetCurveOrder() != 1:
        raise ValueError("closed-coil current currently requires straight tet4 geometry")
    started = time.perf_counter()
    indices = [index for index, name in enumerate(mesh.GetMaterials()) if name in set(names)]
    native = ams.ClosedCoilCurrentPhi(mesh, indices, current_A, origin.tolist(), normal.tolist(),
                                      radius, inverse)
    element_numbers = np.asarray(native["elements"])
    density = np.asarray(native["density"])

    # Order-0 L2 carries one dof per element, numbered by the element.
    scalar = ng.L2(mesh, order=0)
    if (scalar.ndof != mesh.ne or scalar.GetDofNrs(ng.ElementId(ng.VOL, mesh.ne - 1))[0] != mesh.ne - 1):
        raise RuntimeError("unexpected order-0 L2 dof layout")
    components = []
    for k in range(3):
        gf = ng.GridFunction(scalar)
        data = gf.vec.FV().NumPy()
        data[:] = 0.0
        data[element_numbers] = density[:, k]
        components.append(gf)
    current = ng.CF(tuple(components))
    region = mesh.Materials("|".join(re.escape(name) for name in names))
    vertices = np.asarray(native["vertices"], dtype=np.int64)
    potential = np.asarray(native["phi"])

    def build_phi():
        potential_space = ng.H1(mesh, order=1, definedon=region)     # dof = vertex number
        phi = ng.GridFunction(potential_space, name="electric_scalar_potential")
        phi.vec.FV().NumPy()[:] = 0.0
        phi.vec.FV().NumPy()[vertices] = potential
        return phi

    face_flux = float(native["cut_face_flux_A"])
    return _CoilCurrentResult(build_phi, {
            "current": current, "components": components,
            "stats": {"method": "A-phi H1 potential with one thick cut",
                      "current_A": current_A, "conductor_cells": int(len(element_numbers)),
                      "cut_faces": int(native["cut_faces"]),
                      "jump_support_cells": int(native["support_cells"]),
                      "phi_ndof": int(native["phi_ndof"]),
                      "relative_weak_divergence": float(native["relative_weak_divergence"]),
                      "cut_face_flux_A": face_flux,
                      "cut_face_flux_relative_error": (abs(face_flux - current_A) / abs(current_A)
                                                       if current_A else abs(face_flux)),
                      "inverse": inverse, "native_timing_s": dict(native["timing"]),
                      "runtime_s": time.perf_counter() - started}})


def _table(rows):
    """Rows of different lengths as one array, filled up with their first entry."""
    widest = max(map(len, rows))
    return np.array([row + row[:1]*(widest - len(row)) for row in rows])


def _connected_pieces(nodes, count):
    """Smallest number in the connected piece of each vertex or face."""
    label = np.arange(count)
    first, second = np.repeat(nodes[:, 0], nodes.shape[1] - 1), nodes[:, 1:].ravel()
    while True:
        low = np.minimum(label[first], label[second])
        updated = label.copy()
        np.minimum.at(updated, label[first], low)
        np.minimum.at(updated, label[second], low)
        updated = updated[updated]
        if np.array_equal(updated, label):
            return label
        label = updated


def CorrectCoilCurrent(space, current, *, materials=("coil",), max_change=0.1,
                       integration_order=None):
    """Remove the gradient part of a given coil current density.

    A current density J that does not follow the mesh has a small discrete
    divergence, and a curl-curl system with such a right-hand side is
    inconsistent in the air. This solves (grad phi, grad q) = (J, grad q) on
    the elements that carry current, for all scalar functions q whose gradients
    ``space`` can represent, and uses J - grad phi. In this weak sense no
    current leaves through the free surface of the coil. On boundaries where
    ``space`` constrains tangential A (``dirichlet``), phi is zero and the
    current passes through, as in a coil cut by symmetry planes. It must return
    through constrained boundaries connected to the first one: a warning is
    given when a net current remains, because only a conductor between the
    boundaries can then carry it back. Current through periodic boundaries is
    not supported.

    ``space`` is the HCurl space of the analysis and ``current`` the vector
    coefficient function J in A/m^2, real or complex. Only ``materials`` are
    used, and there only the elements where J is not zero, so J may also
    describe a coil inside a coarser material region.

    J is known only at the integration points. The correction does not replace
    a mesh that resolves the coil: compare the ampere turns of ``current`` with
    the wanted value when the coil is not in the mesh. A finer rule is used as
    a check, element by element, and a difference of |J|^2 above half of
    ``max_change`` raises; above 0.001 a warning is given. A thin layer that lies between the points of both rules, next to a
    current that is resolved, stays unseen.

    The part removed, |grad phi| / |J| in the L2 norm of each separate coil,
    must not exceed ``max_change``. A larger part means that J does not flow
    along the coil, that the coil ends at a boundary without a condition on A,
    or that the mesh of the coil is very coarse. Coil elements joined by faces
    count as one coil within a material: give windings that touch each other
    different materials.

    Returns ``rhs``, the assembled LinearForm of J - grad phi on ``space``;
    ``current``, the corrected coefficient function, zero outside the coil;
    and ``stats``. Use
    ``rhs``: another integration rule for ``current`` brings back a small
    divergence. A load added to ``rhs`` must be consistent by itself. Assembly
    is parallel under a caller-owned TaskManager.
    """
    from radia._residual_gate import RELATIVE_LIMIT

    mesh = space.mesh
    if mesh.dim != 3 or current.dim != 3:
        raise ValueError("a three-dimensional mesh and a three-component current are required")
    if current.is_complex and not space.is_complex:
        raise ValueError("a complex current requires a complex space")
    max_change = float(max_change)
    if not 0 < max_change < 1:
        raise ValueError("max_change must lie between 0 and 1")
    names = {materials} if isinstance(materials, str) else set(materials)
    if not names or not names <= set(mesh.GetMaterials()):
        raise ValueError("coil material labels are missing")
    order = 2*space.globalorder + 4 if integration_order is None else int(integration_order)
    if order < 2:
        raise ValueError("integration_order must be at least 2")
    # One rule for every integral: the two sides then cancel to rounding.
    rules = {kind: ng.IntegrationRule(kind, order)
             for kind in (ng.ET.TET, ng.ET.PRISM, ng.ET.PYRAMID, ng.ET.HEX)}
    finer = {kind: ng.IntegrationRule(kind, order + 10) for kind in rules}
    region = mesh.Materials("|".join(re.escape(name) for name in names))

    parts = [(1, current.real), (1j, current.imag)] if current.is_complex else [(1, current)]
    constants = ng.L2(mesh, order=0)

    def squares(fields, measure):
        """Integral of the squared fields over each element."""
        form = ng.LinearForm(constants)
        for field in fields:
            form += field*field*constants.TestFunction()*measure
        form.Assemble()
        return form.vec.FV().NumPy().copy()

    strength = squares([part for _, part in parts], ng.dx(definedon=region, intrules=rules))
    check = squares([part for _, part in parts], ng.dx(definedon=region, intrules=finer))
    if not (np.all(np.isfinite(strength)) and np.all(np.isfinite(check))):
        raise ValueError("the current density must be finite")
    chosen = np.flatnonzero(strength)
    if not len(chosen):
        raise ValueError("the coil carries no current")

    def present(dof):
        return dof >= 0 and space.CouplingType(dof) != ng.COUPLING_TYPE.UNUSED_DOF

    elements = ng.BitArray(mesh.ne)
    elements.Clear()
    for number in chosen:
        elements.Set(int(number))
    dx = ng.dx(definedonelements=elements, intrules=rules)

    # One order above the edge space: its gradients include all that the space can hold.
    scalar = ng.H1(mesh, order=space.globalorder + 1)
    active = ng.BitArray(scalar.ndof)
    active.Clear()
    free = space.FreeDofs()
    nodes, faces, driven, kinds = [], [], [], []
    for number in chosen:
        element = mesh[ng.ElementId(ng.VOL, int(number))]
        dofs = [d for d in space.GetDofNrs(element) if present(d)]
        if not dofs:
            raise ValueError(f"the space is not defined on the coil material {element.mat!r}")
        # NGSolve counts order 0 as 1 on tetrahedra, and every order one higher on the other shapes.
        usual = max(space.globalorder, 1) if element.type == ng.ET.TET else space.globalorder + 1
        if (space.GetFE(ng.ElementId(ng.VOL, int(number))).order > usual
                or space.globalorder == 0 and len(dofs) > len(element.edges)):
            raise ValueError("a space with locally raised order is not supported")
        kinds.append(element.index)
        driven.append(any(free[d] for d in dofs))
        nodes.append([v.nr for v in element.vertices])
        faces.append([f.nr for f in element.faces])
        for dof in scalar.GetDofNrs(element):
            active.Set(dof)
    # A winding that only the finer rule sees. An element that shares a vertex with a seen one is
    # a cut edge of that coil and is counted there.
    extra = [mesh[ng.ElementId(ng.VOL, int(number))]
             for number in np.flatnonzero((strength == 0) & (check > 0))]
    if extra:
        corners = _table(nodes + [[v.nr for v in element.vertices] for element in extra])
        materials_of = np.array(kinds + [element.index for element in extra])
        _, label = np.unique(corners + mesh.nv*materials_of[:, None], return_inverse=True)
        label = label.reshape(corners.shape)
        group = _connected_pieces(label, label.max() + 1)[label[:, 0]]
        unseen = ~np.isin(group[len(nodes):], group[:len(nodes)])
        if unseen.any():
            point = mesh[extra[int(np.argmax(unseen))].vertices[0]].point
            raise ValueError(
                "the integration points do not resolve the coil: a part near "
                f"({point[0]:.4g}, {point[1]:.4g}, {point[2]:.4g}) lies between them. "
                "Refine the mesh or make it follow the coil")
    nodes, faces, kinds = _table(nodes), _table(faces), np.array(kinds)
    used = np.unique(nodes)
    pieces = _connected_pieces(nodes, mesh.nv)[used]

    # Boundary regions whose elements have only constrained unknowns.
    constrained = [True]*len(mesh.GetBoundaries())
    for element in mesh.Elements(ng.BND):
        if constrained[element.index]:
            dofs = [d for d in space.GetDofNrs(element) if present(d)]
            constrained[element.index] = bool(dofs) and not any(free[d] for d in dofs)
    walls = [[v.nr for v in element.vertices] for element in mesh.Elements(ng.BND)
             if constrained[element.index]]
    in_coil = np.zeros(mesh.nv, dtype=bool)
    in_coil[used] = True
    held = np.zeros(mesh.nv, dtype=bool)
    touched = set()
    for element in mesh.Elements(ng.BND):
        if constrained[element.index]:
            corners = [v.nr for v in element.vertices]
            held[corners] = True
            for dof in scalar.GetDofNrs(element):
                active.Clear(dof)
            if in_coil[corners].all():
                touched.add(element.mat)
    loose = np.setdiff1d(pieces, pieces[held[used]])
    for vertex in loose:  # the constant of a piece that touches no constrained boundary
        active.Clear(int(vertex))

    p, q = scalar.TnT()
    laplace = ng.BilinearForm(scalar, symmetric=True)
    laplace += ng.grad(p)*ng.grad(q)*dx
    laplace.Assemble()
    inverse = laplace.mat.Inverse(active, inverse="sparsecholesky")
    projector = ng.Projector(active, True)
    gradient, residual = None, 0.0
    leaving = np.zeros(mesh.nv, dtype=complex)
    for unit, part in parts:
        load = ng.LinearForm(scalar)
        load += part*ng.grad(q)*dx
        load.Assemble()
        phi = ng.GridFunction(scalar)
        phi.vec.data = inverse*load.vec
        rest = load.vec.CreateVector()
        rest.data = load.vec - laplace.mat*phi.vec
        leaving += unit*rest.FV().NumPy()[:mesh.nv]  # current through the constrained vertices
        rest.data = projector*rest
        load.vec.data = projector*load.vec
        scale = ng.Norm(load.vec)
        if scale > 0:
            residual = max(residual, ng.Norm(rest)/scale)
        term = unit*ng.grad(phi)
        gradient = term if gradient is None else gradient + term
    if not np.isfinite(residual) or residual > RELATIVE_LIMIT:
        raise RuntimeError(f"coil current correction residual {residual:.3e} exceeds {RELATIVE_LIMIT:g}")

    # Judged for each coil (elements joined by faces, one material): a large coil must not hide a
    # wrong small one.
    _, sides = np.unique(faces + mesh.nface*kinds[:, None], return_inverse=True)
    sides = sides.reshape(faces.shape)
    _, owner = np.unique(_connected_pieces(sides, sides.max() + 1)[sides[:, 0]], return_inverse=True)
    if not np.bincount(owner, driven).all():
        raise ValueError("the space has no free unknown in a coil, so its current would have no effect")
    known = np.bincount(owner, strength[chosen])
    # Element by element: differences of single elements would cancel in a sum.
    difference = np.abs(check - strength)
    unresolved = float(max(np.max(np.bincount(owner, difference[chosen])/known),
                           difference.sum()/strength.sum()))
    if unresolved > max_change/2:  # half: the finer rule has an error of its own
        raise ValueError(
            f"the integration points do not resolve the coil: |J|^2 changes by {unresolved:.3g} with a finer "
            f"rule, more than max_change/2={max_change/2:g}. Refine the mesh or make it follow the coil")
    lost = squares((gradient.real, gradient.imag) if current.is_complex else (gradient,), dx)
    removed = np.sqrt(np.bincount(owner, lost[chosen])/known)
    worst = int(np.argmax(removed))
    change = float(removed[worst])
    if not change <= max_change:
        place = np.mean([mesh[ng.NodeId(ng.VERTEX, int(v))].point
                         for v in np.unique(nodes[owner == worst])], axis=0)
        raise ValueError(
            f"the correction would remove {change:.3g} of the current density, more than max_change={max_change:g}, "
            f"in the coil centred near ({place[0]:.4g}, {place[1]:.4g}, {place[2]:.4g}). "
            "Check that the current flows along the coil and that a coil cut by a boundary ends where "
            "the space constrains tangential A")
    if unresolved > 1e-3:
        warnings.warn(
            f"the current ends or changes inside elements (|J|^2 differs by {unresolved:.3g} with a finer rule). "
            "Make the mesh follow the coil, refine it or raise integration_order, and compare the ampere turns "
            "of the returned current with the wanted value", stacklevel=2)
    net = []
    if walls:
        wall = _connected_pieces(_table(walls), mesh.nv)
        at_wall = used[held[used]]
        _, group = np.unique(wall[at_wall], return_inverse=True)
        net = [abs(leaving[at_wall[group == k]].sum()) for k in range(group.max(initial=-1) + 1)]
        if net and max(net) > 1e-6*np.abs(leaving[at_wall]).sum():
            warnings.warn(
                f"a net current of {max(net):.4g} A passes from one constrained boundary to another that is not "
                "connected to it. Without a conductor that carries it back, the field problem has no solution: "
                "constrain tangential A also on the outer boundary that joins them", stacklevel=2)
    inside = ng.GridFunction(constants)
    inside.vec.FV().NumPy()[chosen] = 1
    # A branch, not a product: J may be undefined outside the coil.
    corrected = ng.IfPos(inside - .5, current - gradient, ng.CF((0, 0, 0)))
    rhs = ng.LinearForm(space)
    rhs += corrected*space.TestFunction()*dx
    rhs.Assemble()
    return {"rhs": rhs, "current": corrected,
            "stats": {"removed_part": change, "removed_parts": removed.tolist(),
                      "unresolved_part": unresolved, "net_boundary_currents": net,
                      "coil_elements": int(len(chosen)), "coil_pieces": len(removed),
                      "through_boundaries": sorted(touched),
                      "potential_unknowns": active.NumSet(), "linear_relative_residual": residual,
                      "integration_order": order}}
