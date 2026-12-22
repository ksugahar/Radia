"""Constrained dense reference system for the section impedance boundary law."""

import numpy as np
from scipy.linalg import solve


def SolveSectionBoundarySystem(
        magnetic, contour_test, contour_trace, section_impedance,
        divergence, drive, *, incident_electric=None, incident_trace=None):
    """Solve a gauge-fixed Galerkin system with section-trace composition.

    Magnetic is the weak inductive impedance including its frequency
    factor. Contour_trace maps sheet coefficients to magnetic samples.
    Section_impedance maps those samples to axial electric samples and
    may be a sparse block diagonal matrix. Contour_test pairs the
    resulting electric samples with the surface test functions, including
    the contour and station quadrature weights. Divergence has its
    redundant gauge rows removed by the caller.

    Incident_electric is a weak electric excitation with the sign of
    the right-hand side. Incident_trace is added to the sheet trace.
    """
    magnetic = np.asarray(magnetic, dtype=complex)
    test = np.asarray(contour_test)
    trace = np.asarray(contour_trace)
    divergence = np.asarray(divergence)
    drive = np.asarray(drive)
    section_action = section_impedance @ trace
    lhs = magnetic + test @ section_action
    n = lhs.shape[0]
    weak_drive = np.zeros(n, dtype=complex)
    if incident_electric is not None:
        weak_drive += incident_electric
    if incident_trace is not None:
        weak_drive -= test @ (section_impedance @ incident_trace)

    constraints = len(drive)
    system = np.block([
        [lhs, divergence.T],
        [divergence, np.zeros((constraints, constraints))],
    ])
    rhs = np.concatenate((weak_drive, drive))
    solution = solve(system, rhs, assume_a="gen")
    residual = np.linalg.norm(system @ solution - rhs)
    scale = np.linalg.norm(rhs)
    relative_residual = float(residual / scale if scale else residual)
    if not relative_residual <= 1e-6:
        raise RuntimeError(f"section boundary solve residual {relative_residual:.3g} exceeds 1e-6")

    sheet = solution[:n]
    magnetic_trace = trace @ sheet
    if incident_trace is not None:
        magnetic_trace += incident_trace
    return sheet, solution[n:], magnetic_trace, relative_residual


def _SectionTracePairing(axial_weak, physical_area, reference_area):
    """Return the physical trace average and its metric-weighted dual test."""
    from scipy.sparse import diags

    average = diags(1 / physical_area) @ axial_weak
    return average, (diags(reference_area) @ average).T

_VALIDATION_SEED = 2212


def _ValidationRows(total, requested):
    from operator import index

    if requested is None:
        return np.arange(total, dtype=np.int32)
    try:
        count = index(requested)
    except TypeError as exc:
        raise ValueError("validation_rows must be an integer") from exc
    if isinstance(requested, (bool, np.bool_)) or not 1 <= count < total:
        raise ValueError("validation_rows must be at least 1 and less than the electric row count")
    rng = np.random.default_rng(_VALIDATION_SEED)
    return np.sort(rng.choice(total, count, replace=False)).astype(np.int32)


def _DirectSingleLayerRows(operator, vector, selected_rows, progress):
    columns = np.arange(len(vector), dtype=np.int32)
    result = np.empty(len(selected_rows), dtype=complex)
    for start in range(0, len(selected_rows), 64):
        rows = selected_rows[start:start + 64]
        end = start + len(rows)
        result[start:end] = np.asarray(operator.CalcSubMatrix(rows, columns)) @ vector
        if progress is not None and (start % 4096 == 0 or end == len(selected_rows)):
            progress("direct single-layer validation", end, len(selected_rows))
    return result


def SolveSweptSurface(path, omega, conductivity, *, aca_eps=None, corrected_trace=False,
                      return_source=None, progress=None, diagnostic_sink=None, validation_rows=None):
    """Solve the checked swept surface at one ampere.

    Compressed solves check every direct row by default. Explicit sampling
    can detect spread errors and usually misses defects confined to a few
    rows. A sampled result has an estimate and no full independent residual.
    """
    if validation_rows is not None and aca_eps is None:
        raise ValueError("validation_rows requires the compressed solve")
    from netgen.occ import OCCGeometry, WorkPlane
    from ngsolve import BND, BilinearForm, HDivSurface, LinearForm, Mesh, SurfaceL2, div, ds
    from ngsolve.bem import LaplaceSL
    from scipy.sparse import block_diag, coo_matrix, diags

    from .coil_inductance_ngsolve import _dof_cluster_coords, _ngsolve_csr, _to_dense
    from .section_impedance import AssembleExteriorTrace, MU_0, SectionImpedance
    from .swept_surface import ReadSweptSurface

    mesh, metadata = ReadSweptSurface(path, omega=omega, conductivity=conductivity)
    frames = np.asarray(metadata["stations"])
    contour = np.asarray(metadata["contour"])
    n = len(contour)
    chord = np.diff(frames[:, 0], axis=0)
    chord_lengths = np.linalg.norm(chord, axis=1)
    directions = chord / chord_lengths[:, None]
    tangents = np.cross(frames[:, 1], frames[:, 2])
    line_lengths = chord_lengths.copy()
    section_blocks = []
    cache = {}
    edge_lengths = np.linalg.norm(np.roll(contour, -1, axis=0) - contour, axis=1)

    for i in range(len(chord)):
        turn = tangents[i + 1] - tangents[i]
        turn_size = np.linalg.norm(turn)
        radius = None
        polygon = contour
        if turn_size > 1e-10:
            radius = chord_lengths[i] / turn_size
            line_lengths[i] = 2 * radius * np.arcsin(turn_size / 2)
            # The center is on the turn side of the first tangent.
            outward = np.cross(tangents[i], np.cross(tangents[i], tangents[i + 1]))
            radial = frames[i, 1:] @ (outward / np.linalg.norm(outward))
            polygon = contour @ np.column_stack((radial, [-radial[1], radial[0]]))
        # Sweep-equivalent sections may differ at the level of roundoff.
        key = (None if radius is None else round(radius * 1e12),
               np.rint(polygon * 1e12).astype(np.int64).tobytes())
        if key not in cache:
            wire = WorkPlane().MoveTo(*polygon[0])
            for j, point in enumerate(np.roll(polygon, -1, axis=0)):
                wire.LineTo(*point, name=f"e{j}")
            section_mesh = Mesh(OCCGeometry(wire.Close().Face(), dim=2).GenerateMesh(
                maxh=float(edge_lengths.min()) / 2))
            section = SectionImpedance(section_mesh, omega, conductivity, bend_radius=radius)
            order = [section.labels.index(f"e{j}") for j in range(n)]
            cache[key] = section.matrix[np.ix_(order, order)]
        section_blocks.append(cache[key])

    if progress is not None:
        progress("section factorizations", len(cache), len(chord))
    rt = HDivSurface(mesh, order=0)
    direct_rows = _ValidationRows(rt.ndof, validation_rows) if aca_eps is not None else None
    sampled = validation_rows is not None
    validation = "sampled" if sampled else "full"
    sampled_residual = compressed_residual = None
    p0 = SurfaceL2(mesh, order=0)
    u, v = rt.TnT()
    q = p0.TestFunction()

    def pairing(integrand):
        form = BilinearForm(trialspace=rt, testspace=p0)
        form += integrand * ds
        form.Assemble()
        return _ngsolve_csr(form.mat)

    divergence = pairing(div(u.Trace()) * q)
    drive = []
    for label in ("source", "sink"):
        load = LinearForm(p0)
        load += q * ds(label)
        load.Assemble()
        values = load.vec.FV().NumPy().copy()
        drive.append(values / values.sum())

    rows, cols, weights = [], [], []
    panel_directions = np.zeros((p0.ndof, 3))
    panel_transverse = np.zeros((p0.ndof, 3))
    panel_area = np.ones(p0.ndof)
    for panel in mesh.Elements(BND):
        if panel.mat != "side":
            continue
        verts = [vertex.nr for vertex in panel.vertices]
        station = min(verts) // n
        a, b = sorted({vertex % n for vertex in verts})
        segment = b if a == 0 and b == n - 1 else a
        dof, = p0.GetDofNrs(panel)
        rows.append(station * n + segment)
        cols.append(dof)
        weights.append(1)
        points = np.asarray([tuple(mesh[vertex].point) for vertex in panel.vertices])
        raw_normal = np.cross(points[1] - points[0], points[2] - points[0])
        length = np.linalg.norm(raw_normal)
        normal = raw_normal / length
        tangent = directions[station] - normal * (normal @ directions[station])
        tangent /= np.linalg.norm(tangent)
        panel_directions[dof] = tangent
        panel_transverse[dof] = np.cross(normal, tangent)
        panel_area[dof] = length / 2
    aggregate = coo_matrix((weights, (rows, cols)), shape=(len(chord) * n, p0.ndof)).tocsr()
    axial = sum(diags(panel_directions[:, k]) @ pairing(u.Trace()[k] * q) for k in range(3))
    transverse = sum(diags(panel_transverse[:, k]) @ pairing(u.Trace()[k] * q)
                     for k in range(3))
    transverse_mass = transverse.T @ diags(1 / panel_area) @ transverse
    cap_form = BilinearForm(rt)
    cap_form += u.Trace() * v.Trace() * ds("source|sink")
    cap_form.Assemble()
    cap_mass = _ngsolve_csr(cap_form.mat)
    surface_impedance = (1 + 1j) * np.sqrt(omega * MU_0 / (2 * conductivity))
    local_mass = transverse_mass + cap_mass
    # The section supplies h*E, where h is the bend metric. In the
    # exterior pairing use reference area (chord length times contour
    # length), while averaging physical magnetic traces by physical area.
    axial_weak = aggregate @ axial
    strip_area = aggregate @ panel_area
    reference_area = np.outer(chord_lengths, edge_lengths).ravel()
    average, test = _SectionTracePairing(axial_weak, strip_area, reference_area)

    from scipy.sparse.linalg import splu

    principal, mass = AssembleExteriorTrace(rt, separate=True, use_fmm=aca_eps is not None)
    row, col, values = mass.COO()
    sparse_mass = coo_matrix(
        (np.asarray(values, dtype=complex), (np.asarray(row), np.asarray(col))),
        shape=(rt.ndof, rt.ndof),
    ).tocsc()
    mass_factor = splu(sparse_mass)
    incident_a = np.zeros(rt.ndof)
    incident_h = np.zeros(rt.ndof, dtype=complex)
    return_self_L = 0.0
    if return_source is not None:
        points, strengths, return_self_L = return_source
        incident_a, weak_h = _ImpressedReturnPairings(rt, points, strengths)
        incident_h = mass_factor.solve(weak_h.astype(complex))
    incident_electric = -1j * omega * incident_a - surface_impedance * (local_mass @ incident_h)
    sl_operator = LaplaceSL(u.Trace() * ds, use_fmm=aca_eps is not None) * v.Trace() * ds
    block = block_diag([
        (line_lengths[i] / chord_lengths[i]) * matrix
        for i, matrix in enumerate(section_blocks)
    ], format="csr")
    if corrected_trace:
        from .near_trace import AssembleCorrectedPrincipalValue

        if aca_eps is None:
            far, near, _ = AssembleCorrectedPrincipalValue(rt, progress=progress)
        else:
            far, near, _ = AssembleCorrectedPrincipalValue(
                rt, far_coords=_dof_cluster_coords(mesh, rt), aca_eps=aca_eps, progress=progress)

        def corrected_principal(current):
            return (far.MatVec(np.ascontiguousarray(current.real))
                    + 1j * far.MatVec(np.ascontiguousarray(current.imag))
                    + near @ current)

    d = divergence[:-1]
    g = (drive[0] - drive[1])[:-1]
    far_sample_error = None
    if aca_eps is None:
        sl = _to_dense(sl_operator.mat)
        principal_dense = far + near.toarray() if corrected_trace else _to_dense(principal)
        projected = mass_factor.solve(principal_dense)
        projected[np.diag_indices(rt.ndof)] += 0.5
        sheet, potential, trace, residual = SolveSectionBoundarySystem(
            1j * omega * MU_0 * sl + surface_impedance * (local_mass @ projected),
            test.toarray(), average @ projected, block, d.toarray(), g,
            incident_electric=incident_electric, incident_trace=average @ incident_h,
        )
    else:
        from scipy.sparse import bmat
        from scipy.sparse.linalg import LinearOperator, gmres

        from .coil_inductance_ngsolve import _build_hdiv_hmatrix

        coords = _dof_cluster_coords(mesh, rt)
        if progress is not None:
            progress("single-layer compression", 0, 1)
        apply_sl, _ = _build_hdiv_hmatrix(sl_operator, coords, aca_eps)
        if progress is not None:
            progress("single-layer compression", 1, 1)
        # Evaluate the independent action from Galerkin entries. At large
        # scale the FMM action may be repeatable without being additive.
        def apply_trace(current):
            if corrected_trace:
                return mass_factor.solve(corrected_principal(current)) + 0.5 * current
            source = principal.CreateColVector()
            source.FV().NumPy()[:] = current
            weak = (principal * source).Evaluate().FV().NumPy().copy()
            return mass_factor.solve(weak) + 0.5 * current
        constraint_scale = float(np.max(np.abs(block.data)))
        def matvec(vector):
            current, multiplier = vector[:rt.ndof], vector[rt.ndof:]
            physical = apply_trace(current)
            electric = (1j * omega * MU_0 * apply_sl(current) + test @ (block @ (average @ physical))
                        + surface_impedance * (local_mass @ physical))
            return np.concatenate((electric + constraint_scale * (d.T @ multiplier), constraint_scale * (d @ current)))

        electric_rhs = incident_electric - test @ (block @ (average @ incident_h))
        rhs = np.concatenate((electric_rhs, constraint_scale * g))
        operator = LinearOperator((len(rhs), len(rhs)), matvec=matvec, dtype=complex)
        scaled_divergence = constraint_scale * d
        preconditioner_matrix = bmat([
            [surface_impedance * sparse_mass, scaled_divergence.T],
            [scaled_divergence, None],
        ], format="csc")
        preconditioner_factor = splu(preconditioner_matrix)
        inverse = LinearOperator(operator.shape, matvec=preconditioner_factor.solve, dtype=complex)
        if progress is not None:
            progress("saddle solve", 0, len(rhs))
        iteration = 0

        def report_iteration(residual):
            nonlocal iteration
            iteration += 1
            if iteration == 1 or iteration % 32 == 0:
                progress(f"saddle preconditioned residual {residual:.3g}", iteration, 0)

        solve_rhs = rhs
        solution = np.zeros_like(rhs)
        for correction in range(3):
            update, code = gmres(
                operator, solve_rhs, M=inverse, rtol=1e-10, atol=0,
                restart=min(len(rhs), 512), maxiter=12,
                callback=report_iteration if progress is not None else None, callback_type="pr_norm",
            )
            solution += update
            sheet, potential = solution[:rt.ndof], constraint_scale * solution[rt.ndof:]
            physical = apply_trace(sheet) + incident_h
            trace = average @ physical
            if diagnostic_sink is not None:
                diagnostic_sink(correction, dict(sheet=sheet.copy(), potential=potential.copy()))
            reference_field = 1j * omega * MU_0 * _DirectSingleLayerRows(sl_operator, sheet, direct_rows, progress)
            if sampled:
                continuity_defect = d @ sheet - g
                other_electric = (test @ (block @ trace) + surface_impedance * (local_mass @ physical)
                                  + d.T @ potential + 1j * omega * incident_a)
                compressed_electric = other_electric + 1j * omega * MU_0 * apply_sl(sheet)
                compressed_residual = float(
                    np.hypot(np.linalg.norm(compressed_electric),
                             np.linalg.norm(continuity_defect)) / np.linalg.norm(g))
                direct_electric = other_electric[direct_rows] + reference_field
                sampled_residual = float(
                    np.hypot(np.sqrt(rt.ndof / len(direct_rows)) * np.linalg.norm(direct_electric),
                             np.linalg.norm(continuity_defect)) / np.linalg.norm(g))
                if code or not (sampled_residual <= 1e-6 and compressed_residual <= 1e-6):
                    raise RuntimeError(
                        f"sampled validation failed (estimate {sampled_residual:.3g}, "
                        f"compressed residual {compressed_residual:.3g}); run full validation")
                residual = None
                break
            electric_terms = (
                reference_field, test @ (block @ trace), surface_impedance * (local_mass @ physical),
                d.T @ potential, 1j * omega * incident_a,
            )
            continuity = d @ sheet
            true_defect = np.concatenate((sum(electric_terms), continuity - g))
            residual = float(np.linalg.norm(true_defect) / np.linalg.norm(g))
            if diagnostic_sink is not None:
                term_norms = np.asarray([np.linalg.norm(term) for term in electric_terms])
                electric_norm = np.linalg.norm(true_defect[:rt.ndof])
                continuity_norm = np.linalg.norm(true_defect[rt.ndof:])
                diagnostic_sink(correction, dict(
                    sheet=sheet.copy(), potential=potential.copy(), defect=true_defect.copy(),
                    residual=residual, electric_term_norms=term_norms,
                    electric_relative=float(electric_norm / max(term_norms.max(), np.finfo(float).tiny)),
                    continuity_relative=float(continuity_norm / max(np.linalg.norm(g),
                                                                     np.linalg.norm(continuity))),
                ))
            if progress is not None:
                electric_error = np.linalg.norm(true_defect[:rt.ndof]) / np.linalg.norm(g)
                continuity_error = np.linalg.norm(true_defect[rt.ndof:]) / np.linalg.norm(g)
                progress(f"independent residual {residual:.3g} "
                         f"(electric {electric_error:.3g}, continuity {continuity_error:.3g})",
                         correction, 2)
            if code or not np.isfinite(residual) or residual <= 1e-6:
                break
            # Solve for the update against the scaled defect. The Krylov
            # stopping norm is then relative to the defect, not the drive.
            solve_rhs = -true_defect
            solve_rhs[rt.ndof:] *= constraint_scale
        if not sampled and (code or not residual <= 1e-6):
            raise RuntimeError(f"HACApK solve returned {code} with true residual {residual:.3g}")
    if aca_eps is None:
        physical = projected @ sheet + incident_h
    elif corrected_trace:
        from .near_trace import CheckFarAction
        far_sample_error = CheckFarAction(rt, far, sheet)
    cap_R = surface_impedance.real * np.vdot(physical, cap_mass @ physical).real
    transverse_R = surface_impedance.real * np.vdot(physical, transverse_mass @ physical).real
    section_work = (trace.conj() * np.outer(chord_lengths, edge_lengths).ravel()
                    * (block @ trace)).reshape(len(chord), n).sum(axis=1)
    surface_work = section_work.sum()
    port = -potential @ (drive[0] - drive[1])[:-1]
    return dict(R=float(surface_work.real + cap_R + transverse_R), cap_R=float(cap_R),
                transverse_R=float(transverse_R), station_R=section_work.real, L=float(port.imag / omega + np.vdot(sheet, incident_a).real + return_self_L),
                port_impedance=port, relative_residual=residual, sheet=sheet,
                far_sample_error=far_sample_error, validation=validation,
                validation_rows_checked=len(direct_rows) if sampled else rt.ndof,
                validation_rows_total=rt.ndof, validation_seed=_VALIDATION_SEED if sampled else None,
                sampled_residual_estimate=sampled_residual, compressed_residual=compressed_residual)


def _ImpressedReturnPairings(space, points, strengths):
    """Pair an impressed, unit-current volume quadrature with RT0 tests."""
    from .near_trace import _RT0PanelData

    points = np.asarray(points, dtype=float)
    strengths = np.asarray(strengths, dtype=float)
    if (points.ndim != 2 or points.shape[1] != 3 or strengths.shape != points.shape
            or not len(points) or not np.isfinite(points).all() or not np.isfinite(strengths).all()):
        raise ValueError("invalid impressed return quadrature")
    triangles, dofs, signs = _RT0PanelData(space)
    barycentric = (np.ones((3, 3)) + 3 * np.eye(3)) / 6
    potential = np.zeros(space.ndof)
    trace = np.zeros(space.ndof)
    from .section_impedance import MU_0

    for start in range(0, len(triangles), 128):
        sl = slice(start, start + 128)
        vertices = triangles[sl]
        targets = barycentric @ vertices
        raw_normals = np.cross(vertices[:, 1] - vertices[:, 0], vertices[:, 2] - vertices[:, 0])
        normals = raw_normals / np.linalg.norm(raw_normals, axis=1)[:, None]
        test = (targets[:, :, None] - vertices[:, None]) * signs[sl, None, :, None] / 6
        delta = targets[:, :, None] - points[None, None]
        distance = np.linalg.norm(delta, axis=-1)
        a = (1 / distance) @ strengths * (MU_0 / (4 * np.pi))
        h = (np.cross(strengths, delta) / distance[..., None]**3).sum(axis=2) / (4 * np.pi)
        np.add.at(potential, dofs[sl], np.einsum("pqti,pqi->pt", test, a))
        np.add.at(trace, dofs[sl], np.einsum(
            "pqti,pqi->pt", test, np.cross(normals[:, None], h)))
    return potential, trace

def main(argv=None):
    """Run the swept-section coil solver and emit a JSON result."""
    import argparse
    import json

    from ngsolve import SetNumThreads, TaskManager

    parser = argparse.ArgumentParser(description=main.__doc__)
    parser.add_argument("surface", help="Netgen .vol with a matching .vol.json station map")
    parser.add_argument("--frequency", type=float, required=True, help="frequency in Hz")
    parser.add_argument("--conductivity", type=float, required=True, help="conductivity in S/m")
    parser.add_argument("--threads", type=int, default=1, help="NGSolve CPU thread count")
    parser.add_argument("--aca-eps", type=float, help="HACApK relative assembly tolerance")
    parser.add_argument("--validation-rows", type=int, help="sample direct rows in compressed mode; default checks all rows")
    parser.add_argument("--return-source", required=True,
                        help="NPZ with unit-current quadrature points, strengths and self_L")
    args = parser.parse_args(argv)
    if args.threads < 1:
        parser.error("--threads must be positive")
    with np.load(args.return_source, allow_pickle=False) as source:
        impressed = (source["points"], source["strengths"], float(source["self_L"]))
    SetNumThreads(args.threads)
    with TaskManager():
        result = SolveSweptSurface(
            args.surface, 2*np.pi*args.frequency, args.conductivity, aca_eps=args.aca_eps,
            corrected_trace=True, return_source=impressed, validation_rows=args.validation_rows,
        )
    port = result["port_impedance"]
    print(json.dumps(dict(R_ohm=result["R"], L_H=result["L"], cap_R_ohm=result["cap_R"],
                          transverse_R_ohm=result["transverse_R"], port_R_ohm=port.real,
                          port_X_ohm=port.imag, relative_residual=result["relative_residual"],
                          validation=result["validation"],
                          validation_rows_checked=result["validation_rows_checked"],
                          validation_rows_total=result["validation_rows_total"],
                          validation_seed=result["validation_seed"],
                          sampled_residual_estimate=result["sampled_residual_estimate"],
                          compressed_residual=result["compressed_residual"]),
                     indent=2))


if __name__ == "__main__":
    main()
