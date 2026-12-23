"""Quadrature-based Newton iteration for total/reduced scalar potentials.

The source split, interface constraint and finite-element spaces are fixed.
Only the constitutive tangent is reassembled; the PCHIP coenergy is
differentiated by NGSolve, without a projected permeability iteration.
"""
from __future__ import annotations

import math
import time
import numpy as np


class MixedOmegaNewtonNotConverged(RuntimeError):
    def __init__(self, message, state):
        super().__init__(message)
        self.state = state


def _memoize_linked_source(function):
    from .kelvin_solver import _memoize_linked_source
    return _memoize_linked_source(function)


def _point_tangent(mesh, table, nonlinear, linear_mu_cf, iron_h, mu0):
    """Symmetric d2w/dH2 at mapped points: the PCHIP law in iron, the constant mu elsewhere."""
    import ngsolve as ng
    from .bh_law import MonotoneBHPiecewiseCubicHermiteInterpolator

    H_table, B_table = table[:, 0], table[:, 1]
    law = MonotoneBHPiecewiseCubicHermiteInterpolator(H_table, B_table, extrapolate=False)
    slope = law.derivative()
    H_last, B_last = float(H_table[-1]), float(B_table[-1])
    iron_mask = mesh.MaterialCF({name: 1.0 for name in nonlinear}, default=0.0)

    def evaluate(points):
        mask = np.asarray(iron_mask(points)).ravel() > 0.5
        mu = np.asarray(linear_mu_cf(points)).ravel()
        tensor = np.zeros((len(points), 6))
        tensor[~mask, 0] = tensor[~mask, 3] = tensor[~mask, 5] = mu[~mask]
        if mask.any():
            H = np.asarray(iron_h(points[mask]), dtype=float).reshape(-1, 3)
            # The same radial smoothing as the co-energy of the residual.
            magnitude = np.sqrt(np.sum(H * H, axis=1) + 1e-24)
            inside = magnitude <= H_last
            B = B_last + mu0 * (magnitude - H_last)
            dB = np.full(magnitude.shape, mu0)
            B[inside] = law(magnitude[inside])
            dB[inside] = slope(magnitude[inside])
            secant = B / magnitude
            radial = (dB - secant) / (magnitude * magnitude)
            values = np.column_stack((secant + radial * H[:, 0] * H[:, 0], radial * H[:, 0] * H[:, 1], radial * H[:, 0] * H[:, 2],
                                      secant + radial * H[:, 1] * H[:, 1], radial * H[:, 1] * H[:, 2], secant + radial * H[:, 2] * H[:, 2]))
            tensor[mask] = values
        return tensor

    return evaluate


@_memoize_linked_source
def SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin(
        mesh, H_s, source_potential, R_K, offset, *, bh_table,
        nonlinear_materials, reduced_materials, total_materials,
        interface_boundary, order=1, mu_r_initial=1000.0,
        tolerance=2e-5, residual_tolerance=1e-8, max_iterations=40,
        max_halvings=12, observation_points=None, progress_callback=None,
        bonus_intorder=4, inverse="sparsecholesky", mu_r_by_material=None,
        condense_matching_trace=False, linear_solver="direct",
        material_bonus_intorder=None, Backend="cpu", **linear_options):
    """Newton with residual backtracking and the production PCHIP B(H) law.

    Nonlinear materials must lie in the physical total-potential region.
    Orders one and two use the same quadrature-evaluated constitutive law.
    ``material_bonus_intorder`` sets the quadrature of that law (the iron
    co-energy, its linearization and the field-change and audit integrals);
    ``None`` keeps ``bonus_intorder``. A high assembly bonus serves the Kelvin
    and source terms; applied to the PCHIP co-energy it multiplies the
    linearization cost (12 is about 50 times 4 on a P2 mesh), so it is set
    separately and must be validated like any quadrature choice.
    The law is evaluated by native spline lookup (``_build_bh_spline_law``,
    exact to rounding), not by the nested per-interval expression whose
    automatic differentiation grows with the table length.
    Caller owns TaskManager, as for the linear mixed solver. Failure raises
    ``MixedOmegaNewtonNotConverged`` carrying iteration diagnostics.

    On CPU, ``linear_solver="cg"`` uses AMG for the Newton tangent's SPD block.
    The matching-trace form uses H1 AMG and the mixed form uses AMGPreconditioner
    after eliminating the matching trace constraints. The initial linear solve
    uses the same solver.

    ``Backend="gpu"`` with the condensed form and ``linear_solver="cg"`` builds each
    tangent and its preconditioner on the device. The constitutive tensor is evaluated
    at the quadrature points on the host and crosses as coefficient data; the nonlinear
    residual stays a host quadrature evaluation with no matrix. There is no fallback.
    """
    if inverse != "sparsecholesky":
        raise ValueError("direct FE solves require inverse='sparsecholesky'")
    if Backend not in ("cpu", "gpu"):
        raise ValueError(f"Backend must be 'cpu' or 'gpu', got {Backend!r}")
    if Backend == "gpu" and (not condense_matching_trace or linear_solver != "cg"):
        raise ValueError("Backend='gpu' needs condense_matching_trace=True and linear_solver='cg'")
    import ngsolve as ng
    from .kelvin_solver import (
        SolveMagnetostaticMixedTotalReducedOmegaKelvin,
        SolveMagnetostaticMatchingTraceTotalReducedOmega,
        _audit_mixed_omega_constitutive_field, _matching_trace_direct_inverse)
    from .bh_law import _bh_interpolation_kind
    from .scalar_potential_solver import _build_bh_spline_law

    mu0 = 4e-7 * math.pi
    table = np.asarray(bh_table, dtype=float)
    if (table.ndim != 2 or table.shape[1] != 2 or len(table) < 2
            or not np.isfinite(table).all() or np.any(table[0] != 0)
            or np.any(np.diff(table[:, 0]) <= 0)
            or np.any(np.diff(table[:, 1]) <= 0)):
        raise ValueError("B(H) must start at [0,0] and have finite strictly increasing H and B")
    nonlinear = tuple(nonlinear_materials)
    reduced = tuple(reduced_materials)
    total = tuple(total_materials)
    if not nonlinear or not set(nonlinear) <= set(total):
        raise ValueError("Newton nonlinear_materials must be nonempty and in total_materials")
    if int(order) not in (1, 2):
        raise ValueError("Newton supports order 1 or 2")
    if (not math.isfinite(float(mu_r_initial)) or float(mu_r_initial) <= 0
            or not 0 < tolerance < 1 or not 0 < residual_tolerance < 1
            or int(max_iterations) < 1 or int(max_halvings) < 0):
        raise ValueError("invalid Newton initial permeability, tolerance or iteration limit")
    if progress_callback is not None and not callable(progress_callback):
        raise ValueError("progress_callback must be callable")
    if "return_system" in linear_options or "mu_cf" in linear_options:
        raise ValueError("Newton owns the assembled system and constitutive coefficient")
    if linear_solver not in ("direct", "cg"):
        raise ValueError("Newton linear_solver must be direct or cg")
    b_of, coenergy_of, _ = _build_bh_spline_law(table)
    if material_bonus_intorder is None:
        material_bonus_intorder = bonus_intorder
    if type(material_bonus_intorder) is not int or material_bonus_intorder < 0:
        raise ValueError("material_bonus_intorder must be a nonnegative integer or None")

    # Hybrid materials: a linear total material needs its own permeability, and
    # a nonlinear one must not be overridden.  Without these checks a missing
    # entry silently solved that material as air.
    from .kelvin_material import _is_kelvin_material
    linear_mu = dict(mu_r_by_material or {})
    nonlinear_set = set(nonlinear)
    if set(linear_mu) & nonlinear_set:
        raise ValueError("mu_r_by_material must not override nonlinear materials")
    kelvin_names = {name for name in total if _is_kelvin_material(
        name, linear_options.get("kelvin_mats", ("kelvin",)),
        exact=bool(linear_options.get("kelvin_match_exact", False)))}
    missing_linear = set(total) - nonlinear_set - kelvin_names - set(linear_mu)
    if missing_linear:
        raise ValueError(f"declare mu_r_by_material for linear total materials: {sorted(missing_linear)}")
    initial_mu = dict(linear_mu)
    initial_mu.update({name: float(mu_r_initial) for name in nonlinear})
    started = time.perf_counter()
    if condense_matching_trace:
        allowed = {"kelvin_mats", "kelvin_match_exact", "dirichlet_bbbnd",
                   "total_source_h", "total_source_materials", "interface_constraint_scale"}
        active_options = {key for key, value in linear_options.items() if value is not None}
        if linear_options.get("kelvin_mats", ()) or active_options - allowed:
            raise ValueError("matching-trace Newton supports finite domains with a point gauge only")
        result = SolveMagnetostaticMatchingTraceTotalReducedOmega(
            mesh, H_s, source_potential, reduced_materials=reduced, total_materials=total,
            interface_boundary=interface_boundary, order=order, mu_r_by_material=initial_mu,
            bonus_intorder=bonus_intorder, inverse=inverse, return_system=True,
            solver=linear_solver, cg_tolerance=1e-10, Backend=Backend,
            cg_preconditioner="bddc_h1amg" if Backend == "gpu" else "h1amg",
            dirichlet_bbbnd=linear_options.get("dirichlet_bbbnd", "GND"),
            total_source_h=linear_options.get("total_source_h"),
            total_source_materials=linear_options.get("total_source_materials", ()))
        result.update(kelvin_materials=(), total_source_h=linear_options.get("total_source_h"),
                      total_source_materials=linear_options.get("total_source_materials", ()))
    else:
        result = SolveMagnetostaticMixedTotalReducedOmegaKelvin(
            mesh, H_s, source_potential, R_K, offset,
            reduced_materials=reduced, total_materials=total,
            interface_boundary=interface_boundary, order=order,
            mu_r_by_material=initial_mu, bonus_intorder=bonus_intorder,
            inverse=inverse, linear_solver=linear_solver, return_system=True, **linear_options)
    initial_seconds = time.perf_counter() - started
    fes = result["fes"]
    solution = result["solution"]
    rhs = result["system"]["linear_form"].vec.CreateVector()
    rhs.data = result["system"]["linear_form"].vec
    free = np.fromiter(fes.FreeDofs(), dtype=bool, count=fes.ndof)
    selector = mesh.Materials("|".join(nonlinear))
    kelvin = tuple(result["kelvin_materials"])
    if set(nonlinear) & set(kelvin):
        raise ValueError("Kelvin exterior materials cannot be nonlinear")
    core = tuple(name for name in total if name not in set(kelvin))
    tangent = ng.BilinearForm(fes, symmetric=True)
    if condense_matching_trace:
        ut, vt = fes.TnT()
        tangent += result["mu_cf"] * ng.grad(ut) * ng.grad(vt) * ng.dx(bonus_intorder=bonus_intorder)
    else:
        (ur, ut, lm), (vr, vt, vm) = fes.TnT()
        tangent += result["mu_cf"] * ng.grad(ur) * ng.grad(vr) * ng.dx(
            definedon=mesh.Materials("|".join(reduced + kelvin)), bonus_intorder=bonus_intorder)
        tangent += result["mu_cf"] * ng.grad(ut) * ng.grad(vt) * ng.dx(
            definedon=mesh.Materials("|".join(core)), bonus_intorder=bonus_intorder)
        scale = linear_options.get("interface_constraint_scale")
        if scale is None:
            scale = mu0 / float(R_K)
        tangent += scale * (lm * (vt.Trace() - vr.Trace())
                            + vm * (ut.Trace() - ur.Trace())) * ng.ds(
            definedon=mesh.Boundaries(interface_boundary), bonus_intorder=bonus_intorder)
    harmonic = result["total_source_h"]
    harmonic_names = set(result["total_source_materials"])
    zero = ng.CF((0., 0., 0.))
    source = mesh.MaterialCF({name: harmonic if harmonic is not None
                            and name in harmonic_names else zero for name in core})
    energy_source = zero
    rules = {}
    rule_orders = {}
    tangent_assembly = "simd_no_coil_source"
    if harmonic is not None and harmonic_names.intersection(nonlinear):
        from .vector_potential_solver import _newton_source_at_quadrature

        cached_source, rules, rule_orders = _newton_source_at_quadrature(
            source, fes, nonlinear, material_bonus_intorder,
            simplex_difforder=1, allow_uncached=True)
        if cached_source is None:
            energy_source = source
            tangent_assembly = "scalar_field_coefficient"
        else:
            energy_source = cached_source
            tangent_assembly = "simd_quadrature_source"
    quadrature_orders = {str(element): value for element, value in rule_orders.items()}
    trial_h = energy_source - ng.grad(ut)
    # Smooth only the radial norm at machine-scale H, not the B(H) table.
    hmag = ng.sqrt(ng.InnerProduct(trial_h, trial_h) + 1e-24)
    correction = (coenergy_of(hmag)
                  - 0.5 * mu0 * float(mu_r_initial) * ng.InnerProduct(trial_h, trial_h))
    energy = ng.SymbolicEnergy(correction.Compile(), definedon=selector,
                               bonus_intorder=material_bonus_intorder)
    for element_type, rule in rules.items():
        energy.SetIntegrationRule(element_type, rule)
    residual_form = tangent
    residual_form += energy
    if Backend == "cpu":
        from ._isotropic_newton import radial_hessian_form

        tangent = ng.BilinearForm(fes, symmetric=True)
        for integrator in residual_form.integrators[:-1]:
            tangent += integrator
        state = energy_source - ng.grad(solution if condense_matching_trace else solution.components[1])
        constitutive = radial_hessian_form(
            coenergy_of, state, ng.grad(ut), ng.grad(vt), 1e-24,
            isotropic_offset=mu0 * float(mu_r_initial))
        integrator = ng.SymbolicBFI(constitutive, definedon=selector,
                                    bonus_intorder=material_bonus_intorder)
        for element_type, rule in rules.items():
            integrator.SetIntegrationRule(element_type, rule)
        tangent += integrator
    preconditioner = None
    if linear_solver == "cg" and Backend == "cpu" and condense_matching_trace:
        preconditioner = ng.Preconditioner(tangent, "h1amg")
    residual = rhs.CreateVector()
    trial = solution.vec.CreateVector()
    step = solution.vec.CreateVector()

    def evaluate(vector):
        residual_form.Apply(vector, residual)
        residual.data -= rhs
        value = float(np.linalg.norm(residual.FV().NumPy()[free]))
        if not math.isfinite(value):
            raise RuntimeError("non-finite mixed Omega Newton residual")
        return value

    norm = evaluate(solution.vec)
    reference_norm = max(float(np.linalg.norm(rhs.FV().NumPy()[free])), norm, 1e-30)
    history = []
    converged = norm / reference_norm <= residual_tolerance
    relative_change = 0.0 if converged else None
    integration_order = max(4, 2 * int(order) + int(material_bonus_intorder))
    # H_cf refers to this persistent solution; updating it preserves all lifts.
    field_h = result["H_cf"]
    # The nonlinear integrals run over the iron only, so they use the iron's
    # own field.  H_cf is a MaterialCF whose air entry holds the coil source,
    # and a compiled MaterialCF evaluates every material's entry at every
    # point: ESRF Example 6 spent 1875 s per iteration evaluating the coil at
    # iron quadrature points.  The returned B_cf stays uncompiled for the
    # same reason.
    iron_h = source - ng.grad(solution if condense_matching_trace else solution.components[1])
    iron_magnitude = ng.sqrt(ng.InnerProduct(iron_h, iron_h) + 1e-24)
    secant = (b_of(iron_magnitude) / iron_magnitude).Compile()
    iron_b = (secant * iron_h).Compile()
    physical_mu = mesh.MaterialCF({name: secant for name in nonlinear}, default=result["mu_cf"])
    field_b = physical_mu * field_h
    previous = ng.GridFunction(fes)
    reason = "iteration limit"
    trace_factor_cache = {}
    device = None
    device_report = None
    if Backend == "gpu":
        from radia.backends import LoadGPUBackend
        fem_gpu = LoadGPUBackend("fem_gpu")
        tangent_tensor = _point_tangent(mesh, table, nonlinear, result["mu_cf"], iron_h, mu0)
    for iteration in range(1, int(max_iterations) + 1):
        if converged:
            break
        row = {"iteration": iteration, "residual_relative_before": norm / reference_norm,
               "tangent_assembly": tangent_assembly,
               "tangent_quadrature_orders": quadrature_orders}
        previous.vec.data = solution.vec
        before_h = source - ng.grad(previous if condense_matching_trace else previous.components[1])
        before_mag = ng.sqrt(ng.InnerProduct(before_h, before_h) + 1e-24)
        before_b = (b_of(before_mag) / before_mag * before_h).Compile()
        t0 = time.perf_counter()
        if Backend == "gpu":
            if device is None:
                device = fem_gpu.DeviceSystem(
                    fes, fem_gpu.Coefficients(stiff=1.0, stiff_aux=1.0),
                    bonus=(max(int(bonus_intorder), int(material_bonus_intorder)), 0, 0), tangent=tangent_tensor)
            else:
                device.UpdateTangent()
        else:
            tangent.Assemble()
        row["assembly_s"] = time.perf_counter() - t0
        t0 = time.perf_counter()
        if Backend == "gpu":
            device.Setup("amg" if int(order) == 1 else "bddc")
        elif preconditioner is not None:
            from ngsolve.krylovspace import CGSolver
            inv = CGSolver(mat=tangent.mat, pre=preconditioner.mat, tol=1e-10,
                           maxiter=3000, printrates=False)
        elif condense_matching_trace:
            inv = tangent.mat.Inverse(fes.FreeDofs(), inverse=inverse)
        else:
            inv = _matching_trace_direct_inverse(
                tangent.mat, fes, order=order, cache=trace_factor_cache,
                primal_cg=linear_solver == "cg")
        row["factorization_s"] = time.perf_counter() - t0
        if Backend == "cpu" and linear_solver == "cg" and not condense_matching_trace:
            row["amg_setup_s"] = inv.amg_setup_s
        linear_rhs = residual.CreateVector()
        linear_rhs.data = residual
        linear_rhs.FV().NumPy()[~free] = 0.0
        solve_started = time.perf_counter()
        if Backend == "gpu":
            device_report = device.Solve(np.array(linear_rhs.FV().NumPy(), copy=True), tolerance=1e-10, max_iterations=3000)
            step.FV().NumPy()[:] = -device_report.pop("solution")
            absolute_linear = float(device_report["true_residual"]) * float(device_report["initial_norm"])
            device_iterations = int(device_report["iterations"])
        else:
            step.data = -(inv * linear_rhs)
            linear_error = residual.CreateVector()
            linear_error.data = tangent.mat * step + residual
            absolute_linear = float(np.linalg.norm(linear_error.FV().NumPy()[free]))
            device_iterations = None
        row["linear_solve_s"] = time.perf_counter() - solve_started
        from radia._residual_gate import residual_scale
        rhs_norm = float(np.linalg.norm(residual.FV().NumPy()[free]))
        linear_scale = residual_scale(rhs_norm, reference_norm)
        relative_linear = absolute_linear / linear_scale
        row["linear_rhs_relative_residual"] = absolute_linear / residual_scale(rhs_norm)
        row["linear_reference_norm"] = reference_norm
        row["linear_residual_scale"] = linear_scale
        if preconditioner is not None:
            relative_linear = row["linear_rhs_relative_residual"]
            row["linear_residual_scale"] = residual_scale(rhs_norm)
        row["linear_residual_relative"] = relative_linear
        row["linear_iterations"] = device_iterations if Backend == "gpu" else getattr(inv, "iterations", None)
        # The linear acceptance contract is independent of nonlinear stopping.
        from radia._residual_gate import RELATIVE_LIMIT
        row["linear_residual_limit"] = RELATIVE_LIMIT
        if not math.isfinite(relative_linear) or relative_linear > RELATIVE_LIMIT:
            raise MixedOmegaNewtonNotConverged("Newton linear solve did not converge",
                                              {"nonlinear_stats": {"converged": False,
                                               "history": history + [row]}})
        if Backend != "gpu":
            del inv
        alpha = 1.0
        accepted = False
        t0 = time.perf_counter()
        for halving in range(int(max_halvings) + 1):
            trial.data = solution.vec + alpha * step
            trial_norm = evaluate(trial)
            if trial_norm <= (1 - 1e-4 * alpha) * norm or trial_norm / reference_norm <= residual_tolerance:
                accepted = True
                break
            alpha *= 0.5
        row.update(line_search_s=time.perf_counter() - t0, step_length=alpha,
                   line_search_evaluations=halving + 1, line_search_accepted=accepted)
        if not accepted:
            history.append(row)
            reason = "residual backtracking failed"
            break
        solution.vec.data = trial
        norm = trial_norm
        t0 = time.perf_counter()
        delta = (iron_b - before_b).Compile()
        numerator = float(ng.Integrate(ng.InnerProduct(delta, delta), mesh,
                                      definedon=selector, order=integration_order))
        denominator = float(ng.Integrate(ng.InnerProduct(iron_b, iron_b), mesh,
                                        definedon=selector, order=integration_order))
        relative_change = math.sqrt(max(numerator, 0.) / max(denominator, 1e-60))
        row["field_change_s"] = time.perf_counter() - t0
        row.update(residual_relative=norm / reference_norm,
                   relative_B_change=relative_change)
        history.append(row)
        if progress_callback is not None:
            progress_callback(dict(row))
        converged = norm / reference_norm <= residual_tolerance and relative_change <= tolerance

    stats = dict(method="quadrature_pchip_newton", material_sampling="integration_point",
                 tangent_assembly=tangent_assembly, tangent_quadrature_orders=quadrature_orders,
                 matching_trace_condensed=bool(condense_matching_trace), linear_solver=linear_solver,
                 backend=Backend, device_report=device_report,
                 bh_interpolation=_bh_interpolation_kind(table[:, 0], table[:, 1]),
                 bh_evaluation="spline", bonus_intorder=int(bonus_intorder),
                 material_bonus_intorder=int(material_bonus_intorder),
                 converged=bool(converged), iterations=len(history),
                 residual_relative=norm / reference_norm, residual_tolerance=float(residual_tolerance),
                 relative_B_change=relative_change, tolerance=float(tolerance), history=history,
                 initial_linear_solve_s=initial_seconds, elapsed_s=time.perf_counter() - started)
    if not converged:
        raise MixedOmegaNewtonNotConverged(f"mixed Omega Newton: {reason}", {"nonlinear_stats": stats})
    result.update(mu_cf=physical_mu, B_cf=field_b, nonlinear_stats=stats, system=None,
                  assembled_energy=None, linear_residual=None)
    result["constitutive_field_audit"] = _audit_mixed_omega_constitutive_field(
        mesh, iron_h, iron_b, table, nonlinear, integration_order=integration_order)
    if observation_points is not None:
        points = np.asarray(observation_points, dtype=float).reshape(-1, 3)
        stats["observation_field_T"] = [list(field_b(mesh(*p))) for p in points]
    return result
