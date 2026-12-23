"""Private axisymmetric field kernels used by ModelIR and formulation verification."""

import math

from ngsolve import (
    BilinearForm, CoefficientFunction, Conj, GridFunction, InnerProduct,
    Integrate, LinearForm, NumberSpace, dx, grad, sqrt, x,
)

from ...radia_ngsolve._direct import solve_symmetric
from ...radia_ngsolve.solve import (
    _axisymmetric_dof_constraint_rows,
    _axisymmetric_reduction,
    _axisymmetric_triplet_rows,
    _raise_not_converged,
    _require_driven_conductor,
    _solve_with_axisymmetric_point_potentials,
    add_axisymmetric_mixed_boundary_terms,
    add_axisymmetric_ring_current_loads,
    axisymmetric_constraint_residual_contract,
    axisymmetric_point_potential_constraint_contract,
)


def solve_axi_magnetostatic(
    mesh, nu, Jr=None, magnets=None, order=2, dirichlet="axis|outer",
    ring_currents=None, point_potentials=None, dof_constraints=None,
    mixed_boundaries=None, *, diagnostics=None,
):
    """Axisymmetric A_phi magnetostatics via the H1Henrotte FESpace.

    Weak form in the meridional (r,z) plane (r = NGSolve x, dx = dr dz):
        K += nu*(1/r)*(r*dA/dr+A)*(r*dv/dr+v)*dx + nu*r*dA/dz*dv/dz*dx
    Flux density: B_z = grad(u)[0] + u/r,  B_r = -grad(u)[1]

    Parameters
    ----------
    mesh      : 2D (r,z) mesh; r=0 axis MUST be included in ``dirichlet``.
    nu        : reluctivity CF (NU0/mu_r per material).
    Jr        : phi-direction current density [A/m^2] CF or None.
    magnets   : {material: (Hc, theta_deg)} where theta is from the r-axis [deg].
                theta=90 => axial (+z) magnetization.
    order     : H1Henrotte order.  order>=2 (P2/Q2) uses the symbolic A=psi weak
                form below.  order=1 (P1/Q1) is dispatched to the V-DOF custom-BFI
                path (:func:`_solve_axi_magnetostatic_vdof_order1`): the {1,r^2,z}
                A=psi reconstruction B_z=dA/dr+A/r cannot represent a uniform axial
                B_z at order 1, but the V-DOF stiffness K_ij=2pi/mu r_i r_j INT
                grad(psi_i).grad(psi_j)/r CAN (the linear flux-function
                formulation), so order 1 recovers the expected O(h) sphere
                convergence. Default 2.
    dirichlet : boundary tag for A_phi = 0 (must include the r=0 axis).
    ring_currents : iterable of ``(radius_m, axial_m, current_a)`` ideal
                azimuthal rings.  The source coordinate must be an embedded
                mesh vertex; the exact weak load is ``I*r0*v(r0,z0)``.
    point_potentials : iterable of ``(radius_m, axial_m, a_phi_wb_per_m)``
                exact vertex constraints. Supported on the order>=2 linear
                lane; nonzero values on the symmetry axis are invalid.
    dof_constraints : iterable of ``(master_dof, slave_dof, phase)`` signed
                identifications enforcing ``slave = phase*master``.
    mixed_boundaries : mapping ``boundary_name -> (c0, c1)`` for Robin or
                natural meridional boundary terms.

    Returns the H1Henrotte GridFunction ``gfu`` (A_phi at DOFs). Validated:
    magnetized sphere B_in = 2 mu0 mu_r Hc/(mu_r+2) to -0.05 % at order 2
    (validation_test/radia_mcp/test_axi_magnetostatic.py).  For order=1 the gfu is in the V-DOF basis;
    the average flux density is :func:`axi_vdof_magnet_bz_average`.
    """
    ring_rows = _axisymmetric_triplet_rows(ring_currents, "ring_currents")
    potential_rows = _axisymmetric_triplet_rows(
        point_potentials, "point_potentials"
    )
    constraint_rows = _axisymmetric_dof_constraint_rows(dof_constraints)
    if order < 2:
        if potential_rows or constraint_rows or mixed_boundaries:
            raise NotImplementedError(
                "point, signed-DOF and mixed-boundary constraints are not "
                "implemented for order-1; use order>=2"
            )
        return _solve_axi_magnetostatic_vdof_order1(
            mesh, nu, Jr, magnets, ring_rows, dirichlet, diagnostics=diagnostics
        )
    from .axisym_eddy_circuit import henrotte_space
    fes = henrotte_space(mesh, order=order, dirichlet=dirichlet)
    u, v = fes.TnT()
    r = x
    a = BilinearForm(fes, symmetric=True)
    a += nu * (1.0 / r) * (r * grad(u)[0] + u) * (r * grad(v)[0] + v) * dx
    a += nu * r * grad(u)[1] * grad(v)[1] * dx
    f = LinearForm(fes)
    if Jr is not None:
        f += Jr * r * v * dx
    if magnets is not None:
        for mat, (Hc, theta_deg) in magnets.items():
            th = math.radians(theta_deg)
            reg = mesh.MaterialCF({mat: 1.0}, default=0.0)
            f += reg * Hc * math.sin(th) * (r * grad(v)[0] + v) * dx
            f += -reg * Hc * math.cos(th) * r * grad(v)[1] * dx
    add_axisymmetric_mixed_boundary_terms(a, f, u, v, mixed_boundaries)
    a.Assemble()
    f.Assemble()
    add_axisymmetric_ring_current_loads(fes, mesh, f.vec, ring_rows)
    gfu = GridFunction(fes)
    gfu.vec.data = _solve_with_axisymmetric_point_potentials(
        fes,
        mesh,
        a.mat,
        f.vec,
        potential_rows,
        inverse="sparsecholesky",
        dof_constraints=constraint_rows,
    )
    if diagnostics is not None:
        diagnostics.update(axisymmetric_constraint_residual_contract(
            fes, mesh, a.mat, f.vec, gfu.vec,
            point_potentials=potential_rows, dof_constraints=constraint_rows,
        ))
    return gfu


def solve_axi_magnetostatic_dual_boundary_average(
    mesh,
    nu,
    *,
    dual_boundary,
    Jr=None,
    magnets=None,
    order=2,
    dirichlet="axis",
    ring_currents=None,
    point_potentials=None,
    dof_constraints=None,
    mixed_boundaries=None,
):
    """Average natural- and essential-truncation axisymmetric solutions.

    Both component fields are returned with the average so callers can verify
    the construction without applying either component residual to the average.
    """
    ring_rows = _axisymmetric_triplet_rows(ring_currents, "ring_currents")
    potential_rows = _axisymmetric_triplet_rows(
        point_potentials, "point_potentials"
    )
    constraint_rows = _axisymmetric_dof_constraint_rows(dof_constraints)
    common = {
        "Jr": Jr,
        "magnets": magnets,
        "order": order,
        "ring_currents": ring_rows,
        "point_potentials": potential_rows,
        "dof_constraints": constraint_rows,
        "mixed_boundaries": mixed_boundaries,
    }
    natural = solve_axi_magnetostatic(
        mesh, nu, dirichlet=dirichlet, **common
    )
    essential_tags = "|".join(
        part
        for part in (str(dirichlet).strip("|"), str(dual_boundary).strip("|"))
        if part
    )
    essential = solve_axi_magnetostatic(
        mesh, nu, dirichlet=essential_tags, **common
    )
    averaged = GridFunction(natural.space)
    averaged.vec.data = 0.5 * (natural.vec + essential.vec)
    return averaged, natural, essential


def _solve_axi_magnetostatic_vdof_order1(
    mesh, nu, Jr, magnets, ring_currents, dirichlet, *, diagnostics=None
):
    """Order-1 (P1/Q1) axisymmetric magnetostatics via the V-DOF custom-BFI path.

    The order-1 {1,r^2,z} A=psi reconstruction B_z=dA/dr+A/r cannot represent a
    uniform axial B_z, but the V-DOF stiffness  K_ij = 2pi/mu r_i r_j INT
    grad(psi_i).grad(psi_j)/r  (the linear flux-function form, =
    AxiHenrotteStiffnessBFI on the V-DOF P1/Q1 elements) CAN.  The magnet source is
    built GRAD-FREE as  f = K_magnet . V_M, where V_M is the magnetization
    potential nodal vector (curl A_M = Hc M_hat); choosing mu=1 inside the magnet
    for K_magnet makes mu cancel.  Only the reliable Id evaluator is used (current
    source); the unreliable grad-in-LinearForm path is avoided.  The dead axis DOFs
    (r~0, where the V-DOF basis N_A=r psi/r vanishes) are pinned to A_phi=0 on top
    of ``dirichlet``.  Returns the V-DOF GridFunction (A_phi at vertices); use
    :func:`axi_vdof_magnet_bz_average` for the average flux density.
    """
    import numpy as np
    from ngsolve import BitArray, CoefficientFunction as CF
    from .axisym_eddy_circuit import henrotte_space, henrotte_stiffness

    mu_cf = 1.0 / nu
    fes = henrotte_space(mesh, order=1, dirichlet=dirichlet)
    aK = BilinearForm(fes, symmetric=True); aK += henrotte_stiffness(mu_cf); aK.Assemble()
    nv = fes.ndof
    r_node = np.array([mesh[v_].point[0] for v_ in mesh.vertices])
    z_node = np.array([mesh[v_].point[1] for v_ in mesh.vertices])

    fvec = aK.mat.CreateColVector(); fvec.FV().NumPy()[:] = 0.0
    if Jr is not None:
        # phi-current source: f_i = 2 pi r_i INT Jr psi_i  (Id LinearForm = reliable)
        v = fes.TestFunction()
        bj = LinearForm(fes); bj += Jr * v * dx; bj.Assemble()
        fvec.FV().NumPy()[:] += 2.0 * math.pi * r_node * np.asarray(bj.vec, dtype=float)
    if magnets is not None:
        VM = GridFunction(fes)
        tmp = aK.mat.CreateColVector()
        for mat, (Hc, theta_deg) in magnets.items():
            th = math.radians(theta_deg)
            mu_src = CF(mesh.MaterialCF({mat: 1.0}, default=1e30))   # mu=1 in magnet
            aKm = BilinearForm(fes, symmetric=True); aKm += henrotte_stiffness(mu_src); aKm.Assemble()
            VM.vec.FV().NumPy()[:] = Hc * (math.sin(th) * r_node / 2.0 - math.cos(th) * z_node)
            tmp.data = aKm.mat * VM.vec
            fvec.data += tmp
    add_axisymmetric_ring_current_loads(
        fes, mesh, fvec, ring_currents, angular_factor=2.0 * math.pi
    )

    free = fes.FreeDofs()
    freeb = BitArray(nv)
    for i in range(nv):
        freeb[i] = bool(free[i]) and (r_node[i] > 1e-9)   # drop dead axis (r~0) DOFs
    gfu = GridFunction(fes)
    gfu.vec.data = solve_symmetric(aK.mat, freeb, fvec, "axisymmetric V-DOF solve")
    if diagnostics is not None:
        selected = np.asarray(list(freeb), dtype=bool)
        error = fvec.CreateVector()
        error.data = aK.mat * gfu.vec - fvec
        diagnostics["relative_reduced_residual"] = float(
            np.linalg.norm(error.FV().NumPy()[selected])
            / max(np.linalg.norm(fvec.FV().NumPy()[selected]), np.finfo(float).tiny)
        )
    return gfu


def axi_vdof_magnet_bz_average(mesh, nu, magnets, gfu):
    """Volume-averaged magnetization-direction flux density for an order-1 V-DOF
    solution (:func:`solve_axi_magnetostatic` with order=1).  Exact and grad-free:
    <M_hat.B>_mat = (f.V) / (2 pi Hc INT_mat r dr dz), where f = K_mat.V_M is the
    same source the solver built and  f.V = INT_mat Hc M_hat.B dV.  For an axial
    magnet (theta=90) this is <B_z>.  Returns a dict {material: <M_hat.B>}.
    """
    import numpy as np
    from ngsolve import CoefficientFunction as CF, InnerProduct, Integrate, x as r_cf
    from .axisym_eddy_circuit import henrotte_stiffness
    fes = gfu.space
    r_node = np.array([mesh[v_].point[0] for v_ in mesh.vertices])
    z_node = np.array([mesh[v_].point[1] for v_ in mesh.vertices])
    out = {}
    VM = GridFunction(fes)
    for mat, (Hc, theta_deg) in magnets.items():
        th = math.radians(theta_deg)
        mu_src = CF(mesh.MaterialCF({mat: 1.0}, default=1e30))
        aKm = BilinearForm(fes, symmetric=True); aKm += henrotte_stiffness(mu_src); aKm.Assemble()
        VM.vec.FV().NumPy()[:] = Hc * (math.sin(th) * r_node / 2.0 - math.cos(th) * z_node)
        f = aKm.mat * VM.vec
        volr = Integrate(r_cf, mesh, definedon=mesh.Materials(mat))
        out[mat] = InnerProduct(f, gfu.vec) / (2.0 * math.pi * Hc * volr)
    return out


def _require_off_axis_current_drive(mesh, driven_region):
    """The constant Vc/r winding field has no finite cross-section at r=0."""
    from ngsolve import VOL

    selected = {name for name, active in zip(
        mesh.GetMaterials(), mesh.Materials(driven_region).Mask()) if active}
    for element in mesh.Elements(VOL):
        if element.mat in selected and any(
                mesh.vertices[v.nr].point[0] <= 0.0 for v in element.vertices):
            raise ValueError(
                "axisymmetric Vc/r current drive requires r > 0 throughout "
                "driven_region; a conductor touching r=0 needs a regular "
                "imposed current-density formulation")


def solve_axi_eddy(mesh, nu, sigma, omega, driven_region=None, total_current=None,
                    applied_Vc=None, Jr=None, order=3, dirichlet="axis|outer", *, diagnostics=None):
    """Axisymmetric time-harmonic eddy currents via H1Henrotte.

    Solves (K + j*w*M) A_phi = f where K is the H1Henrotte stiffness and
    M = sigma*r (r-weighted sigma-mass for the 3D volume element 2*pi*r dr dz).

    Drive modes:
    * ``Jr`` : imposed phi-direction current density [A/m^2] CF.
    * ``driven_region`` + ``total_current`` : CURRENT-DRIVEN conductor.
      A NumberSpace scalar Vc (= r*E_phi, constant) is added; ``total_current``
      is the current through a meridional conductor cross-section,
      I = int J_phi dr dz, fixed by
      int sigma*(-j*w*A + Vc/r) dr dz = I  over ``driven_region``.
      Other conductors in ``sigma`` carry induced eddy current alone; an
      empty or non-conducting ``driven_region`` raises ValueError.
      The driven cross-section must lie strictly at r > 0; Vc/r is singular
      for a conductor touching the symmetry axis.
    * ``applied_Vc`` : VOLTAGE-DRIVEN. Vc = r*E_phi is PRESCRIBED (a known
      constant [V/turn/radian]); the cross-section current is
      I = int sigma*(-j*w*A + Vc/r) dr dz.  The source covers
      ``driven_region`` when given, else every conductor in ``sigma``.

    Returns compound gfu (A_phi, Vc) in current-driven mode, else H1Henrotte gfu.
    Flux density: B_z = grad(u)[0] + u/r, B_r = -grad(u)[1]

    Validated: static limit (sigma=0) agrees with solve_axi_magnetostatic;
    time-harmonic via Cu-disk eddy eigenvalue tau_1 = 224.31 us, 0.27 % gap to
    BEM-Foster (see validation_test/axifem/research/verification/test_disk_eigenvalue.py).
    """
    if total_current is not None and driven_region is None:
        raise ValueError("total_current requires driven_region")
    if driven_region is not None and total_current is None and applied_Vc is None:
        raise ValueError("driven_region requires total_current or applied_Vc")
    if total_current is not None and applied_Vc is not None:
        raise ValueError("total_current and applied_Vc are mutually exclusive")
    if total_current is not None and Jr is not None:
        import math
        from ngsolve import Conj, Integrate
        overlap = float(Integrate((Jr * Conj(Jr)).real, mesh,
                                  definedon=mesh.Materials(driven_region)))
        if not math.isfinite(overlap) or overlap > 0:
            raise ValueError("Jr must vanish on the current-driven region")
    from .axisym_eddy_circuit import henrotte_space
    r = x

    if driven_region is not None and total_current is not None:
        if not omega > 0:
            raise ValueError("current-driven axisymmetric A-V solve needs omega > 0: "
                             "the potential is scaled by 1/(j omega)")
        # Solve for W = Vc/(j*omega).  Since J_phi = sigma*(-j*omega*A +
        # Vc/r), the physical cross-section-current constraint becomes
        #   j*omega int sigma*(-A + W/r) dr dz = I.
        # Its A coupling is therefore identical to the A-equation coupling,
        # making the complex bilinear form symmetric.  Restore Vc afterwards.
        # The drive and the constraint act on the driven conductor only; every
        # other conductor keeps its eddy reaction but carries no impressed field.
        _require_off_axis_current_drive(mesh, driven_region)
        _require_driven_conductor(mesh, sigma, driven_region, 1.0 / r)
        fes_h1 = henrotte_space(mesh, order=order, complex=True, dirichlet=dirichlet)
        fes = fes_h1 * NumberSpace(mesh, complex=True)
        (Az, Vc), (dA, dV) = fes.TnT()
        a = BilinearForm(fes, symmetric=True)
        a += nu * (1.0 / r) * (r * grad(Az)[0] + Az) * (r * grad(dA)[0] + dA) * dx
        a += nu * r * grad(Az)[1] * grad(dA)[1] * dx
        a += 1j * omega * sigma * r * Az * dA * dx
        a += -1j * omega * sigma * Vc * dA * dx(driven_region)
        a += -1j * omega * sigma * Az * dV * dx(driven_region)
        # NumberSpace alone gives a low default order for the nonpolynomial 1/r term.
        a += 1j * omega * sigma * (1.0 / r) * Vc * dV * dx(driven_region, bonus_intorder=4)
        f = LinearForm(fes)
        if Jr is not None:
            f += Jr * r * dA * dx
        a.Assemble()
        f.Assemble()
        f.vec.FV().NumPy()[fes.Range(1).start] += complex(total_current)
        gfu = GridFunction(fes)
        gfu.vec.data = solve_symmetric(a.mat, fes.FreeDofs(), f.vec,
                                       "axisymmetric A-V net-current solve")
        if diagnostics is not None:
            diagnostics["relative_residual"] = _axisymmetric_free_residual(fes, a.mat, f.vec, gfu.vec)
        gfu.vec.FV().NumPy()[fes.Range(1).start] *= 1j * omega
        return gfu

    fes = henrotte_space(mesh, order=order, complex=True, dirichlet=dirichlet)
    u, v = fes.TnT()
    a = BilinearForm(fes)
    a += nu * (1.0 / r) * (r * grad(u)[0] + u) * (r * grad(v)[0] + v) * dx
    a += nu * r * grad(u)[1] * grad(v)[1] * dx
    a += 1j * omega * sigma * r * u * v * dx
    f = LinearForm(fes)
    if Jr is not None:
        f += Jr * r * v * dx
    if applied_Vc is not None:
        # Vc = r*E_phi (constant); source: sigma*(Vc/r)*v*r dx = sigma*Vc*v*dx
        f += sigma * applied_Vc * v * (dx if driven_region is None else dx(driven_region))
    a.Assemble()
    f.Assemble()
    gfu = GridFunction(fes)
    gfu.vec.data = solve_symmetric(a.mat, fes.FreeDofs(), f.vec, "axisymmetric eddy solve")
    if diagnostics is not None:
        diagnostics["relative_residual"] = _axisymmetric_free_residual(fes, a.mat, f.vec, gfu.vec)
    return gfu


def _axisymmetric_free_residual(fes, matrix, load, state):
    import numpy as np

    free = np.asarray(list(fes.FreeDofs()), dtype=bool)
    error = load.CreateVector()
    error.data = matrix * state - load
    return float(np.linalg.norm(error.FV().NumPy()[free]) /
                 max(np.linalg.norm(load.FV().NumPy()[free]), np.finfo(float).tiny))


def solve_axi_magnetostatic_nonlinear(
    mesh,
    nu_of_B,
    Jr=None,
    order=2,
    dirichlet="axis|outer",
    relax=0.5,
    max_iter=80,
    tol=1e-5,
    min_iter=3,
    magnets=None,
    ring_currents=None,
    point_potentials=None,
    dof_constraints=None,
    mixed_boundaries=None,
):
    """Axisymmetric A_phi magnetostatics with SATURATING B-H via Picard.

    Same iteration as ``solve_planar_magnetostatic_nonlinear`` but for the
    axisymmetric H1Henrotte FESpace.

    ``nu_of_B`` : callable(B_cf) -> nu_cf where
        B_cf = CF((grad(u)[0]+u/r, -grad(u)[1]))  is the current (Bz, Br) field.
    ``magnets`` : optional ``{material: (Hc, theta_deg)}``, using the same
        axisymmetric magnetization load and angle convention as
        :func:`solve_axi_magnetostatic`.  Keeping this load inside every Picard
        step is required for nonlinear permanent-magnet/iron models.
    ``ring_currents`` : optional ideal azimuthal rings
        ``(radius_m, axial_m, current_a)``.  Their exact vertex-Dirac load is
        re-applied at every Picard step.
    ``point_potentials`` : optional exact vertex ``A_phi`` constraints.  The
        elimination is repeated for each Picard matrix and the relaxed iterate
        is projected back to the prescribed values.
    ``dof_constraints`` : optional signed trace identifications, eliminated at
        every Picard iteration.
    ``mixed_boundaries`` : optional Robin/natural boundary coefficient mapping.

    Example Froehlich/Kennelly curve (no gradient-recovery issue in axi since we
    sample away from the axis)::

        def nu_of_B(B):
            Bmag = sqrt(InnerProduct(B, B) + 1e-20)
            Bc = IfPos(Bmag - 0.98*Bsat, 0.98*Bsat, Bmag)
            return iron_ind * alpha/(1 - beta*Bc) + (1 - iron_ind) * NU0

    Returns the converged H1Henrotte GridFunction A_phi.
    """
    ring_rows = _axisymmetric_triplet_rows(ring_currents, "ring_currents")
    potential_rows = _axisymmetric_triplet_rows(
        point_potentials, "point_potentials"
    )
    constraint_rows = _axisymmetric_dof_constraint_rows(dof_constraints)
    if order < 2 and potential_rows:
        raise NotImplementedError(
            "point-potential constraints are not implemented for order-1 H1Henrotte"
        )

    from radia.axifem import H1Henrotte
    fes = H1Henrotte(mesh, order=order, dirichlet=dirichlet)
    u_trial, v = fes.TnT()
    r = x
    gfu = GridFunction(fes)
    gfu.vec[:] = 0.0
    potential_evidence = axisymmetric_point_potential_constraint_contract(
        fes, mesh, potential_rows
    )
    if constraint_rows:
        initial_reduction = _axisymmetric_reduction(
            fes, mesh, potential_rows, constraint_rows
        )
        gfu.vec.FV().NumPy()[:] = initial_reduction["known"]
    else:
        for row in potential_evidence:
            gfu.vec[row["dof_index"]] = row["a_phi_wb_per_m"]
    prev = None
    for it in range(max_iter):
        B = CoefficientFunction((grad(gfu)[0] + gfu / r, -grad(gfu)[1]))
        nu_cur = nu_of_B(B)
        a = BilinearForm(fes, symmetric=True)
        a += nu_cur * (1.0 / r) * (r * grad(u_trial)[0] + u_trial) * (r * grad(v)[0] + v) * dx
        a += nu_cur * r * grad(u_trial)[1] * grad(v)[1] * dx
        f = LinearForm(fes)
        if Jr is not None:
            f += Jr * r * v * dx
        if magnets is not None:
            for mat, (Hc, theta_deg) in magnets.items():
                th = math.radians(theta_deg)
                reg = mesh.MaterialCF({mat: 1.0}, default=0.0)
                f += reg * Hc * math.sin(th) * (r * grad(v)[0] + v) * dx
                f += -reg * Hc * math.cos(th) * r * grad(v)[1] * dx
        add_axisymmetric_mixed_boundary_terms(
            a, f, u_trial, v, mixed_boundaries
        )
        a.Assemble()
        f.Assemble()
        add_axisymmetric_ring_current_loads(fes, mesh, f.vec, ring_rows)
        gnew = GridFunction(fes)
        gnew.vec.data = _solve_with_axisymmetric_point_potentials(
            fes,
            mesh,
            a.mat,
            f.vec,
            potential_rows,
            inverse="sparsecholesky",
            dof_constraints=constraint_rows,
        )
        gfu.vec.data = (1.0 - relax) * gfu.vec + relax * gnew.vec
        for row in potential_evidence:
            gfu.vec[row["dof_index"]] = row["a_phi_wb_per_m"]
        B_cur = CoefficientFunction((grad(gfu)[0] + gfu / r, -grad(gfu)[1]))
        cur = Integrate(InnerProduct(B_cur, B_cur) * dx, mesh)
        if prev is not None and it + 1 >= min_iter and abs(cur - prev) < tol * max(abs(cur), 1e-30):
            break
        prev = cur
    else:
        _raise_not_converged("solve_axi_magnetostatic_nonlinear", max_iter, cur, prev)
    return gfu


def solve_axi_eddy_harmonic(mesh, mu_cf, sigma_cf, omega, applied_A,
                            order=1, dirichlet="axis|outer"):
    """Forced time-harmonic axisymmetric eddy currents via the closed-form C++
    AxiHenrotte integrators + a complex scipy solve -- the CORRECT axi eddy path.

    H1Henrotte's symbolic NGSolve weak-form assembly CANNOT build the complex
    ``nu*stiffness + j*w*sigma*mass`` system: the AxiHenrotte DiffOps are
    real-coefficient only, so mixing a real stiffness with the complex j*w*sigma
    mass in one BilinearForm fails (this is why the grad-weak-form solve_axi_eddy
    only works at sigma=0 / via the K,M eigenvalue path).  Instead we assemble the
    REAL closed-form element matrices

        K = AxiHenrotteStiffnessBFI(mu_cf)      (note: PERMEABILITY mu, not nu)
        M = AxiHenrotteSigmaMassBFI(sigma_cf)

    -- the SAME validated integrators behind the Cu-disk tau_1 eigenvalue --
    symmetrise them (BFI stores one triangle), form the complex
    ``S = K + j*w*M`` in scipy and solve  S x = b  with
    ``b_i = int sigma * applied_A * v_i`` (eddy driven by an imposed A_phi field,
    e.g. ``applied_A = B0*x/2`` for a uniform axial B0 -- the Kameari convention).

    ORDER 1 (P1 triangle) is the default workhorse.  ORDER=2 (P2 triangle / Q2
    quad) now also works: the earlier "axis-singularity" was a dead per-element
    face-center DOF that the FESpace reserved for Q2 quads but P2 triangles never
    use, leaving K/M rank-deficient on triangle meshes.  AxiHenrotteFESpace now
    marks those trig-center slots UNUSED (axi_henrotte_fespace FinalizeUpdate), so
    P2 assembles full rank -- verified: Cu-disk P_eddy(order=2)=5.55e-2 W vs
    (order=1)=5.44e-2 W, and the sphere eddy eigenvalue lam_min(P2)=20.28 is closer
    to the exact j1^2=20.19 than P1's 20.89 (the expected higher-order gain).

    Returns ``(gfu, P_eddy)``:
      * ``P_eddy`` -- time-averaged 3-D eddy loss [W] = 0.5*w^2 * Re(x^H M x)
        ( = 0.5 sigma w^2 int |A|^2 2 pi r dr dz ), straight from the matrix M.
        This is the RELIABLE scalar output (matrix-based, no field eval).
      * ``gfu`` -- complex H1Henrotte GridFunction holding the solution DOFs.
        Its pointwise value/gradient eval is now RELIABLE: the AxiHenrotte
        FESpace is complex-capable (iscomplex from the ``complex`` flag) and the
        DiffOps implement the complex ``CalcMatrix`` overloads (src/ext/axifem),
        validated to machine precision in validation_test/radia_mcp/test_axi_henrotte_complex_eval.py
        -- so |A|/B post-processing of this complex solution works (this is what
        unblocks the nonlinear mu(|B|) Picard layer).  Requires the rebuilt
        axifem extension.  ``P_eddy`` remains the matrix-based reference.

    Validated (validation_test/radia_mcp/test_axi_eddy_harmonic.py): for a Cu disk in a uniform
    applied B0, the eddy loss P_eddy(w) is positive, rises with w, and is
    w^2-suppressed at low frequency (the eddy onset) -- and the raw conductor-DOF
    solution shows flux expelled (|A| -> 0) as w rises past 1/(2 pi tau_1),
    tau_1 = 224 us.  The K, M are the SAME integrators behind the validated
    Cu-disk tau_1 eigenvalue, now in a forced harmonic solve.
    """
    import numpy as np
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from radia.axifem import (H1Henrotte, AxiHenrotteStiffnessBFI,
                                     AxiHenrotteSigmaMassBFI)

    fes = H1Henrotte(mesh, order=order, dirichlet=dirichlet)
    aK = BilinearForm(fes, symmetric=True)
    aK += AxiHenrotteStiffnessBFI(mu_cf)
    aK.Assemble()
    aM = BilinearForm(fes, symmetric=True)
    aM += AxiHenrotteSigmaMassBFI(sigma_cf)
    aM.Assemble()
    bf = LinearForm(fes)
    bf += sigma_cf * applied_A * fes.TestFunction() * dx
    bf.Assemble()

    n = fes.ndof

    def _coo(mat):
        rr, cc, vv = mat.COO()
        return sp.csr_matrix((np.asarray(vv, dtype=float),
                              (np.asarray(rr, dtype=int), np.asarray(cc, dtype=int))),
                             shape=(n, n))

    free = np.array([i for i in range(n) if fes.FreeDofs()[i]], dtype=int)
    K = _coo(aK.mat)[free[:, None], free[None, :]]; K = (K + K.T) * 0.5
    M = _coo(aM.mat)[free[:, None], free[None, :]]; M = (M + M.T) * 0.5
    bv = np.asarray(bf.vec, dtype=float)[free].astype(complex)
    xf = spla.spsolve((K + 1j * omega * M).tocsc(), bv)
    P_eddy = 0.5 * omega * omega * float(np.real(np.conj(xf) @ (M @ xf)))

    fes_c = H1Henrotte(mesh, order=order, complex=True, dirichlet=dirichlet)
    gfu = GridFunction(fes_c)
    arr = gfu.vec.FV().NumPy()
    arr[:] = 0.0
    arr[free] = xf
    return gfu, P_eddy


def solve_axi_eddy_harmonic_nonlinear(mesh, mu_of_B, sigma_cf, omega, applied_A,
                                      order=1, dirichlet="axis|outer",
                                      relax=0.5, max_iter=60, tol=1e-4):
    """NONLINEAR (saturating mu(|B|)) forced time-harmonic axisymmetric eddy
    currents -- a Picard fixed point on top of :func:`solve_axi_eddy_harmonic`.

    Each sweep reassembles the closed-form stiffness ``K = AxiHenrotteStiffnessBFI(mu)``
    with the permeability updated from the CURRENT complex A_phi solution, keeps the
    sigma-mass ``M = AxiHenrotteSigmaMassBFI(sigma)`` fixed, and re-solves the complex
    ``S = K + j*w*M`` in scipy.  This is the effective-permeability harmonic-balance
    approximation for nonlinear AC -- the axisymmetric analog of
    :func:`solve_planar_eddy_nonlinear`.

    ``mu_of_B`` : callable(Bmag_cf) -> mu_cf, taking the SCALAR amplitude |B| and
    returning a PERMEABILITY CF.  NOTE the convention is PERMEABILITY mu (what
    AxiHenrotteStiffnessBFI expects) -- the RECIPROCAL of the planar solver's
    ``nu_of_B`` reluctivity.  The amplitude is built from the complex A_phi
    (``B_r = -dA/dz``, ``B_z = dA/dr + A/r``, ``|B| = sqrt(|B_r|^2 + |B_z|^2)``)::

        def mu_of_B(Bmag):                       # Frohlich/Kennelly soft saturation
            return MU0 * (1.0 + (mu_r - 1.0) / (1.0 + (Bmag / Bsat) ** 2))

    This RELIES on the complex H1Henrotte field eval (the src/ext/axifem complex
    CalcMatrix fix): the BFI samples ``mu_of_B(|B(A)|)`` at element centroids, which
    evaluates the complex A_phi value AND gradient there.  ``relax`` under-relaxes
    the DOF vector (0.3-0.5 for hard saturation).  ORDER=1 ONLY (P2 AxiHenrotte has
    an axis-singularity NaN).  Reduces EXACTLY to :func:`solve_axi_eddy_harmonic`
    when ``mu_of_B`` is constant.  Returns ``(gfu, P_eddy)`` with
    ``P_eddy = 0.5 w^2 Re(x^H M x)`` the reliable matrix-based eddy loss [W].
    """
    import numpy as np
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from radia.axifem import (H1Henrotte, AxiHenrotteStiffnessBFI,
                                     AxiHenrotteSigmaMassBFI)

    fes = H1Henrotte(mesh, order=order, complex=True, dirichlet=dirichlet)
    n = fes.ndof
    free = np.array([i for i in range(n) if fes.FreeDofs()[i]], dtype=int)

    def _coo(mat):
        rr, cc, vv = mat.COO()
        return sp.csr_matrix((np.asarray(vv, dtype=float),
                              (np.asarray(rr, dtype=int), np.asarray(cc, dtype=int))),
                             shape=(n, n))

    # sigma-mass M and the RHS are FIXED across Picard sweeps.
    aM = BilinearForm(fes, symmetric=True)
    aM += AxiHenrotteSigmaMassBFI(sigma_cf)
    aM.Assemble()
    M = _coo(aM.mat)[free[:, None], free[None, :]]; M = (M + M.T) * 0.5

    bf = LinearForm(fes)
    bf += sigma_cf * applied_A * fes.TestFunction() * dx
    bf.Assemble()
    bv = np.asarray(bf.vec, dtype=float)[free].astype(complex)

    gfu = GridFunction(fes)
    arr = gfu.vec.FV().NumPy()
    arr[:] = 0.0

    # |B| amplitude CF from the current complex A_phi (gfu holds the iterate; the
    # CF re-evaluates with gfu's updated values each sweep).  x == r in axisym.
    dA = grad(gfu)
    Br = -dA[1]
    Bz = dA[0] + gfu / x
    Bmag = sqrt((Br * Conj(Br) + Bz * Conj(Bz)).real + 1e-30)
    mu_cf = mu_of_B(Bmag)

    xf = np.zeros(free.shape[0], dtype=complex)
    sweeps = 0
    for it in range(max_iter):
        aK = BilinearForm(fes, symmetric=True)
        aK += AxiHenrotteStiffnessBFI(mu_cf)          # mu sampled from |B(gfu)| at centroids
        aK.Assemble()
        K = _coo(aK.mat)[free[:, None], free[None, :]]; K = (K + K.T) * 0.5
        xnew = spla.spsolve((K + 1j * omega * M).tocsc(), bv)
        dnorm = float(np.linalg.norm(xnew - xf) / (np.linalg.norm(xnew) + 1e-30))
        xf = xnew if it == 0 else (1.0 - relax) * xf + relax * xnew
        arr[:] = 0.0
        arr[free] = xf                                # update gfu for the next |B|
        sweeps = it + 1
        if it > 0 and dnorm < tol:
            break
    else:
        raise RuntimeError(
            f"solve_axi_eddy_harmonic_nonlinear: Picard iteration did not converge in "
            f"{max_iter} iterations (last relative change {dnorm:.3e})")

    P_eddy = 0.5 * omega * omega * float(np.real(np.conj(xf) @ (M @ xf)))
    return gfu, P_eddy
