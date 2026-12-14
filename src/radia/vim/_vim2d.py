"""Planar (2D) HDiv-VIM soft-iron demag layer -- BDM1/Q2 and BDM2/Q3 motor cross-sections.

The C++ 2D log-kernel charge Gram (``build_charge_gram`` auto-routes ``HDiv(mesh2d, order=1|2)``:
charges = -div M on tri/quad cells + M.n on boundary edges, kernel -ln(r)/(2 pi)) supplies the
matrix-free demag operator N = B^T G B.

* ``_PlanarDemagBody`` -- C++ matrix-free N, a sparse per-element averaging operator, the
  linear weighted mass and pointwise constrained nonlinear energy
  solves, analytic exterior field evaluation
  from the charge quadrature clouds, and volume-average magnetization.
* ``radia.Torque`` -- Maxwell-stress torque on a circle in air (real fields, or complex
  phasors -> the TIME-AVERAGED torque).
* ``radia.Solve`` -- the shared solve entry with 2D mesh dispatch.

Validation lineage (2026-07-03, distilled from the planar HDiv-VIM research layer; details in
memory ``hdiv-vim-tri-quad-motor``): disk deep-saturation vs the analytic fixed point
M = Mof(H0 - M/2) to 3e-4 (mesh floor) .. 2e-6; ellipse 2:1 nonlinear at 0/45/90 deg vs the
secant-bisection reference 1e-4..3e-3; salient-bar + 6-wire-stator torque-angle sweep vs an
exact-Newton nonlinear FEM mean 0.58%; rotating-field induction gates (conducting cylinder vs the
Bessel closed form 0.19%; mini-cage torque-slip vs an all-in-one FEM 0.5%).

TaskManager: NGSolve assembly uses the caller's region; the C++ solve/apply kernels also self-wrap so
direct ``_PlanarDemagBody`` use remains parallel and deterministic.
"""
from __future__ import annotations

import radia
import numpy as np
import ngsolve as ng
import scipy.sparse as sp
from scipy.sparse.linalg import LinearOperator, cg

from ._regional import _law_groups, _regional_hdiv
from ._vim import _build_charge_gram_2d, _configure_cpp_operator, _material_interface, build_charge_gram
from ._capabilities import validate_hdiv_configuration
import radia._radia_pybind as _rp
from radia.planar_materials import PerRegionChi
from ._planar_energy import _PlanarEnergy

from radia import MU0 as _MU0

class _PlanarDemagBody:
    """One planar soft-iron body on the matrix-free C++ 2D charge Gram.

    ``rt=True`` selects NGSolve's Raviart--Thomas family explicitly.  The
    default remains the historical NGSolve/BDM path for API compatibility.
    """

    def __init__(self, mesh, order=1, eta=2.0, cg_tol=1e-10, cg_maxit=5000,
                 image_masks=None, image_signs=None, rt=False, laws=None):
        if mesh.dim != 2:
            raise ValueError("Planar HDiv: mesh.dim must be 2 (got %d)" % mesh.dim)
        self.mesh = mesh
        self.order = int(order)
        self.rt = bool(rt)
        self.geometry_order = max(1, int(mesh.GetCurveOrder()))
        validate_hdiv_configuration(
            2, {len(el.vertices) for el in mesh.Elements(ng.VOL)},
            self.order, self.geometry_order)
        self.fes = ng.HDiv(mesh, order=self.order, RT=self.rt)
        self._solve_space = self.fes
        self._coordinates = None
        self._bonus_intorder = 2*self.geometry_order
        if isinstance(laws, dict) and _material_interface(mesh, laws):
            if self.geometry_order != 1:
                raise NotImplementedError("Regional planar HDiv traces require straight mesh geometry")
            labels = tuple(dict.fromkeys(mesh.GetMaterials()))
            missing = sorted(set(labels) - set(laws))
            if missing:
                raise ValueError(f"Missing planar HDiv laws for regions {missing}")
            self.fes, self._coordinates = _regional_hdiv(self.fes, laws, labels, rt=self.rt)
            self._solve_space = self._coordinates
            self.B, self.G, self.Mm = _configure_cpp_operator(*_build_charge_gram_2d(
                self.fes, eta=eta, image_masks=image_masks, image_signs=image_signs,
                coordinates=self._coordinates))
        else:
            self.B, self.G, self.Mm = build_charge_gram(
                self.fes, eta=eta, image_masks=image_masks, image_signs=image_signs)
        chk = self.G.hex_state_check()
        if chk["ctor"] != chk["now"]:
            raise RuntimeError("Planar HDiv: 2D Gram state canary mismatch %r" % (chk,))
        self.B = self.B.tocsr()
        self.Mm = self.Mm.tocsr()
        self.ndof = self.B.shape[1]
        self.n_charge = int(self.G.ndof())
        self.cg_tol = float(cg_tol)
        self.cg_maxit = int(cg_maxit)
        self.last_linear_iterations = 0
        self.last_solve_timings = {}
        self._material_energy = None
        # ---- sparse per-element averaging operator E [2*nel, ndof] + areas ----
        fesL = ng.VectorL2(mesh, order=0)
        u = self.fes.TrialFunction()
        vL = fesL.TestFunction()
        mixed = ng.BilinearForm(trialspace=self.fes, testspace=fesL)
        mixed += ng.InnerProduct(u, vL) * ng.dx(bonus_intorder=self._bonus_intorder)
        mixed.Assemble()
        areas = ng.Integrate(
            ng.CoefficientFunction(1.0), mesh, element_wise=True,
            order=max(4, 2*self.geometry_order+2))
        rows, cols, vals = mixed.mat.COO()
        self.nel = mesh.ne
        self.areas = np.array([areas[k] for k in range(self.nel)])
        row_to_out = np.full(fesL.ndof, -1, dtype=np.int64)
        for el in mesh.Elements(ng.VOL):
            dn = fesL.GetDofNrs(el)
            if len(dn) != 2:
                raise RuntimeError("Planar HDiv: VectorL2(order=0) element dof count != 2")
            row_to_out[dn[0]] = 2 * el.nr
            row_to_out[dn[1]] = 2 * el.nr + 1
        mixed_rows = row_to_out[np.asarray(rows, dtype=np.int64)]
        if np.any(mixed_rows < 0):
            raise RuntimeError("Planar HDiv: VectorL2 row was not assigned to an element")
        mixed_vals = np.asarray(vals, dtype=float) / self.areas[mixed_rows // 2]
        self._E = sp.coo_matrix(
            (mixed_vals, (mixed_rows, np.asarray(cols, dtype=np.int64))),
            shape=(2 * self.nel, self.fes.ndof),
        ).tocsr()
        if self._coordinates is not None:
            self._E = self._E @ self._coordinates.lift
        # averaging-operator gate: the constant (1,0) must average to (1,0) on every element
        direction = ng.CoefficientFunction((1.0, 0.0))
        if self._coordinates is None:
            gf = ng.GridFunction(self.fes)
            gf.Set(direction)
            coefficients = gf.vec.FV().NumPy().copy()
        else:
            coefficients = self.project(direction)
        chk1 = self._element_average(coefficients)
        if not (np.allclose(chk1[:, 0], 1.0, atol=1e-8) and np.allclose(chk1[:, 1], 0.0, atol=1e-8)):
            raise RuntimeError("Planar HDiv: per-element averaging operator failed the "
                               "constant gate")
        # element -> L2(order=0) scalar dof map (for the secant-chi weighted mass)
        self._fes0 = ng.L2(mesh, order=0)
        self._el2dof0 = np.zeros(self.nel, dtype=int)
        for el in mesh.Elements(ng.VOL):
            dn = self._fes0.GetDofNrs(el)
            self._el2dof0[el.nr] = dn[0]
        self._gfchi = ng.GridFunction(self._fes0)
        self._field_coefficients = None
        self._field_evaluator = None

    # ---------------- projections / solves ----------------
    @staticmethod
    def _coo_arrays(matrix):
        matrix = matrix.tocoo()
        return (
            np.ascontiguousarray(matrix.row, dtype=np.int32),
            np.ascontiguousarray(matrix.col, dtype=np.int32),
            np.ascontiguousarray(matrix.data, dtype=np.float64),
        )

    def _element_average(self, coefficients):
        return np.asarray(self._E @ np.asarray(coefficients, dtype=float)).reshape(self.nel, 2)

    def apply_demag(self, m):
        """Apply N m = B^T G B m in C++ without materializing N."""
        return self.G.apply_configured_demag(
            np.ascontiguousarray(m, dtype=np.float64), True)

    def _mass_riesz(self, rhs):
        return self.G.apply_configured_mass_riesz(
            np.ascontiguousarray(rhs, dtype=np.float64))

    def _solve_mass_system(self, mass, inv_chi, rhs, x0=None):
        if sp.issparse(mass):
            mI, mJ, mV = self._coo_arrays(mass)
            self.G.configure_mass_matrix(mI, mJ, mV, self.ndof)
        elif mass is not None:
            self.G.configure_mass_matrix_ngsolve(mass)
        result = self.G.solve_configured_linear_material_mass_riesz(
            float(inv_chi),
            np.ascontiguousarray(rhs, dtype=np.float64), self.cg_tol,
            self.cg_maxit, True,
            None if x0 is None else np.ascontiguousarray(x0, dtype=np.float64))
        self.last_linear_iterations = int(result["iters"])
        self.last_solve_timings = dict(result.get("timings", {}))
        if self.last_linear_iterations >= self.cg_maxit:
            raise RuntimeError(
                "Planar HDiv: C++ mass-Riesz CG did not converge in %d iterations"
                % self.cg_maxit)
        return np.asarray(result["m"], dtype=float)

    def _factor_tangent(self, mass):
        return mass.Inverse(self._solve_space.FreeDofs(), inverse="sparsecholesky")

    def _solve_mass_preconditioned_tangent(self, mass, rhs):
        # Assemble keeps the sparse pattern. The factor retains its old values
        # until Update, so it can precondition the newly assembled tangent.
        reuse_factor = mass is None or mass is getattr(self, "_newton_mass", None)
        if mass is not None:
            self._newton_mass = mass
        if not reuse_factor:
            self._newton_factor = self._factor_tangent(mass)
            self.last_solve_timings["tangent_factorizations"] += 1
        mass = self._newton_mass
        inverse = self._newton_factor
        vector = mass.CreateRowVector()
        image = mass.CreateColVector()
        vector_values = vector.FV().NumPy()
        image_values = image.FV().NumPy()

        def tangent(state):
            vector_values[:] = state
            mass.Mult(vector, image)
            demag = self.apply_demag(state)
            demag += image_values
            return demag

        def precondition(state):
            vector_values[:] = state
            inverse.Mult(vector, image)
            return image_values.copy()

        shape = (self.ndof, self.ndof)
        operator = LinearOperator(shape, matvec=tangent, dtype=float)
        preconditioner = LinearOperator(shape, matvec=precondition, dtype=float)
        retry_limit = min(getattr(self, "_factor_retry_steps", 32), self.cg_maxit)
        result, status = cg(operator, rhs, M=preconditioner, rtol=self.cg_tol,
                            maxiter=retry_limit if reuse_factor else self.cg_maxit)
        rhs_norm = np.linalg.norm(rhs)
        true_limit = 1e-6 * rhs_norm

        def certify():
            if not np.isfinite(result).all():
                return np.inf, None
            vector_values[:] = result
            mass.Mult(vector, image)
            demag = self.apply_demag(result)
            return np.linalg.norm(demag + image_values - rhs), demag

        error, change_demag = certify()
        if reuse_factor and (status != 0 or not error <= true_limit):
            guess = result if error < rhs_norm else None
            if getattr(self, "_jacobi_tangent", False):
                inverse = self._newton_factor = self._factor_tangent(mass)
            else:
                inverse.Update()
            self.last_solve_timings["tangent_factorizations"] += 1
            result, status = cg(operator, rhs, x0=guess, M=preconditioner, rtol=self.cg_tol,
                                maxiter=self.cg_maxit)
            error, change_demag = certify()
            if status != 0 or not error <= true_limit:
                inverse = self._newton_factor = self._factor_tangent(mass)
                self.last_solve_timings["tangent_factorizations"] += 1
                result, status = cg(operator, rhs, M=preconditioner, rtol=self.cg_tol,
                                    maxiter=self.cg_maxit)
                error, change_demag = certify()
        if status != 0:
            raise RuntimeError(f"Planar energy tangent CG failed with status {status}")
        if not error <= true_limit:
            raise RuntimeError("Planar cone tangent solve exceeded the true residual limit")
        return result, change_demag

    def project(self, H_cf):
        """Galerkin (L2) projection of a 2-component CoefficientFunction.

        Solves M a = INT H.v dx on the HDiv space, as the 3D path does.
        ``GridFunction.Set`` interpolates instead, which is not Galerkin
        consistent where a magnet field is discontinuous at touching iron.
        """
        u, v = self.fes.TnT()
        load = ng.LinearForm(self.fes)
        load += H_cf * v * ng.dx
        load.Assemble()
        if self._coordinates is not None:
            return self._mass_riesz(self._coordinates.restrict @ load.vec.FV().NumPy())
        if getattr(self, "_projection_inverse", None) is None:
            # The geometry mass is fixed for the body; factor it once.
            mass = ng.BilinearForm(self.fes)
            mass += u * v * ng.dx
            mass.Assemble()
            self._projection_mass = mass
            self._projection_inverse = mass.mat.Inverse(
                self.fes.FreeDofs(), inverse="sparsecholesky")
        gf = ng.GridFunction(self.fes)
        gf.vec.data = self._projection_inverse * load.vec
        return gf.vec.FV().NumPy().copy()

    def weighted_mass(self, invchi_e):
        """W = INT (1/chi(x)) u.v dx with per-element 1/chi (L2 order-0 coefficient)."""
        arr = self._gfchi.vec.FV().NumPy()
        arr[self._el2dof0] = invchi_e
        u, v = self.fes.TnT()
        W = ng.BilinearForm(self.fes)
        W += self._gfchi * ng.InnerProduct(u, v) * ng.dx(
            bonus_intorder=self._bonus_intorder)
        W.Assemble()
        return W.mat if self._coordinates is None else self._coordinates.project_matrix(W.mat)

    def SolveLinear(self, chi, mu_ext):
        """(M/chi + B^T G B) m = M mu_ext via C++ mass-Riesz CG."""
        if self._coordinates is not None:
            raise ValueError("A uniform law requires rebuilding the planar HDiv body")
        return self._solve_mass_system(self.Mm, 1.0 / chi, self.Mm @ mu_ext)

    def solve_weighted(self, invchi_e, mu_ext, x0=None):
        """Solve a per-element secant-susceptibility system without a dense matrix."""
        return self._solve_mass_system(
            self.weighted_mass(invchi_e), 1.0, self.Mm @ mu_ext, x0=x0)

    def SolveNonlinear(self, bh_table, mu_ext, tol=1e-6, maxit=300, *, Initial=None, TangentReuse=True):
        """Solve the pointwise constrained inverse material energy."""
        regional = isinstance(bh_table, dict)
        interface = _material_interface(self.mesh, bh_table) if regional else None
        if (self._coordinates is None) != (interface is None):
            raise ValueError("Changed material interfaces require rebuilding the planar HDiv body")
        if interface is not None:
            groups = _law_groups(bh_table, self._coordinates.groups)
            if groups != self._coordinates.groups:
                raise ValueError("Changed material interfaces require rebuilding the planar HDiv body")
        tables = bh_table.items() if regional else ((None, bh_table),)
        samples = [(region, np.asarray(values, dtype=float)) for region, values in tables]
        key = regional, tuple((region, values.shape, values.tobytes()) for region, values in samples)
        # The body owns a fixed mesh and HDiv space. Copy the table's content
        # into the key so an in-place edit invalidates the assembled material.
        if self._material_energy is None or key != self._material_energy[0]:
            table = dict(samples) if regional else samples[0][1]
            energy = _PlanarEnergy(self.fes, table, vertex_constraints=not self.rt,
                                   coordinates=self._coordinates)
            self._material_energy = key, energy
        return self._material_energy[1].solve(
            self, self.Mm @ mu_ext, tol, maxit, Initial, tangent_reuse=TangentReuse)

    # ---------------- postprocessing ----------------
    def M_elem(self, m):
        """Per-element average magnetization [nel, 2]."""
        return self._element_average(m)

    def M_avg(self, m):
        """Area-averaged magnetization (Mx, My)."""
        Me = self._element_average(m)
        w = self.areas / self.areas.sum()
        return float(w @ Me[:, 0]), float(w @ Me[:, 1])

    def demag_factors(self):
        """Rayleigh-quotient demag factors (Dx, Dy) of the uniform modes."""
        out = []
        for comp in ((1.0, 0.0), (0.0, 1.0)):
            direction = ng.CoefficientFunction(comp)
            if self._coordinates is None:
                gf = ng.GridFunction(self.fes)
                gf.Set(direction)
                mu = gf.vec.FV().NumPy().copy()
            else:
                mu = self.project(direction)
            out.append(float(mu @ self.apply_demag(mu)) / float(mu @ (self.Mm @ mu)))
        return tuple(out)

    def H_at(self, P, m):
        """Exterior H of the body's charges at P [n,2] (branch-free; valid outside the body).

        The solved source is materialized and cached in the persistent C++ evaluator."""
        evaluator = self.field_evaluator(m)
        return np.asarray(evaluator.field(np.ascontiguousarray(P, dtype=np.float64).reshape(-1, 2)), float)

    def field_evaluator(self, m):
        """Return the immutable C++ evaluator for ``m``, rebuilding only when coefficients change."""
        coefficients = np.ascontiguousarray(m, dtype=np.float64).reshape(-1)
        if (self._field_evaluator is None or self._field_coefficients is None
                or not np.array_equal(coefficients, self._field_coefficients)):
            self._field_evaluator = self.G.create_planar_field_evaluator(coefficients)
            self._field_coefficients = coefficients.copy()
        return self._field_evaluator

    def field_cf(self, m, *, source_angle=0.0, target_angle=0.0, center=(0.0, 0.0)):
        """Return the native NGSolve H-field in the target body's local frame.

        ``source_angle`` and ``target_angle`` are rigid rotations in radians
        about the common ``center``.  The returned two-component
        CoefficientFunction evaluates the immutable solved source directly in
        C++; it is suitable for HDiv projection and mutual body coupling inside
        the caller's ``TaskManager`` region.
        """
        cx, cy = map(float, center)
        return _rp._PlanarHDivFieldCoefficient(
            self.field_evaluator(m), float(source_angle), float(target_angle), cx, cy)

    def Az_at(self, P, m):
        """Exterior A_z of the body's charges: A = +mu0 q/(2 pi) atan2(dy, dx) summed over the
        charge clouds (dA/dy = mu0 H_x, -dA/dx = mu0 H_y; single-valued as a FIELD because the
        total charge is zero).

        BRANCH-CUT CAVEAT: the atan2 FORMULA has a cut along the -x ray of EVERY charge.  It is
        safe when the whole evaluation set sees the charges from one side (e.g. strictly below /
        above / to the +x side of the body).  For points that SURROUND the body (e.g. a bar ring
        around a rotor core) use the polar-integrated single-valued construction
        (dA/dphi = mu0 r H_r anchored on the cut-free +x axis; closure over 2 pi is exact by
        Gauss/zero-total-charge) -- see docs/electric_machine's helper module.

        The solved source and all IMA copies are retained by the persistent C++ evaluator."""
        evaluator = self.field_evaluator(m)
        return np.asarray(evaluator.az(np.ascontiguousarray(P, dtype=np.float64).reshape(-1, 2)), float)


def _integrate_circle_torque(H_total_at, Rc, n, center, *, time_average):
    """Maxwell-stress torque per unit length about ``center`` on a circle of radius Rc in AIR
    (B = mu0 H).  ``H_total_at(P)`` returns the TOTAL H at P [n,2] -- real for a static field,
    or complex phasors, in which case the TIME-AVERAGED torque (1/2) Re(H_r H_phi^*) is returned.
    T_static = mu0 Rc^2 oint H_r H_phi dphi."""
    phi = np.linspace(0.0, 2 * np.pi, n, endpoint=False)
    P = np.stack([center[0] + Rc * np.cos(phi), center[1] + Rc * np.sin(phi)], axis=1)
    H = np.asarray(H_total_at(P))
    if H.shape != (n, 2):
        raise ValueError("Planar H callback must return an array of shape (samples, 2)")
    if np.iscomplexobj(H) and not time_average:
        raise ValueError("Phasor stress requires time_average=True")
    er = np.stack([np.cos(phi), np.sin(phi)], axis=1)
    et = np.stack([-np.sin(phi), np.cos(phi)], axis=1)
    Hr = (H * er).sum(axis=1)
    Ht = (H * et).sum(axis=1)
    acc = float((Hr * Ht.conj()).real.sum())
    if time_average:
        acc *= 0.5
    return _MU0 * Rc * Rc * (2 * np.pi / n) * acc


def solve_planar_demag(mesh, mu_r=None, H_ext=None, bh_table=None, *, magnets=None, order=1, eta=2.0,
                       cg_tol=1e-10, cg_maxit=5000, nl_tol=1e-6, nl_maxit=300, tangent_reuse=True,
                       image_masks=None, image_signs=None):
    """The ``radia.Solve`` 2D dispatch target: planar soft-iron demag solve.

    ``magnets`` is an optional list of SEPARATE-body PERMANENT MAGNETS [(pm_mesh, M_fixed), ...]
    whose RIGID field (the shared planar_charges._magnet_field_coefficient) is added to the applied field before
    the H(div) projection -- a hard PM does not demagnetize, so it is a one-way source (no iteration).
    Embedded-PM regions (design B, ``pm=``) are not yet wired here (they need a soft/hard partition of
    the _PlanarDemagBody).

    Returns dict: M (n_el,2) per-element magnetization, M_avg (2,), demag_factors (Dx, Dy),
    iters, residual, ndof, n_el, n_charge, nonlinear (bool), linear_solver='mass-riesz-cg-2d', and
    body (the _PlanarDemagBody -- reuse it for field evaluation / Maxwell torque / sweeps: G is
    built ONCE, a rigid rotation of the body is only a new H_ext).  The caller wraps TaskManager.
    """
    if H_ext is None:
        raise ValueError("radia.Solve: H_ext (2-component CoefficientFunction) is required")
    if (mu_r is None) == (bh_table is None):
        raise ValueError("radia.Solve: provide EXACTLY ONE of mu_r (linear) or bh_table "
                         "(nonlinear)")
    if magnets:
        from radia.planar_charges import _magnet_field_coefficient
        H_ext = H_ext + _magnet_field_coefficient(magnets)             # rigid PM source (design A), shared CF
    body = _PlanarDemagBody(
        mesh, order=order, eta=eta, cg_tol=cg_tol, cg_maxit=cg_maxit,
        image_masks=image_masks, image_signs=image_signs, laws=bh_table if bh_table is not None else mu_r)
    mu_ext = body.project(H_ext)
    if isinstance(mu_r, dict):
        regions = [element.mat for element in mesh.Elements(ng.VOL)]
        susceptibility = PerRegionChi(regions, mu_r)
        if np.all(susceptibility == susceptibility[0]):
            m = body.SolveLinear(susceptibility[0], mu_ext)
        else:
            m = body.solve_weighted(1.0 / susceptibility, mu_ext)
        iters, res, nonlinear = 1, 0.0, False
    elif mu_r is not None:
        if not mu_r > 1.0:
            raise ValueError("radia.Solve: mu_r must be > 1 (got %r)" % (mu_r,))
        m = body.SolveLinear(mu_r - 1.0, mu_ext)
        iters, res, nonlinear = 1, 0.0, False
    else:
        m, iters, res = body.SolveNonlinear(bh_table, mu_ext, tol=nl_tol, maxit=nl_maxit,
                                      TangentReuse=tangent_reuse)
        nonlinear = True
    Mx, My = body.M_avg(m)
    field_evaluator = body.field_evaluator(m)
    return {
        "M": body.M_elem(m),
        "m": m,
        "M_avg": np.array([Mx, My]),
        "demag_factors": body.demag_factors(),
        "iters": iters,
        "residual": res,
        "ndof": body.ndof,
        "order": body.order,
        "geometry_order": body.geometry_order,
        "n_el": body.nel,
        "n_charge": body.n_charge,
        "nonlinear": nonlinear,
        "linear_solver": "mass-riesz-cg-2d",
        "linear_iterations": body.last_linear_iterations,
        "solve_timings": body.last_solve_timings,
        "body": body,
        "image_masks": [] if image_masks is None else list(image_masks),
        "image_signs": [] if image_signs is None else list(image_signs),
        "_field_evaluator": field_evaluator,
        "field_evaluator_stats": dict(field_evaluator.stats()),
    }
