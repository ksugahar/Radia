"""Reduced vector potential solver (A_r formulation, Radia + NGSolve).

Implements the reduced vector potential method for magnetostatic
field computation combining Radia BEM source fields with NGSolve FEM.

Method:
    B = B_s + curl(A_r)
    H = nu * B
    Weak form: int(nu * curl(A_r) . curl(v)) = int((nu_0 - nu) * B_s . curl(v))

Features:
    - Linear materials (mu_r per domain)
    - Nonlinear materials (B-H curve, Newton with coenergy)
    - Nonlinear Picard iteration with under-relaxation
    - HCurl FE space with nograds=True gauge
    - BDDC+CG iterative solver for large problems

Usage:
    import radia
    from radia.vector_potential_solver import VectorPotentialSolver

    solver = VectorPotentialSolver(mesh, mu_r_dict={'iron': 1000}, order=2)
    solver.SetSourceFromRadia(coil, resolution=41)
    solver.SolveLinear(dirichlet='outer')
    B_cf = solver.GetFluxDensity()

Comparison with ScalarPotentialSolver (Simkin):
    ScalarPotentialSolver: H = H_s - grad(phi),  source = H_s
    VectorPotentialSolver: B = B_s + curl(A_r),   source = B_s
"""

from contextlib import nullcontext
from dataclasses import dataclass
import numpy as np
from math import sqrt as msqrt
from time import perf_counter

from radia._bddc_ams import BDDCWithAMSCoarse, CheckBDDCAMSApplication
from radia._residual_gate import RELATIVE_LIMIT as LINEAR_RELATIVE_RESIDUAL_LIMIT

MU_0 = 4 * np.pi * 1e-7
DEFAULT_GAUGE_EPSILON = 1.0e-6
_AMS_REBUILD_FACTOR = 2

# Direct FE solves use NGSolve's native factorization, without a fallback.
DIRECT_INVERSE_TYPE = "sparsecholesky"


def DirectInverseType(solver="direct"):
    """Resolve a direct solver request without loading another backend."""
    if solver not in ("direct", "sparsecholesky"):
        raise ValueError("direct solver must be 'direct' or 'sparsecholesky'")
    return DIRECT_INVERSE_TYPE


def _relative_residual_on_free_dofs(residual_values, rhs_values, free_dof_mask):
    """Return the algebraic residual norm on unconstrained HCurl DOFs."""
    residual = np.asarray(residual_values)
    rhs = np.asarray(rhs_values)
    free = np.asarray(free_dof_mask, dtype=bool)
    if residual.shape != rhs.shape or free.shape != residual.shape:
        raise ValueError("residual, RHS, and free-DOF mask shapes must match")
    residual_norm = float(np.linalg.norm(residual[free]))
    rhs_norm = float(np.linalg.norm(rhs[free]))
    if not np.isfinite(rhs_norm):
        return float('inf')
    if rhs_norm > 0.0:
        return residual_norm / rhs_norm
    return 0.0 if residual_norm == 0.0 else float("inf")


@dataclass(frozen=True)
class PicardDiagnostics:
    """Convergence of a reduced-A Picard solve and its final linear step."""

    Converged: bool
    Iterations: int
    NonlinearUpdateNorm: float | None
    NonlinearTolerance: float
    LinearRelativeResidual: float | None


class _LinearResidualError(RuntimeError):
    def __init__(self, relative, what):
        super().__init__(
            f"{what} true relative residual {relative:.6e} exceeds "
            f"{LINEAR_RELATIVE_RESIDUAL_LIMIT:.1e}"
        )
        self.relative = relative


class PicardConvergenceError(RuntimeError):
    """A failed Picard solve with its convergence diagnostics."""

    def __init__(self, message, diagnostics):
        super().__init__(message)
        self.Diagnostics = diagnostics


def _check_linear_residual(relative, what):
    if not np.isfinite(relative) or relative > LINEAR_RELATIVE_RESIDUAL_LIMIT:
        raise _LinearResidualError(relative, what)
    return relative


def _linear_relative_residual(matrix, rhs, solution, free, what):
    residual = rhs.CreateVector()
    residual.data = rhs - matrix * solution
    relative = _relative_residual_on_free_dofs(
        residual.FV().NumPy(), rhs.FV().NumPy(), free)
    return _check_linear_residual(relative, what)


def _build_nu_of_b_interpolator(bh_data):
    """Invert the production monotone PCHIP B(H) law for reduced-A.

    HDiv-MMM and Omega-reduced-Omega consume B(H) directly.  Reduced-A needs
    H(B), so each scalar value is inverted against that same PCHIP curve rather
    than constructing a second interpolation law.  Above the table, the shared
    vacuum-slope continuation has the analytic inverse.
    """
    from scipy.optimize import brentq
    from radia.scalar_potential_solver import _build_bh_interpolator

    bh = np.asarray(bh_data, dtype=float)
    if bh.ndim != 2 or bh.shape[1] < 2 or bh.shape[0] < 2:
        raise ValueError("bh_data must contain at least two [H, B] rows")
    h_values = bh[:, 0]
    b_values = bh[:, 1]
    b_of_h = _build_bh_interpolator(bh)
    h_min = float(h_values[0])
    h_max = float(h_values[-1])
    b_min = float(b_values[0])
    b_max = float(b_values[-1])
    positive = np.flatnonzero((h_values > 0.0) & (b_values > 0.0))
    if positive.size == 0:
        raise ValueError("bh_data must contain a positive H, B sample")
    initial_reluctivity = float(h_values[positive[0]] / b_values[positive[0]])

    def nu_of_b(value):
        b_value = max(float(value), 0.0)
        if b_value <= max(b_min, 1.0e-15):
            return initial_reluctivity
        if b_value <= b_max:
            h_value = brentq(
                lambda candidate: b_of_h(candidate) - b_value,
                h_min,
                h_max,
                xtol=1.0e-10,
                rtol=1.0e-13,
                maxiter=100,
            )
        else:
            h_value = h_max + (b_value - b_max) / MU_0
        return float(h_value / b_value)

    return nu_of_b, b_max


def _match_linear_form_quadrature(energy, fes, bonus_intorder):
    """Give a curl(A) SymbolicEnergy the quadrature of solve_linear's forms.

    NGSolve integrates a symbolic linear form, and a SymbolicEnergy, at order
    2*p + bonus_intorder for an element of order p. On triangles and
    tetrahedra only, the energy lowers that by 2*difforder of its trial
    proxies, i.e. by 2 for curl(A). Restoring exactly that reduction on the
    simplex types keeps every other element type on the shared rule.
    """
    from ngsolve import ET, VOL, ElementId, IntegrationRule

    simplex_orders = {}
    for el in fes.mesh.Elements(VOL):
        if el.type in (ET.TRIG, ET.TET) and el.type not in simplex_orders:
            simplex_orders[el.type] = fes.GetFE(ElementId(el)).order
    for et, order in simplex_orders.items():
        energy.SetIntegrationRule(
            et, IntegrationRule(et, 2 * order + bonus_intorder))
    return energy


def _newton_source_at_quadrature(source, fes, region, bonus_intorder, *,
                                 simplex_difforder=0, allow_uncached=False):
    """Sample the source once on the exact iron points used by Newton."""
    from ngsolve import (
        CF, ET, VOL, ElementId, GridFunction, IntegrationRule, VectorValued,
    )
    from ngsolve.comp import IntegrationRuleSpace

    if not isinstance(source, CF) or tuple(source.dims) != (3,) or source.is_complex:
        raise ValueError('Newton source must be a real three-component CoefficientFunction')

    # The original energy overrides the simplex rule using the first FE
    # of that type on the mesh, and uses the local FE order everywhere else.
    simplex_orders = {}
    for el in fes.mesh.Elements(VOL):
        if el.type in (ET.TRIG, ET.TET) and el.type not in simplex_orders:
            simplex_orders[el.type] = fes.GetFE(ElementId(el)).order

    rule_orders = {}
    for el in fes.Elements(VOL):
        if el.mat not in region:
            continue
        order = simplex_orders.get(el.type)
        if order is None:
            order = fes.GetFE(ElementId(el)).order
        quadrature_order = 2 * order + bonus_intorder
        if el.type in simplex_orders:
            quadrature_order -= 2 * simplex_difforder
        if rule_orders.setdefault(el.type, quadrature_order) != quadrature_order:
            if allow_uncached:
                return None, {}, {}
            raise ValueError("Newton source cache requires one quadrature rule per iron element type")

    iron = fes.mesh.Materials("|".join(region))
    rules = {et: IntegrationRule(et, order) for et, order in rule_orders.items()}
    quadrature_order = max(rule_orders.values(), default=0)
    # IntegrationRuleSpace uses 2 * space order. Some consecutive orders
    # share points, so check the actual ordered coordinates before assembly.
    for space_order in range(quadrature_order // 2, (quadrature_order + 1) // 2 + 1):
        space = IntegrationRuleSpace(fes.mesh, order=space_order, definedon=iron)
        sample_rules = space.GetIntegrationRules()
        if all(et in sample_rules and np.array_equal(rule.points, sample_rules[et].points)
               for et, rule in rules.items()):
            break
    else:
        if allow_uncached:
            return None, {}, rule_orders
        raise ValueError(
            "Newton source cache cannot represent the iron quadrature points "
            f"for rule orders {rule_orders}; choose a compatible bonus_intorder or mesh")

    cache = GridFunction(VectorValued(space, dim=3), name="B_source_at_iron_quadrature")
    # Explicitly skip the vector space's dummy elements outside the iron.
    cache.Interpolate(source, definedon=iron)
    if not np.isfinite(cache.vec.FV().NumPy()).all():
        raise ValueError("Newton source is nonfinite at iron quadrature points")
    return cache, rules, rule_orders


def _coercive_bh_law(B_values, H_values):
    """Return NGSolve H(B) and coenergy laws with a vacuum high-field tail.

    NGSolve ``BSpline`` objects have compact support: evaluation above the
    final knot returns zero.  A nonlinear Newton step can temporarily leave
    the tabulated range even when the accepted physical solution does not.
    Using the bare spline there removes magnetic coercivity and leaves only
    the source coupling, creating a nonphysical large-field energy branch.

    Extend the final tabulated point to three times its B value (at least
    5 T), as before, then continue H with the vacuum slope for *all* larger B.
    The matching quadratic coenergy tail preserves value and first derivative
    at the endpoint (up to the next-representable-float endpoint sample).
    """

    from ngsolve import BSpline, CF, IfPos

    B_values = [float(value) for value in B_values]
    H_values = [float(value) for value in H_values]
    B_max_ext = max(B_values[-1] * 3.0, 5.0)
    H_max_ext = (
        H_values[-1] + (B_max_ext - B_values[-1]) / MU_0
    )
    h_spline = BSpline(
        2, [0.0] + B_values + [B_max_ext],
        H_values + [H_max_ext],
    )
    w_spline = h_spline.Integrate()

    # At the exact final knot NGSolve may already select the compact-support
    # exterior.  Sample the last representable interior value for the tail's
    # additive constant; the difference from the endpoint is round-off scale.
    B_endpoint_inside = float(np.nextafter(B_max_ext, 0.0))
    w_max_ext = w_spline(CF(B_endpoint_inside))

    def h_of_b(B):
        delta = B - B_max_ext
        return IfPos(
            B_max_ext - B,
            h_spline(B),
            H_max_ext + delta / MU_0,
        )

    def w_star(B):
        delta = B - B_max_ext
        return IfPos(
            B_max_ext - B,
            w_spline(B),
            w_max_ext + H_max_ext * delta
            + 0.5 * delta * delta / MU_0,
        )

    return h_of_b, w_star, {
        'B_max_ext': float(B_max_ext),
        'H_max_ext': float(H_max_ext),
        'B_endpoint_inside': B_endpoint_inside,
    }

def _require_inactive_ams_task_manager():
    from radia.ams import TaskManagerActive

    if TaskManagerActive():
        raise RuntimeError("Native AMS setup and update require an inactive TaskManager")


class VectorPotentialSolver:
    """Reduced vector potential magnetostatic solver (Radia + NGSolve).

    Parameters
    ----------
    mesh : ngsolve.Mesh
        FEM mesh with material labels.
    iron_domains : str or list of str
        Material name(s) for iron regions.
    mu_r : float
        Default relative permeability for iron.
    mu_r_dict : dict, optional
        Per-domain mu_r, e.g. {'iron': 1000, 'steel': 500}.
    order : int
        FEM polynomial order (default: 2).
    kelvin_region : str, optional
        Material name of the compactified Kelvin exterior domain.
    kelvin_radius : float, optional
        Inner radius R of Kelvin exterior domain [m].
    kelvin_center : list/tuple, optional
        Center of Kelvin exterior domain [x, y, z] in meters.
    ams_options : dict, optional
        Set ``num_smooth`` to select the number of l1-Jacobi pre/post smoothing
        steps (default: 2).
    """

    def __init__(self, mesh, iron_domains='iron', mu_r=1000.0, order=2,
                 mu_r_dict=None, kelvin_region=None, kelvin_radius=None,
                 kelvin_center=None, ams_options=None):
        self.mesh = mesh
        self.order = order

        # Material setup
        if mu_r_dict is not None:
            self._mu_r_dict = dict(mu_r_dict)
            self.iron_domains = list(mu_r_dict.keys())
            self.mu_r = max(mu_r_dict.values())
        else:
            if isinstance(iron_domains, str):
                iron_domains = [iron_domains]
            self.iron_domains = iron_domains
            self.mu_r = float(mu_r)
            self._mu_r_dict = {d: float(mu_r) for d in self.iron_domains}

        # Kelvin transform
        self._kelvin_region = kelvin_region
        self._kelvin_radius = kelvin_radius
        self._kelvin_center = kelvin_center or [0, 0, 0]
        if self._kelvin_region and self._kelvin_radius is None:
            raise ValueError("kelvin_radius is required when kelvin_region is set")

        # AMS preconditioner options
        self._ams_options = {
            'num_smooth': 2,
        }
        if ams_options:
            self._ams_options.update(ams_options)
        self._ams_cache = {}

        # Source field: B_s (vector, 3 components)
        self._B_source_cf = None
        self._kelvin_source_cf = None
        self._radia_obj = None

        # Solution storage
        self._A_gf = None
        self._B_cf = None
        self._H_cf = None
        self._last_linear_stats = None
        self._last_nonlinear_stats = None
        self._picard_diagnostics = None

    # ------------------------------------------------------------------
    # Source field setup
    # ------------------------------------------------------------------

    def SetSourceFromRadia(self, radia_obj, resolution=41, bbox=None):
        """Set source field B_s from a Radia coil object.

        Computes B_s on a voxel grid via ``radia.Field(obj, 'b', points)``
        and creates a VoxelCoefficient for efficient FEM integration.

        Parameters
        ----------
        radia_obj : int
            Radia object handle (coil).
        resolution : int
            Voxel grid resolution per dimension.
        bbox : list of [min, max] pairs, optional
            Custom bounding box [[xmin,xmax],[ymin,ymax],[zmin,zmax]].
        """
        import radia
        from ngsolve import VoxelCoefficient, CF

        self._radia_obj = radia_obj

        if bbox is not None:
            pass
        elif self._kelvin_region:
            bbox = self._compute_physical_bbox()
        else:
            pmin, pmax = self.mesh.ngmesh.bounding_box
            pmin = [pmin[i] for i in range(3)]
            pmax = [pmax[i] for i in range(3)]
            margin = 0.05 * max(pmax[i] - pmin[i] for i in range(3))
            bbox = [[pmin[i] - margin, pmax[i] + margin] for i in range(3)]

        nx = ny = nz = resolution
        x = np.linspace(bbox[0][0], bbox[0][1], nx)
        y = np.linspace(bbox[1][0], bbox[1][1], ny)
        z = np.linspace(bbox[2][0], bbox[2][1], nz)

        xx, yy, zz = np.meshgrid(x, y, z, indexing='ij')
        points = np.column_stack([xx.ravel(), yy.ravel(), zz.ravel()])

        B_field = np.asarray(radia.Field(radia_obj, 'b', points))

        start = (bbox[0][0], bbox[1][0], bbox[2][0])
        end = (bbox[0][1], bbox[1][1], bbox[2][1])

        cfs = []
        for comp in range(3):
            data = B_field[:, comp].reshape(nx, ny, nz)
            data = np.ascontiguousarray(data.transpose(2, 1, 0))
            cfs.append(VoxelCoefficient(start, end, data, linear=True))

        self.SetSourceCoefficientFunction(CF(tuple(cfs)))

    def SetSourceFromCallback(self, b_func, resolution=41):
        """Set source field B_s from a Python callback.

        Parameters
        ----------
        b_func : callable
            ``b_func(x, y, z) -> (Bx, By, Bz)`` returning B in Tesla.
            **Contract**: ``b_func`` MUST accept NumPy ndarrays of equal
            shape for x, y, z and return an array-like of shape
            ``(..., 3)`` (the trailing axis is the vector component).
            A scalar-only callback (one that only handles plain floats)
            is detected at runtime and wrapped via ``np.vectorize`` with
            a ``DeprecationWarning`` -- this fallback is ~50-200x slower
            than a properly vectorized callback at resolution=41.
        resolution : int
            Voxel grid resolution per dimension. Default 41 -> ~69k
            points; a non-vectorized callback dominates panel startup.
        """
        import warnings
        from ngsolve import VoxelCoefficient, CF

        pmin, pmax = self.mesh.ngmesh.bounding_box
        pmin = [pmin[i] for i in range(3)]
        pmax = [pmax[i] for i in range(3)]
        margin = 0.05 * max(pmax[i] - pmin[i] for i in range(3))
        bbox = [[pmin[i] - margin, pmax[i] + margin] for i in range(3)]

        nx = ny = nz = resolution
        x = np.linspace(bbox[0][0], bbox[0][1], nx)
        y = np.linspace(bbox[1][0], bbox[1][1], ny)
        z = np.linspace(bbox[2][0], bbox[2][1], nz)

        xx, yy, zz = np.meshgrid(x, y, z, indexing='ij')
        pts_flat = np.column_stack([xx.ravel(), yy.ravel(), zz.ravel()])

        # Probe: detect whether b_func is array-vectorized.  This is a
        # single, documented back-compat shim (see docstring) -- NOT a
        # silent algorithmic fallback (which CLAUDE.md "No Fallbacks"
        # forbids).
        xs = pts_flat[:, 0]
        ys = pts_flat[:, 1]
        zs = pts_flat[:, 2]
        probe = np.array([0.0, 1.0])
        vectorized = True
        try:
            _ = np.asarray(b_func(probe, probe, probe))
        except (TypeError, ValueError):
            vectorized = False

        if vectorized:
            B_field = np.asarray(b_func(xs, ys, zs), dtype=float)
            B_field = B_field.reshape(-1, 3)
        else:
            warnings.warn(
                "SetSourceFromCallback: b_func is not NumPy-vectorized; "
                "falling back to np.vectorize wrapper "
                "(~50-200x slower at resolution=41). "
                "Make b_func accept ndarrays of x, y, z and return "
                "shape (..., 3) to remove this warning.",
                DeprecationWarning,
                stacklevel=2,
            )
            vec_b = np.vectorize(b_func, signature='(),(),()->(3)')
            B_field = np.asarray(vec_b(xs, ys, zs), dtype=float)

        start = (bbox[0][0], bbox[1][0], bbox[2][0])
        end = (bbox[0][1], bbox[1][1], bbox[2][1])

        cfs = []
        for comp in range(3):
            data = B_field[:, comp].reshape(nx, ny, nz)
            data = np.ascontiguousarray(data.transpose(2, 1, 0))
            cfs.append(VoxelCoefficient(start, end, data, linear=True))

        self.SetSourceCoefficientFunction(CF(tuple(cfs)))

    def _total_flux_density(self, reaction_cf):
        """Total B, with the Kelvin material handled explicitly.

        The plain source coefficient is a physical-coordinate quantity, so
        evaluating it at a Kelvin computational point silently returns the
        field of a completely different location.  Either the caller supplied
        the pulled-back source, or that region reports NaN rather than a
        number a reader could mistake for the field.
        """
        from ngsolve import CoefficientFunction

        total = self._B_source_cf + reaction_cf
        if not self._kelvin_region:
            return total
        if self._kelvin_source_cf is not None:
            kelvin_total = self._kelvin_source_cf + reaction_cf
        else:
            kelvin_total = CoefficientFunction(
                (float("nan"), float("nan"), float("nan")))
        components = []
        for component in range(3):
            components.append(self.mesh.MaterialCF(
                {self._kelvin_region: kelvin_total[component]},
                default=total[component]))
        return CoefficientFunction(tuple(components))

    def SetSourceCoefficientFunction(self, B_source_cf, kelvin_source_cf=None):
        """Set source field B_s directly from an NGSolve CoefficientFunction.

        ``kelvin_source_cf`` is the SAME source pulled back into the Kelvin
        exterior, for example ``radia.KelvinRadiaFluxDensity``.  The reduced
        right-hand side is assembled on the iron alone, so the solve never
        needs it; the TOTAL field does.  Without it the reported total B inside
        a Kelvin material would be the plain source evaluated at compactified
        coordinates, which is wrong by orders of magnitude, so that region is
        filled with NaN instead of a plausible number.

        Parameters
        ----------
        B_source_cf : ngsolve.CoefficientFunction
            Vector CF of dimension 3 giving B_s in Tesla.
        """
        self._B_source_cf = B_source_cf
        self._kelvin_source_cf = kelvin_source_cf

    def SolveLinear(self, dirichlet='default',
                     eps=DEFAULT_GAUGE_EPSILON, solver='auto',
                     kelvin_eps=None, *, bonus_intorder=0,
                     ams_solve_context=nullcontext):
        """Solve the linear A_r formulation.

        For AMS, call this method outside TaskManager.
        Pass ``ams_solve_context=ngsolve.TaskManager`` to enter a
        caller-selected region for each Krylov solve. The default is serial.

        Finds A_r in HCurl satisfying:
            int(nu * curl(A_r) . curl(v)) = int((nu_0 - nu) * B_s . curl(v))

        Then: B = B_s + curl(A_r), H = nu * B.

        Parameters
        ----------
        dirichlet : str
            Boundary label for Dirichlet BC (A x n = 0).
        eps : float
            Dimensionless gauge regularization strength in physical regions.
        solver : str
            'auto' (AMS if available, else BDDC for large, direct for small),
            'ams' (l1-Jacobi AMS), 'bddc', 'bddc_ams', 'sparsecholesky',
            or 'direct'. Kelvin
            systems use direct below 200,001 DOFs and BDDC above that limit;
            their Periodic high-order space does not support the current AMS
            auxiliary-space construction.
        kelvin_eps : float, optional
            Dimensionless gauge regularization strength in the compactified
            Kelvin region. Defaults to ``eps``. This separate control is for
            convergence studies; weakening only one side can make BDDC local
            blocks singular.
        bonus_intorder : int
            Additional quadrature order for the stiffness and source load.
        """
        from ngsolve import (GridFunction, BilinearForm, LinearForm,
                             curl, InnerProduct, dx, Preconditioner,
                             TaskManager)
        from ngsolve.krylovspace import CGSolver

        if self._B_source_cf is None:
            raise RuntimeError("Set source field first (SetSourceFromRadia)")

        nu_cf = self._build_nu_cf()
        nu_0 = 1.0 / MU_0
        physical_eps, resolved_kelvin_eps = self._resolve_gauge_epsilons(
            eps, kelvin_eps)

        fes = self._make_hcurl_space(dirichlet)
        free_dof_mask = np.fromiter(
            fes.FreeDofs(), dtype=np.bool_, count=int(fes.ndof))

        solver = self._select_solver(fes.ndof, solver)

        A = fes.TrialFunction()
        v = fes.TestFunction()

        all_mats = list(dict.fromkeys(self.mesh.GetMaterials()))

        # Bilinear form: nu * curl(A) . curl(v) + eps*nu_0 * A . v.
        # BDDC inverts element-local blocks. Both the physical and Kelvin
        # regions therefore need a non-degenerate gauge term; strengthening
        # only the compactified exterior does not regularize physical blocks.
        physical_gauge_coeff = physical_eps * nu_0
        kelvin_gauge_coeff = (
            resolved_kelvin_eps * nu_0
            if resolved_kelvin_eps is not None else physical_gauge_coeff)
        a = BilinearForm(fes, symmetric=True)
        for mat in all_mats:
            a += nu_cf * InnerProduct(curl(A), curl(v)) * dx(
                mat, bonus_intorder=bonus_intorder)
            gauge_coeff = (kelvin_gauge_coeff
                           if mat == self._kelvin_region
                           else physical_gauge_coeff)
            a += gauge_coeff * InnerProduct(A, v) * dx(mat)

        pre_bddc = None
        if solver == 'bddc':
            pre_bddc = Preconditioner(a, 'bddc')
        elif solver == 'bddc_ams':
            pre_bddc, _ = BDDCWithAMSCoarse(a, fes, self.mesh)
        a.Assemble()

        # RHS: (nu_0 - nu) * B_s . curl(v)
        nu_contrast = nu_0 - nu_cf
        f = LinearForm(fes)
        for mat in self.iron_domains:
            f += nu_contrast * InnerProduct(self._B_source_cf, curl(v)) * dx(
                mat, bonus_intorder=bonus_intorder)
        f.Assemble()

        self._A_gf = GridFunction(fes, name='A_reduced')

        iterations = None
        if solver == 'ams':
            pre = self._setup_ams_preconditioner(
                a.mat, fes, physical_gauge_coeff)
            with ams_solve_context():
                inv = CGSolver(mat=a.mat, pre=pre, maxiter=2000,
                               tol=1e-10, printrates=False)
                self._A_gf.vec.data = inv * f.vec
            iterations = getattr(inv, 'iterations', None)
        elif solver in ('bddc', 'bddc_ams'):
            if solver == 'bddc_ams':
                CheckBDDCAMSApplication(pre_bddc.mat, f.vec, free_dof_mask)
            inv = CGSolver(mat=a.mat, pre=pre_bddc.mat, maxiter=2000,
                           tol=1e-12 if solver == 'bddc_ams' else 1e-10, printrates=False)
            self._A_gf.vec.data = inv * f.vec
            iterations = getattr(inv, 'iterations', None)
        else:
            self._A_gf.vec.data = (
                a.mat.Inverse(fes.FreeDofs(), inverse=DirectInverseType(solver))
                * f.vec)

        solution_values = np.asarray(self._A_gf.vec.FV().NumPy())
        linear_residual = f.vec.CreateVector()
        linear_residual.data = f.vec - a.mat * self._A_gf.vec
        relative_residual = _relative_residual_on_free_dofs(
            linear_residual.FV().NumPy(), f.vec.FV().NumPy(), free_dof_mask)
        if not np.all(np.isfinite(solution_values)):
            raise RuntimeError(
                "reduced-A linear solve produced a non-finite solution or "
                "residual; increase eps in both physical and Kelvin regions"
            )
        _check_linear_residual(relative_residual, "reduced-A linear solve")
        self._last_linear_stats = {
            'solver': solver,
            'direct_inverse': (DirectInverseType(solver)
                               if solver not in ('ams', 'bddc', 'bddc_ams') else None),
            'ndof': int(fes.ndof),
            'iterations': (int(iterations) if iterations is not None else None),
            'physical_gauge_epsilon': physical_eps,
            'kelvin_gauge_epsilon': resolved_kelvin_eps,
            'relative_residual': relative_residual,
            'linear_relative_residual': relative_residual,
            'relative_residual_limit': LINEAR_RELATIVE_RESIDUAL_LIMIT,
        }

        self._B_cf = self._total_flux_density(curl(self._A_gf))
        self._H_cf = nu_cf * self._B_cf

        return self._A_gf

    # ------------------------------------------------------------------
    # Newton nonlinear solver (coenergy)
    # ------------------------------------------------------------------

    def SolveNonlinearNewton(self, bh_data, tol=1e-4, maxiter=50,
                               dirichlet='default', verbose=True,
                               solver='auto', eps=DEFAULT_GAUGE_EPSILON,
                               *, bonus_intorder=0, task_manager=nullcontext):
        """Newton iteration with SymbolicEnergy for nonlinear B-H curve.

        The caller selects the TaskManager. For AMS, pass
        ``task_manager=ngsolve.TaskManager`` and call from outside TaskManager
        so setup and update can run between parallel regions. Without AMS,
        an enclosing TaskManager is also supported.

        Uses magnetic coenergy w*(B) = integral_0^B H(B') dB' and NGSolve
        automatic differentiation for the Jacobian. Energy-based line
        search guarantees monotone convergence. With Kelvin configured, the
        exterior energy uses the metric-weighted reaction curl alone. A
        pulled-back source is needed only for the exterior total field.
        The iron source is sampled once on the energy quadrature points.
        A rule that the NGSolve sampling space cannot match raises ValueError.

        Parameters
        ----------
        bh_data : list of [H, B] pairs
            Tabulated B-H curve. H in A/m, B in Tesla.
        tol : float
            Convergence tolerance (energy residual).
        maxiter : int
            Maximum Newton iterations.
        dirichlet : str
            Boundary label for Dirichlet BC.
        verbose : bool
            Print iteration progress.
        solver : str
            'auto', 'ams', 'bddc', 'bddc_ams', 'sparsecholesky', or 'direct'.
        eps : float
            Dimensionless gauge regularization strength.
        bonus_intorder : int
            Additional quadrature order for the source field B_s, with the
            same meaning as in ``solve_linear``: in the linear B-H range both
            paths then give the same field. B_s is usually not polynomial,
            and in iron its quadrature error is balanced by nu * curl(A_r)
            with a small nu, so per-element iron B is sensitive to it in
            proportion to mu_r while the iron mean is not. Raise it when
            per-element iron B matters and B_s varies within an element.

        In ``_last_nonlinear_stats``, ``iterations`` counts Newton loop checks.
        A converged solve reports the number of Newton steps plus one for
        the final convergence check.
        """
        bonus_intorder = int(bonus_intorder)
        if bonus_intorder < 0:
            raise ValueError(f"bonus_intorder must be >= 0, got {bonus_intorder}")
        from ngsolve import (GridFunction, BilinearForm,
                             SymbolicEnergy, InnerProduct, curl,
                             sqrt, Preconditioner, GetNumThreads)
        from ngsolve import SymbolicBFI
        from ngsolve.krylovspace import CGSolver
        from ._isotropic_newton import radial_hessian_form

        fes = self._make_hcurl_space(dirichlet)
        solver = self._select_solver(fes.ndof, solver)
        if solver == 'ams':
            _require_inactive_ams_task_manager()

        from radia.ams import TaskManagerActive

        with task_manager():
            active = TaskManagerActive()
            task_threads = GetNumThreads() if active else 1
            if verbose:
                print(f"  TaskManager active={active}, FE threads={task_threads}, "
                      f"configured threads={GetNumThreads()}")

        if self._B_source_cf is None:
            raise RuntimeError("Set source field first")

        # Build H(B) BSpline and coenergy w*(B) = integral_0^B H(B') dB'
        # Same pattern as ScalarPotentialSolver but with inverted curve.
        bh = np.array(bh_data)
        H_tab, B_tab = bh[:, 0], bh[:, 1]

        # Sort by B (invert the B-H curve)
        sort_idx = np.argsort(B_tab)
        B_sorted = B_tab[sort_idx].tolist()
        H_sorted = H_tab[sort_idx].tolist()

        # Remove duplicate B values
        B_unique, H_unique = [B_sorted[0]], [H_sorted[0]]
        for i in range(1, len(B_sorted)):
            if B_sorted[i] > B_unique[-1]:
                B_unique.append(B_sorted[i])
                H_unique.append(H_sorted[i])

        # The spline is compactly supported; keep vacuum coercivity beyond
        # its last knot during Newton trial steps and post-processing.
        h_of_b, w_star, _ = _coercive_bh_law(B_unique, H_unique)

        if verbose:
            print(f"  HCurl DOFs: {fes.ndof}")

        A, V = fes.TnT()
        sol = GridFunction(fes, name='A_newton')
        sol.vec[:] = 0

        reaction = curl(A)
        test_reaction = curl(V)

        # Physical materials
        all_mats = list(set(self.mesh.GetMaterials()))
        phys_mats = [m for m in all_mats if m != self._kelvin_region]
        iron_mats = [m for m in phys_mats if m in self._mu_r_dict]
        air_mats = [m for m in phys_mats if m not in self._mu_r_dict]

        # Energy functional (symmetric for Newton)
        a = BilinearForm(fes, symmetric=True)

        nu_0 = 1.0 / MU_0
        tangent = BilinearForm(fes, symmetric=True)
        curl_product = InnerProduct(reaction, test_reaction)
        reaction_squared = InnerProduct(reaction, reaction)
        # The vacuum source cross term cancels the source work in air.
        # The compactified exterior therefore needs only the reaction energy.
        for mat in air_mats:
            a += _match_linear_form_quadrature(SymbolicEnergy(
                nu_0 / 2 * reaction_squared,
                definedon=self.mesh.Materials(mat),
                bonus_intorder=bonus_intorder), fes, bonus_intorder)
            tangent += _match_linear_form_quadrature(SymbolicBFI(
                nu_0 * curl_product, definedon=self.mesh.Materials(mat),
                bonus_intorder=bonus_intorder), fes, bonus_intorder)
        if self._kelvin_region:
            # Use the curl-curl quadrature of the linear exterior form.
            a += SymbolicEnergy(
                self._build_nu_cf() / 2 * reaction_squared,
                definedon=self.mesh.Materials(self._kelvin_region),
                bonus_intorder=bonus_intorder)

            tangent += SymbolicBFI(
                self._build_nu_cf() * curl_product,
                definedon=self.mesh.Materials(self._kelvin_region),
                bonus_intorder=bonus_intorder)

        # In iron the source work makes the residual curl(H - H_s).
        with task_manager():
            if iron_mats:
                source, rules, _ = _newton_source_at_quadrature(
                    self._B_source_cf, fes, iron_mats, bonus_intorder)
                total = source + reaction
                magnitude = sqrt(InnerProduct(total, total) + 1e-12)
                constitutive = radial_hessian_form(
                    w_star, source + curl(sol), reaction, test_reaction, 1e-12)
                for mat in iron_mats:
                    region = self.mesh.Materials(mat)
                    # SIMD assembly with cached point values can crash on
                    # pyramid quadrature.
                    integrator = SymbolicBFI(
                        constitutive, definedon=region, bonus_intorder=bonus_intorder,
                        simd_evaluate=False)
                    energy = SymbolicEnergy(
                        w_star(magnitude) - nu_0 * InnerProduct(source, reaction),
                        definedon=self.mesh.Materials(mat),
                        bonus_intorder=bonus_intorder)
                    for element_type, rule in rules.items():
                        energy.SetIntegrationRule(element_type, rule)
                        integrator.SetIntegrationRule(element_type, rule)
                    a += energy
                    tangent += integrator

        # Gauge regularization: eps * |A|^2 / 2
        eps, _ = self._resolve_gauge_epsilons(eps, None)
        gauge_coeff = eps * nu_0
        a += SymbolicEnergy(
            gauge_coeff / 2.0 * InnerProduct(A, A))

        tangent += SymbolicBFI(gauge_coeff * InnerProduct(A, V))

        # Newton iteration with energy line search

        au = sol.vec.CreateVector()
        r = sol.vec.CreateVector()
        w = sol.vec.CreateVector()
        sol_new = sol.vec.CreateVector()

        pre_bddc = None
        with task_manager():
            if solver == 'bddc':
                pre_bddc = Preconditioner(tangent, type='bddc',
                                          inverse='sparsecholesky')
            elif solver == 'bddc_ams':
                pre_bddc, _ = BDDCWithAMSCoarse(tangent, fes, self.mesh)

        converged = False
        ams = None
        full_build_iterations = None
        history = []
        free_dof_mask = np.array(fes.FreeDofs(), dtype=bool)
        for it in range(maxiter):
            with task_manager():
                E0 = a.Energy(sol.vec)

                tangent.Assemble()
                a.Apply(sol.vec, au)
                r.data = -au
            row = {}

            if solver == 'ams':
                ams, full_build_iterations, row = self._solve_nonlinear_ams_step(
                    tangent.mat, fes, gauge_coeff, ams, full_build_iterations, history,
                    r, w, 1e-10, task_manager)
            else:
                with task_manager():
                    if solver in ('bddc', 'bddc_ams'):
                        if solver == 'bddc_ams':
                            CheckBDDCAMSApplication(pre_bddc.mat, r, free_dof_mask)
                        inv = CGSolver(mat=tangent.mat, pre=pre_bddc.mat,
                                       maxiter=2000, tol=1e-12 if solver == 'bddc_ams' else 1e-10,
                                       printrates=False)
                        w.data = inv * r
                    else:
                        inv = tangent.mat.Inverse(fes.FreeDofs(),
                                            inverse=DirectInverseType(solver))
                        w.data = inv * r

            err = InnerProduct(w, r)
            row.update(
                iteration=it + 1,
                linear_relative_residual=_linear_relative_residual(
                    tangent.mat, r, w, free_dof_mask, f"vector-potential Newton step {it + 1}"),
                newton_decrement=float(err),
            )
            history.append(row)
            if verbose:
                print(f"   Newton {it}: err = {err:.2e}, "
                      f"E = {E0:.6e}")

            if abs(err) < tol:
                converged = True
                if verbose:
                    print(f"   Converged at Newton iteration {it}")
                break

            with task_manager():
                # Energy line search
                sol_new.data = sol.vec + w
                E = a.Energy(sol_new)
                tau = 1.0
                while E > E0 and tau > 1e-10:
                    tau *= 0.5
                    sol_new.data = sol.vec + tau * w
                    E = a.Energy(sol_new)
                    if verbose and tau < 0.5:
                        print(f"     line search: tau = {tau:.2e}, "
                              f"E = {E:.6e}")

                sol.vec.data = sol_new

        if not converged and verbose:
            print(f"   WARNING: Not converged after {maxiter} iterations")

        # Store results
        self._A_gf = sol
        B_cf = self._total_flux_density(curl(sol))
        self._B_cf = B_cf

        # H from inverted B-H: H = nu_eff * B where nu_eff = H(|B|) / |B|
        B_mag_post = sqrt(InnerProduct(B_cf, B_cf) + 1e-30)
        nu_eff = h_of_b(B_mag_post) / B_mag_post
        iron_indicator = self._build_domain_indicator()
        nu_total = iron_indicator * nu_eff + (1 - iron_indicator) * (1.0 / MU_0)
        if self._kelvin_region:
            nu_total = self.mesh.MaterialCF(
                {self._kelvin_region: self._build_nu_cf()}, default=nu_total)
        self._H_cf = nu_total * B_cf

        self._last_nonlinear_stats = {
            'solver': solver, 'converged': converged, 'iterations': len(history),
            'tolerance': float(tol), 'history': history,
            'task_manager_active': active, 'task_threads': task_threads,
        }
        return sol

    def _solve_nonlinear_newton_p1(self, bh_data, *, dirichlet='default', current_cf=None,
                                  current_materials=None, observation_points=None,
                                  **options):
        """First-order Newton for the B-H law (lowest-order Nedelec, fast path).

        Wraps :func:`radia.p1_newton.SolveP1Newton` for this solver's mesh
        and iron domains: reduced A with the source set by ``set_source_*``
        (``B = B_s + curl A``), or total A when ``current_cf`` (A/m^2 on
        ``current_materials``, e.g. from
        :func:`radia.meshed_current.SolveClosedCoilCurrentPhi`) is given.
        The element flux is constant per element and the reluctivity the
        exact inverse of the shared PCHIP law; see the module for the Jacobian,
        the linear solvers (``linear_solver='ams'`` beta-zero by default,
        ``'direct'``) and the stopping rule (``newton_tolerance``,
        optional ``field_tolerance``). Further keywords go to that function.

        Requires ``order=1`` and no Kelvin region, and must be called
        **outside** ``ngsolve.TaskManager``: the native AMS setup refuses to run
        inside one, so this path owns its parallel regions. Raises when it
        does not converge. Stores A, B, H and the statistics like the other
        solve methods and returns the A GridFunction.
        """
        from radia.p1_newton import SolveP1Newton

        if int(self.order) != 1:
            raise ValueError("_solve_nonlinear_newton_p1 needs VectorPotentialSolver(order=1)")
        if self._kelvin_region:
            raise NotImplementedError("_solve_nonlinear_newton_p1 supports finite domains only")
        if current_cf is None and self._B_source_cf is None:
            raise RuntimeError("Set a source field first, or pass current_cf for total A")
        if current_cf is not None and self._B_source_cf is not None:
            raise ValueError("pass current_cf only without a reduced source field")
        result = SolveP1Newton(
            self.mesh, bh_data, iron=tuple(self.iron_domains),
            source_cf=self._B_source_cf if current_cf is None else None,
            current_cf=current_cf, current_materials=current_materials,
            dirichlet='.*' if dirichlet == 'default' else dirichlet,
            observation_points=observation_points, **options)
        self._A_gf = result["A"]
        self._B_cf = result["B_cf"]
        self._H_cf = result["H_cf"]
        self._last_nonlinear_stats = result["stats"]
        self._last_p1_newton = result
        return result["A"]

    # ------------------------------------------------------------------
    # Picard nonlinear solver
    # ------------------------------------------------------------------

    @property
    def PicardDiagnostics(self):
        """Diagnostics of the latest completed or convergence-failed Picard solve."""
        return self._picard_diagnostics

    def SolveNonlinear(self, bh_data, tol=1e-4, maxiter=50, relax=0.3,
                        dirichlet='default', verbose=True, solver='auto',
                        eps=DEFAULT_GAUGE_EPSILON, kelvin_eps=None, *,
                        anderson_depth=0, anderson_transform="log",
                        nu_initial=None, observation_points=None,
                        ams_solve_context=nullcontext):
        """Picard iteration for nonlinear A_r formulation.

        For AMS, call this method outside TaskManager.
        Pass ``ams_solve_context=ngsolve.TaskManager`` to enter a
        caller-selected region for each Krylov solve. The default is serial.

        Each iteration: solve linear -> evaluate |B| -> update nu -> repeat.

        Weak form per iteration:
            (nu_k * curl A_{k+1}, curl v) = ((1/mu_0 - nu_k) * B_s, curl v)

        Parameters
        ----------
        bh_data : list of [H, B] pairs
            Tabulated B-H curve. H in A/m, B in Tesla.
        tol : float
            Convergence tolerance (max |dB|/B_sat).
        maxiter : int
            Maximum Picard iterations.
        relax : float
            Under-relaxation for nu update (0.3 = 30% damping).
        dirichlet : str
            Boundary label for Dirichlet BC.
        verbose : bool
            Print iteration progress.
        solver : str
            'auto', 'ams', 'bddc', 'bddc_ams', 'sparsecholesky', or 'direct'.
        eps : float
            Dimensionless gauge regularization strength in physical regions.
        kelvin_eps : float, optional
            Dimensionless gauge regularization strength in the compactified
            Kelvin region. Defaults to ``eps``.
        anderson_depth : int
            Memory depth of the constrained Anderson mixing of the per-element
            reluctivity (:mod:`radia.picard_acceleration`); 0 is the plain damped
            update above.  The mixed iterate is projected onto an envelope that
            includes evaluated B-H targets, extrapolated in ``anderson_transform`` space
            (``"log"`` by default), and reverted when it worsens the residual.
        nu_initial : array, optional
            Per-element reluctivity warm start in mesh element order of the iron
            elements (``_last_nonlinear_stats["element_numbers"]`` of an earlier
            solve); default is the initial reluctivity of the curve everywhere.
        observation_points : array (N, 3), optional
            Points at which the iteration-to-iteration change of B is recorded in
            ``_last_nonlinear_stats["history"]``, so the stopping criterion can be
            judged where the result is consumed.

        Access convergence diagnostics through ``PicardDiagnostics``.
        Iterations counts attempted Picard passes. NonlinearUpdateNorm is the
        latest completed field change normalized by saturation flux density,
        or None before the first comparison. LinearRelativeResidual is the
        last checked free-DOF linear residual, or None before a linear step.
        PicardConvergenceError carries Diagnostics on iteration exhaustion or
        rejection by the linear residual gate.
        """
        self._picard_diagnostics = None
        from ngsolve import (HCurl, L2, GridFunction, BilinearForm, LinearForm,
                             curl, InnerProduct, dx, VOL, Preconditioner,
                             TaskManager)
        if self._B_source_cf is None:
            raise RuntimeError("Set source field first")

        from radia.picard_acceleration import (
            ConstrainedAndersonAccelerator, EstimateContractionRate)

        nu_of_b, B_sat = _build_nu_of_b_interpolator(bh_data)
        nu_iron_init = nu_of_b(0.0)
        nu_air = 1.0 / MU_0
        if int(anderson_depth) < 0:
            raise ValueError("anderson_depth must be non-negative")

        # FE space
        fes = self._make_hcurl_space(dirichlet)
        free_dof_mask = np.fromiter(
            fes.FreeDofs(), dtype=np.bool_, count=int(fes.ndof))

        if verbose:
            print(f"  HCurl DOFs: {fes.ndof}")

        A_trial = fes.TrialFunction()
        v = fes.TestFunction()

        # Per-element nu (L2, order=0)
        fes_nu = L2(self.mesh, order=0)
        nu_gf = GridFunction(fes_nu)

        # Initialize nu on physical materials. The Kelvin metric remains a
        # continuous CoefficientFunction and is assembled separately.
        iron_elements = []
        for el in self.mesh.Elements(VOL):
            mat = str(el.mat) if hasattr(el, 'mat') else str(
                self.mesh.GetMaterials()[el.nr])
            if mat in self._mu_r_dict:
                nu_gf.vec[el.nr] = nu_iron_init
                iron_elements.append((int(el.nr), self._element_centroid(el)))
            elif mat != self._kelvin_region:
                nu_gf.vec[el.nr] = nu_air
        element_numbers = [nr for nr, _ in iron_elements]
        nu_current = np.full(len(iron_elements), float(nu_iron_init))
        if nu_initial is not None:
            warm = np.asarray(nu_initial, dtype=float)
            if warm.shape != (len(iron_elements),):
                raise ValueError(
                    "nu_initial must hold one reluctivity per iron element "
                    f"({len(iron_elements)}); got shape {warm.shape}")
            if not np.all(np.isfinite(warm)) or np.any(warm <= 0.0):
                raise ValueError("nu_initial must be finite and positive")
            nu_current = warm.astype(float, copy=True)
            for (nr, _), value in zip(iron_elements, nu_current):
                nu_gf.vec[nr] = float(value)
        # Initial permeability is not necessarily the maximum permeability.
        # Expand this envelope with evaluated constitutive targets below.
        accelerator = ConstrainedAndersonAccelerator(
            depth=int(anderson_depth), relaxation=float(relax),
            lower=min(nu_air, float(np.min(nu_current, initial=nu_iron_init))),
            upper=float(np.max(nu_current, initial=nu_air)),
            transform=str(anderson_transform))
        observation = None
        if observation_points is not None:
            observation = np.asarray(observation_points, dtype=float).reshape(-1, 3)
            for point in observation:
                if not self.mesh(*map(float, point)):
                    raise ValueError(
                        f"observation point lies outside the mesh: {point.tolist()}")
        history = []
        observed_previous = None
        observed_field = None

        all_mats = list(dict.fromkeys(self.mesh.GetMaterials()))
        phys_mats = [m for m in all_mats if m != self._kelvin_region]
        kelvin_nu = None
        if self._kelvin_region:
            from radia.kelvin_source import KelvinReluctivityFactor
            kelvin_nu = nu_air * KelvinReluctivityFactor(
                center=self._kelvin_center, radius=self._kelvin_radius, coefficient=True,
            )

        A_gf = GridFunction(fes, name='A_picard')
        A_gf.vec[:] = 0

        B_old_arr = None
        converged = False
        final_relative_change = None
        maximum_linear_relative_residual = 0.0
        linear_relative_residual = None
        iterations = 0
        physical_eps, resolved_kelvin_eps = self._resolve_gauge_epsilons(
            eps, kelvin_eps)
        physical_gauge_coeff = physical_eps * nu_air
        kelvin_gauge_coeff = (
            resolved_kelvin_eps * nu_air
            if resolved_kelvin_eps is not None else physical_gauge_coeff)
        solver = self._select_solver(fes.ndof, solver)

        if verbose:
            solver_names = {'ams': 'AMS+CG', 'bddc': 'BDDC+CG', 'bddc_ams': 'BDDC+AMS+CG',
                            'direct': 'SparseCholesky', 'sparsecholesky': 'SparseCholesky'}
            print(f"  Picard iteration (solver: {solver_names.get(solver, solver)}):")

        ams = None
        full_build_iterations = None
        for it in range(maxiter):
            iterations = it + 1
            # Assemble: nu * curl(A) . curl(v) + eps * A . v
            a = BilinearForm(fes, symmetric=True)
            for mat in phys_mats:
                a += nu_gf * InnerProduct(curl(A_trial), curl(v)) * dx(mat)
                a += physical_gauge_coeff * InnerProduct(
                    A_trial, v) * dx(mat)
            if kelvin_nu is not None:
                a += kelvin_nu * InnerProduct(curl(A_trial), curl(v)) * dx(
                    self._kelvin_region)
                a += kelvin_gauge_coeff * InnerProduct(A_trial, v) * dx(
                    self._kelvin_region)

            # RHS: (1/mu_0 - nu) * B_s . curl(v)
            nu_contrast = 1.0 / MU_0 - nu_gf
            f = LinearForm(fes)
            for mat in self.iron_domains:
                f += nu_contrast * InnerProduct(
                    self._B_source_cf, curl(v)) * dx(mat)

            if solver == 'bddc':
                pre_bddc = Preconditioner(a, 'bddc')
            elif solver == 'bddc_ams':
                pre_bddc, _ = BDDCWithAMSCoarse(a, fes, self.mesh)

            a.Assemble()
            f.Assemble()

            if solver == 'ams':
                ams, full_build_iterations, ams_row = self._solve_nonlinear_ams_step(
                    a.mat, fes, physical_gauge_coeff, ams, full_build_iterations,
                    history, f.vec, A_gf.vec, 1e-8, ams_solve_context)
            elif solver in ('bddc', 'bddc_ams'):
                from ngsolve.krylovspace import CGSolver
                if solver == 'bddc_ams':
                    CheckBDDCAMSApplication(pre_bddc.mat, f.vec, free_dof_mask)
                inv = CGSolver(a.mat, pre_bddc.mat, maxiter=2000,
                               tol=1e-12 if solver == 'bddc_ams' else 1e-8, printrates=False)
                A_gf.vec.data = inv * f.vec
            else:
                A_gf.vec.data = a.mat.Inverse(
                    fes.FreeDofs(), inverse=DirectInverseType(solver)) * f.vec

            try:
                linear_relative_residual = _linear_relative_residual(
                    a.mat, f.vec, A_gf.vec, free_dof_mask, f"reduced-A Picard step {iterations}")
            except _LinearResidualError as error:
                diagnostics = PicardDiagnostics(
                    False, iterations, final_relative_change, float(tol), error.relative)
                self._picard_diagnostics = diagnostics
                raise PicardConvergenceError(str(error), diagnostics) from error
            maximum_linear_relative_residual = max(
                maximum_linear_relative_residual, linear_relative_residual
            )

            # B_total = B_s + curl(A_r)
            B_total_cf = self._B_source_cf + curl(A_gf)

            # Update nu in iron from |B| at the element centroids.  A centroid
            # that no element contains is a broken mesh, not a zero field.
            B_new_arr = np.empty(len(iron_elements))
            nu_target = np.empty(len(iron_elements))
            for index, (nr, (cx, cy, cz)) in enumerate(iron_elements):
                mip = self.mesh(cx, cy, cz)
                if not mip:
                    raise RuntimeError(
                        f"iron element {nr} centroid ({cx}, {cy}, {cz}) lies "
                        "outside the mesh")
                B_val = B_total_cf(mip)
                B_mag = float(np.sqrt(
                    B_val[0]**2 + B_val[1]**2 + B_val[2]**2))
                B_new_arr[index] = B_mag
                nu_target[index] = nu_of_b(B_mag) if B_mag > 1e-10 else nu_iron_init
            if not np.all(np.isfinite(nu_target)) or np.any(nu_target <= 0.0):
                raise RuntimeError("B-H law produced a non-positive or non-finite reluctivity")
            if nu_target.size:
                accelerator.lower = min(accelerator.lower, float(np.min(nu_target)))
                accelerator.upper = max(accelerator.upper, float(np.max(nu_target)))
            entry = {"iteration": it + 1,
                     "linear_relative_residual": linear_relative_residual}
            if solver == 'ams':
                entry.update(ams_row)
            if observation is not None:
                observed_field = np.asarray(
                    [[float(value) for value in B_total_cf(self.mesh(*point))]
                     for point in observation], dtype=float)
                if observed_previous is not None:
                    scale = max(float(np.max(np.linalg.norm(observed_field, axis=1))),
                                1.0e-30)
                    entry["observation_relative_change"] = float(
                        np.max(np.linalg.norm(observed_field - observed_previous, axis=1))
                        / scale)
                observed_previous = observed_field

            # Damped Picard (depth 0) or constrained Anderson mixing of nu.
            nu_current = np.asarray(accelerator.Step(nu_current, nu_target), dtype=float)
            for (nr, _), value in zip(iron_elements, nu_current):
                nu_gf.vec[nr] = float(value)
            entry["nu_min"] = float(np.min(nu_current)) if nu_current.size else None
            entry["nu_max"] = float(np.max(nu_current)) if nu_current.size else None

            # Convergence check
            if B_old_arr is not None and len(B_old_arr) == len(B_new_arr):
                max_change = np.max(np.abs(B_new_arr - B_old_arr)) / B_sat
                final_relative_change = float(max_change)
                entry["relative_B_change"] = final_relative_change
                history.append(entry)
                if verbose:
                    mip_0 = self.mesh(0, 0, 0)
                    Bz_now = B_total_cf(mip_0)[2]
                    print(f"   iter {it}: max |dB|/B_sat = {max_change:.2e}, "
                          f"Bz = {Bz_now * 1e3:.1f} mT")
                if max_change < tol:
                    converged = True
                    if verbose:
                        print(f"   Converged at iteration {it}")
                    break
            else:
                history.append(entry)
                if verbose:
                    mip_0 = self.mesh(0, 0, 0)
                    Bz_now = B_total_cf(mip_0)[2]
                    print(f"   iter {it}: initial, "
                          f"Bz = {Bz_now * 1e3:.1f} mT")

            B_old_arr = B_new_arr.copy()

        self._last_nonlinear_stats = {
            'maximum_iterations': int(maxiter),
            'maximum_linear_relative_residual': maximum_linear_relative_residual,
            'direct_inverse': (DirectInverseType(solver)
                               if solver in ('direct', 'sparsecholesky') else None),
            'solver': solver,
            'physical_gauge_epsilon': physical_eps,
            'kelvin_gauge_epsilon': resolved_kelvin_eps,
            'relaxation': float(relax),
            'anderson_depth': int(anderson_depth),
            'warm_start': nu_initial is not None,
            'history': history,
            'contraction_rate_estimate': EstimateContractionRate(
                [row['relative_B_change'] for row in history
                 if 'relative_B_change' in row]),
            'nu_elements': nu_current.tolist(),
            'element_numbers': element_numbers,
            'anderson': accelerator.GetStatistics(),
        }
        if observed_field is not None:
            self._last_nonlinear_stats['observation_points_m'] = observation.tolist()
            self._last_nonlinear_stats['observation_field_T'] = observed_field.tolist()
        diagnostics = PicardDiagnostics(
            converged, iterations, final_relative_change, float(tol), linear_relative_residual)
        self._picard_diagnostics = diagnostics
        if not converged:
            raise PicardConvergenceError(
                f"Reduced-A Picard solve did not converge after {iterations} iterations",
                diagnostics)

        # Store results
        self._A_gf = A_gf
        B_cf = self._B_source_cf + curl(A_gf)
        self._B_cf = B_cf
        if kelvin_nu is None:
            self._H_cf = nu_gf * B_cf
        else:
            self._H_cf = self.mesh.MaterialCF(
                {self._kelvin_region: kelvin_nu}, default=nu_gf) * B_cf

        return A_gf

    # ------------------------------------------------------------------
    # Hysteresis solver (Hantila polarization method for A_r)
    # ------------------------------------------------------------------

    def SolveHysteresis(self, mat_factory, tol=1e-4, maxiter=50, alpha=500.0,
                         dirichlet='default', verbose=True, solver='auto',
                         relax=0.0, *, ams_solve_context=nullcontext):
        """Hantila polarization iteration for A_r with energy hysteresis.

        For AMS, call this method outside TaskManager.
        Pass ``ams_solve_context=ngsolve.TaskManager`` to enter a
        caller-selected region for each Krylov solve. The default is serial.

        Uses the Hantila (1975) polarization method adapted for the
        vector potential formulation. The LHS is assembled once (constant
        reluctivity nu_alpha in iron, nu_0 in air). The RHS is updated
        each iteration from the polarization residual R = M - alpha*H.

        H is derived from B without needing Inverse(B->H):
            H = (B/mu_0 - R_prev) / (1 + alpha)

        Parameters
        ----------
        mat_factory : callable
            Factory: mat_factory() -> int (Radia material handle).
        tol : float
            Convergence tolerance (max |dB| / B_sat).
        maxiter : int
            Maximum Picard iterations.
        alpha : float
            Polarization parameter (>= max susceptibility). Default 500.
        dirichlet : str
            Boundary label for Dirichlet BC (A x n = 0).
        verbose : bool
            Print iteration progress.
        solver : str
            'auto', 'ams', 'bddc', 'bddc_ams', 'sparsecholesky', or 'direct'.
        relax : float
            Under-relaxation for R update (0.0 = full step, 0.5 = half).
        """
        import radia
        from ngsolve import (HCurl, VectorL2, GridFunction, BilinearForm,
                             LinearForm, curl, InnerProduct, dx, VOL,
                             Preconditioner, TaskManager, CF)

        if self._B_source_cf is None:
            raise RuntimeError("Set source field first")

        nu_0 = 1.0 / MU_0
        nu_alpha = 1.0 / (MU_0 * (1 + alpha))

        # Per-element material handles (persistent across time steps)
        n_iron = 0
        for el in self.mesh.Elements(VOL):
            if str(el.mat) in self._mu_r_dict:
                n_iron += 1

        if not hasattr(self, '_hys_handles') or self._hys_handles is None:
            self._hys_handles = [mat_factory() for _ in range(n_iron)]
            if verbose:
                print(f"   Created {n_iron} per-element material handles")

        handles = self._hys_handles

        # FE space: HCurl with nograds gauge
        if dirichlet == 'default':
            fes = HCurl(self.mesh, order=self.order, dirichlet='.*',
                        nograds=True)
        else:
            fes = HCurl(self.mesh, order=self.order, dirichlet=dirichlet,
                        nograds=True)

        if verbose:
            print(f"   HCurl DOFs: {fes.ndof}")

        A_trial = fes.TrialFunction()
        v = fes.TestFunction()

        # Polarization residual R = M - alpha*H (VectorL2 order=0)
        fes_vec = VectorL2(self.mesh, order=0)
        R_gf = GridFunction(fes_vec, name='R_polar')
        R_gf.vec[:] = 0

        # Material classification
        all_mats = list(set(self.mesh.GetMaterials()))
        phys_mats = [m for m in all_mats if m != self._kelvin_region]
        iron_mats = [m for m in phys_mats if m in self._mu_r_dict]
        air_mats = [m for m in phys_mats if m not in self._mu_r_dict]

        # Iron element indices and centroids
        iron_els = []
        for el in self.mesh.Elements(VOL):
            if str(el.mat) in self._mu_r_dict:
                iron_els.append((el.nr, self._element_centroid(el)))

        # Bilinear form: CONSTANT LHS (assembled once)
        eps = 1e-10
        # The fixed scalar-reluctivity curl-curl and mass terms are symmetric.
        a = BilinearForm(fes, symmetric=solver == 'bddc_ams')
        for mat in iron_mats:
            a += nu_alpha * InnerProduct(curl(A_trial), curl(v)) * dx(mat)
        for mat in air_mats:
            a += nu_0 * InnerProduct(curl(A_trial), curl(v)) * dx(mat)
        a += eps * InnerProduct(A_trial, v) * dx  # gauge

        solver_type = self._select_solver(fes.ndof, solver)
        pre_bddc = None
        if solver_type == 'bddc':
            pre_bddc = Preconditioner(a, 'bddc')
        elif solver_type == 'bddc_ams':
            # The fixed hysteresis gauge can be smaller than roundoff in
            # the wirebasket curl-curl block. Stabilize only the AMS
            # surrogate; the assembled operator and residual stay exact.
            pre_bddc, _ = BDDCWithAMSCoarse(
                a, fes, self.mesh, coarse_shift=DEFAULT_GAUGE_EPSILON)
        a.Assemble()

        nel = len(list(self.mesh.Elements(VOL)))

        # Save material states before iteration
        saved_states = [h.SaveState() for h in handles]

        A_gf = GridFunction(fes, name='A_hysteresis')
        A_gf.vec[:] = 0
        B_old = np.zeros(len(iron_els))

        converged = False
        history = []
        free_dof_mask = np.array(fes.FreeDofs(), dtype=bool)
        for iteration in range(maxiter):
            # RHS: contrast + polarization residual
            f = LinearForm(fes)
            for mat in iron_mats:
                f += (nu_0 - nu_alpha) * InnerProduct(
                    self._B_source_cf, curl(v)) * dx(mat)
                f += (1.0 / (1 + alpha)) * InnerProduct(
                    R_gf, curl(v)) * dx(mat)
            f.Assemble()

            # Solve (LHS pre-assembled).
            if solver_type == 'ams':
                from ngsolve.krylovspace import CGSolver
                pre = self._setup_ams_preconditioner(a.mat, fes, eps)
                with ams_solve_context():
                    inv = CGSolver(a.mat, pre, maxiter=2000, tol=1e-10,
                                   printrates=False)
                    A_gf.vec.data = inv * f.vec
            elif solver_type in ('bddc', 'bddc_ams'):
                from ngsolve.krylovspace import CGSolver
                if solver_type == 'bddc_ams':
                    CheckBDDCAMSApplication(pre_bddc.mat, f.vec, free_dof_mask)
                inv = CGSolver(a.mat, pre_bddc.mat, maxiter=2000,
                               tol=1e-12 if solver_type == 'bddc_ams' else 1e-10, printrates=False)
                A_gf.vec.data = inv * f.vec
            else:
                A_gf.vec.data = a.mat.Inverse(
                    fes.FreeDofs(), inverse=DirectInverseType(solver_type)) * f.vec
            history.append({
                "iteration": iteration + 1,
                "linear_relative_residual": _linear_relative_residual(
                    a.mat, f.vec, A_gf.vec, free_dof_mask,
                    f"hysteresis Picard step {iteration + 1}"),
            })

            # B = B_s + curl(A_r) at centroids
            B_total_cf = self._B_source_cf + curl(A_gf)

            # Restore states before Forward(H)
            for h, s in zip(handles, saved_states):
                h.RestoreState(s)

            # Derive H from B, Forward(H) -> M, update R
            B_new = np.zeros(len(iron_els))
            for idx, (el_nr, centroid) in enumerate(iron_els):
                try:
                    mip = self.mesh(*centroid)
                    B_val = [float(B_total_cf(mip)[i]) for i in range(3)]
                except Exception:
                    B_val = [0.0, 0.0, 0.0]

                # H = (B/mu_0 - R_prev) / (1 + alpha)
                R_prev = [R_gf.vec[d * nel + el_nr] for d in range(3)]
                H_val = [(B_val[i] / MU_0 - R_prev[i]) / (1 + alpha)
                         for i in range(3)]

                # Forward(H) -> M
                M_val = list(handles[idx].Magnetization(H_val))

                B_mag = msqrt(B_val[0]**2 + B_val[1]**2 + B_val[2]**2)
                B_new[idx] = B_mag

                # R = M - alpha * H (with optional under-relaxation)
                omega = 1.0 - relax
                for d in range(3):
                    R_target = M_val[d] - alpha * H_val[d]
                    if relax > 0 and iteration > 0:
                        R_gf.vec[d * nel + el_nr] = (
                            (1 - omega) * R_gf.vec[d * nel + el_nr]
                            + omega * R_target)
                    else:
                        R_gf.vec[d * nel + el_nr] = R_target

            # Convergence check
            if iteration > 0:
                max_change = np.max(np.abs(B_new - B_old)) / max(2.0, 1e-10)
                if verbose:
                    print(f"   iter {iteration}: "
                          f"max |dB|/B_sat = {max_change:.2e}")
                if max_change < tol:
                    converged = True
                    if verbose:
                        print(f"   Converged at iteration {iteration}")
                    break
            elif verbose:
                print(f"   iter 0: initial solve")

            B_old[:] = B_new

        if not converged and verbose:
            print(f"   WARNING: Not converged after {maxiter} iterations")

        # Commit converged states for next time step
        if converged:
            for h in handles:
                h.CommitState()

        self._last_nonlinear_stats = {
            'solver': solver_type, 'converged': converged, 'iterations': len(history),
            'tolerance': float(tol), 'history': history,
        }
        # Store results
        self._A_gf = A_gf
        B_cf = self._B_source_cf + curl(A_gf)
        self._B_cf = B_cf

        # H = nu_alpha*B - R/(1+alpha) in iron, nu_0*B in air
        iron_indicator = self._build_domain_indicator()
        H_iron = nu_alpha * B_cf - (1.0 / (1 + alpha)) * R_gf
        H_air = nu_0 * B_cf
        self._H_cf = iron_indicator * H_iron + (1 - iron_indicator) * H_air

        # Save per-element M for ToRadia() pipeline
        self._M_per_element = {}
        for idx, (el_nr, centroid) in enumerate(iron_els):
            try:
                mip = self.mesh(*centroid)
                B_val = [float(B_cf(mip)[i]) for i in range(3)]
            except Exception:
                B_val = [0.0, 0.0, 0.0]
            R_prev = [R_gf.vec[d * nel + el_nr] for d in range(3)]
            H_val = [(B_val[i] / MU_0 - R_prev[i]) / (1 + alpha)
                     for i in range(3)]
            M_val = list(handles[idx].Magnetization(H_val))
            self._M_per_element[el_nr] = M_val

        return A_gf

    # ------------------------------------------------------------------
    # Result access
    # ------------------------------------------------------------------

    def GetFluxDensity(self):
        """Get B field CoefficientFunction (Tesla, dim=3).

        B = B_s + curl(A_r).
        """
        if self._B_cf is None:
            raise RuntimeError("Call solve_linear() or SolveNonlinearNewton() first")
        return self._B_cf

    def GetFieldStrength(self):
        """Get H field CoefficientFunction (A/m, dim=3).

        H = nu * B.
        """
        if self._H_cf is None:
            raise RuntimeError("Call solve_linear() or SolveNonlinearNewton() first")
        return self._H_cf

    def GetVectorPotential(self):
        """Get reduced vector potential GridFunction (HCurl)."""
        if self._A_gf is None:
            raise RuntimeError("Call solve_linear() or SolveNonlinearNewton() first")
        return self._A_gf

    def ProjectToHDiv(self, order=None):
        """Project B field onto HDiv GridFunction (ensures div(B)=0).

        Parameters
        ----------
        order : int, optional
            HDiv polynomial order. Default: same as solver order.

        Returns
        -------
        ngsolve.GridFunction
            B field in HDiv space.
        """
        from ngsolve import HDiv, GridFunction

        if self._B_cf is None:
            raise RuntimeError("Call solve first")

        if order is None:
            order = self.order
        fes_hdiv = HDiv(self.mesh, order=order)
        B_gf = GridFunction(fes_hdiv, name='B')
        B_gf.Set(self._B_cf)
        return B_gf

    def GetMagnetizationPerElement(self):
        """Get per-element magnetization from hysteresis solve.

        Returns
        -------
        dict
            {element_nr: [Mx, My, Mz]} in A/m.
        """
        if not hasattr(self, '_M_per_element') or self._M_per_element is None:
            raise RuntimeError("Call SolveHysteresis() first")
        return self._M_per_element

    def ToRadia(self, coil=None):
        """Convert solved magnetization to Radia objects for analytical field.

        Creates Radia Tetrahedron/Hexahedron elements with per-element
        magnetization from SolveHysteresis(). The resulting Radia objects
        evaluate B using exact analytical surface charge formulas -- no mesh
        needed in the gap region.

        Parameters
        ----------
        coil : radia.Object, optional
            Radia coil object to combine with iron contribution.

        Returns
        -------
        radia.Compound
            Owning Radia compound.
        """
        import radia

        M_dict = self.GetMagnetizationPerElement()

        container = radia.Compound.FromMesh(
            self.mesh,
            magnetization=lambda index: M_dict.get(index, (0, 0, 0)),
            material_filter=list(self._mu_r_dict),
        )

        if coil is not None:
            container = radia.Compound([container, coil])

        return container

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _build_nu_cf(self):
        """Build domain-wise nu CoefficientFunction (linear).

        nu = 1/(mu_0 * mu_r) for iron, 1/mu_0 for air.
        """
        nu_0 = 1.0 / MU_0
        nu_dict = {d: nu_0 / mr for d, mr in self._mu_r_dict.items()}
        if self._kelvin_region:
            from radia.kelvin_source import KelvinReluctivityFactor
            nu_dict[self._kelvin_region] = nu_0 * KelvinReluctivityFactor(
                center=self._kelvin_center, radius=self._kelvin_radius, coefficient=True,
            )
        return self.mesh.MaterialCF(nu_dict, default=nu_0)

    def _make_hcurl_space(self, dirichlet):
        """Create the NGSolve-native HCurl space for the configured domain."""
        from ngsolve import HCurl, Periodic

        if not self._kelvin_region:
            boundary = '.*' if dirichlet == 'default' else dirichlet
            return HCurl(
                self.mesh, order=self.order, dirichlet=boundary, nograds=True)

        from radia.kelvin_identify_ngsolve import HasKelvinIdentification
        if not HasKelvinIdentification(self.mesh):
            raise RuntimeError(
                "Kelvin HCurl requires kelvin_int/kelvin_ext point "
                "identifications in the .vol mesh"
            )
        kwargs = {"order": self.order, "nograds": True}
        if dirichlet not in ('default', 'GND'):
            kwargs["dirichlet"] = dirichlet
        return Periodic(HCurl(self.mesh, **kwargs))

    def _build_domain_indicator(self):
        """Build indicator CF: 1.0 in iron, 0.0 elsewhere."""
        iron_dict = {d: 1.0 for d in self.iron_domains}
        return self.mesh.MaterialCF(iron_dict, default=0.0)

    def _compute_physical_bbox(self):
        """Compute bounding box of physical (non-Kelvin) domains."""
        from ngsolve import VOL
        pmin = [1e30, 1e30, 1e30]
        pmax = [-1e30, -1e30, -1e30]
        for el in self.mesh.Elements(VOL):
            mat = (el.mat if hasattr(el, 'mat')
                   else str(self.mesh.GetMaterials()[el.nr]))
            if mat == self._kelvin_region:
                continue
            for v in el.vertices:
                pt = self.mesh.vertices[v.nr].point
                for i in range(3):
                    pmin[i] = min(pmin[i], pt[i])
                    pmax[i] = max(pmax[i], pt[i])
        margin = 0.1 * max(pmax[i] - pmin[i] for i in range(3))
        return [[pmin[i] - margin, pmax[i] + margin] for i in range(3)]

    def _periodic_lowest_order_gradient(self, fes):
        """Edge-vertex discrete gradient of a Periodic (Kelvin) order-1 HCurl space.

        ``CreateGradient`` has no Periodic variant.  The gradient of the
        Periodic order-1 H1 space is interpolated into ``fes`` element by
        element; for lowest-order spaces that is exact, so every used edge row
        is one +1/-1 vertex pair once roundoff is removed.  Rows of edges the
        identification left unused (never free) take the plain gradient of
        their own vertices, so each row is an edge-vertex pair as AMS requires.
        """
        from ngsolve import H1, HCurl, Periodic, ConvertOperator, grad
        from radia.ngsolve_sparse import RealSparseMatrixType

        h1 = Periodic(H1(self.mesh, order=1))
        u = h1.TrialFunction()
        rows, cols, vals = ConvertOperator(
            spacea=h1, spaceb=fes, trial_proxy=grad(u)).COO()
        rows, cols, vals = np.asarray(rows), np.asarray(cols), np.asarray(vals)
        keep = np.abs(vals) > 1e-9
        rows, cols, vals = rows[keep], cols[keep], np.rint(vals[keep])
        if np.any(np.abs(np.asarray(vals)) != 1.0):
            raise RuntimeError("Periodic HCurl gradient has entries other than +-1")
        count = np.bincount(rows, minlength=fes.ndof)
        signed = np.bincount(rows, weights=vals, minlength=fes.ndof)
        if np.any((count != 0) & ((count != 2) | (signed != 0.0))):
            raise RuntimeError("Periodic HCurl gradient rows are not edge-vertex pairs")
        empty = np.flatnonzero(count == 0)
        free = fes.FreeDofs()
        if any(free[int(index)] for index in empty):
            raise RuntimeError("a free Periodic HCurl DOF has no gradient row")
        plain = HCurl(self.mesh, order=1, nograds=True)
        if plain.ndof != fes.ndof:
            raise RuntimeError("Periodic HCurl DOF numbering differs from its base space")
        plain_gradient, _ = plain.CreateGradient()
        prow, pcol, pval = (np.asarray(v) for v in plain_gradient.COO())
        fill = np.isin(prow, empty)
        rows = np.concatenate([rows, prow[fill]])
        cols = np.concatenate([cols, pcol[fill]])
        vals = np.concatenate([vals, pval[fill]])
        matrix = RealSparseMatrixType().CreateFromCOO(
            rows.tolist(), cols.tolist(), vals.tolist(), fes.ndof, h1.ndof)
        return matrix, int(h1.ndof)

    def _solve_nonlinear_ams_step(
            self, matrix, fes, mass_coeff, ams, full_build_iterations, history,
            rhs, solution, tolerance, solve_context):
        from ngsolve.krylovspace import CGSolver

        _require_inactive_ams_task_manager()
        start = perf_counter()
        if ams is None:
            kind = 'full'
        elif history[-1]['cg_iterations'] > _AMS_REBUILD_FACTOR * full_build_iterations:
            kind = 'rebuild'
        else:
            kind = 'update'

        if kind == 'update':
            ams.Update(matrix)
        else:
            ams = self._setup_ams_preconditioner(
                matrix, fes, mass_coeff, reuse_hierarchy=True)
        setup_s = perf_counter() - start
        with solve_context():
            inverse = CGSolver(matrix, ams, maxiter=2000, tol=tolerance, printrates=False)
            solution.data = inverse * rhs
        iterations = int(inverse.iterations)
        if kind != 'update':
            full_build_iterations = iterations
        return ams, full_build_iterations, {
            'ams_build_kind': kind, 'preconditioner_s': setup_s,
            'cg_iterations': iterations,
        }

    def _setup_ams_preconditioner(self, a_mat, fes, h1_mass_coeff, *, reuse_hierarchy=False):
        """Set up the l1-Jacobi AMS preconditioner outside TaskManager.

        Parameters
        ----------
        a_mat : BaseMatrix
            Assembled HCurl system matrix.
        fes : HCurl FESpace
            HCurl finite element space.
        h1_mass_coeff : CoefficientFunction or float
            Coefficient for H1 gradient subspace problem.
            Magnetostatic: eps (gauge regularization).
            Eddy current: eps * nu + omega * sigma.
        """
        import radia.ams as ams

        _require_inactive_ams_task_manager()
        opts = self._ams_options
        if int(self.order) != 1:
            raise ValueError(
                "AMS requires HCurl order=1; use solver='bddc' for order>=2"
            )

        # Cache G_mat and the H1 size (invariant across Newton/Picard iterations)
        if self._ams_cache.get('fes_id') != id(fes):
            if getattr(self, '_kelvin_region', None):
                G_mat, h1_ndof = self._periodic_lowest_order_gradient(fes)
            else:
                G_mat, h1_fes = fes.CreateGradient()
                h1_ndof = int(h1_fes.ndof)
            self._ams_cache = {
                'G_mat': G_mat, 'h1_ndof': h1_ndof, 'fes_id': id(fes),
            }
        G_mat = self._ams_cache['G_mat']
        h1_ndof = self._ams_cache['h1_ndof']

        if int(h1_ndof) != int(self.mesh.nv):
            raise RuntimeError(
                "AMS order-1 gradient space must have one H1 DOF per mesh "
                f"vertex (got {h1_ndof} DOFs for {self.mesh.nv} vertices)"
            )
        coordinates = [self.mesh.vertices[index].point
                       for index in range(self.mesh.nv)]
        coord_x = [float(point[0]) for point in coordinates]
        coord_y = [float(point[1]) for point in coordinates]
        coord_z = [float(point[2]) for point in coordinates]

        return ams.AMSPreconditioner(
            mat=a_mat,
            grad_mat=G_mat,
            freedofs=fes.FreeDofs(),
            coord_x=coord_x,
            coord_y=coord_y,
            coord_z=coord_z,
            num_smooth=opts['num_smooth'],
            cycle_type=1,
            print_level=0,
            reuse_hierarchy=reuse_hierarchy,
        )

    def _select_solver(self, fes_ndof, solver):
        """Select solver type based on DOF count and availability."""
        if solver != 'auto':
            if solver == 'ams' and int(self.order) != 1:
                raise ValueError(
                    "solver='ams' requires HCurl order=1; use solver='bddc' "
                    "for order>=2"
                )
            return solver
        if getattr(self, '_kelvin_region', None):
            return 'direct' if fes_ndof <= 200_000 else 'bddc'
        if fes_ndof <= 200_000:
            return 'direct'
        if int(self.order) != 1:
            return 'bddc'
        try:
            import radia.ams as ams
            if hasattr(ams, 'AMSPreconditioner'):
                return 'ams'
            return 'bddc'
        except ImportError as exc:
            raise ImportError('Automatic solver selection requires radia.ams') from exc

    def _resolve_gauge_epsilons(self, eps, kelvin_eps):
        """Validate physical/Kelvin dimensionless gauge coefficients."""
        physical_eps = float(eps)
        if not np.isfinite(physical_eps) or physical_eps <= 0.0:
            raise ValueError("eps must be a positive finite number")

        if not getattr(self, '_kelvin_region', None):
            if kelvin_eps is not None:
                raise ValueError(
                    "kelvin_eps requires a configured kelvin_region")
            return physical_eps, None

        resolved_kelvin_eps = (
            physical_eps if kelvin_eps is None else float(kelvin_eps))
        if (not np.isfinite(resolved_kelvin_eps)
                or resolved_kelvin_eps <= 0.0):
            raise ValueError("kelvin_eps must be a positive finite number")
        return physical_eps, resolved_kelvin_eps

    def _element_centroid(self, el):
        """Compute centroid of a volume element."""
        verts = el.vertices
        coords = np.zeros(3)
        for v in verts:
            pt = self.mesh.vertices[v.nr].point
            coords += np.array([pt[0], pt[1], pt[2]])
        coords /= len(verts)
        return tuple(coords)
