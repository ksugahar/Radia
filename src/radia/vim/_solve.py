"""radia.vim._solve -- consolidated production demag-solve entry (productionization M1).

`radia.Solve(mesh, mu_r=.., H_ext=..)`           -- LINEAR soft iron (scalar mu_r),
`radia.Solve(mesh, mu_r=.., B_r=.., H_ext=..)`   -- LINEAR recoil permanent magnet, and
`radia.Solve(mesh, bh_table=.., H_ext=..)`       -- NONLINEAR soft iron (real BH table),

the production FEEC/HDiv soft-iron demag path used by `rad.Solve`.
Both modes take an ARBITRARY applied field `H_ext` (any NGSolve CoefficientFunction -- e.g. a coil's
Biot-Savart field `rad.FieldCoefficient(coil,'h')`, the C-type electromagnet driver) and return per-element M.

## Formulation (verified-first, 2026-06-15)
ONE projected weak form everywhere -- the magnetization M is the BDM1/BDM2 primary, the constitutive law
M = M(H) is imposed in the L2 sense (M_mass m = INT M(H).v dx), and H = h_ext - M_mass^-1 N m is the
weak total field (N = B^T G B, h_ext = H_ext L2-projected onto the selected HDiv order).  LINEAR soft iron is the
CONSTANT-chi special case M = chi H, giving the form-1 system

    (M_mass + M_chi M_mass^-1 N) m = M_chi h_ext ,   M_chi = INT chi(x) u.v dx   (the chi-weighted mass),

solved +N (the -N system is mu_r-independent but NON-physical -- wrong sign).  For a SINGLE region
(uniform chi) this is identical bit-for-bit to ((1/chi) M_mass + N) m = M_mass h_ext (verified vs the
analytic sphere to 1.4e-4); for PER-REGION chi it is the consistent generalization, and it makes a
linear region agree with its nonlinear-table equivalent (the 1/chi-weighted form differs at material
interfaces by O(h)).  NONLINEAR iron solves the same projected residual by Newton (below).

NONLINEAR -- a **symmetric energy-Newton** method on the co-energy residual.  Its Hessian is
`W_tan + N`, with `W_tan` the differential-reluctivity HDiv mass and `N` the symmetric demag operator.
Each Newton step is one all-C++ preconditioned CG solve plus an Armijo line search, after a scalar-chi
linear warmstart.  WHY Newton, not the earlier Anderson-Hantila fixed point: Hantila/Picard's contraction
rho = (chi_max - chi_min)/(chi_max + chi_min) -> 1 as the iron saturates (chi_max ~ 1e4 unsaturated,
chi_min ~ 10 at the pole), so it STALLS on real silicon steel (measured: ~1e-2 residual after 300
iters, NOT converged) -- Newton's quadratic step is immune to the chi-range.  VERIFIED: the real CEFC
Si-steel C-type at 3000 AT converges relF 0.55 -> 8e-7 in ~24 iters, gap B within ~1% of the FEM truth
(Anderson-Hantila could not solve it at all).  N = B^T G B stays SPD-PSD (G the SPD Coulomb Gram), the
de-Rham loops sit in ker(N) and are carried by M_mass (no loop-star), and the scalable C++ charge-Gram
H-matvec is the only O(N log N) cost.

## Linear solve dispatch -- SYMMETRIC C++ CG (symmetric HACApK)
For the common scalar-mu_r case, `linear_solver="auto"` (the DEFAULT) solves the SPD +N system
`((1/chi)M_mass + N) m = M_mass h_ext` by CG, preconditioned with the FULL BDM1 H(div) mass inverse
`M_mass^{-1}` (the MASS RIESZ map), ENTIRELY in C++ (sparsecholesky mass factor + C++ Krylov, no Python glue).
CG is used because the charge-Gram is applied via the EXACTLY-SYMMETRIC H-matvec (`ApplySymmetric`): the
HACApK H-matrix stores both (I,J) and (J,I) leaf blocks but ACA-truncates them INDEPENDENTLY, so the
GENERAL matvec is only approximately symmetric; `ApplySymmetric` instead applies the UPPER-triangular leaves
only -- each upper leaf supplies its own block AND the mirror as its exact transpose -- so the operator is
machine-symmetric (||G - G^T|| == 0) regardless of the per-block truncation.  This makes CG robust BY
CONSTRUCTION at all N (it removes the asymmetry failure mode entirely), and the symmetric matvec is ~1.4x
FASTER than the general one (it touches half the leaves).  So CG is the default again (Sugahara 2026-06-27,
"対称HACApKを実装しよう。CGがいいね").  `linear_solver="cpp-cg"` is an explicit name for this symmetric C++ CG.
The old Python nonsymmetric Krylov, system-A H-LU, and Python sparse-LU paths are removed from HDiv-VIM.
(The mass Riesz makes the
operator well-conditioned by construction -- the earlier "h-explosion => need AMS" was a monopole-Gram
artifact; the accurate analytic Gram + mass Riesz needs no auxiliary-space preconditioner.)

The uniform-linear C++ CG path (auto/cpp-cg) builds the analytic Gram
at `gram_eps=1e-7`, like the per-region and nonlinear paths.  (Symmetry is STRUCTURAL, independent of the ACA
accuracy, so the tolerance only sets the solution accuracy.)  An explicit `gram_eps` always wins.  All material solve
paths are fail-loud: a non-converged solve RAISES (No-Fallbacks) rather than returning a wrong M.

ON THE EARLIER "+N CG SCALE WALL" (recorded honestly): an earlier nonsymmetric-solver retreat was motivated by a
report that the GENERAL-matvec CG diverges past nf ~ 20k (the spurious ACA antisymmetry growing with N).  When
the symmetric matvec was added, a re-measurement could NOT reproduce that divergence at HDiv scales: even with
the lossy monopole far (max asymmetry) + a distorted hex + mu_r up to 1e6, the GENERAL-matvec CG converges
fine through nf ~ 51k (the measured operator asymmetry stays ~1e-9, far below a CG-breaking level).  So the
symmetric CG default is a BY-CONSTRUCTION robustness guarantee + a speedup, not a fix for an actively
reproducing failure at these scales; the original retreat was conservative.

The Gram BUILD dominates the cost (the per-pair analytic quadrature; cube N=8 = 47 s all-analytic vs a
~0.3 s mass-riesz solve; nonlinear sphere nf=9403 = 200 s exact build vs ~1 s/Newton-step solve).  Because
N = B^T G B is GEOMETRY-ONLY (material-independent), the PRECISION-PRESERVING fast build is the default for
the analytic-Gram material paths: uniform-linear `auto` / `cpp-cg` (symmetric mass-Riesz CG, already
validated at tight Gram eps), plus per-region linear and nonlinear Newton.  Prescribed fixed-M sources
enter only through the assembled applied-field LinearForm; all material paths use the same symmetric
C++ operator on TET and polytope HEX/WEDGE.
`ho_far_factor=2` (near pairs = exact analytic) + `far_quad=4` (far pairs = a low-order double-quadrature of
 1/r, O((size/r)^4) -- degree-2 4-pt tet / 3-pt tri, or, for hex/wedge, the same degree-2 rule on the
centroid-fan sub-tets / sub-triangles).  This REPRODUCES the all-analytic Gram (uniform-linear sphere
transverse 7.26e-4 == exact 7.25e-4, demag identical; NONLINEAR sphere nf=9403 Mz agrees to 3e-7 with the
SAME 8 Newton iters) at ~4.5-9.4x faster build (linear cube N=8: 47 -> 10 s; nonlinear nf=9403: 200 -> 21 s).
The cheap centroid-monopole far (`far_quad=0`) is equally fast but leaks ~0.12% transverse (> the 1e-3
golden) -- so it is never defaulted; the low-quad far is what makes the fast build lossless.  Use
`ho_far_factor` for the separation threshold; `inf` forces the all-high-order reference build.

KELVIN-LESS: the 1/r charge Gram IS the open boundary; only
the iron is meshed -- no air box / Kelvin needed.  The NONLINEAR path uses the analytic charge Gram
(scalable `_ChargeGramHMatrix` at tight gram_eps), REQUIRED for div M != 0 (non-uniform M) bodies.

## Scope (M1)
Per-region soft iron, LINEAR (`mu_r` scalar or `{material: mu_r}` dict) AND NONLINEAR (`bh_table` one
[[H,B]] table or `{material: [[H,B]]}` dict).  N = B^T G B is geometry-only, so multi-grade iron enters
ONLY through the (1/chi)-weighted HDiv mass (linear) / the per-element constitutive law (nonlinear).
Permanent magnets use the documented four-level ladder: fixed/given MagnetizationSource, this solve's
linear-recoil B_r law, simplified Play, and full B-input EnergyStop.  Fixed PM + iron source coupling is
live.  `vim.SolveCoupled` supplies mutually coupled linear-recoil PM + nonlinear iron and segmented
linear-recoil bodies on independent spaces.  `vim.SolveCoupledHysteresis` supplies the stateful
EnergyStop/Play PM + nonlinear-iron history coupling.  This entry is also the soft-iron demag backend
used by `rad.Solve`.

Per CLAUDE.md "TaskManager Wrap Policy: Caller Wraps, Helper Does NOT" -- this library helper does NOT
open a TaskManager; the caller wraps the call in `with ng.TaskManager():`.
"""

from radia._region_names import exact_keys
import radia
import math
import os
import time
from math import pi as _PI

import numpy as np
import scipy.sparse as sp
import ngsolve as ng

import radia._radia_pybind as _rp
from . import _image
from ._vim import (
    _material_interface,
    _require_curve_order,
    build_charge_gram,
    _volume_vertex_counts,
)
from ._capabilities import validate_hdiv_configuration
from ._nonlinear import (_bh_table_funcs, _material_rule_space, _rule_integrator,
                         _table_tensor_tangent, _table_tensor_tangent_multi,
                         _bh_inverse_funcs, _reluctivity_tangent, _reluctivity_tangent_multi,
                         _validate_bh_table, _bh_table_falling_magnetization)


from ._field_batch import _LazyFieldResult, _OperatorBackedResult


from radia import MU0 as _MU0
_LINEAR_SOLVERS = {"auto", "cpp-cg"}
_NONLINEAR_SOLVERS = {"energy-newton", "picard-mass-riesz", "picard-energy", "forward-newton"}
_PRECONDITIONERS = {"auto", "mass-riesz", "jacobi", "reference-diagonal"}
_LAST_CPP_SOLVE_TIMINGS = {}
_LAST_NONLINEAR_SOLVE_STATS = {}


def _hdiv_space_with_image_constraints(
        mesh, order, image_planes, cyclic_periodic_boundaries=()):
    """Create the NGSolve HDiv space, removing symmetry-odd normal traces.

    An image plane with positive scalar-potential parity has odd normal
    magnetization.  Its normal trace is therefore exactly zero on the cut
    plane.  Leaving those trace unknowns in the reduced problem makes the
    result depend on tiny quadrature cross-couplings; an explicit full mesh
    has no corresponding internal-face charge.  NGSolve's compressed-space
    wrapper is the natural FEEC representation of this essential trace
    condition and keeps every assembled matrix on the native C++ path.
    """
    base = ng.HDiv(mesh, order=int(order))
    periodic_slave_dofs = ()
    if cyclic_periodic_boundaries:
        if any(float(sign) > 0.0 for _axis, sign in image_planes):
            raise NotImplementedError(
                "radia.Solve: a '+' mirror constraint and an azimuthal "
                "periodic HDiv trace cannot be combined")
        if not mesh.ngmesh.GetIdentifications():
            raise ValueError(
                "radia.Solve: cyclic_periodic_boundaries requires NGSolve "
                "PERIODIC point identifications between the two sector faces")
        available = tuple(mesh.GetBoundaries())
        missing = sorted(set(cyclic_periodic_boundaries) - set(available))
        if missing:
            raise ValueError(
                "radia.Solve: cyclic periodic boundary labels are missing: %s"
                % missing)
        boundary_counts = {name: 0 for name in cyclic_periodic_boundaries}
        boundary_vertices = {name: set() for name in cyclic_periodic_boundaries}
        for element in mesh.Elements(ng.BND):
            name = available[element.index]
            if name in boundary_counts:
                boundary_counts[name] += 1
                boundary_vertices[name].update(
                    int(vertex.nr) + 1 for vertex in element.vertices)
        for name in cyclic_periodic_boundaries:
            if boundary_counts[name] <= 0:
                raise ValueError(
                    "radia.Solve: cyclic periodic boundary %r has no facets"
                    % name)
        first, second = cyclic_periodic_boundaries
        if boundary_vertices[first] & boundary_vertices[second]:
            raise ValueError(
                "radia.Solve: cyclic periodic sector faces must have disjoint "
                "vertex sets")
        linked = {first: set(), second: set()}
        for endpoint_a, endpoint_b, *_identification_number in mesh.ngmesh.GetIdentifications():
            endpoint_a = int(getattr(endpoint_a, "nr", endpoint_a))
            endpoint_b = int(getattr(endpoint_b, "nr", endpoint_b))
            if (endpoint_a in boundary_vertices[first]
                    and endpoint_b in boundary_vertices[second]):
                linked[first].add(endpoint_a)
                linked[second].add(endpoint_b)
            elif (endpoint_b in boundary_vertices[first]
                    and endpoint_a in boundary_vertices[second]):
                linked[first].add(endpoint_b)
                linked[second].add(endpoint_a)
        if any(linked[name] != boundary_vertices[name]
               for name in cyclic_periodic_boundaries):
            raise ValueError(
                "radia.Solve: NGSolve PERIODIC identifications must pair every "
                "vertex on the two cyclic_periodic_boundaries")
        from radia.vim._periodic_seam import CheckPeriodicSeamOrientation
        CheckPeriodicSeamOrientation(mesh, (first, second))
        periodic = ng.Periodic(base)
        active = periodic.FreeDofs()
        periodic_slave_dofs = tuple(
            index for index in range(periodic.ndof) if not active[index])
        if not periodic_slave_dofs:
            raise ValueError(
                "radia.Solve: mesh identifications did not identify any HDiv "
                "trace DoFs on the cyclic sector faces")
        base = ng.Compress(periodic, active)
    scale = max((abs(float(value))
                 for vertex in mesh.vertices for value in vertex.point), default=1.0)
    plane_tol = 128.0 * np.finfo(float).eps * max(scale, 1.0)
    image_axes = sorted({int(axis) for axis, _sign in image_planes})
    if image_axes:
        # Every image plane (either sign) must bound the reduced mesh: a mesh
        # that crosses a plane overlaps its own mirror image, which is then
        # counted twice without any error.  A gap to a '-' plane is valid.
        points = np.asarray([vertex.point for vertex in mesh.vertices], dtype=float)
        for axis in image_axes:
            lowest, highest = float(np.min(points[:, axis])), float(np.max(points[:, axis]))
            if lowest < -plane_tol and highest > plane_tol:
                raise ValueError(
                    "radia.Solve: the reduced mesh crosses the image plane %s=0 "
                    "(%s spans [%g, %g]); it must lie on one side of every image plane"
                    % ("xyz"[axis], "xyz"[axis], lowest, highest))
    constrained_axes = tuple(sorted({int(axis) for axis, sign in image_planes
                                     if float(sign) > 0.0}))
    if not constrained_axes:
        return base, (), periodic_slave_dofs

    axis_dofs = {axis: set() for axis in constrained_axes}
    for element in mesh.Elements(ng.BND):
        coordinates = np.asarray([mesh.vertices[v.nr].point for v in element.vertices], dtype=float)
        for axis in constrained_axes:
            if np.max(np.abs(coordinates[:, axis])) <= plane_tol:
                axis_dofs[axis].update(int(dof) for dof in base.GetDofNrs(element) if int(dof) >= 0)

    missing = ["xyz"[axis] for axis, dofs in axis_dofs.items() if not dofs]
    if missing:
        raise ValueError(
            "radia.Solve: image symmetry requires a boundary face on the coordinate plane(s) %s=0; "
            "no HDiv trace DOFs were found. The reduced mesh must end exactly on every image plane."
            % ",".join(missing))

    constrained = tuple(sorted(set().union(*axis_dofs.values())))
    active = ng.BitArray(base.ndof)
    active[:] = True
    for dof in constrained:
        active[dof] = False
    return ng.Compress(base, active), constrained, periodic_slave_dofs


def _resolve_highorder_preconditioner(preconditioner, *, nonlinear, nonlinear_solver, vertex_counts, n_face):
    """Use the reference-mass diagonal for default 3D energy Newton on both backends."""
    if preconditioner != "auto":
        return preconditioner, "explicit:%s" % preconditioner
    if not nonlinear:
        return "mass-riesz", "auto:linear-mass-riesz"
    if nonlinear_solver != "energy-newton":
        return "mass-riesz", "auto:%s-mass-riesz" % nonlinear_solver
    return "reference-diagonal", "auto:energy-newton-reference-diagonal"


def _clear_cpp_solve_timings():
    global _LAST_CPP_SOLVE_TIMINGS
    _LAST_CPP_SOLVE_TIMINGS = {}


def _capture_cpp_solve_timings(res):
    global _LAST_CPP_SOLVE_TIMINGS
    try:
        timings = dict(res.get("timings", {}) or {})
    except Exception:
        timings = {}
    clean = {}
    for key, value in timings.items():
        try:
            clean[str(key)] = float(value)
        except (TypeError, ValueError):
            pass
    if not _LAST_CPP_SOLVE_TIMINGS:
        _LAST_CPP_SOLVE_TIMINGS = clean
        return
    # Nonlinear solves call the C++ W-CG many times.  Sum timing/count-like
    # quantities so the final artifact reflects the full nonlinear solve, while
    # preserving state/identity diagnostics from the most recent inner solve.
    for key, value in clean.items():
        # "last_*" (like "hmatvec_last_*") are state of the most recent inner
        # solve -- converged flag, final residual -- not additive quantities.
        if (key.startswith("hmatvec_last_") or key.startswith("last_") or
                key == "mass_riesz_geometry_preconditioner"):
            _LAST_CPP_SOLVE_TIMINGS[key] = value
        else:
            _LAST_CPP_SOLVE_TIMINGS[key] = _LAST_CPP_SOLVE_TIMINGS.get(key, 0.0) + value


def _clear_nonlinear_solve_stats():
    global _LAST_NONLINEAR_SOLVE_STATS
    _LAST_NONLINEAR_SOLVE_STATS = {}


def _capture_nonlinear_solve_stats(stats):
    global _LAST_NONLINEAR_SOLVE_STATS
    _LAST_NONLINEAR_SOLVE_STATS = dict(stats or {})


def _i32(a):
    return np.ascontiguousarray(a, dtype=np.int32)


def _f64(a):
    return np.ascontiguousarray(a, dtype=np.float64)


def _configure_cpp_mass(H, mass, n_face):
    """Keep NGSolve sparse matrices native; accept SciPy only for external callers."""
    if sp.issparse(mass):
        coo = sp.coo_matrix(mass)
        H.configure_mass_matrix(
            _i32(coo.row), _i32(coo.col), _f64(coo.data), int(n_face))
    else:
        H.configure_mass_matrix_ngsolve(mass)


def _uses_hdiv_cone_solver(solver, preconditioner, compensated_memory_mb, continuation, cg_x0, warmstart):
    return (solver == "energy-newton" and preconditioner in ("auto", "mass-riesz")
            and not compensated_memory_mb and continuation == 1
            and not cg_x0 and warmstart in ("none", "picard"))

def _geometry_mass_apply(H, vector):
    """Apply the immutable NGSolve HDiv mass through the persistent C++ operator."""
    return np.asarray(H.apply_configured_geometry_mass(_f64(vector)), dtype=float)


def _h_solve_auto_prec(H, mass, n_face, inv_chi, rhs, tol, maxit, *, x0=None):
    if mass is not None:
        _configure_cpp_mass(H, mass, n_face)
    kwargs = {"x0": None if x0 is None else _f64(x0)}
    return H.solve_configured_linear_material_auto_prec(
        float(inv_chi), _f64(rhs), float(tol), int(maxit), **kwargs)


def _h_solve_mass_riesz(H, mass, n_face, inv_chi, rhs, tol, maxit, *,
                        symmetric=True, x0=None, compensated_memory_mb=0):
    if mass is not None:
        _configure_cpp_mass(H, mass, n_face)
    kwargs = {"x0": None if x0 is None else _f64(x0)}
    return H.solve_configured_linear_material_mass_riesz(
        float(inv_chi), _f64(rhs), float(tol), int(maxit), bool(symmetric), compensated_memory_mb=compensated_memory_mb, **kwargs)


def _resolve_gram_params(*, gram_eps, far_quad, ho_far_factor):
    """Resolve the production HDiv BDM1/BDM2 charge-Gram build defaults.

    ``far_quad`` controls the smooth, well-separated rule and ``ho_far_factor``
    controls the near/far boundary.  ``inf`` forces the all-high-order
    reference build.  There is no lower-order solver branch or legacy
    near-factor knob.
    """
    return {
        "eps": gram_eps if gram_eps is not None else 1e-7,
        "far_quad": far_quad if far_quad is not None else 3,
        "ho_far_factor": ho_far_factor if ho_far_factor is not None else 2.0,
    }


def _solve_linear_mass_riesz_cpp(H, n_face, rhs, chi, tol, maxit):
    """DEFAULT uniform-chi linear solve: mass-Riesz-preconditioned CG ENTIRELY in C++ on the SPD +N system
    ((1/chi)M_mass + B^T G B) m = f_ext, with G applied via the EXACTLY-SYMMETRIC charge-Gram
    H-matvec (`ApplySymmetric`: the upper-triangular leaves define both triangles, so the operator is
    machine-symmetric -- ||G - G^T|| == 0 -- regardless of the per-block ACA truncation).  This is why CG
    is the default again (Sugahara 2026-06-27, "対称HACApKを実装しよう。CGがいいね"): the symmetric Gram
    makes CG robust BY CONSTRUCTION at all N -- it removes the asymmetry failure mode that motivated the
    earlier solver retreat (the spurious antisymmetric part of the GENERAL ACA matvec).  Mass-Riesz precond
    via a sparsecholesky SPD factor of the HDiv mass (eigenvalues vs M_mass are (1/chi)+d, d in [0,1], bounded ->
    ~3-5x fewer iters than diagonal Jacobi).  The whole Krylov loop (O(N log N) symmetric H-matvec +
    per-iteration sparsecholesky mass solve + vector ops) runs in C++ -- no Python per-iteration glue, no splu.
    The symmetric matvec is also ~1.4x FASTER than the general one (it skips the lower-triangle leaves).
    `H.solve_configured_linear_material_mass_riesz(..., symmetric=True)` is the default; pass
    symmetric=False only to
    cross-check against the general (asymmetric) matvec."""
    inv_chi = 1.0 / float(chi)
    res = _h_solve_mass_riesz(
        H, None, int(n_face), inv_chi, rhs, tol, int(maxit))
    _capture_cpp_solve_timings(res)
    iters = int(res["iters"])
    if iters >= int(maxit):                      # fail-loud (No-Fallbacks): never return a non-converged M
        raise RuntimeError(
            "radia.Solve (symmetric mass-riesz CG): did NOT converge in %d iters (n_face=%d).  The "
            "operator is the EXACTLY-symmetric SPD +N system, so CG should converge -- a non-convergence "
            "here means an ill-conditioned material/mesh. Tighten gram_eps or raise maxit."
            % (maxit, n_face))
    return np.asarray(res["m"], float), iters


def _solve_linear_jacobi_cpp(H, system_mass, n_face, rhs, inv_chi, tol, maxit):
    """Diagnostic linear solve: exact Jacobi diagonal of (inv_chi*system_mass + N), then C++ CG.

    This is intentionally not the default.  It gives the hex/H-matrix benchmark a direct apples-to-apples
    comparison against the production mass-Riesz preconditioner while keeping the same symmetric charge-Gram
    H-matvec and C++ Krylov loop.
    """
    res = _h_solve_auto_prec(
        H, system_mass, int(n_face), float(inv_chi), rhs, tol, int(maxit))
    _capture_cpp_solve_timings(res)
    iters = int(res["iters"])
    if iters >= int(maxit):
        raise RuntimeError(
            "radia.Solve (symmetric Jacobi-CG): did NOT converge in %d iters (n_face=%d).  "
            "Use preconditioner='mass-riesz' for the production Riesz-map preconditioner."
            % (maxit, n_face))
    return np.asarray(res["m"], float), iters


def _solve_linear_W_cpp(H, W, n_face, rhs, tol, maxit):
    """PER-REGION linear solve ENTIRELY in C++: the SYMMETRIC Galerkin system (M_{1/chi} + N) m = f_ext
    by symmetric mass-Riesz CG.  W = M_{1/chi} = INT (1/chi(x)) u.v dx is the SYSTEM mass; the immutable
    geometry mass M_mass is the Riesz preconditioner.  Passing W as the 'mass' COO with inv_chi=1.0 makes
    the C++ kernel (`solve_configured_linear_material_mass_riesz`, symmetric=True) compute
    A = W + B^T G B while preconditioning with M_mass^{-1} (sparsecholesky).  Keeping the Riesz map material-
    independent is the same stable C++ CG contract as the uniform path and lets nonlinear tangent updates
    reuse its factor.  The whole Krylov loop runs in C++ (symmetric charge-Gram H-matvec + sparsecholesky solve
    + vector ops).
    Python declares W and the geometric mass as NGSolve forms; NGSolve assembles them in C++, pybind extracts
    their native sparse matrices directly, and the C++ solver receives the assembled weak load.
    The
    symmetric 1/chi-weighted Galerkin form is CG-able (W, N both symmetric), and for a UNIFORM region it is
    bit-identical to the scalar +N system."""
    res = _h_solve_mass_riesz(
        H, W, int(n_face), 1.0, rhs, tol, int(maxit))
    _capture_cpp_solve_timings(res)
    iters = int(res["iters"])
    if iters >= int(maxit):                      # fail-loud (No-Fallbacks)
        raise RuntimeError(
            "radia.Solve (per-region symmetric mass-riesz CG): did NOT converge in %d iters "
            "(n_face=%d).  The (M_{1/chi} + N) operator is SPD, so a non-convergence means an ill-"
            "conditioned material/mesh; tighten gram_eps or raise maxit." % (maxit, n_face))
    return np.asarray(res["m"], float), iters


def _checked_compensated_memory_mb(value):
    if (isinstance(value, bool) or not isinstance(value, (int, np.integer))
            or not 0 <= int(value) <= 512):
        raise ValueError("radia.Solve: compensated memory budget must be an integer in [0,512] MiB")
    return int(value)


def hdiv_demag_solve(mesh, mu_r=None, H_ext=None, *, B_r=None, bh_table=None,
                     magnetization_sources=None, magnets=None,
                     image=None, image_cyclic=None, image_cyclic_alternating=False,
                     cyclic_periodic_boundaries=None,
                     gram_eps=None, leaf=64, eta=2.0, far_quad=None, tol=1e-8,
                     maxit=4000, nl_maxit=300, nl_tol=1e-6,
                     nonlinear_solver="energy-newton",
                     preconditioner="auto",
                     linear_solver="auto", order=1,
                     curve_order=None, curve_gauss=8, ho_far_factor=None,
                     newton_inner_tol=1e-4, newton_warmstart="none",
                     newton_continuation=1, newton_tangent_reuse=True,
                     newton_cg_x0=False, newton_compensated_memory_mb=0, gram_backend="hmat",
                     exact_dense_memory_mb=None, _operator_cache=None,
                     hex_glpair_n=None, hex_glpair_affine_n=None, _lattice_byte_limit=None):
    """HDiv-type VIM soft-iron demag solve (the +N physical material system).

    ``leaf=64`` is the production ChargeGram H-matrix default. It is
    calibrated for high-order charge rows sharing clustering centres; a
    smaller explicit value requires raw-Gram and PSD validation for the
    selected mesh family.

    Material spec (EXACTLY ONE):
      mu_r     : float > 1 -> LINEAR isotropic soft iron (ONE region), OR a dict {material_name: mu_r}
                 for PER-REGION linear soft iron (multiple iron grades; each mu_r > 1).  N = B^T G B is
                 geometry-only, so per-region enters ONLY through the chi-weighted HDiv mass (form 1).
      B_r      : optional vector remanent flux density (T), supplied with scalar ``mu_r``.  This selects
                 the linear-recoil permanent-magnet law B = mu0*mu_r*H + B_r.  ``B_r`` may be a constant
                 vector or a spatial NGSolve CoefficientFunction within one conforming magnet body.
                 A normal-discontinuous segmented magnet requires separate body spaces so its internal
                 surface charge is retained.  ``mu_r`` is the recoil permeability and must be > 1; the
                 rigid mu_r=1 limit is ``radia.MagnetizationSource``.
      bh_table : [[H,B], ..] (A/m, T; the NonlinearMaterial(table=...) data) -> NONLINEAR isotropic soft iron (ONE
                 region), OR a dict {material_name: [[H,B], ..]} for PER-REGION nonlinear soft iron.
                 N = B^T G B is geometry-only, so per-region nonlinear enters ONLY through the per-element
                 constitutive law + warmstart.
      magnetization_sources : one or more ``radia.MagnetizationSource`` objects.  Each fixed/given
                  magnetization is L2-projected in its OWN HDiv space and contributes its immutable C++
                  field to the iron weak form.  The PM coefficients are never included among the unknowns;
                  separate PM and iron spaces preserve their physical normal jump, including touching
                  interfaces.
    H_ext      : NGSolve CoefficientFunction, the applied field (A/m) -- uniform, analytic, or a coil's
                 Biot-Savart field rad.FieldCoefficient(coil,'h').  Required unless ``B_r``, a magnetization
                  source, or the planar magnets path supplies the drive.
    nl_tol     : for 3D energy-Newton, the norm of the assembled nonlinear
                 residual divided by the fixed stage source-load norm (the
                 initial residual norm for a zero source). It no longer means
                 relative step size. Tiny or settled steps do not certify
                 convergence; existing tolerances must be reassessed using
                 nonlinear_final_relative_residual. Picard stopping contracts
                 are documented separately and are not changed by this rule.
    cyclic_periodic_boundaries : the two named azimuthal cut faces of a
                 connected pure-HEX sector, given as literal labels. Labels
                 starting with periodic_ or cyclic_ are reserved seam markers
                 and must be included in the pair when image_cyclic is set.
                 The mesh must carry NGSolve
                 PERIODIC point identifications and ``image_cyclic=N`` must
                 be set.  The solve uses ``Compress(Periodic(HDiv))`` and
                 removes the paired seam faces from the physical charge skin;
                 omitting this argument on a mesh with periodic/cyclic labels
                 fails loudly instead of leaving artificial seam charge.
    nonlinear_solver='forward-newton' retains the forward B(H) law even
                 where M(H) falls. This route uses NGSolve GMRES with a
                 SparseCholesky geometry-mass preconditioner, accepts one
                 isotropic table, and checks linear and nonlinear true
                 residuals independently. It does not apply inverse-M caps.
    near/far Gram-build tuning:
      ho_far_factor -- the HDiv near/far separation threshold (pass inf to force the all-high-order
                       reference build).
    ``newton_compensated_memory_mb>0`` explicitly retains compensated factor
    intermediates under that extra memory cap (at most512 MiB). It requires
    a BH energy solver and explicit ``preconditioner="mass-riesz"``; zero keeps
    the existing fast arithmetic. Pairing ends at the demag N boundary:
    demag and mass outputs are rounded before their sum forms A. The default
    arithmetic is unchanged, but the fresh original-residual certificate before
    Armijo changes Newton step acceptance and evaluation cost on that path too.
    Each outer compensated N evaluation rebuilds its bounded factor snapshot
    and workspace; trial energy and residual certification evaluate N twice.
    Inner accurate PCG instead retains one snapshot/workspace for that solve.
    No automatic retry or alternate backend.

    Returns dict: M (n_el,3) per-element magnetization, M_avg (3,), iters, demag (Rayleigh factor),
    ndof, n_el, n_charge, nonlinear(bool).  The caller must open `with ng.TaskManager():`.
    """
    newton_compensated_memory_mb = _checked_compensated_memory_mb(newton_compensated_memory_mb)
    if newton_compensated_memory_mb and (
            bh_table is None or nonlinear_solver not in ("energy-newton", "picard-energy")
            or preconditioner != "mass-riesz"):
        raise ValueError("radia.Solve: compensated arithmetic requires a BH energy solver and explicit mass-riesz preconditioning")
    from ._magnetization_source import MagnetizationSource
    if magnetization_sources is None:
        sources = ()
    elif isinstance(magnetization_sources, MagnetizationSource):
        sources = (magnetization_sources,)
    else:
        try:
            sources = tuple(magnetization_sources)
        except TypeError as exc:
            raise TypeError("radia.Solve: magnetization_sources must be a MagnetizationSource or iterable") from exc
    if not all(isinstance(source, MagnetizationSource) and source.mesh.dim == mesh.dim for source in sources):
        raise TypeError("radia.Solve: magnetization sources must have the solve mesh dimension")
    linear_recoil_pm = B_r is not None
    if linear_recoil_pm:
        if bh_table is not None:
            raise ValueError("radia.Solve: B_r selects the linear-recoil permanent-magnet law and cannot "
                             "be combined with bh_table")
        if isinstance(mu_r, dict):
            raise NotImplementedError(
                "radia.Solve: B_r currently requires one scalar recoil mu_r; per-region recoil materials "
                "must be solved as separate permanent-magnet bodies")
        try:
            recoil_mu_r = float(mu_r)
        except (TypeError, ValueError) as exc:
            raise ValueError("radia.Solve: B_r requires scalar recoil mu_r > 1") from exc
        if not np.isfinite(recoil_mu_r) or recoil_mu_r <= 1.0:
            raise ValueError(
                "radia.Solve: linear-recoil B_r requires mu_r > 1; use radia.MagnetizationSource for the "
                "rigid mu_r=1 fixed-magnetization limit")
        dim = int(mesh.dim)
        try:
            uniform_B_r = np.asarray(B_r, dtype=float)
        except (TypeError, ValueError):
            uniform_B_r = None
        if (uniform_B_r is not None and uniform_B_r.shape == (dim,)
                and np.isfinite(uniform_B_r).all()):
            B_r_cf = ng.CoefficientFunction(tuple(float(value) for value in uniform_B_r))
        elif uniform_B_r is not None and uniform_B_r.shape == (dim,):
            raise ValueError("radia.Solve: B_r vector must contain only finite values")
        elif getattr(B_r, "dim", None) == dim:
            B_r_cf = B_r
        else:
            raise ValueError(
                "radia.Solve: B_r must be a length-%d vector or a %d-component NGSolve "
                "CoefficientFunction (got %r)" % (dim, dim, B_r))
    if H_ext is None:
        if linear_recoil_pm or sources or magnets is not None:
            H_ext = ng.CoefficientFunction((0.0,) * int(mesh.dim))
        else:
            raise ValueError("radia.Solve: H_ext (applied-field CoefficientFunction) is required when no "
                             "magnetization source is supplied")
    if getattr(H_ext, "dim", None) != int(mesh.dim):
        raise ValueError("radia.Solve: H_ext must be a %d-component NGSolve CoefficientFunction"
                         % int(mesh.dim))
    if linear_recoil_pm:
        # M = chi*H + B_r/mu0 is exactly the existing symmetric linear HDiv system with
        # H_ext shifted by B_r/(mu0*chi).  The unknown and returned field remain total M.
        H_ext = H_ext + B_r_cf / (_MU0 * (recoil_mu_r - 1.0))
    # ---- HDiv-VIM scope: BDM1/BDM2 on pure TET/HEX/WEDGE/planar meshes ----
    # The tetrahedral monomial-charge Gram, IMA fold, and field evaluator are exact
    # for orders 1 and 2.  The planar log kernel also supports BDM1/Q2 and BDM2/Q3;
    # specialized HEX/WEDGE kernels use the same order without fallback.
    # Mapped HEX BDM2 uses the cancellation-preserving composite charge rule
    # documented on the production high-order path below.
    order = int(order)
    if order not in (1, 2):
        # Production HDiv-MMM is BDM1/BDM2.  Order 0 (broken RT0) exists only as the material-topology
        # operator space of radia.topology_optimization (DemagOperator on HDiv(order=0, discontinuous=True));
        # it is not a solve order, and a silent order-0 solve would hide that distinction.
        raise ValueError(
            "radia.Solve: order must be 1 (BDM1) or 2 (BDM2); got %r.  Order 0 is the broken RT0 "
            "material-topology space of radia.topology_optimization, not a production solve order." % (order,))
    if curve_order is None and mesh.dim == 3 and mesh.GetCurveOrder() >= 2:
        curve_order = int(mesh.GetCurveOrder())
    _vtx = _volume_vertex_counts(mesh)
    validate_hdiv_configuration(mesh.dim, _vtx, order, mesh.GetCurveOrder())
    # IMA mirror symmetry is wired for flat/curved pure-TET/HEX/WEDGE BDM1/BDM2.
    # Mixed and pyramid cases fail loud downstream instead of silently dropping the image.
    if mesh.dim == 2:
        if sources and magnets:
            raise ValueError("Specify one set of prescribed magnetization sources")
        for source in sources:
            if source.mesh is mesh:
                raise ValueError("Fixed magnetization and soft iron require independent meshes")
            if source.magnetization.dtype.kind == "c":
                raise NotImplementedError("Planar static demagnetization requires real magnetization sources")
            H_ext = H_ext + radia.FieldCoefficient(source, "h")
        image_masks, image_signs = [], []
        if image is not None:
            for axes, sign in _image.image_group(_image.parse_image_string(image)):
                if any(axis >= 2 for axis in axes):
                    raise ValueError("radia.Solve (2D): image may contain x/y planes only.")
                image_masks.append(int(sum(1 << axis for axis in axes)))
                image_signs.append(float(sign))
        # ---- PLANAR (2D motor cross-section) branch: matrix-free C++ charge Gram + mass-Riesz CG ----
        # The 2D layer supports the core single-region surface: mu_r (linear) / bh_table
        # (nonlinear) + H_ext.  The 3D-only knobs must stay at their defaults -- fail loud.
        if linear_solver != "auto":
            raise ValueError("radia.Solve (2D): linear_solver must be 'auto' (the planar layer "
                             "uses C++ mass-Riesz CG; got %r)" % (linear_solver,))
        if preconditioner == "auto":
            preconditioner = "mass-riesz"
        if preconditioner != "mass-riesz":
            raise ValueError("radia.Solve (2D): preconditioner must be 'mass-riesz' (got %r)"
                             % (preconditioner,))
        for _nm, _val in (("gram_eps", gram_eps), ("far_quad", far_quad), ("ho_far_factor", ho_far_factor),
                          ("curve_order", curve_order), ("exact_dense_memory_mb", exact_dense_memory_mb)):
            if _val is not None:
                raise ValueError("radia.Solve (2D): %s is a 3D knob; the 2D Gram parameters "
                                 "are fixed by its own gates (got %r)" % (_nm, _val))
        if gram_backend != "hmat":
            raise ValueError("radia.Solve (2D): gram_backend must be 'hmat' (got %r)"
                             % (gram_backend,))
        # Reject controls for spatial images, periodic seams and 3D-only Newton options.
        for _nm, _val, _default in (
                ("image_cyclic", image_cyclic, None),
                ("image_cyclic_alternating", image_cyclic_alternating, False),
                ("cyclic_periodic_boundaries", cyclic_periodic_boundaries, None),
                ("nonlinear_solver", nonlinear_solver, "energy-newton"),
                ("newton_inner_tol", newton_inner_tol, 1e-4),
                ("newton_warmstart", newton_warmstart, "none"),
                ("newton_continuation", newton_continuation, 1),
                ("newton_cg_x0", newton_cg_x0, False),
                ("newton_compensated_memory_mb", newton_compensated_memory_mb, 0),
                ("leaf", leaf, 64),
                ("curve_gauss", curve_gauss, 8),
                ("hex_glpair_n", hex_glpair_n, None),
                ("hex_glpair_affine_n", hex_glpair_affine_n, None)):
            if _val != _default:
                raise ValueError("radia.Solve (2D): %s is not supported by the planar layer "
                                 "(got %r; leave it at %r)" % (_nm, _val, _default))
        # Same public soft-iron table contract and PCHIP B(H) law as 3D
        # (planar_materials.LawFromTable), so validate before it reads it.
        # The planar law anchors a table that starts above H=0 at the origin
        # (planar_materials.FieldStrengthMagnetizationArrays); apply the same anchor before checking.
        planar_falling = None
        if bh_table is not None:
            def _anchored(values):
                arr = np.asarray(values, dtype=float)
                if arr.ndim == 2 and arr.shape[1] == 2 and arr.shape[0] and arr[0, 0] > 0.0:
                    arr = np.vstack([[0.0, 0.0], arr])
                return arr.tolist()
            anchored = ({name: _anchored(values) for name, values in bh_table.items()}
                        if isinstance(bh_table, dict) else _anchored(bh_table))
            _validate_bh_table(anchored, context="radia.Solve (2D)")
            planar_falling = _bh_table_falling_magnetization(
                anchored, context="radia.Solve (2D)")
        from ._vim2d import solve_planar_demag
        result = solve_planar_demag(
            mesh, mu_r=mu_r, H_ext=H_ext, bh_table=bh_table, magnets=magnets,
            order=order, eta=eta, cg_tol=tol, cg_maxit=maxit,
            nl_tol=nl_tol, nl_maxit=nl_maxit, tangent_reuse=newton_tangent_reuse,
            image_masks=image_masks, image_signs=image_signs)
        result["image"] = image
        result["bh_table_falling_magnetization"] = planar_falling
        if linear_recoil_pm:
            result["permanent_magnet_model"] = "linear-recoil"
            result["permanent_magnet_level"] = 2
            result["recoil_mu_r"] = recoil_mu_r
            result["B_r_supplied"] = True
            result["_B_r"] = B_r_cf
        return result
    if magnets is not None:
        raise NotImplementedError(
            "radia.Solve: magnets= is the 2D planar source API; in 3D construct "
            "radia.MagnetizationSource and pass magnetization_sources=[...].")
    for source in sources:
        if source.mesh is mesh:
            raise ValueError(
                "radia.Solve: a prescribed magnetization source and soft iron must use separate mesh "
                "objects/HDiv spaces; using the same mesh would erase the PM/iron normal jump.")
        H_ext = H_ext + radia.FieldCoefficient(source, "h")
    if linear_solver not in _LINEAR_SOLVERS:
        raise ValueError("radia.Solve: linear_solver must be one of %s (got %r)"
                         % (sorted(_LINEAR_SOLVERS), linear_solver))
    if nonlinear_solver not in _NONLINEAR_SOLVERS:
        raise ValueError("radia.Solve: nonlinear_solver must be one of %s (got %r)"
                         % (sorted(_NONLINEAR_SOLVERS), nonlinear_solver))
    if preconditioner not in _PRECONDITIONERS:
        raise ValueError("radia.Solve: preconditioner must be one of %s (got %r)"
                         % (sorted(_PRECONDITIONERS), preconditioner))
    if (mu_r is None) == (bh_table is None):
        raise ValueError("radia.Solve: provide EXACTLY ONE of mu_r (linear) or bh_table (nonlinear)")
    bh_falling_magnetization = None
    cone_route = _uses_hdiv_cone_solver(nonlinear_solver, preconditioner, newton_compensated_memory_mb,
                                        newton_continuation, newton_cg_x0, newton_warmstart)
    if bh_table is not None:
        nonlinear_tables = bh_table
        if isinstance(bh_table, dict) and any(np.ndim(value) == 0 for value in bh_table.values()):
            if not cone_route or newton_warmstart == "picard":
                raise ValueError("Mixed linear and B-H regions require the constrained energy solver without a Picard warm start")
            nonlinear_tables = {name: value for name, value in bh_table.items() if np.ndim(value) != 0}
        if not isinstance(nonlinear_tables, dict) or nonlinear_tables:
            _validate_bh_table(nonlinear_tables)
            bh_falling_magnetization = _bh_table_falling_magnetization(
                nonlinear_tables, inverse=nonlinear_solver != "forward-newton")

    # AUTO-MATCH: a CURVED mesh (mesh.GetCurveOrder()>=2) needs a Gram built on the SAME curved geometry as
    # B/M_mass, else N=B^T G B (straight Gram) is geometry-inconsistent and the demag DRIFTS with geometry order
    # (tet sphere: straight-Gram 0.336/0.308/0.279 at curve 1/2/3; matched curved Gram restores ~1/3 -- 0.338 at
    # curve 2).  Only curve_order=2 (isoparametric P2) is wired in build_charge_gram.  curve_order=0 forces the
    # straight Gram (a deliberate flat-Gram probe); an explicit int overrides the auto-match.  (TET enforced above.)
    if curve_order is None:
        _k = mesh.GetCurveOrder()
        if _k >= 2:
            curve_order = _k
    elif curve_order == 0:
        curve_order = None

    # ---- BDM1/BDM2 material solve ----
    # The per-element change-of-basis in `_vim._charge_basis` (2026-06-28, [[hdiv-highorder-material-solve-wrong]])
    # makes the order-p demag operator N = B^T G B valid (eig(M_mass^-1 N) in [0,1]; per-element M p-converges).
    # LINEAR (uniform-scalar OR per-region dict) mu_r AND flat/curved NONLINEAR (bh_table) are wired via the same
    # all-C++ symmetric mass-Riesz CG / energy-Newton on each supported pure topology.
    # Pure-HEX BDM1 and BDM2 material solves cover affine and mapped Q2
    # geometry.  Mapped BDM2 shape derivatives remain a separate fail-loud
    # limitation until the composite rule is differentiated consistently.
    # Golden: validation_test/feec/test_hdiv_vim_demag_solve*, test_hdiv_vim_highorder_cpp.py.
    result = _solve_highorder(mesh, int(order), mu_r, bh_table, H_ext, image, linear_solver,
                              gram_eps, leaf, eta, far_quad, tol, maxit,
                              curve_order, curve_gauss, ho_far_factor, nl_maxit, nl_tol,
                              nonlinear_solver, preconditioner, newton_inner_tol, newton_warmstart,
                              newton_continuation, newton_tangent_reuse, newton_cg_x0,
                              vertex_counts=_vtx, magnetization_sources=sources,
                              newton_compensated_memory_mb=newton_compensated_memory_mb,
                              gram_backend=gram_backend,
                              exact_dense_memory_mb=exact_dense_memory_mb,
                              operator_cache=_operator_cache,
                              image_cyclic=image_cyclic,
                              image_cyclic_alternating=image_cyclic_alternating,
                              cyclic_periodic_boundaries=cyclic_periodic_boundaries,
                              hex_glpair_n=hex_glpair_n, hex_glpair_affine_n=hex_glpair_affine_n,
                              lattice_byte_limit=_lattice_byte_limit)
    # {region: [H_low, H_high]} where the table's M = B/mu0 - H falls, else None.
    result["bh_table_falling_magnetization"] = bh_falling_magnetization
    if linear_recoil_pm:
        result["permanent_magnet_model"] = "linear-recoil"
        result["permanent_magnet_level"] = 2
        result["recoil_mu_r"] = recoil_mu_r
        result["B_r_supplied"] = True
        result["_B_r"] = B_r_cf
    return result


def _solve_highorder(mesh, order, mu_r, bh_table, H_ext, image, linear_solver,
                     gram_eps, leaf, eta, far_quad, tol, maxit,
                     curve_order=None, curve_gauss=8, ho_far_factor=None, nl_maxit=300, nl_tol=1e-6,
                      nonlinear_solver="energy-newton", preconditioner="auto",
                      newton_inner_tol=1e-4, newton_warmstart="none", newton_continuation=1,
                      newton_tangent_reuse=True, newton_cg_x0=False, vertex_counts=None,
                      magnetization_sources=(), gram_backend="hmat",
                      exact_dense_memory_mb=None, operator_cache=None,
                      image_cyclic=None, image_cyclic_alternating=False,
                      cyclic_periodic_boundaries=None,
                      hex_glpair_n=None, hex_glpair_affine_n=None,
                      newton_compensated_memory_mb=0, lattice_byte_limit=None):
    """BDM1/BDM2 HDiv soft-iron demag solve.  The order-p charge-Gram demag operator N = B^T G B is
    a VALID demag operator since the per-element change-of-basis fix (2026-06-28,
    [[hdiv-highorder-material-solve-wrong]]): eig(M_mass^-1 N) in [0,1] and the material solve p-converges
    (no 2x/4x blow-up).  Supports the LINEAR (uniform-scalar OR per-region dict) mu_r case via the SAME
    all-C++ symmetric mass-Riesz CG as the production path; unsupported combinations fail loud (No-Fallbacks).
    Mapped/non-affine HEX BDM2 uses a complete-host tensor source rule for
    smooth pairs and target-anchored radial Duffy integration for adjacent
    volume-boundary pairs.  The charge quotient remains B^T G B, so loop
    nullspaces are annihilated to roundoff on affine and mapped meshes alike.
    The CALLER opens `with ng.TaskManager():` (same contract as radia.Solve)."""
    t_total = time.perf_counter()
    vertex_counts = (_volume_vertex_counts(mesh) if vertex_counts is None
                     else frozenset(vertex_counts))
    # IMA mirror symmetry: wired for flat/Curve(2) pure-TET (C++ highorder QuadDotRefl->PhiInner) AND pure-HEX /
    # pure-WEDGE (the C++ QuadBlockHex/Wedge(mask) reflected block) paths -- the Gram folds the mirror-image
    # charge interactions so a reduced 1/2,1/4,1/8 model reproduces the full model.  The same fold is used
    # on P2-curved TET/HEX/WEDGE geometry; MIXED / pyramid still fail loud.
    image_masks, image_signs = [], []
    image_planes = []
    if image is not None:
        _ivtx = vertex_counts
        if _ivtx not in ({4}, {8}, {6}):
            raise NotImplementedError(
                "radia.Solve: IMA image symmetry is wired for flat/Curve(2) pure-TET / pure-HEX / pure-WEDGE "
                "BDM1/BDM2 Gram; MIXED / pyramid reduced models are not supported.  Got vertex counts %s."
                % sorted(_ivtx))
        _planes = _image.parse_image_string(image)
        image_planes = list(_planes)
        # (2026-07-05) hex/wedge IMA now handles ANTISYMMETRIC (negative-sign, field-PERPENDICULAR) planes too:
        # the on-plane cut-face self-term is computed with the EXACT self-radial in the reflected block (the
        # QuadBlockHex/Wedge "R(host)==host -> self_pair" fix), so the large perpendicular cut-face charge
        # cancels exactly for sign -1 instead of the earlier ~1.5% hex / ~29% wedge quadrature residual.
        for axes, sign in _image.image_group(_planes):
            image_masks.append(int(sum(1 << a for a in axes)))
            image_signs.append(float(sign))
    # CYCLIC (N-fold rotational) reduction: solve ONE sector and let the Gram fold in the other N-1 poles as
    # rotated images about +z.  Unlike a mirror this is not an involution, so the C++ side maps eval points
    # through the INVERSE rotation; and unlike an infinite translational array the finite rotational sum is
    # unconditionally well posed (an infinite dipole lattice sum is only conditionally convergent -- that
    # shape dependence is the demagnetizing-factor phenomenon).  Charges are SCALARS under a rotation that
    # carries the magnetization with the geometry, so alternating N/S poles are just signs (-1)^k.
    image_rot_angle = []
    if isinstance(cyclic_periodic_boundaries, str):
        raise TypeError(
            "radia.Solve: cyclic_periodic_boundaries must be a pair of labels, "
            "not one string")
    cyclic_periodic_boundaries = (() if cyclic_periodic_boundaries is None
                                  else tuple(str(name) for name in
                                             cyclic_periodic_boundaries))
    labeled_periodic_boundaries = tuple(
        name for name in mesh.GetBoundaries()
        if name.startswith(("periodic_", "cyclic_")))
    n_fold = _image.check_cyclic_images(image_cyclic, image_cyclic_alternating)
    if n_fold is not None:
        image_masks, image_signs, image_rot_angle = _image.cyclic_image_terms(
            image_planes, n_fold, bool(image_cyclic_alternating))
        _image.check_half_sector(mesh, image_planes, n_fold)
    if cyclic_periodic_boundaries:
        if image_cyclic is None:
            raise ValueError(
                "radia.Solve: cyclic_periodic_boundaries requires image_cyclic=N")
        if len(cyclic_periodic_boundaries) != 2 or (
                cyclic_periodic_boundaries[0] == cyclic_periodic_boundaries[1]):
            raise ValueError(
                "radia.Solve: cyclic_periodic_boundaries must name two distinct "
                "rotation-related sector faces")
        if image_cyclic_alternating:
            raise NotImplementedError(
                "radia.Solve: connected antiperiodic HDiv sectors are not yet "
                "wired; FFAG guide-field sectors use periodic traces")
        if vertex_counts != {8}:
            raise NotImplementedError(
                "radia.Solve: connected cyclic periodic traces are currently "
                "wired for pure HEX BDM1/BDM2")
    if image_cyclic is not None and set(labeled_periodic_boundaries).difference(
            cyclic_periodic_boundaries or ()):
        raise ValueError(
            "radia.Solve: image_cyclic mesh has azimuthal periodic/cyclic "
            "boundary labels %s; pass cyclic_periodic_boundaries=(min,max) "
            "so the HDiv traces are identified and the seam charge is removed"
            % (labeled_periodic_boundaries,))
    # The flat nonlinear path uses the same high-order Gram as the curved path.  The symmetric energy-Newton
    # is Gram-agnostic and consumes only H.matvec plus the C++ mass-Riesz solve.
    if int(order) > 2:
        # order<=2 uses the EXACT analytic-moment charge potential (machine precision).  For order>=3 the C++
        # Gram falls back to the Duffy singular quadrature (PhiInner -> PhiAtHO_Duffy), which is ~1e-3 accurate
        # -- fine for curved-panel field evaluation, but NOT for the order>=3 MATERIAL solve: the ill-
        # conditioned high-degree monomial basis (cond(B)^2 in N=B^T G B) amplifies the ~1e-3 entry error so
        # the demag spectrum escapes [0,1].  A clean order>=3 material solve needs machine-precision entries
        # (the analytic moments extended with TetMoment2 / degree-3 surface moments), not the Duffy.  Fail loud
        # (No-Fallbacks) until that lands.  [[hdiv-vim-sauter-schwab-cg]]
        raise NotImplementedError(
            "radia.Solve: order>2 material solve is not yet production-clean -- order in {1,2} is exact "
            "(analytic moments); the order>=3 Duffy quadrature is only ~1e-3 and the ill-conditioned "
            "high-degree basis makes the demag spectrum leave [0,1]. Use order in {1,2}.")
    laws = bh_table if bh_table is not None else mu_r
    regional = isinstance(laws, dict) and _material_interface(mesh, laws) is not None
    coordinates = None
    region_signature = None
    if regional:
        if order != 1 or vertex_counts != {4} or curve_order is not None or mesh.GetCurveOrder() != 1:
            raise NotImplementedError("Regional HDiv traces require order-1 affine tetrahedra")
        if image is not None or image_cyclic is not None or lattice_byte_limit is not None:
            raise NotImplementedError("Regional HDiv traces require an unreduced mesh")
        if nonlinear_solver not in ("energy-newton", "picard-energy") and bh_table is not None:
            raise NotImplementedError("Regional nonlinear HDiv requires energy Newton")
        from ._regional import _law_groups, _regional_hdiv

        labels = tuple(dict.fromkeys(mesh.GetMaterials()))
        missing = sorted(set(labels) - set(laws))
        if missing:
            raise ValueError(f"Missing HDiv laws for regions {missing}")
        region_signature = tuple(_law_groups(laws, labels).items())
    _gp = _resolve_gram_params(gram_eps=gram_eps, far_quad=far_quad, ho_far_factor=ho_far_factor)
    eff_eps = _gp["eps"]; eff_far = _gp["far_quad"]; eff_hofar = _gp["ho_far_factor"]
    t_before_fes = time.perf_counter()
    operator_reused = operator_cache is not None
    if operator_reused:
        if not isinstance(operator_cache, dict):
            raise TypeError("radia.Solve: internal operator cache must be owned by radia.SoftIron")
        expected = dict(mesh=mesh, order=int(order), curve_order=curve_order, image=image,
                        image_cyclic=image_cyclic,
                        image_cyclic_alternating=bool(image_cyclic_alternating),
                        cyclic_periodic_boundaries=cyclic_periodic_boundaries,
                        vertex_counts=frozenset(vertex_counts), gram_backend=gram_backend,
                        exact_dense_memory_mb=exact_dense_memory_mb,
                        nonlinear=bool(bh_table is not None), region_signature=region_signature)
        for key, value in expected.items():
            cached = operator_cache.get(key)
            matches = (cached is value) if key == "mesh" else (cached == value)
            if not matches:
                raise ValueError(
                    "radia.Solve: prepared operator mismatch for %s (cached=%r, requested=%r)"
                    % (key, cached, value))
        fes = operator_cache["fes"]
        coordinates = operator_cache.get("coordinates")
        H = operator_cache["charge_gram"]
        n_face = int(operator_cache["n_face"])
        n_el = int(operator_cache["n_el"])
        n_charge = int(operator_cache["n_charge"])
        symmetry_constrained_dofs = tuple(
            operator_cache.get("symmetry_constrained_dofs", ()))
        periodic_slave_dofs = tuple(
            operator_cache.get("periodic_slave_dofs", ()))
        t_before_charge_gram = t_before_fes
        t_after_charge_gram = t_before_fes
        charge_build_timings = {}
    else:
        if curve_order is not None:
            # CURVED (isoparametric P2) demag solve: curve the geometry, then the curved-Duffy charge Gram.
            if int(curve_order) != 2:
                raise NotImplementedError("radia.Solve: only curve_order=2 (isoparametric P2) is wired.")
            _require_curve_order(mesh, int(curve_order), "radia.Solve")
        (fes, symmetry_constrained_dofs,
         periodic_slave_dofs) = _hdiv_space_with_image_constraints(
            mesh, order, image_planes, cyclic_periodic_boundaries)
        if regional:
            fes, coordinates = _regional_hdiv(fes, laws, labels)
        t_before_charge_gram = time.perf_counter()
        if lattice_byte_limit is not None:
            from ._lattice import _build_lattice_charge_gram

            B, H, M_mass = _build_lattice_charge_gram(
                fes, lattice_byte_limit, configured=True,
            )
            charge_build_timings = {}
        else:
            B, H, M_mass = build_charge_gram(
                fes, eps=eff_eps, leafsize=leaf, eta=eta,
                far_quad=eff_far, ho_far_factor=eff_hofar,
                curve_order=(int(curve_order) if curve_order is not None else None),
                curve_gauss=int(curve_gauss), nonlinear=bh_table is not None,
                image_masks=image_masks, image_signs=image_signs,
                image_rot_angle=image_rot_angle,
                excluded_boundaries=cyclic_periodic_boundaries,
                gram_backend=gram_backend,
                exact_dense_memory_mb=exact_dense_memory_mb,
                hex_glpair_n=hex_glpair_n, hex_glpair_affine_n=hex_glpair_affine_n,
                _materialize_mass=False, internal_interfaces=regional)
            charge_build_timings = dict(getattr(build_charge_gram, "last_timings", {}) or {})
        t_after_charge_gram = time.perf_counter()
        n_face = fes.ndof
        n_el = mesh.GetNE(ng.VOL)
        n_charge = B.shape[0]
        del B, M_mass
    preconditioner_requested = preconditioner
    preconditioner, preconditioner_policy = _resolve_highorder_preconditioner(
        preconditioner,
        nonlinear=bh_table is not None,
        nonlinear_solver=nonlinear_solver,
        vertex_counts=vertex_counts,
        n_face=n_face,
    )
    # The linear Galerkin systems consume the assembled weak load directly.
    # Nonlinear schemes that use projected fields retain the cached geometry
    # Riesz map and share its factor with the native Krylov preconditioner.
    source_rhs = ng.LinearForm(fes)
    source_rhs += H_ext * fes.TestFunction() * ng.dx
    source_rhs.Assemble()
    weak_load = _f64(source_rhs.vec.FV().NumPy())
    if bh_table is not None and coordinates is None:
        h_ext = np.asarray(H.apply_configured_mass_riesz(weak_load), dtype=float)
    t_after_projection = time.perf_counter()

    def N_apply(v):
        return np.asarray(H.apply_configured_demag(_f64(v), True), float)

    if operator_reused:
        D = float(operator_cache["demag"])
        cached_stats = operator_cache.get("hmat_stats")
        hmat_stats = None if cached_stats is None else dict(cached_stats)
    else:
        gfMu = ng.GridFunction(fes)
        gfMu.Set(ng.CoefficientFunction((0, 0, 1)))
        mu = gfMu.vec.FV().NumPy().copy()
        denom = float(mu @ _geometry_mass_apply(H, mu))
        D = float((mu @ N_apply(mu)) / denom)
        hmat_stats = (dict(H.stats()) if gram_backend == "hmat" and hasattr(H, "stats")
                      else None)
        if hmat_stats is not None and hasattr(H, "hex_state_breakdown"):
            try:
                _hex_diag = H.hex_state_breakdown()
                if "hexUniformAffineCells" in _hex_diag:
                    hmat_stats["hex_uniform_affine_cells"] = bool(_hex_diag["hexUniformAffineCells"])
                if "hexUniformTransHosts" in _hex_diag:
                    hmat_stats["hex_uniform_trans_hosts"] = bool(_hex_diag["hexUniformTransHosts"])
            except Exception:
                pass
        operator_cache = dict(
            mesh=mesh, order=int(order), curve_order=curve_order, image=image,
            image_cyclic=image_cyclic,
            image_cyclic_alternating=bool(image_cyclic_alternating),
            cyclic_periodic_boundaries=cyclic_periodic_boundaries,
            vertex_counts=frozenset(vertex_counts), gram_backend=gram_backend,
            exact_dense_memory_mb=exact_dense_memory_mb,
            nonlinear=bool(bh_table is not None), region_signature=region_signature, coordinates=coordinates,
            fes=fes, charge_gram=H, n_face=int(n_face), n_el=int(n_el),
            n_charge=int(n_charge), demag=float(D),
            hmat_stats=(None if hmat_stats is None else dict(hmat_stats)),
            symmetry_constrained_dofs=tuple(symmetry_constrained_dofs),
            periodic_slave_dofs=tuple(periodic_slave_dofs),
            build_timings=dict(charge_build_timings))
    t_after_demag_probe = time.perf_counter()

    cone_route = _uses_hdiv_cone_solver(nonlinear_solver, preconditioner_requested, newton_compensated_memory_mb,
                                        newton_continuation, newton_cg_x0, newton_warmstart)
    if bh_table is not None and cone_route:
        preconditioner = "mass-riesz"
        if preconditioner_requested == "auto":
            preconditioner_policy = "auto:constrained-energy"
    t_solve = time.perf_counter()
    _clear_cpp_solve_timings()
    _clear_nonlinear_solve_stats()
    setup_wall_s = t_solve - t_total
    if bh_table is None and not isinstance(mu_r, dict):
        # Per-region and nonlinear solves replace the mutable material mass on
        # the persistent C++ operator.  A later scalar-mu load case needs the
        # immutable geometry mass again.  The C++ call is a no-op while the
        # geometry mass is already active, preserving factor reuse for normal
        # uniform load sweeps.
        H.restore_geometry_mass_matrix()
    if coordinates is not None:
        from ._hdiv_material_operator import _solve_regional_hdiv

        m, iters, stats = _solve_regional_hdiv(
            fes, coordinates, laws, N_apply, source_rhs.vec.FV().NumPy().copy(),
            tol, maxit, nl_tol, nl_maxit, newton_tangent_reuse, preconditioner == "jacobi")
        if bh_table is not None:
            _capture_nonlinear_solve_stats(stats)
        solver_used = "regional-energy-newton" if bh_table is not None else "regional-cg"
    elif bh_table is not None:
        if preconditioner != "mass-riesz" and nonlinear_solver != "energy-newton":
            raise NotImplementedError("radia.Solve: nonlinear_solver=%r is wired only with "
                                      "preconditioner='mass-riesz' for now" % (nonlinear_solver,))
        if nonlinear_solver == "forward-newton":
            # These options steer only the energy-Newton route; ignoring them
            # would report a forward solve the caller did not request.
            for _nm, _val, _default in (
                    ("newton_warmstart", newton_warmstart, "none"),
                    ("newton_continuation", newton_continuation, 1),
                    ("newton_tangent_reuse", newton_tangent_reuse, True),
                    ("newton_cg_x0", newton_cg_x0, False)):
                if _val != _default:
                    raise ValueError("radia.Solve: %s is not supported by forward-newton "
                                     "(got %r; leave it at %r)" % (_nm, _val, _default))
            from ._forward_newton import solve_forward_newton
            m, iters, stats = solve_forward_newton(
                mesh, fes, bh_table, H, h_ext, tol=newton_inner_tol,
                maxit=maxit, nl_tol=nl_tol, nl_maxit=nl_maxit)
            _capture_nonlinear_solve_stats(stats)
            solver_used = "forward-newton-ngsolve"
        elif nonlinear_solver == "picard-mass-riesz":
            m, iters = _solve_nonlinear_picard_mass_riesz_cpp(mesh, fes, bh_table, H, n_face, h_ext,
                                                              tol, maxit, nl_maxit, nl_tol)
            solver_used = "picard-mass-riesz-cpp"
        elif nonlinear_solver == "picard-energy":
            m0, it0 = _solve_nonlinear_picard_mass_riesz_cpp(mesh, fes, bh_table, H, n_face, h_ext,
                                                             tol, maxit, min(nl_maxit, 12),
                                                             max(nl_tol, 1e-2),
                                                             require_convergence=False)
            m, it1 = _solve_static_material(mesh, fes, bh_table, H, n_face, h_ext,
                                                 tol, maxit, nl_maxit, nl_tol, m0=m0,
                                                 inner_tol=newton_inner_tol,
                                                 warmstart="linear",
                                                 continuation_steps=newton_continuation,
                                                 tangent_reuse=newton_tangent_reuse,
                                                 cg_x0=bool(newton_cg_x0),
                                                 inner_preconditioner=preconditioner,
                                                 compensated_memory_mb=newton_compensated_memory_mb)
            iters = int(it0) + int(it1)
            solver_used = "picard-energy-cpp"
        else:                                                   # energy-Newton on the same charge Gram
            if newton_warmstart not in ("linear", "picard", "none"):
                raise ValueError("radia.Solve: newton_warmstart must be 'linear', 'picard', or 'none' "
                                 "(got %r)" % (newton_warmstart,))
            m0 = None
            warm_iters = 0
            if newton_warmstart == "picard":
                m0, warm_iters = _solve_nonlinear_picard_mass_riesz_cpp(
                    mesh, fes, bh_table, H, n_face, h_ext, tol, maxit,
                    min(nl_maxit, 8), max(nl_tol, 5e-3), require_convergence=False)
            m, iters = _solve_static_material(
                mesh, fes, bh_table, H, n_face, h_ext, tol, maxit, nl_maxit, nl_tol, m0=m0,
                inner_tol=newton_inner_tol, warmstart=newton_warmstart,
                continuation_steps=newton_continuation, tangent_reuse=newton_tangent_reuse,
                cg_x0=bool(newton_cg_x0), inner_preconditioner=(
                    "reference-diagonal" if cone_route and preconditioner_requested == "auto" else preconditioner),
                compensated_memory_mb=newton_compensated_memory_mb)
            iters = int(warm_iters) + int(iters)
            solver_used = "energy-newton-cpp"
            if cone_route and preconditioner_requested == "auto":
                preconditioner = _LAST_NONLINEAR_SOLVE_STATS["nonlinear_inner_preconditioner"]
            if _LAST_NONLINEAR_SOLVE_STATS.get("nonlinear_tangent_diagonal_used"):
                preconditioner_policy += ":tangent-scaled"
    elif isinstance(mu_r, dict):                                # per-region linear: W = 1/chi-weighted HDiv mass
        W = _build_invchi_mass(mesh, fes, mu_r, n_face)
        if preconditioner == "jacobi":
            m, iters = _solve_linear_jacobi_cpp(H, W, n_face, weak_load, 1.0, tol, maxit)
            solver_used = "jacobi-cg"
        else:
            m, iters = _solve_linear_W_cpp(H, W, n_face, weak_load, tol, maxit)
            solver_used = "mass-riesz-cg"
    else:                                                       # uniform-scalar linear
        chi = float(mu_r) - 1.0
        if chi <= 0.0:
            raise ValueError("radia.Solve: mu_r must be > 1 (got %r)" % (mu_r,))
        if preconditioner == "jacobi":
            m, iters = _solve_linear_jacobi_cpp(H, None, n_face, weak_load, 1.0 / chi, tol, maxit)
            solver_used = "jacobi-cg"
        else:
            m, iters = _solve_linear_mass_riesz_cpp(H, n_face, weak_load, chi, tol, maxit)
            solver_used = "mass-riesz-cg"
    solve_wall_s = time.perf_counter() - t_solve
    cpp_solve_timings = dict(_LAST_CPP_SOLVE_TIMINGS)
    t_post = time.perf_counter()

    gfM = ng.GridFunction(fes); gfM.vec.FV().NumPy()[:] = m
    vol_el = np.asarray(ng.Integrate(ng.CoefficientFunction(1.0), mesh, element_wise=True), float)
    M_el = np.vstack([
        np.asarray(ng.Integrate(gfM[i], mesh, element_wise=True), float) / vol_el
        for i in range(3)
    ]).T.copy()
    vol = float(np.sum(vol_el))
    M_avg_reduced = np.average(M_el, axis=0, weights=vol_el)   # raw REDUCED-domain average
    # With image= (a symmetry-reduced solve), the raw average above is over the REDUCED domain only.  A
    # magnetization component that is ODD across an image mirror plane (e.g. Mx across a '+x' plane) integrates
    # to a nonzero ONE-SIDED value over the reduced half/quarter/octant, but that value CANCELS exactly against
    # its mirror image in the full domain -- so comparing the raw reduced average to a full-model average is a
    # category error (it is the source of the apparent "+x-z 15% transverse error", which is NOT a Gram bug:
    # the demag/energy matches the full model to ~5e-6).  Report the physical FULL-DOMAIN average as `M_avg`:
    # component c survives iff it is EVEN under every image plane a (normal-to-plane parity = -sign_a,
    # tangential parity = +sign_a; sign +1 symmetric/field-parallel, -1 antisymmetric/field-perpendicular),
    # otherwise its full-domain average is exactly 0.  The raw reduced average stays available as M_avg_reduced.
    M_avg = M_avg_reduced.copy()
    if image is not None:
        for _c in range(3):
            for _a, _s in _image.parse_image_string(image):
                if ((-_s) if _c == _a else _s) < 0:      # component c odd across plane a -> cancels in full domain
                    M_avg[_c] = 0.0
                    break
    if image_rot_angle:
        # image_cyclic=N: the full ring is the solved sector plus its N-1
        # rotated (and, alternating, sign-flipped) copies of equal volume, so
        # the physical average is their mean -- in-plane components cancel
        # around a ring, and every component for most alternating patterns.
        total = M_avg_reduced.copy()
        for _mask, _sign, _angle in zip(image_masks, image_signs, image_rot_angle):
            _c, _s = math.cos(_angle), math.sin(_angle)
            _rotated = np.array([_c*M_avg_reduced[0] - _s*M_avg_reduced[1],
                                 _s*M_avg_reduced[0] + _c*M_avg_reduced[1], M_avg_reduced[2]])
            total += _sign*np.where([_mask & 1, _mask & 2, _mask & 4], -_rotated, _rotated)
        M_avg = total/(len(image_rot_angle) + 1)
    result_type = _LazyFieldResult if int(order) in (1, 2) else _OperatorBackedResult
    out = result_type(
               M=M_el, M_avg=M_avg, gfM=gfM, iters=int(iters), demag=D, ndof=n_face, n_el=n_el,
               n_charge=n_charge, nonlinear=bh_table is not None, linear_solver=solver_used,
               preconditioner=preconditioner, preconditioner_requested=preconditioner_requested,
               preconditioner_policy=preconditioner_policy,
               order=int(order), curve_order=curve_order, image=image,
               gram_backend=gram_backend,
               exact_dense_normalized_gram=bool(
                   getattr(H, "uses_exact_dense_normalized_gram", False)),
               operator_reused=bool(operator_reused),
               symmetry_constrained_dofs=len(symmetry_constrained_dofs), setup_wall_s=setup_wall_s,
               periodic_slave_dofs=len(periodic_slave_dofs),
               cyclic_periodic_boundaries=cyclic_periodic_boundaries,
               solve_wall_s=solve_wall_s, post_wall_s=time.perf_counter() - t_post,
               total_wall_s_internal=time.perf_counter() - t_total,
               fes_wall_s=t_before_charge_gram - t_before_fes,
               charge_gram_wall_s=t_after_charge_gram - t_before_charge_gram,
               charge_basis_wall_s=charge_build_timings.get("charge_basis_wall_s"),
               charge_gram_cpp_wall_s=charge_build_timings.get("charge_gram_cpp_wall_s"),
               hex_state_check_wall_s=charge_build_timings.get("hex_state_check_wall_s"),
               projection_wall_s=t_after_projection - t_after_charge_gram,
               demag_probe_wall_s=t_after_demag_probe - t_after_projection,
               operator_cache=operator_cache)
    out["_charge_gram"] = H
    out["_m_coefficients"] = np.ascontiguousarray(m, dtype=np.float64)
    out["_images"] = tuple(zip(image_masks, image_signs, image_rot_angle or [0.0] * len(image_masks), strict=True))
    out["_magnetization_sources"] = tuple(magnetization_sources)
    out["magnetization_source_count"] = len(magnetization_sources)
    for _k, _v in charge_build_timings.items():
        out.setdefault(_k, _v)
    if cpp_solve_timings:
        out["cpp_solve_timings"] = cpp_solve_timings
        for _k, _v in cpp_solve_timings.items():
            out.setdefault(_k, _v)
    if _LAST_NONLINEAR_SOLVE_STATS:
        out["nonlinear_solve_stats"] = dict(_LAST_NONLINEAR_SOLVE_STATS)
        for _k, _v in _LAST_NONLINEAR_SOLVE_STATS.items():
            out.setdefault(_k, _v)
    if image is not None or image_rot_angle:
        out["M_avg_reduced"] = M_avg_reduced
    if hmat_stats is not None:
        out["hmat_stats"] = hmat_stats
    out["post_wall_s"] = time.perf_counter() - t_post
    out["total_wall_s_internal"] = time.perf_counter() - t_total
    return out


def _build_invchi_mass(mesh, fes, mu_r, n_face):
    """The 1/chi-weighted HDiv mass M_{1/chi} = INT (1/chi(x)) u.v dx for the SYMMETRIC per-region Galerkin
    system A = M_{1/chi} + N (the CG-able all-C++ form -- see _solve_linear_W_cpp).  `mu_r` is a dict
    {material: mu_r} (each > 1).  Fail-loud (No-Fallbacks): every mesh material specified, each mu_r > 1."""
    mats = list(mesh.GetMaterials())
    missing = sorted(set(mats) - set(mu_r))
    if missing:
        raise ValueError("radia.Solve: mu_r dict missing region(s) %s; mesh materials are %s"
                         % (missing, mats))
    bad = {r: mu_r[r] for r in mats if float(mu_r[r]) <= 1.0}
    if bad:
        raise ValueError("radia.Solve: every region mu_r must be > 1 (got %s)" % bad)
    invchi_cf = mesh.MaterialCF(exact_keys({r: 1.0 / (float(mu_r[r]) - 1.0) for r in mats}))
    u, v = fes.TnT()
    a = ng.BilinearForm(fes); a += _rule_integrator(invchi_cf * (u * v), _material_rule_space(fes)); a.Assemble()
    return a.mat


def _solve_nonlinear_picard_mass_riesz_cpp(mesh, fes, bh_table, H, n_face, h_ext, cg_tol, cg_maxit,
                                           nl_maxit, nl_tol, require_convergence=True):
    """Secant-reluctivity Picard with the same C++ mass-Riesz W-CG as the linear HDiv path.

    This is the production nonlinear path inherited from the tet/mass-Riesz line: freeze the elementwise
    secant reluctivity nu_sec(|M|)=|H(M)|/|M|, solve the SPD Galerkin problem

        ( INT nu_sec(M_old) u.v dx + B^T G B ) m_new = M_mass h_ext

    by `solve_configured_linear_material_mass_riesz`, then refresh nu_sec from the inverse BH table.  It keeps the
    weak HDiv / NGSolve formulation (no scalar global chi shortcut) but avoids the energy-Newton tensor
    tangent and line search.  `energy-newton` remains available for hard saturation / robustness checks."""
    rhs_src = _geometry_mass_apply(H, h_ext)
    uf, vf = fes.TnT()
    gfM = ng.GridFunction(fes); l2 = ng.L2(mesh, order=0); gfNu = ng.GridFunction(l2)

    if isinstance(bh_table, dict):
        mats = list(mesh.GetMaterials())
        missing = sorted(set(mats) - set(bh_table))
        if missing:
            raise ValueError("radia.Solve: bh_table dict missing region(s) %s; mesh materials are %s"
                             % (missing, mats))
        region_names = list(bh_table)
        name_to_ridx = {nm: k for k, nm in enumerate(region_names)}
        region_fields = []
        elem_region = np.array([name_to_ridx[mesh[ng.ElementId(ng.VOL, i)].mat] for i in range(mesh.ne)],
                               dtype=int)
        invchi0_e = np.empty(mesh.ne)
        for ridx, nm in enumerate(region_names):
            arr = np.asarray(bh_table[nm], float)
            if arr.ndim != 2 or arr.shape[1] != 2:
                raise ValueError("radia.Solve: bh_table[%r] must be [[H,B], ...] (A/m, T)" % (nm,))
            f, _, _ = _bh_inverse_funcs(arr[:, 0], arr[:, 1])
            region_fields.append(f)
            _, nd0 = f(np.array([1e-12]))
            invchi0_e[elem_region == ridx] = max(float(nd0[0]), 1e-30)

        def _nu_sec_all(Mmag):
            out = np.empty_like(Mmag)
            for ridx, f in enumerate(region_fields):
                sel = elem_region == ridx
                if np.any(sel):
                    out[sel] = f(Mmag[sel])[0]
            return out
    else:
        arr = np.asarray(bh_table, float)
        if arr.ndim != 2 or arr.shape[1] != 2:
            raise ValueError("radia.Solve: bh_table must be [[H,B], ...] (A/m, T)")
        fields, _, _ = _bh_inverse_funcs(arr[:, 0], arr[:, 1])
        _, nd0 = fields(np.array([1e-12]))
        invchi0_e = np.full(mesh.ne, max(float(nd0[0]), 1e-30))

        def _nu_sec_all(Mmag):
            return fields(Mmag)[0]

    def _Mmag(m):
        gfM.vec.FV().NumPy()[:] = m
        gfn = ng.GridFunction(l2)
        gfn.Set(ng.sqrt(ng.InnerProduct(gfM, gfM) + 1e-30))
        return np.maximum(gfn.vec.FV().NumPy(), 1e-30)

    def _W_matrix(nu_vals):
        gfNu.vec.FV().NumPy()[:] = np.maximum(np.asarray(nu_vals, float), 1e-30)
        a = ng.BilinearForm(fes)
        a += _rule_integrator(gfNu * (uf * vf), _material_rule_space(fes))
        a.Assemble()
        return a.mat

    def _solve_W(W_matrix, x0=None):
        res = _h_solve_mass_riesz(
            H, W_matrix, int(n_face), 1.0, rhs_src, cg_tol, int(cg_maxit), x0=x0)
        _capture_cpp_solve_timings(res)
        it = int(res["iters"])
        if it >= int(cg_maxit):
            raise RuntimeError("radia.Solve (Picard mass-Riesz inner W-CG): did NOT converge in %d iters "
                               "(n_face=%d); tighten gram_eps or raise maxit." % (cg_maxit, n_face))
        return np.asarray(res["m"], float), it

    nu = np.maximum(invchi0_e, 1e-30)
    m = np.zeros(n_face, dtype=float)
    rel_step = float("inf")
    nit = 0
    stats = {
        "nonlinear_solver": "picard-mass-riesz",
        "nonlinear_picard_iters": 0,
        "nonlinear_material_relaxation": 0.7,
        "nonlinear_linear_inner_iters": 0,
    }
    # Damping the material coefficient rather than the solved field keeps every outer step an SPD Galerkin
    # solve while avoiding saturation ping-pong on steep tables.
    relax = 0.7

    def _apply(matrix, values):
        vector = matrix.CreateRowVector()
        vector.FV().NumPy()[:] = values
        result = matrix.CreateColVector()
        matrix.Mult(vector, result)
        return np.asarray(result.FV().NumPy(), dtype=float).copy()

    rhs_norm = float(np.linalg.norm(np.asarray(rhs_src, dtype=float))) + 1e-300
    relative_residual = float("inf")
    for it in range(int(nl_maxit)):
        nit = it + 1
        W_current = _W_matrix(nu)
        m_new, inner_iterations = _solve_W(
            W_current, x0=m if it > 0 else None
        )
        stats["nonlinear_picard_iters"] += 1
        stats["nonlinear_linear_inner_iters"] += int(inner_iterations)
        rel_step = float(np.linalg.norm(m_new - m)) / (float(np.linalg.norm(m_new)) + 1e-30)
        m = m_new
        nu_new = np.maximum(_nu_sec_all(_Mmag(m)), 1e-30)
        if rel_step < nl_tol:
            # A contraction close to one makes a tiny step coexist with a
            # large error.  The inner solve satisfies (W(nu) + N) m = b, so
            # the nonlinear residual at m is (W(nu(m)) - W(nu)) m.
            relative_residual = float(np.linalg.norm(
                _apply(_W_matrix(nu_new), m) - _apply(W_current, m))) / rhs_norm
            if relative_residual <= nl_tol:
                stats["nonlinear_final_rel_step"] = float(rel_step)
                stats["nonlinear_final_relative_residual"] = relative_residual
                stats["nonlinear_converged_final_stage"] = True
                _capture_nonlinear_solve_stats(stats)
                return m, nit
        nu = relax * nu_new + (1.0 - relax) * nu
    if nit:
        # Report the last iterate, even if an earlier finite residual was checked.
        relative_residual = float(np.linalg.norm(
            _apply(_W_matrix(nu_new), m) - _apply(W_current, m))) / rhs_norm
    stats["nonlinear_final_rel_step"] = float(rel_step)
    stats["nonlinear_final_relative_residual"] = relative_residual
    stats["nonlinear_converged_final_stage"] = False
    _capture_nonlinear_solve_stats(stats)
    if not require_convergence:
        return m, nit
    raise RuntimeError("radia.Solve (Picard mass-Riesz): did NOT converge -- rel step=%.2e, "
                       "relative residual=%.2e, nl_tol=%.1e after %d iters.  Try "
                       "nonlinear_solver='energy-newton' for the robust co-energy Newton path."
                       % (rel_step, relative_residual, nl_tol, nit))


def _refresh_energy_tangent(reuse, previous_residual, residual):
    return not reuse or previous_residual is None or residual > 0.1 * previous_residual


def _energy_armijo_line_search(m, dm, decrement, material_energy, linear_slope, curvature, evaluate_trial,
                               *, armijo=1e-4, minimum_step=1e-10, with_step=False):
    """Backtracking Armijo search on the energy change computed as a difference, not of two totals.

    E(m) = W(m) + 1/2 m.(N m) - rhs.m with N symmetric, so for a trial m + lam dm
      E(trial) - E(m) = [W(trial) - W(m)] + lam dm.(N m - rhs) + 1/2 lam^2 dm.(N dm).
    The quadratic and linear totals are each far larger than a late Newton decrease and nearly cancel;
    subtracting two totals leaves rounding jitter of the H-matrix apply that can exceed the Armijo bound
    by orders of magnitude. ``linear_slope`` = dm.(N m - rhs) and ``curvature`` = dm.(N dm) are formed
    once per direction. ``evaluate_trial(trial)`` returns (W(trial), E(trial), residual certified); a
    certified trial is accepted first, as before. Returns (lam, trial energy, backtracks) or
    (None, None, backtracks). With ``with_step``, also pass the exact trial fraction to the callback."""
    if not (np.isfinite(decrement) and decrement > 0 and np.isfinite(dm).all()
            and np.isfinite(material_energy) and np.isfinite(linear_slope) and np.isfinite(curvature)):
        return None, None, 0
    lam, backtracks = 1.0, 0
    while lam > minimum_step:
        trial = m + lam * dm
        trial_material, trial_energy, certified = (
            evaluate_trial(trial, lam) if with_step else evaluate_trial(trial))
        if certified:
            return lam, trial_energy, backtracks
        change = (trial_material - material_energy) + lam * linear_slope + 0.5 * lam * lam * curvature
        if np.isfinite(trial_energy) and np.isfinite(change) and change <= -armijo * lam * decrement:
            return lam, trial_energy, backtracks
        lam *= 0.5
        backtracks += 1
    return None, None, backtracks


class _StaticConeActivation(Exception):
    """An interior Newton trial reached an active material constraint."""

    def __init__(self, cone, feasible):
        self.cone = cone
        self.feasible = feasible


def _solve_static_material(mesh, fes, table, operator, ndof, h_ext, cg_tol, cg_maxit, nl_maxit,
                           nl_tol, *, m0, material_quadrature=None, **options):
    from ._hdiv_material_operator import _HDivConeEnergy, _solve_hdiv_cone

    if material_quadrature is not None:
        material_quadrature.cap_tangent = None
    mixed = isinstance(table, dict) and any(np.ndim(value) == 0 for value in table.values())
    if mixed:
        material = _HDivConeEnergy(fes, table, material_quadrature)
        initial = m0
    else:
        try:
            return _solve_nonlinear_energy_cpp(
                mesh, fes, table, operator, ndof, h_ext, cg_tol, cg_maxit, nl_maxit, nl_tol,
                m0=m0, material_quadrature=material_quadrature, **options)
        except _StaticConeActivation as activated:
            material, initial = activated.cone, activated.feasible
    state, iterations, stats = _solve_hdiv_cone(
        material, operator, _geometry_mass_apply(operator, h_ext),
        cg_tol, cg_maxit, nl_tol, nl_maxit, initial=initial,
        tangent_reuse=options["tangent_reuse"], diagonal=options["inner_preconditioner"] == "jacobi")
    if material_quadrature is not None and material.accepted is not None:
        # The adjoint differentiates the stationary problem, not the last penalty stage.
        stage = [sites.stationary(1e8) for sites in material.accepted]
        material.evaluate(state, stage)
        samples = ng.GridFunction(material_quadrature.tensor_samples.space)
        samples.vec.FV().NumPy().reshape(9, -1)[:, material.bounded] = stage[0].cap_tensor().reshape(-1, 9).T
        material_quadrature.cap_tangent = samples.Reshape((3, 3))
    _capture_nonlinear_solve_stats(stats)
    return state, iterations


def _solve_nonlinear_energy_cpp(mesh, fes, bh_table, H, n_face, h_ext, cg_tol, cg_maxit,
                                nl_maxit, nl_tol, m0=None, *, inner_tol="auto", warmstart="linear",
                                continuation_steps=1, tangent_reuse=True, cg_x0=False,
                                inner_preconditioner="mass-riesz", compensated_memory_mb=0,
                                material_quadrature=None):
    """SYMMETRIC ENERGY-NEWTON with an all-C++ inner solve -- the production nonlinear soft-iron path (brings
    the nonlinear solve to C++ parity with the linear mass-Riesz CG; the default for iron-only nonlinear,
    replacing the former Python nonlinear Newton path).

    Co-energy / reluctivity form -- SYMMETRIC + M_mass^-1-free.  The co-energy functional
      E(m) = INT W_co(|M|) dx + 1/2 m.(N m) - (M_mass h_ext).m   (M = the flux field of m; W_co = INT H dM)
    is CONVEX; its gradient is the residual
      R(m) = INT H(M).v dx + N m - M_mass h_ext    (H(M) = the INVERSE-BH reluctance field, H = nu_sec M)
    and its Hessian (the Newton Jacobian) is SYMMETRIC
      J = W_tan + N,  W_tan = INT nu_d u.v dx  (nu_d = dH/dM = (dM/dH)^-1 differential reluctivity tensor),
    so each Newton step  (W_tan + N) dm = -R  is solved by the EXISTING C++ symmetric W-CG
    (`solve_configured_linear_material_mass_riesz`: W = W_tan as both the system mass AND the mass-Riesz sparsecholesky
    preconditioner; N via the symmetric charge-Gram H-matvec).  For large exploratory scaling runs,
    `inner_preconditioner="jacobi"` switches only the inner W-CG preconditioner to the exact diagonal of
    (W+N), avoiding per-CG sparsecholesky solves.  No SciPy linear solve and no M_mass^-1 are used.

    Globalization: a chi0 (zero-field) LINEAR W-CG warmstart; an Armijo line search on the CONVEX ENERGY E
    (the merit -- ||R|| stalls in saturation where the inverse-BH
    H(M) blows up, but E keeps decreasing), tested on the energy change formed directly from the material
    difference and the symmetric quadratic expansion (`_energy_armijo_line_search`), never as the difference
    of two energy totals whose rounding exceeds a late Newton decrease; a HARD-SATURATION BARRIER in the
    inverse BH (M cannot exceed Msat) that repels the M-iterates from the unphysical |M| > Mmax region. Convergence requires the
    assembled nonlinear residual relative to the fixed stage source (or initial residual for zero source).
    A rejected or settled step cannot certify convergence. Single-region (scalar
    bh_table) AND per-region (dict) iron; prescribed fixed-M sources enter through h_ext before this
    constitutive solve.  CALLER opens TaskManager."""
    from ._nonlinear import _EnergyMaterialQuadrature
    compensated_memory_mb = _checked_compensated_memory_mb(compensated_memory_mb)
    if compensated_memory_mb and inner_preconditioner != "mass-riesz":
        raise ValueError("radia.Solve: compensated arithmetic requires explicit mass-riesz preconditioning")

    rhs_src = _geometry_mass_apply(H, h_ext)
    Id = ng.Id(3); uf, vf = fes.TnT()
    l2 = ng.L2(mesh, order=0)
    material = material_quadrature or _EnergyMaterialQuadrature(fes, bh_table)
    from ._hdiv_material_operator import _HDivConeEnergy

    cone = _HDivConeEnergy(fes, bh_table, material)

    def _feasible(trial):
        cone.sample(trial)
        sites, caps, _ = cone._cone_sites()
        return bool(np.all(np.einsum("ij,ij->i", sites, sites) < caps * caps))

    def _N_apply(v):
        if compensated_memory_mb:
            return np.asarray(H._apply_configured_demag_compensated(_f64(v), int(compensated_memory_mb)), float)
        return np.asarray(H.apply_configured_demag(_f64(v), True), float)

    def _bH(H_cf):
        lf = ng.LinearForm(fes); lf += H_cf * vf * material.measure; lf.Assemble()
        return lf.vec.FV().NumPy().copy()

    def _W_matrix(weight_cf, tensor):
        a = ng.BilinearForm(fes)
        form = ng.InnerProduct(weight_cf * uf, vf) if tensor else weight_cf * uf * vf
        a += material.bilinear_integrator(form)
        a.Assemble()
        return a.mat

    def _matrix_diagonal(matrix):
        rows, cols, values = map(np.asarray, matrix.COO())
        diagonal = np.zeros(n_face)
        entries = rows == cols
        diagonal[rows[entries].astype(np.intp)] = values[entries]
        return diagonal

    if inner_preconditioner == "reference-diagonal":
        reference_diagonal = _matrix_diagonal(_W_matrix(1.0, tensor=False))
        if not np.isfinite(reference_diagonal).all() or np.any(reference_diagonal <= 0.0):
            raise RuntimeError("Invalid reference mass diagonal")

    if inner_preconditioner not in ("mass-riesz", "jacobi", "reference-diagonal"):
        raise ValueError("radia.Solve: unsupported energy-newton inner preconditioner "
                         "(got %r)" % (inner_preconditioner,))

    def _solve_W(W_matrix, rhs, *, tol_override=None, x0=None,
                 context="unspecified", compensated_memory_mb=0, configure_mass=True):
        solve_tol = float(cg_tol if tol_override is None else max(float(cg_tol), float(tol_override)))
        if inner_preconditioner == "reference-diagonal":
            tangent_diagonal = _matrix_diagonal(W_matrix)
            if not np.isfinite(tangent_diagonal).all() or np.any(tangent_diagonal <= 0.0):
                raise RuntimeError("Invalid energy-Newton tangent diagonal")
            # The reference floor preserves scaling when demag dominates.
            # Locally stiff material in saturation needs the actual tangent scale.
            diagonal = np.maximum(reference_diagonal, tangent_diagonal)
            if np.any(tangent_diagonal > reference_diagonal):
                stats["nonlinear_tangent_diagonal_used"] = True
            x = np.zeros_like(rhs) if x0 is None else x0.copy()
            operand = W_matrix.CreateColVector()
            output = W_matrix.CreateRowVector()

            def apply(v):
                operand.FV().NumPy()[:] = v
                W_matrix.Mult(operand, output)
                return output.FV().NumPy() + _N_apply(v)

            residual = rhs.copy() if x0 is None else rhs - apply(x)
            reference = float(rhs @ rhs)
            target = solve_tol * solve_tol * reference
            if float(residual @ residual) <= target:
                return x, 0
            z = residual / diagonal
            direction = z.copy()
            rz = float(residual @ z)
            for iteration in range(1, cg_maxit + 1):
                q = apply(direction)
                pq = float(direction @ q)
                if not (np.isfinite(pq) and np.isfinite(rz) and pq > 0 and rz > 0):
                    raise RuntimeError("Reference-diagonal PCG lost positive definiteness")
                alpha = rz / pq
                x += alpha * direction
                residual -= alpha * q
                if float(residual @ residual) <= target:
                    residual = rhs - apply(x)
                    if float(residual @ residual) <= target:
                        return x, iteration
                    z = residual / diagonal
                    direction[:] = z
                    rz = float(residual @ z)
                    continue
                z = residual / diagonal
                rz_next = float(residual @ z)
                direction *= rz_next / rz
                direction += z
                rz = rz_next
            raise RuntimeError("Reference-diagonal PCG failed true residual convergence")
        configured_mass = W_matrix if configure_mass else None
        if inner_preconditioner == "jacobi":
            res = _h_solve_auto_prec(
                H, configured_mass, int(n_face), 1.0, rhs, solve_tol, int(cg_maxit), x0=x0)
        else:
            res = _h_solve_mass_riesz(
                H, configured_mass, int(n_face), 1.0, rhs, solve_tol, int(cg_maxit), x0=x0,
                compensated_memory_mb=int(compensated_memory_mb))
        _capture_cpp_solve_timings(res)
        it = int(res["iters"])
        if it >= int(cg_maxit):
            error = RuntimeError(
                "radia.Solve (energy-Newton inner W-CG): did NOT converge in %d iters "
                "(n_face=%d, context=%s, target=%.3e, preconditioner=%s); "
                "inspect tangent conditioning, Gram accuracy and the iteration limit."
                % (it, n_face, context, solve_tol, inner_preconditioner))
            error.linear_context = str(context)
            error.linear_iterations = it
            error.linear_requested_tolerance = solve_tol
            error.linear_preconditioner = str(inner_preconditioner)
            raise error
        return np.asarray(res["m"], float), it

    def _energy(m, rhs):                        # E(m) = INT W_co(|M|) dx + 1/2 m.Nm - rhs.m
        return material.update(m) + 0.5 * float(m @ _N_apply(m)) - float(rhs @ m)

    def _line_search(m, dm, rhs, decrement, material_energy, N_m):
        def evaluate(trial):
            if not _feasible(trial):
                raise _StaticConeActivation(cone, m)
            trial_material = material.update(trial)
            N_trial = _N_apply(trial)
            trial_energy = trial_material + 0.5 * float(trial @ N_trial) - float(rhs @ trial)
            # Accept a fresh original-equation certificate, never a small step
            # or an energy plateau, as convergence evidence.
            trial_R = _bH(material.field) + N_trial - rhs
            certified = bool(np.isfinite(trial_energy) and np.isfinite(trial_R).all()
                             and float(np.linalg.norm(trial_R)) <= nl_tol * residual_scale)
            if certified:
                stats["nonlinear_residual_certified_trials"] = (
                    stats.get("nonlinear_residual_certified_trials", 0) + 1)
            return trial_material, trial_energy, certified

        if not (np.isfinite(decrement) and decrement > 0 and np.isfinite(dm).all()):
            return None, None, 0
        return _energy_armijo_line_search(
            m, dm, decrement, material_energy, float(dm @ (N_m - rhs)), float(dm @ _N_apply(dm)), evaluate)

    def _forcing_tol(prev_rel_step, stage_final):
        if inner_tol in (None, "fixed"):
            return float(cg_tol)
        if inner_tol == "auto":
            if not stage_final:
                return max(float(cg_tol), 1e-3)
            if not np.isfinite(prev_rel_step):
                return max(float(cg_tol), 1e-3)
            return max(float(cg_tol), min(1e-3, 0.25 * max(float(prev_rel_step), float(nl_tol))))
        return max(float(cg_tol), float(inner_tol))

    nstage = max(1, int(continuation_steps))
    if warmstart not in ("linear", "picard", "none"):
        raise ValueError("radia.Solve: warmstart must be 'linear', 'picard', or 'none' (got %r)" % (warmstart,))
    stats = {
        "nonlinear_inner_preconditioner": inner_preconditioner,
        "nonlinear_inner_tol": inner_tol,
        "nonlinear_continuation_steps": int(nstage),
        "nonlinear_tangent_reuse": bool(tangent_reuse),
        "nonlinear_cg_x0": bool(cg_x0),
        "nonlinear_newton_iters": 0,
        "nonlinear_warmstart_solves": 0,
        "nonlinear_linear_inner_iters": 0,
        "nonlinear_line_search_backtracks": 0,
        "nonlinear_tangent_assemblies": 0,
        "nonlinear_tangent_reuses": 0,
        "nonlinear_fresh_tangent_retries": 0,
        "nonlinear_material_quadrature_order": material.order,
        "nonlinear_convergence_mode": "running",
        "nonlinear_line_search_exhausted": False,
        "nonlinear_residual_tolerance": float(nl_tol),
    }
    alphas = np.linspace(1.0 / nstage, 1.0, nstage)
    invchi0 = None
    m0_provided = m0 is not None
    m = np.asarray(m0, float).copy() if m0_provided else np.zeros(n_face, dtype=float)
    if m0_provided and nstage > 1:
        m *= float(alphas[0])
    dm_prev = None
    total_nit = 0
    final_rel_step = float("inf")
    final_settled = 0
    converged_final = False
    relative_residual = float("inf")

    for istage, alpha in enumerate(alphas):
        rhs_stage = float(alpha) * rhs_src
        stage_final = istage == len(alphas) - 1
        if not m0_provided and istage == 0 and warmstart == "linear" and np.any(rhs_stage):
            # chi0 (zero-field) LINEAR warmstart: (M_{1/chi0} + N) m = M_mass h_ext.
            invchi0 = ng.GridFunction(l2)
            invchi0.Set(material.initial_reluctivity)
            m, it0 = _solve_W(
                _W_matrix(invchi0, tensor=False), rhs_stage, tol_override=max(cg_tol, 1e-6),
                context="linear_warmstart_stage_1", compensated_memory_mb=compensated_memory_mb)
            stats["nonlinear_warmstart_solves"] += 1
            stats["nonlinear_linear_inner_iters"] += int(it0)

        if not _feasible(m):
            raise _StaticConeActivation(cone, np.zeros_like(m))
        converged = False
        settled = 0
        rel_step = float("inf")
        E = _energy(m, rhs_stage)
        Ebest = E
        mbest = m.copy()
        cached_W = None
        previous_residual = None
        residual_scale = None
        for it in range(int(nl_maxit)):
            total_nit += 1
            stats["nonlinear_newton_iters"] += 1
            material_energy = material.update(m)
            H_cf, nud = material.field, material.tangent
            N_m = _N_apply(m)
            R = _bH(H_cf) + N_m - rhs_stage
            if not np.isfinite(R).all() or not np.isfinite(E):
                raise RuntimeError("radia.Solve (energy-Newton): non-finite residual or energy")
            if residual_scale is None:
                residual_scale = float(np.linalg.norm(rhs_stage))
                if residual_scale == 0:
                    residual_scale = max(float(np.linalg.norm(R)), np.finfo(float).tiny)
            relative_residual = float(np.linalg.norm(R)) / residual_scale
            if relative_residual <= nl_tol:
                converged = True
                rel_step = 0.0 if not np.isfinite(rel_step) else rel_step
                break
            rebuild = _refresh_energy_tangent(tangent_reuse, previous_residual, relative_residual)
            previous_residual = relative_residual
            if rebuild:
                cached_W = _W_matrix(nud, tensor=True)
                stats["nonlinear_tangent_assemblies"] += 1
            else:
                stats["nonlinear_tangent_reuses"] += 1
            solve_tol = _forcing_tol(rel_step, stage_final)
            dm, itlin = _solve_W(cached_W, -R, tol_override=solve_tol,
                                 x0=dm_prev if (cg_x0 and dm_prev is not None) else None,
                                 context="newton_stage_%d_iteration_%d" % (istage + 1, it + 1),
                                 configure_mass=rebuild,
                                 compensated_memory_mb=compensated_memory_mb)
            stats["nonlinear_linear_inner_iters"] += int(itlin)
            dec = float(-dm @ R)                             # dm.(-R) = dm^T J dm >= 0
            lam, trial_energy, backtracks = _line_search(m, dm, rhs_stage, dec, material_energy, N_m)
            stats["nonlinear_line_search_backtracks"] += int(backtracks)
            if lam is None and not rebuild:
                # A reused/chord tangent can occasionally lose descent.  Pay for one fresh tangent before
                # reporting failure; rejected trial evaluations changed the quadrature state.
                material.update(m)
                cached_W = _W_matrix(nud, tensor=True)
                stats["nonlinear_tangent_assemblies"] += 1
                stats["nonlinear_fresh_tangent_retries"] += 1
                dm, itlin = _solve_W(cached_W, -R, tol_override=max(cg_tol, min(1e-4, solve_tol)),
                                     x0=dm_prev if (cg_x0 and dm_prev is not None) else None,
                                     context="fresh_tangent_stage_%d_iteration_%d" % (istage + 1, it + 1),
                                     compensated_memory_mb=compensated_memory_mb)
                stats["nonlinear_linear_inner_iters"] += int(itlin)
                dec = float(-dm @ R)
                lam, trial_energy, backtracks = _line_search(m, dm, rhs_stage, dec, material_energy, N_m)
                stats["nonlinear_line_search_backtracks"] += int(backtracks)
            if lam is None:
                stats["nonlinear_final_relative_residual"] = relative_residual
                stats["nonlinear_converged_final_stage"] = False
                stats["nonlinear_convergence_mode"] = "line-search-exhausted"
                stats["nonlinear_line_search_exhausted"] = True
                step_norm = float(np.linalg.norm(dm))
                state_norm = float(np.linalg.norm(m))
                stats["nonlinear_rejected_newton_step_norm"] = step_norm
                stats["nonlinear_rejected_state_norm"] = state_norm
                stats["nonlinear_rejected_relative_newton_step"] = (
                    step_norm / state_norm if state_norm > step_norm / np.finfo(float).max else None)
                stats["nonlinear_rejected_predicted_decrease"] = dec
                _capture_nonlinear_solve_stats(stats)
                error = RuntimeError(
                    "radia.Solve (energy-Newton): Armijo line search failed at stage %d iteration %d; "
                    "relative residual %.3e (target %.3e). No rejected step is accepted."
                    % (istage + 1, it + 1, relative_residual, nl_tol))
                error.nonlinear_stats = dict(stats)
                raise error
            step = lam * dm
            rel_step = float(np.linalg.norm(step)) / (float(np.linalg.norm(m)) + 1e-30)
            m = m + step
            dm_prev = dm
            E = trial_energy
            if E < Ebest:
                Ebest = E
                mbest = m.copy()
            settled = settled + 1 if rel_step < 3e-4 else 0
            material.update(m)
            final_R = _bH(material.field) + _N_apply(m) - rhs_stage
            relative_residual = float(np.linalg.norm(final_R)) / residual_scale
            if np.isfinite(relative_residual) and relative_residual <= nl_tol:
                converged = True
                break
        if not converged:
            m = mbest
            stats["nonlinear_final_relative_residual"] = float(relative_residual)
            stats["nonlinear_converged_final_stage"] = False
            stats["nonlinear_convergence_mode"] = "iteration-limit"
            _capture_nonlinear_solve_stats(stats)
            raise RuntimeError("radia.Solve (energy-Newton): did NOT converge -- relative residual=%.2e (tol %.1e), "
                               "%d settled iters after %d (returning M would be a silent wrong result).  For an "
                               "extreme-saturation / ill-conditioned case, increase continuation or use the "
                               "mass-Riesz preconditioner." % (relative_residual, nl_tol, settled, total_nit))
        final_rel_step = rel_step
        final_settled = settled
        converged_final = stage_final

    stats["nonlinear_final_rel_step"] = float(final_rel_step)
    stats["nonlinear_final_relative_residual"] = float(relative_residual)
    stats["nonlinear_final_settled_iters"] = int(final_settled)
    stats["nonlinear_converged_final_stage"] = bool(converged_final)
    stats["nonlinear_convergence_mode"] = "tolerance"
    cone.sample(m)
    sites, caps, _ = cone._cone_sites()
    stats.update(nonlinear_constraint="closed-ball",
                 nonlinear_constraint_max_ratio=float(np.max(np.linalg.norm(sites, axis=1) / caps, initial=0.)),
                 nonlinear_stationarity=float(relative_residual), nonlinear_cap_excess=0.)
    _capture_nonlinear_solve_stats(stats)
    return m, total_nit
