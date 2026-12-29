"""Coil self-inductance via ngsolve.bem LaplaceSL on HDivSurface (RT₀ by
default; any ``fes_order`` since 2026-09-21, including under ``hacapk_cocr``).

Production replacement for the intree (Python) BEM-A path retired
2026-05-03 after benchmarking showed ngsolve.bem was 50-60x faster
than our pure-Python double-loop assembler at every measured N (302
to 1014 triangles).  ngsolve.bem stores the dense Galerkin matrix
internally and exposes it via COO for O(1) extraction; intree's
``radia.bem.efie_rwg.solve_inductance_source_sink_intree`` was deleted.

Solves the constrained impedance-EFIE on the coil surface (the SOLE
AC formulation since 2026-07-02):

  [jw*mu0*SL + Z_s*M   D^T] [J]   [0]
  [D                    0 ] [p] = [g]      (complex, omega > 0)

where SL = LaplaceSL (single-layer BEM operator on surface currents),
M = HDivSurface mass matrix carrying the complex Leontovich surface
impedance Z_s = (1+j)/(sigma*delta), D = divergence matrix
(HDivSurface -> SurfaceL2), g = source/sink current injection
(+1/A_src at source, -1/A_snk at sink), J = the FINITE-IMPEDANCE
surface current, p = Lagrange multiplier enforcing current
conservation.  At omega == 0 the system reduces to the real vacuum
saddle [SL, D^T; D, 0] (DC limit, R = 0).

External inductance: ``L = mu_0 * (J^H @ SL @ J)``.
AC SIBC resistance:  ``R = Re(Z_s) * (J^H @ M @ J)``.

The historical PEC formulation (real perfect-conductor saddle, R
evaluated post-hoc from the PEC current) was REMOVED 2026-07-02: it
over-estimated R ~3x on tightly-wound coils because the PEC J
concentrates singularly at near-contact gaps/edges where the
Leontovich integral breaks down (kubota 3-turn: 15.14 mOhm vs the
physical 4.63).  See docs/peec/VOLUME_PEEC_DESIGN.md.

Per-triangle J sampling: ``ComputeCentroidsAreasCurrentDensity(...)`` returns
the centroid + area + averaged J vector per BND triangle, ready to
feed into ``radia.bem_sibc_solver.ComputePhiIncidentFromSurfaceCurrentDensity`` for
the workpiece weak-coupling bridge.

Requires: NGSolve >= 6.2.2603 with ngsolve.bem, scipy.
"""
from __future__ import annotations

from radia._region_names import exact_pattern

import time

import numpy as np
from scipy.linalg import solve as scipy_solve
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import minres as scipy_minres
from scipy.sparse.linalg import gmres as scipy_gmres


MU_0 = 4e-7 * np.pi


def _solve_saddle(K, rhs, method, tol=1e-8, maxiter=2000):
    """Solve the saddle-point system K x = rhs.

    method:
      "lu"     dense LAPACK direct solve (scipy.linalg.solve, partial-
               pivot LU) with overwrite_a=True so LAPACK reuses K's
               storage for the LU factors (saves N^2 memory vs the
               default copy).  Best for ndof <~ 25000.  Memory O(N^2),
               work O(N^3).
      "minres" Krylov solver for REAL symmetric indefinite systems
               (scipy.sparse.linalg.minres) -- valid ONLY for the
               omega=0 real vacuum-L saddle.  REJECTED (ValueError)
               for the complex AC impedance-EFIE saddle: minres
               assumes a Hermitian operator, but that system is
               complex-symmetric (K^T = K, not Hermitian), so minres
               silently returns a wrong solution.
      "gmres"  General complex-capable Krylov
               (scipy.sparse.linalg.gmres).  The large-N choice for
               the AC impedance-EFIE saddle.

    NOTE: with method="lu", K is overwritten with its LU factors in
    place.  Callers must not reuse K after this call.
    """
    if method == "minres" and np.iscomplexobj(K):
        # scipy MINRES assumes a real-symmetric / Hermitian operator.
        # The impedance-EFIE saddle is complex-SYMMETRIC (K^T = K, NOT
        # Hermitian), so minres silently returns a WRONG solution
        # (measured: for K=(1+1j)*I it returns (K^H)^-1 b, not K^-1 b,
        # emitting only ComplexWarnings).  Fail fast per CLAUDE.md
        # "No Fallbacks"; use lu or gmres.
        raise ValueError(
            "MINRES cannot solve the complex impedance-EFIE saddle: "
            "scipy minres assumes a Hermitian operator, but this system "
            "is complex-symmetric (K^T = K), so it silently returns a "
            "wrong solution.  Use solver='lu' (dense direct) or "
            "solver='gmres'.")
    if method == "lu":
        x = scipy_solve(K, rhs, overwrite_a=True)
        # K has been overwritten -- cannot compute K@x for residual cheaply
        # without keeping a copy.  Skip the residual check for "lu".
        info = {"method": "lu", "iterations": 1, "residual": 0.0}
        return x, info
    if method == "minres":
        x, code = scipy_minres(K, rhs, rtol=tol, maxiter=maxiter)
        if code != 0:
            raise RuntimeError(
                f"MINRES did not converge (info={code}, "
                f"maxiter={maxiter}, tol={tol})")
        info = {"method": "minres", "iterations": maxiter,
                "residual": float(np.linalg.norm(K @ x - rhs))}
        return x, info
    if method == "gmres":
        x, code = scipy_gmres(K, rhs, rtol=tol, maxiter=maxiter,
                              restart=50)
        if code != 0:
            raise RuntimeError(
                f"GMRES did not converge (info={code}, "
                f"maxiter={maxiter}, tol={tol})")
        info = {"method": "gmres", "iterations": maxiter,
                "residual": float(np.linalg.norm(K @ x - rhs))}
        return x, info
    raise ValueError(
        f"Unknown saddle-point solver: {method!r}.  "
        f"Choices: lu, minres, gmres.")


def _to_dense(mat):
    """Extract dense NumPy array from NGSolve BaseMatrix via COO.

    NGSolve BEM operators (LaplaceSL etc.) store the full dense matrix
    internally as a SparseMatrix with 100% fill.  The built-in
    ToDense() is O(N) slower than necessary (~144 s vs 0.06 s at
    N=5085) because it performs N column-by-column MatVecs instead
    of a direct memory copy.

    This function extracts the COO triplets and converts via scipy,
    which is ~2500x faster.  Note: requires the operator to have
    been constructed with ``use_fmm=False`` so the underlying
    storage is dense (FMM = lazy operator, no COO).
    """
    rows, cols, vals = mat.COO()
    return coo_matrix((vals, (rows, cols)),
                      shape=(mat.height, mat.width)).toarray()


_LOOP_COCR_TOL = 1e-8
_LOOP_COCR_MAXITER = 2000


def _cocr(matvec, b, tol=_LOOP_COCR_TOL, maxiter=_LOOP_COCR_MAXITER):
    """COCR (Sogabe-Zhang 2007) for complex-SYMMETRIC A = A^T (NOT Hermitian).

    Uses UNCONJUGATED inner products (numpy ``@`` on 1-D arrays does not
    conjugate), the correct short-recurrence Krylov method for the complex-
    symmetric loop operator ``Pi A11 Pi``.  Contrast: scipy GMRES restart
    cripples this system (~1e5 matvecs), and COCR on the raw indefinite saddle
    breaks down structurally -- the div-free reduction is what makes COCR fit.
    Valid for real-symmetric A too.  Returns ``(x, iters, status)`` with status
    in {converged, breakdown, maxiter}.  1 matvec per iteration.
    """
    nb = float(np.linalg.norm(b))
    x = np.zeros_like(b)
    if nb == 0.0:
        return x, 0, "converged"
    r = b.copy()
    Ar = matvec(r)
    p = r.copy()
    Ap = Ar.copy()
    rAr = r @ Ar
    for k in range(maxiter):
        ApAp = Ap @ Ap
        if ApAp == 0:
            return x, k, "breakdown"
        alpha = rAr / ApAp
        x = x + alpha * p
        r = r - alpha * Ap
        if float(np.linalg.norm(r)) / nb < tol:
            return x, k + 1, "converged"
        Ar = matvec(r)
        rAr_new = r @ Ar
        if rAr == 0:
            return x, k + 1, "breakdown"
        beta = rAr_new / rAr
        rAr = rAr_new
        p = r + beta * p
        Ap = Ar + beta * Ap
    return x, maxiter, "maxiter"


def _edge_midpoint_coords(mesh, n_J):
    """Edge-midpoint coordinates for the HACApK cluster tree, aligned with the
    RT0 HDivSurface DOF numbering (DOF i == edge.nr i, verified for order-0
    HDivSurface).  Only valid for fes_order == 0; raises otherwise.

    Kept for the order-0 surface-mesh case and as the reference that
    :func:`_dof_cluster_coords` must reproduce exactly there.  New code should
    call ``_dof_cluster_coords``, which is order- and mesh-kind-independent."""
    coords = np.zeros((n_J, 3))
    n_edges = 0
    for e in mesh.edges:
        vs = [mesh.vertices[v.nr].point for v in mesh[e].vertices]
        coords[e.nr] = 0.5 * (np.asarray(vs[0]) + np.asarray(vs[1]))
        n_edges += 1
    if n_edges != n_J:
        raise ValueError(
            f"HACApK loop matvec needs fes_order==0 (RT0): got {n_edges} "
            f"edges but n_J={n_J}.  Use solver='cocr' (dense matvec) for "
            "higher order.")
    return coords


def _dof_cluster_coords(mesh, fes):
    """One cluster-tree point per HDivSurface DOF, for any ``fes_order`` and
    for either a surface mesh or the boundary of a volume mesh.

    The H-matrix builder only needs a geometric location per SL row/column
    to cluster on; it does not care what the basis function is.  DOFs are
    attributed by multiplicity over the boundary elements: a DOF that two
    elements share belongs to their common edge and sits at its midpoint,
    a DOF seen in one element only is a face DOF and sits at the centroid.
    ``fes.GetDofNrs(NodeId(EDGE, .))`` is empty on a surface mesh, which is
    why the attribution goes through the elements.

    At order 0 this reproduces :func:`_edge_midpoint_coords` exactly (checked
    to 0.0 on the beak-fin surface).  Every DOF must be attributed: an
    unassigned row means the space carries DOFs that no boundary element
    owns -- an uncompressed ``HDivSurface`` on a volume mesh does that for
    its interior edges -- and the caller has to ``Compress`` the space first.
    """
    from collections import defaultdict
    from ngsolve import BND

    owners = defaultdict(list)
    for el in mesh.Elements(BND):
        verts = tuple(int(v.nr) for v in el.vertices)
        for dof in fes.GetDofNrs(el):
            if dof >= 0:
                owners[int(dof)].append(verts)
    pts = np.asarray([mesh.vertices[i].point for i in range(mesh.nv)])
    coords = np.full((fes.ndof, 3), np.nan)
    for dof, elems in owners.items():
        if len(elems) == 2:
            shared = sorted(set(elems[0]) & set(elems[1]))
            if len(shared) != 2:
                raise ValueError(
                    f"HDivSurface DOF {dof} is shared by two boundary "
                    f"elements with {len(shared)} common vertices; expected "
                    "an edge (2).  The boundary mesh is not a manifold "
                    "triangulation.")
            coords[dof] = 0.5 * (pts[shared[0]] + pts[shared[1]])
        elif len(elems) == 1:
            coords[dof] = pts[list(elems[0])].mean(axis=0)
        else:
            raise ValueError(
                f"HDivSurface DOF {dof} is owned by {len(elems)} boundary "
                "elements; a closed manifold surface allows 1 (face) or 2 "
                "(edge).")
    missing = int(np.isnan(coords).any(axis=1).sum())
    if missing:
        raise ValueError(
            f"{missing} of {fes.ndof} HDivSurface DOFs belong to no boundary "
            "element (interior-edge DOFs of an uncompressed space on a "
            "volume mesh).  Wrap the space in ngsolve.Compress before "
            "building the HACApK cluster tree.")
    return coords


class _LoopReducedSaddle:
    """Build-once / solve-many divergence-free reduction of the BEM saddle.

    Reduces ``[[A11, D_red^T],[D_red, 0]] [J;p] = [rhs_J; g_red]`` to the
    divergence-free (loop / stream-function) subspace via the sparse
    orthogonal projector onto ker(D_red)::

        Pi = I - D_red^T (D_red D_red^T)^-1 D_red            (sparse splu)
        J  = J_p + J_loop,  J_p = D_red^T (D_red D_red^T)^-1 g_red,
        (Pi A11 Pi) J_loop = Pi (rhs_J - A11 J_p)            (J_loop in ker D_red)

    with ``A11 = jw*mu0*SL + Z_s*M`` (omega>0) or ``SL`` (omega==0).  ``Pi A11
    Pi`` is complex-symmetric and A11-like (SPD-dominated single layer), so
    COCR converges in ~20-30 MESH-INDEPENDENT iterations, replacing the dense
    saddle LU (O(N^3) work, O(N^2) memory) with ~24 matvecs.  The reduction is
    EXACT: on the gapped-torus fixture it reproduces the dense-LU R/L to <0.01%.

    The projector splu, ``J_p`` and (optionally HACApK-compressed) A11 are all
    built ONCE in ``__init__``; ``solve(rhs_J)`` then reuses them for any
    J-block right-hand side.  This is what the coupled Picard loop
    (CoupledBEMSolver) needs -- the coil H-matrix is built once and re-solved
    each iteration against the workpiece back-reaction ``rhs_J = -f_back`` --
    and what the standalone impedance-EFIE (``_loop_cocr_solve``, rhs_J=0) uses.

    Why the loop reduction (not the raw saddle): COCR breaks down on the
    indefinite saddle -- rhs = [0; g] lives entirely in the constraint block so
    the initial ``r^T A r = 0`` -- and diverges on the Schur complement; the
    div-free subspace is where the short-recurrence method actually fits.
    ``D_red`` (one redundant row dropped) is REQUIRED: the full D is
    rank-deficient and ``(D D^T)^-1`` then amplifies g's null component.

    ``matvec_backend``: ``"dense"`` (``SL @ v``, reuses the already-assembled
    dense SL) or ``"hacapk"`` (compress SL to an O(N log N) H-matrix via
    ``HACApKBEMManager``, the ``bem_sibc_solver`` pattern; any fes_order,
    one cluster point per DOF from ``_dof_cluster_coords``; needs
    ``coords``).  HACApK MatVec accuracy is ~3e-7 (>> the FMM backend's
    ~1e-3), so it preserves the accuracy-sensitive R.
    """

    def __init__(self, SL, M, D_red, g_red, omega, Z_s, matvec_backend,
                 coords=None, hacapk_aca_eps=1e-8, hacapk_leaf=64,
                 hacapk_eta=2.0, log_fn=None):
        import scipy.sparse as sp
        import scipy.sparse.linalg as spla
        _log = log_fn if log_fn is not None else (lambda _t, _m: None)
        self.ac = omega > 0.0
        jwm = 1j * omega * MU_0

        if matvec_backend == "hacapk":
            if coords is None:
                raise ValueError(
                    "hacapk loop matvec requires edge-midpoint coords")
            from radia import _radia_pybind as _rpb
            t0 = time.perf_counter()
            SL_h = _rpb.HACApKBEMManager(np.ascontiguousarray(coords),
                                         np.ascontiguousarray(SL))
            SL_h.BuildHMatrix(aca_eps=hacapk_aca_eps,
                              leaf_size=int(hacapk_leaf),
                              eta=hacapk_eta, max_rank=-1, print_level=0)
            st = SL_h.GetStats()
            _log("BEMA",
                f"loop-COCR HACApK H-matrix built "
                f"(compression={st['compression']:.3f}, O(N log N) matvec, "
                f"{time.perf_counter()-t0:.1f}s)")

            def _sl(v):
                return (SL_h.MatVec(np.ascontiguousarray(v.real))
                        + 1j * SL_h.MatVec(np.ascontiguousarray(v.imag)))
        elif matvec_backend == "dense":
            def _sl(v):
                return (SL @ v.real + 1j * (SL @ v.imag)) if np.iscomplexobj(v) else SL @ v
        else:
            raise ValueError(
                f"unknown loop matvec backend {matvec_backend!r} "
                f"(choices: dense, hacapk)")

        if self.ac:
            def _a11(v):
                return jwm * _sl(v) + Z_s * (M @ v)
        else:
            def _a11(v):
                return _sl(v)
        self._a11 = _a11

        Dr = sp.csr_matrix(D_red)
        Drt = Dr.T.tocsr()
        lu_DDt = spla.splu((Dr @ Drt).tocsc())

        def _proj(v):
            Dv = Dr @ v
            if np.iscomplexobj(v):
                y = lu_DDt.solve(Dv.real) + 1j * lu_DDt.solve(Dv.imag)
            else:
                y = lu_DDt.solve(Dv)
            return v - (Drt @ y)
        self._proj = _proj

        self.J_p = Drt @ lu_DDt.solve(g_red)
        if self.ac:
            self.J_p = self.J_p.astype(complex)
        self._c0 = _a11(self.J_p)                 # A11 J_p, reused every solve

        def _mop(v):
            return _proj(_a11(_proj(v)))
        self._mop = _mop
        self._backend = matvec_backend

    def a11(self, v):
        """Apply the (H-matrix or dense) A11 operator -- used for the
        magnetic energy ``J^H A11 J`` in the coupled solver."""
        return self._a11(v)

    def solve(self, rhs_J=None, include_particular=True,
              tol=_LOOP_COCR_TOL, maxiter=_LOOP_COCR_MAXITER):
        """Solve the saddle for a J-block right-hand side ``rhs_J`` (default 0).

        ``include_particular`` selects the constraint-block RHS: True (default)
        uses ``g_red`` (the terminal drive -> adds the particular solution
        ``J_p``); False uses ``0`` (a zero-net-current solve, e.g. the imaginary
        back-reaction current whose terminal current is zero).

        Returns ``(J, iters, status)``; raises RuntimeError on non-convergence
        (No-Fallbacks: a stall means a degenerate mesh or mislabelled ports).
        """
        if include_particular:
            b_red = -self._proj(self._c0)
        else:
            b_red = np.zeros_like(self.J_p)
        if rhs_J is not None:
            b_red = b_red + self._proj(rhs_J)
        J_loop, iters, status = _cocr(self._mop, b_red, tol=tol,
                                      maxiter=maxiter)
        if status != "converged":
            raise RuntimeError(
                f"loop-COCR did not converge (status={status!r}, "
                f"iters={iters}, tol={tol}).  The loop operator is "
                f"SPD-dominated and converges in ~20-30 iters on a well-formed "
                f"coil surface; a stall indicates a degenerate mesh or "
                f"mislabelled source/sink.")
        J = (self.J_p + J_loop) if include_particular else J_loop
        return J, iters, status


def _loop_cocr_solve(SL, M, D_red, g_red, omega, Z_s, matvec_backend,
                     coords=None, tol=_LOOP_COCR_TOL,
                     maxiter=_LOOP_COCR_MAXITER, hacapk_aca_eps=1e-8,
                     hacapk_leaf=64, hacapk_eta=2.0, log_fn=None):
    """Loop-reduced COCR solve of the impedance-EFIE saddle (rhs = [0; g_red]).

    Thin wrapper over :class:`_LoopReducedSaddle` for the standalone coil
    solver.  See that class for the full derivation.  Returns ``(J, info)``.
    """
    saddle = _LoopReducedSaddle(
        SL, M, D_red, g_red, omega, Z_s, matvec_backend, coords=coords,
        hacapk_aca_eps=hacapk_aca_eps, hacapk_leaf=hacapk_leaf,
        hacapk_eta=hacapk_eta, log_fn=log_fn)
    J, iters, _status = saddle.solve(tol=tol, maxiter=maxiter)
    if not saddle.ac:
        J = J.real.copy()
    info = {"method": f"cocr[{matvec_backend}]",
            "iterations": int(iters), "residual": 0.0,
            "matvec": matvec_backend}
    return J, info


def CheckSourceSinkCurrentPath(verts, tris, src_mask, snk_mask,
                                   source_label="source", sink_label="sink",
                                   min_ratio=0.5):
    """Fail loud when the source/sink labels let the EFIE current SHORTCUT.

    The BEM-A impedance-EFIE injects current at ``source_label`` and
    extracts it at ``sink_label``.  It solves for the minimum-energy
    surface current joining them -- so if the two labels are reachable
    along a SHORT path over the conductor surface, the current takes that
    shortcut instead of going around the coil, and the solve silently
    returns a meaningless (tiny) inductance.

    Real incident (2026-07-15, ih_fem_kelvin demo coil): the coil's two
    end-cap faces are each SPLIT in z, and the test helper's
    "two smallest faces" auto-detect labelled the z<0 and z>0 HALVES OF
    THE SAME end-cap as source/sink.  The EFIE then drove current through
    the 2.6 mm thickness instead of around the 66 mm ring and returned
    **L = 0.28 nH instead of ~90-105 nH** (PEEC on the same coil: 104.9 nH)
    -- a 373x error that passed silently into a method comparison.  With
    the caps grouped correctly the same mesh gives 89.96 nH.

    Straight-line distance CANNOT detect this: on that coil the broken
    (through-thickness) separation is 2.4 mm and the correct (across-the-
    gap) separation is 2.6 mm.  What discriminates is the path ALONG THE
    CONDUCTOR SURFACE -- the actual current path:

      * correct : the two caps are separated by the coil's air gap, so the
        surface geodesic must run around the coil  (~186 mm on the demo).
      * broken  : the two labels sit on one cross-section, so the geodesic
        is a couple of mm (~2 mm on the demo) -- a ~90x difference.

    This computes the surface geodesic (Dijkstra over the triangle
    adjacency graph, centroid-to-centroid weights) and raises when it is
    shorter than ``min_ratio`` x the coil's bounding-box extent.  A coil
    whose current genuinely traverses it (cut ring, lead-terminated coil,
    straight bar) has geodesic >= its extent, so the default 0.5 leaves a
    wide margin.

    Args:
        verts: (n_v, 3) coil surface vertices [m].
        tris:  (n_t, 3) triangle vertex indices.
        src_mask, snk_mask: (n_t,) bool triangle masks.
        source_label, sink_label: names, for the diagnostic only.
        min_ratio: geodesic / bbox-extent floor.

    Returns:
        dict with ``geodesic_m``, ``extent_m``, ``ratio`` on success.

    Raises:
        ValueError: the source->sink current path is a shortcut.
    """
    from collections import defaultdict
    from scipy.sparse.csgraph import dijkstra

    verts = np.asarray(verts, dtype=np.float64)
    tris = np.asarray(tris, dtype=np.int64)
    src_mask = np.asarray(src_mask, dtype=bool)
    snk_mask = np.asarray(snk_mask, dtype=bool)
    n_t = len(tris)
    if n_t == 0 or not src_mask.any() or not snk_mask.any():
        # Empty mesh / empty labels are the caller's own fail-fast checks.
        return None

    cent = verts[tris].mean(axis=1)                       # (n_t, 3)
    extent = float(np.max(verts.max(axis=0) - verts.min(axis=0)))
    if extent <= 0.0:
        return None

    # Triangle adjacency: two triangles are neighbours iff they share an edge.
    edge_tris = defaultdict(list)
    for t in range(n_t):
        a, b, c = int(tris[t, 0]), int(tris[t, 1]), int(tris[t, 2])
        for u, v in ((a, b), (b, c), (c, a)):
            edge_tris[(u, v) if u < v else (v, u)].append(t)
    rows, cols, wts = [], [], []
    for ts in edge_tris.values():
        for i in range(len(ts)):
            for j in range(i + 1, len(ts)):
                d = float(np.linalg.norm(cent[ts[i]] - cent[ts[j]]))
                rows += [ts[i], ts[j]]
                cols += [ts[j], ts[i]]
                wts += [d, d]
    if not rows:
        return None
    graph = coo_matrix((wts, (rows, cols)), shape=(n_t, n_t)).tocsr()

    src_idx = np.flatnonzero(src_mask)
    snk_idx = np.flatnonzero(snk_mask)
    dist = dijkstra(graph, indices=src_idx, min_only=True)
    d_geo = float(np.min(dist[snk_idx]))
    if not np.isfinite(d_geo):
        # Disconnected source/sink -- the current cannot flow at all.
        raise ValueError(
            f"BEM-A coil: no surface path connects {source_label!r} to "
            f"{sink_label!r} -- the labelled faces are on disconnected "
            f"components, so no terminal current can flow.  Check that "
            f"--coil-vol is a single connected conductor surface.")

    ratio = d_geo / extent
    if ratio < min_ratio:
        raise ValueError(
            f"BEM-A source/sink placement is degenerate: the shortest "
            f"current path along the coil surface from {source_label!r} to "
            f"{sink_label!r} is only {d_geo * 1e3:.2f} mm = {ratio:.1%} of "
            f"the coil's {extent * 1e3:.1f} mm extent (floor: "
            f"{min_ratio:.0%}).\n"
            f"The EFIE minimises energy, so it will drive the current "
            f"through this SHORTCUT instead of around the coil and return a "
            f"meaningless (tiny) inductance -- silently.  Measured on the "
            f"ih_fem_kelvin demo coil (2026-07-15): L = 0.28 nH instead of "
            f"~90 nH (PEEC: 104.9 nH), a 373x error.\n"
            f"TYPICAL CAUSE: {source_label!r} and {sink_label!r} sit on the "
            f"SAME cross-section -- e.g. the z<0 and z>0 HALVES of one "
            f"end-cap when the cap face is split, or the conductor's top "
            f"and bottom surface at the same station -- instead of on the "
            f"two OPPOSITE current-injection faces.\n"
            f"FIX: label the caps at the OPPOSITE ends of the conductor -- "
            f"ALL sub-faces of one cap -> {source_label!r}, ALL sub-faces of "
            f"the other -> {sink_label!r}.  Sanity check: the two label "
            f"centroids must be separated ALONG the current direction, not "
            f"across the conductor thickness.")
    return {"geodesic_m": d_geo, "extent_m": extent, "ratio": ratio}


def _build_hdiv_hmatrix(operator, coords, aca_eps):
    from scipy.sparse.linalg import LinearOperator

    from radia import _radia_pybind

    manager = _radia_pybind.HACApKBEMManager._from_real_galerkin(
        np.ascontiguousarray(coords), operator.CalcSubMatrixCapsule())
    # Limit Galerkin row and column requests on blocks that compress poorly. Promote
    # blocks that exhaust the rank budget to exact batched dense assembly,
    # leaving the ACA tolerance unchanged for blocks that converge.
    if not manager.BuildHMatrix(aca_eps=aca_eps, max_rank=16):
        raise RuntimeError("HACApK could not assemble the Galerkin operator")

    def matvec(vector):
        vector = np.asarray(vector).ravel()
        real = manager.MatVec(np.ascontiguousarray(vector.real))
        if np.iscomplexobj(vector):
            real = real + 1j * manager.MatVec(np.ascontiguousarray(vector.imag))
        return real

    return LinearOperator((len(coords), len(coords)), matvec=matvec, dtype=float), manager.GetStats()


def _ngsolve_csr(matrix):
    from scipy.sparse import csr_matrix

    rows, cols, values = matrix.COO()
    return csr_matrix((values, (rows, cols)), shape=(matrix.height, matrix.width))


def _prepare_hmatrix_terminal_prima(SL, M, D, g, order, s0, z0):
    from scipy.sparse.linalg import splu
    from radia._residual_gate import RELATIVE_LIMIT

    start = time.perf_counter()
    projector = splu((D @ D.T).tocsc())
    DT = D.T.tocsr()
    lift = DT @ projector.solve(g)
    factor_s = time.perf_counter() - start
    L = SL * MU_0

    def project(vector):
        return vector - DT @ projector.solve(D @ vector)

    def shifted(vector):
        return s0 * (L @ vector) + z0 * (M @ vector)

    def loop_operator(vector):
        return project(shifted(project(vector)))

    basis = []
    basis_orders = []
    max_residual = 0.0
    max_iterations = 0
    previous = previous2 = None
    previous_ratio = 0.0
    start = time.perf_counter()
    for index in range(order):
        if index == 0:
            particular = lift
            forcing = np.zeros(D.shape[1])
            required_divergence = g
        else:
            particular = np.zeros_like(lift)
            forcing = -2*s0*(L @ previous) - z0*(M @ previous)
            if previous2 is not None:
                forcing -= s0*previous_ratio*(L @ previous2)
            required_divergence = np.zeros_like(g)

        particular_field = shifted(particular) if index == 0 else particular
        loop, iterations, status = _cocr(loop_operator, project(forcing - particular_field))
        if status != "converged":
            raise RuntimeError(
                f"HACApK BEM PRIMA shifted COCR {status} at moment {index + 1} "
                f"after {iterations} iterations"
            )
        current = particular + project(loop)
        field = shifted(current)
        error = field - forcing
        branch_scale = max(np.linalg.norm(field), np.linalg.norm(forcing), np.finfo(float).tiny)
        residual = max(np.linalg.norm(project(error)) / branch_scale,
                       np.linalg.norm(D @ current - required_divergence) / np.linalg.norm(g))
        if not residual <= RELATIVE_LIMIT:
            raise RuntimeError(
                f"HACApK BEM PRIMA shifted residual {residual:.3e} "
                f"at moment {index + 1} exceeds {RELATIVE_LIMIT:g}"
            )
        max_residual = max(max_residual, residual)
        max_iterations = max(max_iterations, iterations)

        scale = np.linalg.norm(current)
        if scale == 0.0:
            break
        previous2, previous, previous_ratio = previous, current / scale, 1.0 / scale
        direction = previous.copy()
        for _ in range(2):
            for vector in basis:
                direction -= (vector @ direction) * vector
        norm = np.linalg.norm(direction)
        if norm <= 1e-10:
            continue
        # Remove numerical leakage outside span(g) before normalization.
        divergence = D @ direction
        divergence -= g * ((g @ divergence) / (g @ g))
        direction -= DT @ projector.solve(divergence)
        norm = np.linalg.norm(direction)
        if norm <= 1e-10:
            continue
        basis.append(direction / norm)
        basis_orders.append(index + 1)
        if len(basis) == D.shape[1]:
            break

    if not basis:
        raise RuntimeError("HACApK BEM PRIMA constructed an empty basis")
    moments_s = time.perf_counter() - start
    start = time.perf_counter()
    V = np.column_stack(basis)
    model = dict(V=V, L=V.T @ (L @ V), M=V.T @ (M @ V), C=V.T @ (DT @ g) / (g @ g),
                 q=len(basis), basis_orders=basis_orders, max_solve_residual=max_residual,
                 max_shifted_iterations=max_iterations, factor_s=factor_s,
                 moments_s=moments_s, projection_s=time.perf_counter()-start)
    return model, L, M, D, g, projector


def _prepare_terminal_prima(SL, M, D, g, order, s0, z0):
    from scipy import sparse
    from scipy.sparse.linalg import splu

    from radia.peec_matrices import bem_prima_reduce

    L = MU_0 * SL
    model = bem_prima_reduce(L, M, D, g, order, s0, z0)
    divergence = sparse.csr_matrix(D)
    projector = splu((divergence @ divergence.T).tocsc())
    return model, L, M, divergence, g, projector


def _evaluate_terminal_prima(prepared, omega, s0, z0):
    from radia._residual_gate import RELATIVE_LIMIT

    model, L, M, D, g, projector = prepared
    s = 1j * omega
    Z_s = z0 * np.sqrt(s / s0)
    reduced = s * model["L"] + Z_s * model["M"]
    C = model["C"]
    saddle = np.block([[reduced, C[:, None]], [C[None, :], np.zeros((1, 1))]])
    state = np.linalg.solve(saddle, np.r_[np.zeros(len(C)), 1.0])
    J = model["V"] @ state[:-1]
    electric = s * (L @ J) + Z_s * (M @ J)
    # Recover the full divergence multiplier with the COCR projector.
    forcing = D @ electric
    multiplier = -projector.solve(forcing.real) - 1j * projector.solve(forcing.imag)
    terminal_field = D.T @ multiplier
    branch_error = np.linalg.norm(electric + terminal_field)
    branch_scale = max(np.linalg.norm(electric), np.linalg.norm(terminal_field),
                       np.finfo(float).tiny)
    constraint_error = np.linalg.norm(D @ J - g) / np.linalg.norm(g)
    residual = max(branch_error / branch_scale, constraint_error)
    if not residual <= RELATIVE_LIMIT:
        raise RuntimeError(
            f"BEM PRIMA reconstructed saddle residual {residual:.3e} exceeds {RELATIVE_LIMIT:g}"
        )
    return J, dict(method="prima", q=model["q"], s0=s0, residual=float(residual),
                   max_solve_residual=model["max_solve_residual"],
                   impedance=complex(-g @ multiplier))


def _solve_terminal_prima(SL, M, D, g, omega, Z_s, order, s0, *, prepare=None):
    if not np.isfinite(s0) or s0 <= 0:
        raise ValueError("BEM PRIMA requires a positive finite real shift")
    if not np.isfinite(Z_s) or Z_s.real <= 0 or Z_s.imag != Z_s.real:
        raise ValueError("BEM PRIMA requires the Leontovich impedance (1+j)/(sigma*delta)")
    z0 = float(Z_s.real * np.sqrt(2 * s0 / omega))
    start = time.perf_counter()
    if prepare is None:
        prepare = _prepare_terminal_prima
    prepared = prepare(SL, M, D, g, order, s0, z0)
    basis_s = time.perf_counter() - start
    start = time.perf_counter()
    J, info = _evaluate_terminal_prima(prepared, omega, s0, z0)
    phases = {key: prepared[0][key] for key in ("factor_s", "moments_s", "projection_s")}
    if "max_shifted_iterations" in prepared[0]:
        info["max_shifted_iterations"] = prepared[0]["max_shifted_iterations"]
    return J, dict(info, **phases, basis_s=basis_s, evaluation_s=time.perf_counter() - start)


def ComputeInductanceSourceSinkSweep(mesh, points, **kwargs):
    """Evaluate (omega, surface impedance) pairs on one unchanged mesh."""
    geometry = {}
    return [ComputeInductanceSourceSink(
        mesh, omega=omega, Z_s_complex=impedance, _sweep_geometry=geometry,
        **kwargs) for omega, impedance in points]


def ComputeInductanceSourceSink(
        mesh, source_label="source", sink_label="sink",
        fes_order=0, solver="lu", omega=0.0, Z_s_complex=None,
        log_fn=None, *, prima_order=None, prima_s0=None, prima_aca_eps=1e-10,
        _sweep_geometry=None):
    """Coil impedance via the ngsolve.bem impedance-EFIE saddle (SOLE formulation).

    For ``omega > 0`` this solves the **impedance-EFIE**: the Leontovich
    surface impedance sits INSIDE the saddle system, so the recovered J
    is the *finite-impedance* surface current::

        [ jω μ0 SL + Z_s M   D^T ] [J]   [0]
        [ D                   0  ] [p] = [g]      (complex)

    with R = Re(Z_s)·(Jᴴ M J) (Leontovich SIBC dissipation of the
    finite-impedance J) and L = μ0·(Jᴴ SL J) (EXTERNAL inductance; the
    internal surface reactance Im(Z_s)·(Jᴴ M J)/ω is deliberately NOT
    folded into L, keeping L a pure geometry quantity).

    The historical "PEC post-hoc" formulation (real perfect-conductor
    saddle + R = Re(Z_s)·JᵀMJ evaluated afterwards) was REMOVED
    2026-07-02: the perfect-conductor J concentrates singularly at
    near-touching surfaces and edges, where it varies below the skin
    depth and the Leontovich integral breaks down -- on the kubota
    3-turn pancake it over-estimated R 3× (15.14 mΩ vs the physical
    4.63 mΩ confirmed by volume PEEC / perimeter PEEC / analytic
    proximity).  On smooth geometry (isolated straight wire) the
    impedance-EFIE reproduces the closed-form Bessel R (0.16-0.5 %),
    i.e. nothing was lost by the removal.  See
    docs/peec/VOLUME_PEEC_DESIGN.md "2026-07-02 outcome".

    For ``omega == 0`` (DC) the AC impedance degenerates and the solve
    reduces to the real vacuum-inductance saddle ``[SL, D^T; D, 0]``
    with R = 0 -- the physical DC limit, selected by the caller passing
    ``omega=0`` (frequency=0), not a fallback.

    Args:
        mesh: NGSolve Mesh -- either a surface mesh or a volume mesh whose
            boundary is the conductor.  The space is wrapped in
            ``Compress``, which removes the interior-edge DOFs a volume
            mesh would otherwise carry (their null modes made the dense
            saddle singular before 2026-09-21, when the panel worked
            around it by extracting a flat surface; that also discarded
            the mesh's curving order).  Passing the volume mesh keeps
            ``mesh.Curve(p)`` / the .vol export order effective; on the
            beak-fin fixture the geometry order moved R by 0.067%, the
            basis order by 1.69% -- see
            validation_test/induction_heating/FIN_PEEC_IMPLEMENTATION_2026-09-19.md.
        source_label, sink_label: BND labels for current injection /
            extraction faces.  Set in the OCC face.name = "source"/"sink"
            BEFORE meshing, or rely on the panel's smallest-2-PLANE
            auto-detection.
        fes_order: HDivSurface polynomial order.  0 = RT₀ (= RWG, the
            production setting); 1+ for higher-order is supported by
            NGSolve but not validated against radia goldens here.
        solver: saddle-point solver.
            - "prima": CPU terminal moment projection of the AC impedance-EFIE,
              with an explicit prima_order and optional positive real prima_s0.
            - "hacapk_prima": ACA on on-demand Galerkin blocks, using the same
              PRIMA port formulation and prima_aca_eps for compression.
            - "lu" (dense direct, default): O(N^3) LU of the full complex
              saddle; best for small N (<~5000).
            - "cocr": SCALABLE path -- reduce the saddle to the divergence-
              free (loop / stream-function) subspace and solve the complex-
              symmetric ``Pi A11 Pi`` with COCR in ~24 MESH-INDEPENDENT
              iterations (exact vs LU to <0.01 %), using the dense ``SL @ v``
              matvec.  The recommended solver for medium/large coils.
            - "hacapk_cocr": the same COCR, but the SL matvec is an
              O(N log N) ``HACApKBEMManager``-compressed H-matrix (the
              ``bem_sibc_solver`` pattern; MatVec accuracy ~3e-7).  Any
              fes_order: the cluster tree takes one point per DOF from
              ``_dof_cluster_coords`` (edge DOFs at edge midpoints, face
              DOFs at centroids).  Identical R/L to "cocr"; cuts the
              per-iteration matvec cost on larger meshes.
            - "gmres": scipy GMRES on the dense saddle (unpreconditioned --
              stalls on large saddles, kept for comparison).
            - "minres" is accepted only for the ``omega == 0`` real solve:
              scipy's MINRES silently discards the imaginary part of a complex
              system, so it is REJECTED for the AC impedance-EFIE (fail fast).
        omega: angular frequency [rad/s].  0 selects the DC vacuum-L
            solve (R = 0).
        Z_s_complex: complex Leontovich surface impedance
            ``Z_s = (1+j)/(σ δ)`` [Ohm/sq]; REQUIRED when ``omega > 0``.

    Returns:
        dict with keys
        ``L``         : float [H], external self-inductance at unit terminal current
        ``R``         : float [Ω], SIBC dissipation of the impedance-EFIE J
                        (0.0 for the omega=0 DC solve)
        ``J``         : (n_J,) HDivSurface coefficients (complex for omega>0)
        ``gf_J``      : GridFunction(HDivSurface) holding Re(J)
        ``gf_J_im``   : GridFunction(HDivSurface) holding Im(J)
                        (all-zero for the omega=0 DC solve) -- sample BOTH
                        to reconstruct the complex per-triangle current
        ``SL``, ``D`` : Galerkin operators (post-processing). For hacapk_prima,
            SL is a linear operator and D is sparse.
        ``A_source``, ``A_sink`` : port areas [m²]
        ``residual``  : max|D J - g|, machine precision for LU solve
        ``n_J``, ``n_f`` : DOF counts
        ``t_assembly``, ``t_solve``, ``t_total`` : timings [s]
    """
    from ngsolve import (HDivSurface, SurfaceL2, TaskManager, ds, BND,
                         BilinearForm, LinearForm, div, GridFunction, Compress)
    from ngsolve.bem import LaplaceSL

    # Optional progress log (default no-op).
    _log = log_fn if log_fn is not None else (lambda _t, _m: None)

    # --- Parameter validation FIRST (before the expensive dense
    #     LaplaceSL assembly): fail fast on a bad omega/Zs contract
    #     instead of burning minutes of assembly first. ---
    if solver not in {"lu", "gmres", "minres", "cocr", "hacapk_cocr", "prima", "hacapk_prima"}:
        raise ValueError(
            f"Unknown saddle-point solver: {solver!r}.  "
            "Choices: lu, minres, gmres, cocr, hacapk_cocr, prima, hacapk_prima.")
    if omega > 0.0:
        if Z_s_complex is None or Z_s_complex == 0:
            raise ValueError(
                "omega > 0 requires the complex Leontovich surface "
                "impedance Z_s_complex = (1+1j)/(sigma*delta) "
                f"(got omega={omega}, Z_s_complex={Z_s_complex!r}).  "
                "For a pure vacuum-L solve pass omega=0.")
    elif omega != 0.0:
        # Negative or NaN omega must not silently degrade to the DC
        # vacuum solve (a sign typo in --frequency would return R=0
        # with Z_s_complex ignored).  Fail fast.
        raise ValueError(
            f"omega must be > 0 (AC impedance-EFIE) or exactly 0 "
            f"(DC vacuum-L solve); got omega={omega!r}.")

    if solver in {"prima", "hacapk_prima"} and (omega <= 0 or not isinstance(prima_order, int)
                             or isinstance(prima_order, bool) or prima_order <= 0):
        raise ValueError("BEM PRIMA requires positive frequency and explicit positive order")

    compressed_prima = solver == "hacapk_prima"
    if compressed_prima and not (np.isfinite(prima_aca_eps) and prima_aca_eps > 0):
        raise ValueError("HACApK BEM PRIMA requires a positive finite ACA tolerance")
    t_start = time.perf_counter()

    # ``mesh`` may be a surface mesh or a (possibly curved) volume mesh whose
    # boundary is the conductor.  On a volume mesh HDivSurface allocates a DOF
    # for every mesh edge, interior ones included, and leaves the interior
    # ones unused; Compress removes them so n_J is the boundary count either
    # way (6816 both ways on the beak-fin fixture at RT0, against 14408
    # uncompressed).  It also lets the curved boundary reach the solve, which
    # a flat extracted surface cannot: Curve() needs the CAD to project onto.
    fes_J = Compress(HDivSurface(mesh, order=fes_order))
    fes_L2 = SurfaceL2(mesh, order=max(0, fes_order - 1))
    n_J = fes_J.ndof
    n_f = fes_L2.ndof
    # hacapk_cocr is no longer RT0-only: the cluster tree takes one point per
    # DOF from _dof_cluster_coords, which handles any order.
    _log("BEMA",
        f"FES built: n_J={n_J} (HDivSurface RT{fes_order}), "
        f"n_f={n_f} (SurfaceL2 P{max(0,fes_order-1)})")

    # --- Divergence matrix D: n_f x n_J ---
    _t_D = time.perf_counter()
    u_J = fes_J.TrialFunction()
    q = fes_L2.TestFunction()
    bf_D = BilinearForm(trialspace=fes_J, testspace=fes_L2)
    bf_D += div(u_J.Trace()) * q * ds
    bf_D.Assemble()
    D = _ngsolve_csr(bf_D.mat) if compressed_prima else _to_dense(bf_D.mat)
    _log("BEMA",
        f"div matrix D assembled "
        f"({n_f}x{n_J}, {time.perf_counter()-_t_D:.1f}s)")

    # --- LaplaceSL matrix: n_J x n_J ---
    t0 = time.perf_counter()
    assembly_route = "on-demand HACApK" if compressed_prima else "dense"
    _log("BEMA", f"LaplaceSL assembly start ({assembly_route}, n_J={n_J})")
    jt, jv = fes_J.TnT()
    # NOTE: Caller MUST be inside `with TaskManager():` per CLAUDE.md
    # "Caller Wraps, Helper Does NOT" (2026-05-27).
    key = (compressed_prima, fes_order, prima_aca_eps)
    if _sweep_geometry is not None and key in _sweep_geometry:
        SL, hmatrix_stats = _sweep_geometry[key]
    else:
        hmatrix_stats = None
        V_op = LaplaceSL(jt.Trace() * ds, use_fmm=False) * jv.Trace() * ds
        if compressed_prima:
            SL, hmatrix_stats = _build_hdiv_hmatrix(
                V_op, _dof_cluster_coords(mesh, fes_J), prima_aca_eps)
        else:
            SL = _to_dense(V_op.mat)
        if _sweep_geometry is not None:
            _sweep_geometry[key] = (SL, hmatrix_stats)
    t_assembly = time.perf_counter() - t0
    _log("BEMA", f"LaplaceSL assembled ({t_assembly:.1f}s)")

    # --- Source/sink RHS ---
    f_src = LinearForm(fes_L2)
    f_src += q * ds(exact_pattern((source_label,)))
    f_src.Assemble()
    g_src = f_src.vec.FV().NumPy().copy()
    A_src = np.sum(g_src)

    f_snk = LinearForm(fes_L2)
    f_snk += q * ds(exact_pattern((sink_label,)))
    f_snk.Assemble()
    g_snk = f_snk.vec.FV().NumPy().copy()
    A_snk = np.sum(g_snk)

    if A_src < 1e-30 or A_snk < 1e-30:
        return {"error": (f"Source/sink faces not found "
                          f"(A_src={A_src}, A_snk={A_snk}).  "
                          f"Check BND labels {source_label!r} and "
                          f"{sink_label!r}.  Available: "
                          f"{list(set(mesh.GetBoundaries()))}")}

    g = g_src / A_src - g_snk / A_snk

    # --- Saddle point system (drop one constraint to deflate the
    #     1-D null space of the constant function on closed surfaces) ---
    D_red = D[:-1, :]
    g_red = g[:-1]
    n_constraint = n_f - 1

    t0 = time.perf_counter()
    _saddle_n = n_J + n_constraint
    _zero_c = None if compressed_prima else np.zeros((n_constraint, n_constraint))

    if omega > 0.0:
        # --- Impedance-EFIE (the sole AC formulation): Z_s sits INSIDE
        #     the system so J is the finite-impedance (not perfect-
        #     conductor) current.  The (1,1) block is jω μ0 SL + Z_s M
        #     (complex); the resistive Z_s M term penalises the singular
        #     edge/near-contact concentration that made the removed PEC
        #     post-hoc integral over-estimate R 3x on tightly-wound
        #     coils.  (omega/Z_s_complex contract already validated at
        #     the top of the function, before assembly.) ---
        # Mass matrix on HDivSurface (∫_S jt·jv dS) for the Z_s M block.
        bf_M = BilinearForm(fes_J)
        bf_M += jt.Trace() * jv.Trace() * ds
        bf_M.Assemble()
        M = _ngsolve_csr(bf_M.mat) if compressed_prima else _to_dense(bf_M.mat)
        if compressed_prima:
            J, solve_info = _solve_terminal_prima(
                SL, M, D_red, g_red, omega, Z_s_complex, prima_order,
                omega if prima_s0 is None else prima_s0, prepare=_prepare_hmatrix_terminal_prima)
            solve_info.update(method="hacapk_prima", hmatrix=hmatrix_stats)
        elif solver == "prima":
            J, solve_info = _solve_terminal_prima(
                SL, M, D_red, g_red, omega, Z_s_complex, prima_order,
                omega if prima_s0 is None else prima_s0)
        elif solver in ("cocr", "hacapk_cocr"):
            # Scalable path: reduce the saddle to the div-free (loop)
            # subspace and solve the complex-symmetric Pi A11 Pi with COCR
            # (~24 mesh-independent iters) instead of the O(N^3) dense LU.
            mv = "hacapk" if solver == "hacapk_cocr" else "dense"
            coords = (_dof_cluster_coords(mesh, fes_J)
                      if mv == "hacapk" else None)
            _log("BEMA",
                f"impedance-EFIE {solver} solve (div-free reduction, "
                f"matvec={mv})")
            J, solve_info = _loop_cocr_solve(
                SL, M, D_red, g_red, omega, Z_s_complex, mv,
                coords=coords, log_fn=_log)
        else:
            _log("BEMA",
                f"impedance-EFIE saddle assembly (complex, "
                f"{_saddle_n}x{_saddle_n}, ~{(_saddle_n*_saddle_n*16)/1e9:.1f} GB)")
            A11 = 1j * omega * MU_0 * SL + Z_s_complex * M
            Kc = np.block([
                [A11,                          D_red.T.astype(complex)],
                [D_red.astype(complex),        _zero_c.astype(complex)]
            ])
            del A11   # np.block copied it; free ~n_J^2 x 16 B before the LU
            rhs = np.zeros(n_J + n_constraint, dtype=complex)
            rhs[n_J:] = g_red
            _log("BEMA", f"impedance-EFIE solve start (method={solver})")
            x, solve_info = _solve_saddle(Kc, rhs, method=solver)
            J = x[:n_J]                       # complex current
        t_lu = time.perf_counter() - t0
        JHMJ = float(np.real(np.vdot(J, M @ J)))
        JHSLJ = float(np.real(np.vdot(J, SL @ J)))
        # R = Re(Zs)*(J^H M J): the Leontovich SIBC dissipation of the
        # finite-impedance J -- physical, unlike the removed PEC
        # post-hoc integral.
        R_coil = float(Z_s_complex.real * JHMJ)
        # L = mu0*(J^H SL J): EXTERNAL inductance (pure geometry).  The
        # internal surface reactance Im(Zs)*(J^H M J)/omega is
        # deliberately NOT folded into L: L stays the geometry quantity
        # every downstream consumer and golden expects, and only R
        # carries the conductor physics.
        L = float(MU_0 * JHSLJ)
        residual = float(np.max(np.abs(D @ J - g)))
        _log("BEMA",
            f"impedance-EFIE done "
            f"({solve_info.get('method', solver)}, {t_lu:.1f}s): "
            f"R={R_coil*1e3:.4f} mOhm, L={L*1e9:.2f} nH")
        gf_J = GridFunction(fes_J)
        gf_J.vec.FV().NumPy()[:] = np.ascontiguousarray(J.real)
        gf_J_im = GridFunction(fes_J)
        gf_J_im.vec.FV().NumPy()[:] = np.ascontiguousarray(J.imag)
    else:
        # --- omega == 0: DC / vacuum-inductance solve (real saddle,
        #     R = 0).  The physical DC limit selected by frequency=0;
        #     the AC surface impedance does not exist here.  (Negative
        #     or NaN omega already rejected at the top of the
        #     function.) ---
        if solver in ("cocr", "hacapk_cocr"):
            mv = "hacapk" if solver == "hacapk_cocr" else "dense"
            coords = (_dof_cluster_coords(mesh, fes_J)
                      if mv == "hacapk" else None)
            _log("BEMA",
                f"DC vacuum-L {solver} solve (div-free reduction, "
                f"matvec={mv})")
            J, solve_info = _loop_cocr_solve(
                SL, None, D_red, g_red, 0.0, None, mv,
                coords=coords, log_fn=_log)
        else:
            _log("BEMA",
                f"DC vacuum-L saddle assembly: K is {_saddle_n}x{_saddle_n} "
                f"(~{(_saddle_n*_saddle_n*8)/1e9:.1f} GB), solver={solver}")
            K = np.block([
                [SL,              D_red.T],
                [D_red, _zero_c]
            ])
            rhs = np.zeros(n_J + n_constraint)
            rhs[n_J:] = g_red
            _log("BEMA",
                f"DC saddle solve start (method={solver}, ndof={_saddle_n})")
            x, solve_info = _solve_saddle(K, rhs, method=solver)
            J = x[:n_J]
        t_lu = time.perf_counter() - t0
        _log("BEMA",
            f"DC solve done ({solve_info.get('method', solver)}, "
            f"iters={solve_info.get('iterations','-')}, "
            f"residual={solve_info.get('residual',0.0):.2e}, {t_lu:.1f}s)")
        L = MU_0 * J @ SL @ J
        residual = np.max(np.abs(D @ J - g))
        R_coil = 0.0
        gf_J = GridFunction(fes_J)
        gf_J.vec.FV().NumPy()[:] = J
        gf_J_im = GridFunction(fes_J)
        gf_J_im.vec[:] = 0.0

    t_total = time.perf_counter() - t_start

    return {
        'L': float(L),
        'R': R_coil,
        'n_J': n_J,
        'n_f': n_f,
        'A_source': float(A_src),
        'A_sink': float(A_snk),
        't_assembly': round(t_assembly, 2),
        't_solve': round(t_lu, 2),
        't_total': round(t_total, 2),
        'residual': float(residual),
        'solver': solve_info,
        'J': J,
        'SL': SL,
        'D': D,
        'gf_J': gf_J,
        'gf_J_im': gf_J_im,
    }


def ComputeCentroidsAreasCurrentDensity(mesh, gf_J):
    """Sample the HDivSurface coil current at each BND triangle's centroid.

    Returns (centroids, areas, J_per_tri) -- (n_t, *)-shaped float64
    arrays.  ``gf_J`` is a REAL GridFunction; since the impedance-EFIE
    current is complex, callers reconstruct the complex per-triangle
    current by sampling BOTH GridFunctions returned by
    ``ComputeInductanceSourceSink``::

        cen, ar, J_re = ComputeCentroidsAreasCurrentDensity(mesh, res["gf_J"])
        _,   _,  J_im = ComputeCentroidsAreasCurrentDensity(mesh, res["gf_J_im"])
        J_per_tri = J_re + 1j * J_im

    (``radia.bem_sibc_solver.ComputePhiIncidentFromSurfaceCurrentDensity`` is
    real-only, so downstream keeps bridging Re and Im separately.)

    Per-element averaging via NGSolve ``Integrate(..., element_wise=True)``
    over each component of the HDivSurface field.  This avoids the
    HDivSurface-specific reference-coord evaluation API and Just Works
    for any fes_order (RT₀ or higher).
    """
    from ngsolve import Integrate, BND, CF
    n_bnd = mesh.GetNE(BND)
    # Per-element area (denominator for the average).
    elem_A = Integrate(CF(1), mesh, VOL_or_BND=BND, element_wise=True)
    # Per-element integral of each J component.
    elem_J = [
        Integrate(gf_J[i], mesh, VOL_or_BND=BND, element_wise=True)
        for i in range(3)
    ]
    centroids = np.zeros((n_bnd, 3), dtype=np.float64)
    areas = np.zeros(n_bnd, dtype=np.float64)
    J_per_tri = np.zeros((n_bnd, 3), dtype=np.float64)
    for i, el in enumerate(mesh.Elements(BND)):
        a = abs(elem_A[el.nr])
        if a < 1e-30:
            continue
        pts = [mesh.vertices[v.nr].point for v in el.vertices]
        centroids[i] = np.mean(pts, axis=0)
        areas[i] = a
        J_per_tri[i] = [elem_J[k][el.nr] / a for k in range(3)]
    return centroids, areas, J_per_tri
