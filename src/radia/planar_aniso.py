"""radia.planar_aniso -- 2D anisotropic-susceptibility linear demag solver.

Grain-oriented (GO) silicon steel and other uniaxially-anisotropic laminations obey M = X.H with X a
2x2 susceptibility tensor (``planar_materials._chi_tensor``: chi_par along the easy axis, chi_perp
across it).  The production HDiv-VIM planar layer handles isotropic scalar chi; tensor chi is kept in
this dense direct helper because a matrix-free Picard on M is ILL-CONDITIONED for a real chi (the demag
operator X.N has spectral radius ~ chi_max/2, so the Picard diverges for chi>>2).  This assembles the demag
operator N DENSELY on the SHARED planar_charges kernel (N[i,j] = field at centroid i from a unit
magnetisation on element j, the Gauss-sampled M.n log-charge cloud) and solves the well-conditioned
dense system directly:

    (I - X_blockdiag N) M = X_blockdiag H0 .

Because N is built from ``planar_charges``, post-processing shares the same exterior-field and
Maxwell-stress machinery as the HDiv-VIM planar layer.  Verified: the anisotropic disk matches the
analytic M = (I + D X)^-1 X H0 (D = 1/2) to ~3e-4.

2D moment methods are FEW-element (motor cross-section ~1e2-1e3 DOF), so the dense O(n^3) solve is
cheap; for very large n use the scalar solvers (this is the tensor-chi niche).

"""
from __future__ import annotations

import numpy as np
import ngsolve as ng

from radia.planar_charges import _charge_field, _gauss01
from radia.planar_materials import RegionIdentifiers, _check_regions
from radia.planar_geometry import _extract_geometry, _element_materials, _pm_hard_M

from radia import MU0 as _MU0


def _element_clouds(mesh, ngauss):
    """Per element: (Xq (m,2), NWL (m,2)) -- the edge Gauss points and, at each, the OUTWARD normal
    times the edge length * Gauss weight, so the M.n charge of a unit e_d magnetisation is NWL[:,d]."""
    if mesh.dim != 2:
        raise ValueError("planar_aniso: mesh.dim must be 2 (got %d)" % mesh.dim)
    pts = np.array([list(mesh[v].point)[:2] for v in mesh.vertices])
    tg, wg = _gauss01(ngauss)
    clouds = []
    for el in mesh.Elements(ng.VOL):
        V = pts[[v.nr for v in el.vertices]]
        x, y = V[:, 0], V[:, 1]
        A2 = np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
        if A2 < 0:
            V = V[::-1]
        c = V.mean(axis=0)
        nv = len(V)
        Xs, NW = [], []
        for i in range(nv):
            P0 = V[i]; P1 = V[(i + 1) % nv]
            t = P1 - P0; L = np.hypot(t[0], t[1]); th = t / L
            nout = np.array([th[1], -th[0]])
            mid = 0.5 * (P0 + P1)
            if nout @ (mid - c) < 0:
                nout = -nout
            X = P0[None, :] + tg[:, None] * (P1 - P0)[None, :]            # (ngauss, 2)
            Xs.append(X)
            NW.append(np.tile(nout, (ngauss, 1)) * (L * wg)[:, None])     # (ngauss, 2): n_out * L * w
        clouds.append((np.vstack(Xs), np.vstack(NW)))
    return clouds


def _dense_demag_operator(mesh, centroids=None, ngauss=6):
    """Dense demag operator N (2n x 2n): (N @ M_flat)[i] = field at centroid i from magnetisation M
    (M_flat = [Mx0,My0,Mx1,My1,...]).  Built column-by-column via the shared _charge_field kernel."""
    if centroids is None:
        _, _, centroids, _ = _extract_geometry(mesh)
    clouds = _element_clouds(mesh, ngauss)
    n = len(clouds)
    N = np.zeros((2 * n, 2 * n))
    for j, (Xq, NWL) in enumerate(clouds):
        for d in range(2):
            H = _charge_field(Xq, np.ascontiguousarray(NWL[:, d]), centroids)   # (n,2) field at centroids
            N[0::2, 2 * j + d] = H[:, 0]
            N[1::2, 2 * j + d] = H[:, 1]
    return N


def _X_from_mats(mats, material):
    if not isinstance(material, dict):
        return np.tile(material.tensor, (len(mats), 1, 1))
    _check_regions(mats, material, "material")
    tensors = np.empty((len(mats), 2, 2))
    for name, ids in RegionIdentifiers(mats).items():
        tensors[ids] = material[name].tensor
    return tensors


def _blockdiag_X(X):
    """(m,2,2) per-element tensors -> (2m,2m) block-diagonal."""
    m = len(X)
    Xbd = np.zeros((2 * m, 2 * m))
    for k in range(m):
        Xbd[2 * k:2 * k + 2, 2 * k:2 * k + 2] = X[k]
    return Xbd


def _solve_linear_material(mesh, material, H0=(0.0, 0.0), *, pm=None, ngauss=6,
                           applied_at_centroids=None):
    """Solve the planar tensor system, optionally with fixed regional magnets."""
    _, _, centroids, areas = _extract_geometry(mesh)
    n = len(areas)
    N = _dense_demag_operator(mesh, centroids, ngauss)
    H0v = np.asarray(H0, float)
    applied = np.broadcast_to(H0v, (n, 2))
    if applied_at_centroids is not None:
        applied = applied + applied_at_centroids(centroids)
    if not pm:
        X = _X_from_mats(_element_materials(mesh), material)
        Xbd = _blockdiag_X(X)
        M = np.linalg.solve(np.eye(2 * n) - Xbd @ N, Xbd @ applied.ravel()).reshape(n, 2)
        w = areas / areas.sum()
        return {"M": M, "M_avg": np.array([w @ M[:, 0], w @ M[:, 1]]), "n_el": n, "ndof": 2 * n,
                "pm": False, "linear_solver": "dense-aniso-2d"}
    # design B: soft (X) + hard (fixed-M PM) partition, solve the soft subsystem with the PM source
    mats = _element_materials(mesh)
    hard = set(pm)
    if isinstance(material, dict) and (overlap := hard & set(material)):
        raise ValueError(f"Regions cannot have both a linear material and fixed magnetization: {sorted(overlap)}")
    soft_ids = np.array([i for i, m in enumerate(mats) if m not in hard], int)
    hard_ids = np.array([i for i, m in enumerate(mats) if m in hard], int)
    if soft_ids.size == 0:
        raise ValueError("Planar linear solve: pm covers every region -- no soft iron to solve")
    M_hard = _pm_hard_M(mesh, pm, mats, n)
    Xsoft = _blockdiag_X(_X_from_mats([mats[i] for i in soft_ids], material))
    sdof = np.ravel([[2 * i, 2 * i + 1] for i in soft_ids])
    hdof = np.ravel([[2 * i, 2 * i + 1] for i in hard_ids])
    Nss = N[np.ix_(sdof, sdof)]
    Nsh = N[np.ix_(sdof, hdof)]
    rhs = Xsoft @ (applied[soft_ids].ravel() + Nsh @ M_hard[hard_ids].ravel())
    Msoft = np.linalg.solve(np.eye(2 * len(soft_ids)) - Xsoft @ Nss, rhs).reshape(-1, 2)
    M = np.zeros((n, 2))
    M[soft_ids] = Msoft
    M[hard_ids] = M_hard[hard_ids]
    w = areas / areas.sum()
    return {"M": M, "M_avg": np.array([w @ M[:, 0], w @ M[:, 1]]), "n_el": n, "ndof": 2 * len(soft_ids),
            "pm": True, "linear_solver": "dense-aniso-2d"}
