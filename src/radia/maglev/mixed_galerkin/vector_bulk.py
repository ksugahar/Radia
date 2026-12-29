"""Interior conductor curl-curl modes and uniform-field Foster residues."""
from __future__ import annotations

import numpy as np


_POLE_RTOL = 1e-7


def _csr(matrix):
    from scipy.sparse import csr_matrix

    rows, cols, values = matrix.COO()
    return csr_matrix((np.asarray(values), (np.asarray(rows), np.asarray(cols))),
                      shape=(matrix.height, matrix.width))


def _mask(dofs):
    return np.array(list(dofs), dtype=bool)


def BulkFosterVectorViaEigen(mesh, sigma: float, mu: float,
                            n_per_dir: int = 12, order: int = 2,
                            conductor_bnd: str = "conductor_surface",
                            targets=None, *, return_capture=False, max_modes=96):
    """Compute the slowest positive decay modes of a homogeneous conductor.

    The tangential vector potential vanishes on the entire boundary. The
    NGSolve full-match pattern conductor_bnd must select that entire boundary.
    The model excludes the exterior reaction field. It assumes a
    simply connected conductor with connected boundary. The eigenproblem
    uses curl-curl stiffness divided by mu and mass weighted by sigma.
    Gradients are retained in the finite element space and projected out
    in the mass inner product.

    Returns (lam, tau, G, volume, leading_tau). Returns at least the
    starting count up to the positive dimension, with complete clusters
    at the cutoff. Each mode has tau = 1/lam and G = b b.T, where b contains the
    mass inner products of the normalized mode with the three uniform-field
    vector potentials. Sum the residues of a degenerate eigenspace to
    obtain its basis-independent residue. Mesh error can split a
    degenerate eigenvalue into nearby distinct poles.

    leading_tau[k] summarizes the cluster with the largest summed
    directional residue among the computed poles. Clusters group
    numerically coincident eigenvalues (relative separation at most
    1e-7 from the first eigenvalue). The reported time is the cluster's
    residue-weighted mean and ties favor the slower cluster. Mesh
    splitting beyond the coincidence tolerance remains visible in the
    spectrum. The summary can switch when clusters exchange dominance.
    Use the full poles and residues for response fitting.
    n_per_dir starts the search, capped by the positive dimension.
    Double the count until each winning
    cluster carries at least as much residue as all omitted modes can
    carry together. The search stops at the greater of the starting
    count and max_modes (default 96), or at the positive dimension.
    It raises if a direction remains uncertified.
    Completing a coincident cluster can add modes at the cutoff.
    With return_capture, append the three fractions of the discrete
    positive-mode residue represented by the returned modes.
    The former targets argument is deprecated and has no effect on mode
    selection.
    """
    from warnings import warn

    from ngsolve import (BilinearForm, CoefficientFunction, HCurl,
                         Integrate, LinearForm, curl, dx, x, y, z)
    from scipy.sparse.linalg import LinearOperator, eigsh, splu

    if targets is not None:
        warn("targets is deprecated and ignored", DeprecationWarning, stacklevel=2)
    if not (np.isfinite(sigma) and np.isfinite(mu) and sigma > 0 and mu > 0):
        raise ValueError("sigma and mu must be finite and positive")
    if n_per_dir < 1 or max_modes < 1:
        raise ValueError("mode counts must be positive")
    if not all(mesh.Boundaries(conductor_bnd).Mask()):
        raise ValueError("conductor_bnd must select the entire conductor boundary")

    points = np.array([list(vertex.point) for vertex in mesh.vertices])
    lo, hi = points.min(axis=0), points.max(axis=0)
    cx, cy, cz = (lo + hi) / 2
    shift = np.pi**2 / (mu * sigma * np.max(hi - lo)**2)
    fes = HCurl(mesh, order=order, dirichlet=conductor_bnd)
    free = _mask(fes.FreeDofs())
    u, v = fes.TnT()
    stiffness = BilinearForm(fes)
    stiffness += curl(u) * curl(v) / mu * dx
    mass = BilinearForm(fes)
    mass += sigma * u * v * dx
    stiffness.Assemble()
    mass.Assemble()
    S = _csr(stiffness.mat)[free][:, free]
    M = _csr(mass.mat)[free][:, free]
    S = ((S + S.T) * 0.5).tocsc()
    M = ((M + M.T) * 0.5).tocsc()

    gradient, h1 = fes.CreateGradient()
    D = _csr(gradient)[free][:, _mask(h1.FreeDofs())].tocsc()
    limit = S.shape[0] - D.shape[1]
    if limit < 1:
        raise RuntimeError("no positive finite element modes")
    count = min(n_per_dir, limit)

    inverse = splu(S + shift * M)
    if D.shape[1]:
        MD = M @ D
        poisson = splu((D.T @ MD).tocsc())

        def solve(rhs):
            return inverse.solve(rhs) - D @ poisson.solve(D.T @ rhs) / shift
    else:
        solve = inverse.solve

    # On positive modes this has eigenvalues 1/(lambda + shift); it
    # annihilates the gradient kernel rather than returning zero-curl poles.
    op = LinearOperator(S.shape, matvec=solve, dtype=float)
    rx, ry, rz = x - cx, y - cy, z - cz
    drives = [CoefficientFunction(components) / 2 for components in
              ((0, -rz, ry), (rz, 0, -rx), (-ry, rx, 0))]
    loads = []
    for drive in drives:
        load = LinearForm(fes)
        load += sigma * drive * v * dx
        load.Assemble()
        loads.append(load.vec.FV().NumPy()[free])
    loads = np.array(loads).T
    # Parseval in the mass-orthonormal positive eigenspace. Project the
    # Riesz representative of each drive off the discrete gradients.
    representatives = splu(M).solve(loads)
    if D.shape[1]:
        representatives -= D @ poisson.solve(D.T @ loads)
    total = np.sum(representatives * (M @ representatives), axis=0)

    count_limit = min(max(count, max_modes), limit)
    requested = min(count + 4, limit)
    while True:
        if requested == S.shape[0]:
            from scipy.linalg import eigh
            lam, modes = eigh(S.toarray(), M.toarray())
        else:
            lam, modes = eigsh(S, k=requested, M=M, sigma=-shift, OPinv=op, which="LM",
                               ncv=min(S.shape[0], max(2 * requested + 1, 32)), tol=1e-10)
            order_idx = np.argsort(lam)
            lam, modes = lam[order_idx], modes[:, order_idx]
        clusters = _complete_pole_clusters(lam, count, requested == limit)
        if not clusters or clusters[-1].stop < count:
            requested = min(2 * requested, limit)
            continue
        end = clusters[-1].stop
        lam, modes = lam[:end], modes[:, :end]
        sv, mv = S @ modes, M @ modes
        residual = np.linalg.norm(sv - mv * lam, axis=0) / np.linalg.norm(sv, axis=0)
        if np.any(lam <= 0) or np.any(~np.isfinite(residual) | (residual > 1e-6)):
            raise RuntimeError("positive curl-curl eigenmodes did not converge")

        b = modes.T @ loads
        tau = 1 / lam
        directional_residue = b**2
        kept = directional_residue.sum(axis=0)
        capture = np.divide(kept, total, out=np.zeros_like(total), where=total > 0)
        leading_tau, winning = _dominant_pole_times(tau, directional_residue, clusters)
        missing = np.flatnonzero((winning <= 0) | (winning < total - kept))
        if not missing.size:
            break
        if count == count_limit:
            details = ", ".join(f"{'xyz'[k]} (kept fraction {capture[k]:.3e})" for k in missing)
            remedy = "increase max_modes" if max_modes < limit else "use a larger eigenspace"
            raise RuntimeError(
                f"uncertified dominant pole after {end} kept modes for direction(s) {details}; {remedy}")
        count = min(2 * count, count_limit)
        requested = min(count + 4, limit)

    result = (lam, tau, b[:, :, None] * b[:, None, :], float(Integrate(1, mesh)), leading_tau)
    return (*result, capture) if return_capture else result


def _complete_pole_clusters(lam, count, full_spectrum):
    # The first eigenvalue fixes a cluster's boundary. An incomplete
    # trailing cluster stays entirely in the unseen residue budget.
    clusters = []
    start = 0
    while start < count and start < len(lam):
        stop = np.searchsorted(lam, lam[start] * (1 + _POLE_RTOL), side="right")
        if stop == len(lam) and not full_spectrum:
            break
        clusters.append(slice(start, stop))
        start = stop
    return clusters


def _dominant_pole_times(tau, directional_residue, clusters):
    """Select by eigenspace residue, independently of the modal basis."""
    shares = np.array([directional_residue[c].sum(axis=0) for c in clusters])
    leading = {}
    for k, winner in enumerate(np.argmax(shares, axis=0)):
        share = shares[winner, k]
        cluster = clusters[winner]
        if share > 0:
            leading[k] = tau[cluster] @ directional_residue[cluster, k] / share
    return leading, shares.max(axis=0)
