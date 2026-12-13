"""Energy-POD reduced-order workflow for nonlinear HDiv-MMM (CPU).

Built only on Radia's public prepared operator
(``radia.vim.PrepareHDivMaterialOperator``): Radia owns the full-order
operator, the material law, the projected operators and the reduced material
assembly; this module owns snapshot generation, the energy-orthonormal basis,
the reduced Newton solve and ECSW element sampling.

Call everything inside the caller's ``ngsolve.TaskManager()`` with one
prepared owner per case.  Nothing here certifies accuracy: measure the
reduced solution against full-order solves at held-out drives.  Projection
runs one basis column at a time on the CPU; no GPU route and no large-scale
performance is claimed.
"""
from __future__ import annotations

import numpy as np

RESIDUAL_LIMIT = 1e-6  # Radia's linear/nonlinear true relative residual limit


def InitialReluctivity(owner, *, Region=None) -> float:
    """Differential reluctivity of the material law at zero magnetization."""
    return float(owner.EvaluateMaterial(np.zeros((1, 3)), Region=Region)[2][0])


def LinearState(owner, load, *, Region=None):
    """Frozen initial-reluctivity solution for ``load`` and that reluctivity."""
    nu0 = InitialReluctivity(owner, Region=Region)
    return owner.SolveWithReluctivity(load, nu0), nu0


def SecantIncrements(owner, load, linear, nu0, drive, *, steps=6):
    """kH snapshots: state increments of ``steps`` secant (fixed-point) updates.

    Starts from ``drive * linear``.  Each step evaluates H = M / chi at the
    material points, updates the positive secant susceptibility through the
    monotone inverse law and solves the frozen-reluctivity problem.  Zero-field
    points keep the initial susceptibility.  Single-law tables only (the inverse
    is taken without a region).
    """
    if int(steps) != steps or steps < 1:
        raise ValueError("steps must be a positive integer")
    scaled = drive * load
    state = drive * linear
    susceptibility = np.full(1, 1.0 / nu0)
    increments = []
    for _ in range(int(steps)):
        field = owner.SampleMagnetization(state) / susceptibility.reshape(-1, 1)
        magnitude = np.linalg.norm(field, axis=1)
        magnetization = owner.EvaluateMagnetization(field)
        susceptibility = np.divide(np.linalg.norm(magnetization, axis=1), magnitude,
                                   out=np.full(len(field), 1.0 / nu0), where=magnitude > 0)
        new_state = owner.SolveWithReluctivity(scaled, 1.0 / susceptibility, Initial=state)
        increments.append(new_state - state)
        state = new_state
    return increments


def EnergyBasis(owner, snapshots, *, anchor=None, relative_cutoff=1e-14):
    """Energy-orthonormal POD basis (``V.T @ G @ V = I`` with G the energy metric).

    ``snapshots`` is a list of ``(n,)`` states or an ``(n, k)`` array.  With
    ``anchor`` (normally the linear state) the first column spans it exactly and
    the snapshots are orthogonalized against it.  Modes are ordered by energy and
    kept while the metric eigenvalue exceeds ``relative_cutoff`` times the largest.
    Returns ``(basis, info)``; ``info["orthonormality_error"]`` is the Frobenius
    norm of ``V.T G V - I`` measured with a fresh projection.
    """
    from scipy.linalg import solve_triangular

    samples = np.column_stack(snapshots) if not isinstance(snapshots, np.ndarray) else snapshots
    samples = np.ascontiguousarray(samples, dtype=np.float64)
    if samples.ndim != 2 or samples.shape[1] == 0:
        raise ValueError("Need at least one snapshot of shape (n,)")
    q = None
    if anchor is not None:
        anchor = np.ascontiguousarray(anchor, dtype=np.float64)
        metric, _ = owner.ProjectEnergyMetric(np.column_stack((anchor, samples)))
        if metric[0, 0] <= 0:
            raise RuntimeError("The anchor state has no energy")
        q = anchor / np.sqrt(metric[0, 0])
        samples = samples - np.outer(q, metric[0, 1:] / np.sqrt(metric[0, 0]))
    weighted, _ = owner.ProjectEnergyMetric(samples)
    norms = np.sqrt(np.maximum(0.0, weighted.diagonal()))
    keep = norms > max(1e-15, norms.max() * 1e-13)
    if not np.any(keep):
        raise RuntimeError("Snapshots carry no energy beyond the anchor")
    modes = samples[:, keep] / norms[keep]
    normalized = weighted[np.ix_(keep, keep)] / np.outer(norms[keep], norms[keep])
    values, vectors = np.linalg.eigh((normalized + normalized.T) * 0.5)
    keep = values > relative_cutoff * values[-1]
    modes = modes @ (vectors[:, keep][:, ::-1] / np.sqrt(values[keep][::-1]))
    if q is not None:
        cross, _ = owner.ProjectEnergyMetric(np.column_stack((q, modes)))
        modes = modes - np.outer(q, cross[0, 1:])
    gram, _ = owner.ProjectEnergyMetric(modes)
    lower = np.linalg.cholesky((gram + gram.T) * 0.5)
    modes = solve_triangular(lower, modes.T, lower=True).T
    basis = modes if q is None else np.column_stack((q, modes))
    gram, stats = owner.ProjectEnergyMetric(basis)
    deviation = float(np.linalg.norm(gram - np.eye(len(gram))))
    return basis, {"rank": basis.shape[1], "eigenvalues": values[keep][::-1].tolist(),
                   "orthonormality_error": deviation, "projection": stats}


def SolveReduced(reduced, reduced_load, initial=None, *, max_iterations=60,
                 tolerance=RESIDUAL_LIMIT, armijo=1e-4, max_backtracks=25):
    """Energy Newton with Armijo backtracking on a prepared reduced assembly.

    Converged when the reduced residual norm is at most ``tolerance`` times the
    reduced load norm.  Returns ``(coordinates, info)``; raises when the line
    search or the iteration budget fails.  A zero load returns zero.
    """
    load = np.ascontiguousarray(reduced_load, dtype=np.float64)
    scale = float(np.linalg.norm(load))
    coords = np.zeros_like(load) if initial is None else np.array(initial, dtype=np.float64)
    if scale == 0:
        return np.zeros_like(load), {"iterations": 0, "relative_residual": 0.0}
    history = []
    for iteration in range(int(max_iterations) + 1):
        energy, residual, tangent = reduced.Evaluate(coords, ReducedLoad=load)
        relative = float(np.linalg.norm(residual) / scale)
        history.append(relative)
        if relative <= tolerance:
            return coords, {"iterations": iteration, "relative_residual": relative,
                            "history": history}
        if iteration == max_iterations:
            break
        step = np.linalg.solve((tangent + tangent.T) * 0.5, -residual)
        slope = float(residual @ step)
        for alpha in 0.5 ** np.arange(int(max_backtracks)):
            trial = coords + alpha * step
            trial_energy, trial_residual, _ = reduced.Evaluate(trial, Tangent=False, ReducedLoad=load)
            if (trial_energy <= energy + armijo * alpha * slope
                    or np.linalg.norm(trial_residual) <= tolerance * scale):
                coords = trial
                break
        else:
            raise RuntimeError(f"Reduced line search failed at iteration {iteration}: "
                               f"relative residual {relative:.3e}")
    raise RuntimeError(f"Reduced Newton budget exhausted: relative residual {relative:.3e}")


def TrainECSW(full_reduced, training_coordinates, elements, *, batch=512,
              tolerance=1e-8, max_iterations=None):
    """Fit nonnegative element weights (ECSW) to full-rule material contributions.

    ``full_reduced`` is ``owner.PrepareReducedAssembly(basis)`` (full rule);
    ``training_coordinates`` are reduced states (e.g. converged training
    solutions); ``elements`` the candidate volume element numbers.  Each training
    state contributes its material energy and residual, scaled by their full
    sums so every state weighs equally.  Contributions are gathered in element
    batches.  Returns ``(elements, weights, info)`` for
    ``owner.PrepareReducedAssembly(basis, Elements=..., Weights=...)``.
    The NNLS is dense in the number of candidate elements.
    """
    from scipy.optimize import nnls

    elements = np.asarray(elements)
    if elements.ndim != 1 or elements.size == 0:
        raise ValueError("elements must be a non-empty 1-D list of element numbers")
    blocks, targets = [], []
    for coords in training_coordinates:
        coords = np.ascontiguousarray(coords, dtype=np.float64)
        energy = np.empty(elements.size)
        residual = np.empty((elements.size, coords.size))
        for start in range(0, elements.size, int(batch)):
            part = elements[start:start + int(batch)]
            energy[start:start + part.size], residual[start:start + part.size] = \
                full_reduced.EvaluateMaterialByElement(coords, part)
        design = np.vstack((energy[None, :], residual.T))
        target = design.sum(axis=1)
        norm = np.linalg.norm(target)
        if norm == 0:
            continue
        blocks.append(design / norm)
        targets.append(target / norm)
    if not blocks:
        raise ValueError("Training states carry no material contribution")
    design, target = np.vstack(blocks), np.concatenate(targets)
    kwargs = {} if max_iterations is None else {"maxiter": int(max_iterations)}
    weights, _ = nnls(design, target, **kwargs)
    selected = weights > tolerance * weights.max()
    fit = float(np.linalg.norm(design[:, selected] @ weights[selected] - target)
                / np.linalg.norm(target))
    return elements[selected], weights[selected], {
        "sample_size": int(selected.sum()), "candidates": int(elements.size),
        "relative_fit_residual": fit, "training_states": len(blocks)}


def ContinuationSolve(owner, load, drives, *, initial=None, max_depth=4):
    """Opt-in drive sweep: reuse each converged state, bisect failed increments.

    Not the default route: ``owner.Solve`` from zero stays the plain call.  Every
    failed attempt is kept in the returned record.  Returns ``(states, record)``
    with one converged state per requested drive.
    """
    record, states = [], []
    lower, state = 0.0, initial

    def advance(low, start, high, depth):
        try:
            result = owner.Solve(high * load, Initial=start)
            record.append({"from": low, "to": high, "ok": True})
            return result
        except RuntimeError as exc:
            record.append({"from": low, "to": high, "ok": False, "error": str(exc)})
            if depth >= max_depth:
                raise
            middle = 0.5 * (low + high)
            mid_state = advance(low, start, middle, depth + 1)
            return advance(middle, mid_state, high, depth + 1)

    for drive in drives:
        state = advance(lower, state, float(drive), 0)
        states.append(state)
        lower = float(drive)
    return states, record


def RelativeFieldError(owner, reference, state, points, applied_h):
    """``|B(state) - B(reference)| / |B_total(reference)|`` at ``points``.

    ``applied_h`` is the applied H (A/m) at ``points`` for the same drive; the
    MU0 factor cancels, so H is compared directly.
    """
    reference_h = owner.Field(reference, points)
    delta = owner.Field(state - reference, points)
    return float(np.linalg.norm(delta) / np.linalg.norm(reference_h + applied_h))
