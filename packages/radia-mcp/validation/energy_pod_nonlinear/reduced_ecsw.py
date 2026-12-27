"""Reduced element-sampled Newton solve for the material equilibrium."""
from time import perf_counter

import numpy as np


NEWTON_TOL = 1e-6


def solve(samples, weights, law, demag, rhs, initial):
    start = perf_counter()
    coordinates = initial.copy()
    flat = np.ascontiguousarray(samples).reshape(-1, len(initial))
    norm = np.linalg.norm(rhs)

    def evaluate(x):
        m = (flat @ x).reshape(-1, 3)
        magnitude = np.linalg.norm(m, axis=1)
        _, secant, differential, energy = law.evaluate(magnitude).T
        residual = demag @ x + flat.T @ ((weights*secant)[:, None]*m).ravel() - rhs
        value = weights @ energy + 0.5*x @ demag @ x - x @ rhs
        return value, residual, m, magnitude, secant, differential

    state = evaluate(coordinates)
    smallest = []
    failure = None
    for iteration in range(61):
        energy, residual, m, magnitude, secant, differential = state
        error = np.linalg.norm(residual)/norm
        unit = np.divide(m, magnitude[:, None], out=np.zeros_like(m),
                         where=magnitude[:, None] > 0)
        direction = np.einsum("pi,pir->pr", unit, samples)
        local = (secant[:, None, None]*samples +
                 (differential-secant)[:, None, None]*unit[:, :, None]*direction[:, None, :])
        tangent = demag + flat.T @ (weights[:, None, None]*local).reshape(flat.shape)
        tangent = (tangent + tangent.T)/2
        if not np.isfinite(tangent).all() or not np.isfinite(error) or not np.isfinite(energy):
            failure = "nonfinite Newton state"
            break
        smallest.append(float(np.linalg.eigvalsh(tangent)[0]))
        if smallest[-1] <= 0:
            failure = "nonpositive reduced tangent"
            break
        if error <= NEWTON_TOL:
            break
        if iteration == 60:
            failure = "Newton iteration limit"
            break
        step = np.linalg.solve(tangent, -residual)
        linear_error = np.linalg.norm(tangent @ step + residual)/np.linalg.norm(residual)
        if not np.isfinite(linear_error) or linear_error > 1e-6:
            failure = "Newton linear residual exceeds tolerance"
            break
        slope = residual @ step
        for scale in 0.5**np.arange(25):
            trial = coordinates + scale*step
            next_state = evaluate(trial)
            if (next_state[0] <= energy + 1e-4*scale*slope or
                    np.linalg.norm(next_state[1]) <= NEWTON_TOL*norm):
                state, coordinates = next_state, trial
                break
        else:
            failure = "line search limit"
            break
    return (coordinates if failure is None else None,
            dict(converged=failure is None, failure=failure, iterations=iteration,
                 residual=float(error) if np.isfinite(error) else None,
                 tangent_min_eigenvalues=smallest, seconds=perf_counter()-start))
