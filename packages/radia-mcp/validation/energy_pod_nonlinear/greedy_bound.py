"""Full residual error estimates for the Example 6 HDiv POD study."""

import numpy as np
from scipy.sparse.linalg import LinearOperator, cg


def monotonicity_constant(inverse, cap, tail_slope):
    """Return the smallest inverse-law slope relative to its initial slope."""
    start = inverse.x[:-1]
    end = inverse.x[1:].copy()
    # PPoly extrapolates the last polynomial if the cap lies past its knots.
    end[-1] = max(end[-1], cap)
    width = np.clip(cap - start, 0, end - start)
    cubic, quadratic, linear, _ = inverse.c
    turning = np.divide(-quadratic, 3 * cubic, out=np.zeros_like(cubic), where=cubic != 0)
    turning = np.clip(turning, 0, width)

    def derivative(offset):
        return linear + offset * (2 * quadratic + 3 * cubic * offset)

    active = width > 0
    beta = min(tail_slope, derivative(0)[active].min(),
               derivative(width)[active].min(), derivative(turning)[active].min())
    nu = float(inverse.derivative()(0.0))
    if not np.isfinite([beta, nu]).all() or min(beta, nu) <= 0:
        raise ValueError("Expected a positive lower bound on inverse material slope")
    return min(1.0, beta / nu)


class ResidualBound:
    """Use a full material residual and an energy-metric Riesz solve."""

    def __init__(self, operator, mass_inverse, nu, alpha, vertex_values, cap):
        self.operator = operator
        self.mass_inverse = mass_inverse
        self.nu = nu
        self.alpha = alpha
        self.vertex_values = vertex_values
        self.cap = cap
        shape = (operator.Space.ndof,) * 2
        self.metric = LinearOperator(shape, matvec=operator.ApplyEnergyMetric, dtype=float)
        self.preconditioner = LinearOperator(shape, matvec=mass_inverse, dtype=float)

    def norm(self, state):
        squared = state @ (self.metric @ state)
        if not np.isfinite(squared) or squared < 0:
            raise RuntimeError("Invalid squared energy norm")
        return np.sqrt(squared)

    def residual(self, state, load):
        peak = np.linalg.norm(self.vertex_values(state), axis=1).max()
        if not np.isfinite(peak):
            raise RuntimeError("Nonfinite vertex magnetization")
        feasible = state
        correction = 0.0
        if peak > self.cap:
            feasible = state * ((1 - 1e-12) * self.cap / peak)
            correction = float(self.norm(state - feasible))
        samples = self.operator.SampleMagnetization(feasible)
        field, _, _, _ = self.operator.EvaluateMaterial(samples)
        residual = (self.operator.ApplyDemagnetization(feasible) +
                    self.operator.AssembleRuleLoad(field) - load)
        return residual, correction

    def mass_dual_upper(self, residual):
        squared = residual @ self.mass_inverse(residual) / self.nu
        if not np.isfinite(squared) or squared < 0:
            raise RuntimeError("Invalid squared dual norm correction")
        return np.sqrt(squared)

    def riesz_interval(self, residual, correction):
        riesz, status = cg(self.metric, residual, M=self.preconditioner,
                           rtol=1e-8, maxiter=10000)
        defect = residual - self.metric @ riesz
        defect_norm = np.linalg.norm(defect)
        if status or not np.isfinite(defect_norm) or defect_norm > 1e-6 * np.linalg.norm(residual):
            raise RuntimeError("Riesz solve failed the true residual check")
        defect_bound = self.mass_dual_upper(defect)
        magnitude = self.norm(riesz)
        lower = correction + max(0.0, magnitude - defect_bound) / self.alpha
        upper = correction + (magnitude + defect_bound) / self.alpha
        return float(lower), float(upper)

    def estimate(self, state, load):
        residual, correction = self.residual(state, load)
        _, upper = self.riesz_interval(residual, correction)
        return upper, correction
