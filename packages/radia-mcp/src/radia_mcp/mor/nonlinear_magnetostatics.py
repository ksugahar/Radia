"""Small energy-based POD example with three-component material blocks."""

try:
    import numpy as np
except ImportError:
    np = None


def material(state, beta=0.2):
    """Return the inverse law and its tangent for one vector."""
    if np is None:
        raise ImportError("The magnetostatics example requires NumPy.")
    transverse = beta + state @ state
    return transverse * state, transverse * np.eye(3) + 2 * np.outer(state, state)


class MagnetostaticExample:
    def __init__(self, beta=0.2, nu=1.0):
        self.beta = beta
        self.nu = nu
        if np is None:
            raise ImportError("The magnetostatics example requires NumPy.")
        rng = np.random.default_rng(17)
        factors = 0.1 * rng.standard_normal((4, 12))
        self.demag = factors.T @ factors
        self.weights = np.linspace(0.8, 1.2, 4)
        self.metric = self.demag + nu * np.diag(np.repeat(self.weights, 3))

    def residual_tangent(self, state, load):
        residual = self.demag @ state - load
        tangent = self.demag.copy()
        for i, weight in enumerate(self.weights):
            block = slice(3 * i, 3 * (i + 1))
            field, jacobian = material(state[block], self.beta)
            residual[block] += weight * field
            tangent[block, block] += weight * jacobian
        return residual, tangent

    def solve(self, load, basis=None):
        if basis is None:
            basis = np.eye(len(load))
        coordinates = np.zeros(basis.shape[1])
        for _ in range(100):
            residual, tangent = self.residual_tangent(basis @ coordinates, load)
            projected = basis.T @ residual
            norm = np.linalg.norm(projected)
            if norm < 1e-11:
                return basis @ coordinates
            step = np.linalg.solve(basis.T @ tangent @ basis, projected)
            for exponent in range(30):
                trial = coordinates - 2.0**(-exponent) * step
                trial_residual, _ = self.residual_tangent(basis @ trial, load)
                if np.linalg.norm(basis.T @ trial_residual) < norm:
                    coordinates = trial
                    break
            else:
                raise RuntimeError("Newton line search failed.")
        raise RuntimeError("Newton iteration limit reached.")

    def pod(self, loads):
        snapshots = np.column_stack([self.solve(load) for load in loads])
        factor = np.linalg.cholesky(self.metric).T
        modes, _, _ = np.linalg.svd(factor @ snapshots, full_matrices=False)
        return np.linalg.solve(factor, modes)

    def bound(self, state, load):
        residual, _ = self.residual_tangent(state, load)
        alpha = min(1.0, self.beta / self.nu)
        return np.sqrt(residual @ np.linalg.solve(self.metric, residual)) / alpha
