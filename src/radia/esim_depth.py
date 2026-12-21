"""Bounded depth refinement for the ESIM phasor cell (not a cycle solver)."""
from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded


def _aitken_weight(residual, previous, weight):
    """Panel-wise relaxation with fallback when the fixed-point residual grows."""
    delta = residual - previous
    denominator = np.sum(abs(delta)**2, axis=1)
    numerator = np.sum((previous.conj()*delta).real, axis=1)
    ratio = np.divide(-weight*numerator, denominator, out=np.full_like(weight, .5),
                      where=denominator > 0)
    growing = np.sum(abs(residual)**2, axis=1) > np.sum(abs(previous)**2, axis=1)
    return np.where(growing, .5, np.clip(ratio, .25, 1.5))


class TemperatureCellBatch:
    """Independent finite cells sharing a node count, packed into one band."""

    def __init__(self, nodes, temperatures, cylinder, material, frequency):
        self.nodes = nodes
        self.cylinder = np.asarray(cylinder, dtype=bool)
        self.material = material
        self.temperature = (temperatures[:, 1:] + temperatures[:, :-1]) / 2
        self.dx = np.diff(nodes, axis=1)
        if (not np.isfinite(nodes).all()
                or np.any(self.dx <= 64*np.finfo(float).eps*nodes[:, -1:])):
            raise ValueError("unresolved ESIM-T depth interval")
        material.Conductivity(temperatures)
        self.rho = 1 / material.Conductivity(self.temperature)
        radius = (nodes[:, 1:] + nodes[:, :-1]) / 2
        weight = np.where(self.cylinder[:, None], radius, 1.)
        self.conductance = self.rho * weight / self.dx
        self.volume = self.dx * weight
        self.omega = 2*np.pi*frequency
        self.mu = material.Permeability(self.temperature, 0.)
        self.active_counts = []
        self.relative_change = 0.

    def Solve(self, amplitude, tol=1e-8, max_iter=200, *, strict=True):
        if max_iter < 1 or not 0 < tol < 1:
            raise ValueError("invalid ESIM-T nonlinear iteration controls")
        amplitude = np.asarray(amplitude, dtype=float)
        if (amplitude.shape != self.cylinder.shape
                or not np.isfinite(amplitude).all() or np.any(amplitude <= 0)):
            raise ValueError("expected positive finite amplitudes for all ESIM-T panels")
        active = np.arange(len(amplitude))
        field = np.empty_like(self.nodes, dtype=complex)
        n = self.nodes.shape[1]
        previous = np.zeros_like(self.mu)
        weights = np.ones(len(amplitude))
        self.relative_change = 0.
        for iteration in range(max_iter):
            self.active_counts.append(len(active))
            mu = self.mu[active]
            conductance = self.conductance[active]
            mass = .5j * self.omega * mu * self.volume[active]
            diagonal = np.zeros((len(active), n), dtype=complex)
            diagonal[:, :-1] += conductance + mass
            diagonal[:, 1:] += conductance + mass
            upper, lower = -conductance.copy(), -conductance.copy()
            rhs = np.zeros_like(diagonal)
            cylinder = self.cylinder[active]
            diagonal[cylinder, -1] = diagonal[~cylinder, 0] = 1
            lower[cylinder, -1] = upper[~cylinder, 0] = 0
            rhs[cylinder, -1] = amplitude[active[cylinder]]
            rhs[~cylinder, 0] = amplitude[active[~cylinder]]
            scale = np.abs(diagonal)
            diagonal /= scale
            upper /= scale[:, :-1]
            lower /= scale[:, 1:]
            rhs /= scale
            band = np.zeros((3, len(active), n), dtype=complex)
            band[0, :, 1:] = upper
            band[1] = diagonal
            band[2, :, :-1] = lower
            h = solve_banded((1, 1), band.reshape(3, -1), rhs.ravel(),
                             check_finite=False).reshape(rhs.shape)
            residual = diagonal*h-rhs
            residual[:, :-1] += upper*h[:, 1:]
            residual[:, 1:] += lower*h[:, :-1]
            if (not np.isfinite(h).all()
                    or np.any(np.linalg.norm(residual, axis=1) > 1e-6*amplitude[active])):
                raise RuntimeError("ESIM-T batched algebraic residual failed")
            field[active] = h
            midpoint = abs((h[:, :-1] + h[:, 1:]) * .5)
            target = self.material.Permeability(self.temperature[active], midpoint)
            change = np.max(abs(target-mu), axis=1) / np.max(abs(mu), axis=1)
            unfinished = change >= tol
            if not np.any(unfinished) or iteration + 1 == max_iter:
                self.relative_change = float(np.max(change))
                if strict and np.any(unfinished):
                    raise RuntimeError("ESIM-T batched nonlinear iteration limit")
                break
            active = active[unfinished]
            residual = (target-mu)[unfinished]
            if iteration:
                weights[active] = _aitken_weight(residual, previous[active], weights[active])
            previous[active] = residual
            trial = mu[unfinished] + weights[active, None]*residual
            bad = np.any(trial <= 0, axis=1)
            weights[active[bad]] = .5
            self.mu[active] = mu[unfinished] + weights[active, None]*residual
        loss = .5 * self.rho * abs(np.diff(field, axis=1)/self.dx)**2
        volume = self.volume / np.where(self.cylinder, self.nodes[:, -1], 1.)[:, None]
        power = np.sum(loss*volume, axis=1)
        midpoint = abs((field[:, :-1]+field[:, 1:])*.5)
        reactive = .5*self.omega*np.sum(self.mu*midpoint**2*volume, axis=1)
        return 2*(power+1j*reactive)/amplitude**2, power, loss


def _add_depth_arguments(parser):
    parser.add_argument('--esim-cell-max-iter', type=int, default=200,
                        help='Bounded nonlinear iterations per ESIM depth mesh')
    parser.add_argument('--esim-cell-mesh-tol', type=float, default=1e-3,
                        help='Relative nested depth Z and power convergence')
    parser.add_argument('--esim-cell-max-nodes', type=int, default=32769,
                        help='Maximum ESIM probe mesh nodes; unresolved cells fail')


def _depth_controls(args):
    return dict(cell_max_iter=getattr(args, 'esim_cell_max_iter', 200),
                mesh_tol=getattr(args, 'esim_cell_mesh_tol', 1e-3),
                max_nodes=getattr(args, 'esim_cell_max_nodes', 32769))


def DepthMesh(length, delta, count, cylinder=False):
    """Fixed physical grading strength; increasing count never collapses cells."""
    if not np.isfinite(length) or length <= 0 or int(count) != count or count < 4:
        raise ValueError('ESIM depth requires positive length and >=4 nodes')
    strength = np.log1p(length / max(float(delta), length * 1e-12))
    t = np.linspace(0., 1., int(count))
    depth = length * np.expm1(strength * t) / np.expm1(strength) if strength else length*t
    return length - depth[::-1] if cylinder else depth


def _linear_cell(solver, H0, mu, *, element_rho=None):
    """Conservative nonuniform control volumes, row scaled before band solve.

    exp(+i omega t): -rho div(grad H) + i omega mu H = 0.
    Axis and insulated midplane have zero flux; halfspace end has H=0.
    """
    x = solver.mesh_points
    dx = np.diff(x)
    if not np.all(np.isfinite(dx)) or np.any(dx <= 64*np.finfo(float).eps*x[-1]):
        raise RuntimeError('ESIM depth mesh has unresolved floating-point intervals')
    n = len(x)
    cylinder = getattr(solver, 'geometry', '') == 'cylinder'
    finite = hasattr(solver, 'half_thickness')
    faces = (x[:-1] + x[1:])*.5
    left = np.r_[x[0], faces]
    right = np.r_[faces, x[-1]]
    volume = (right**2-left**2)*.5 if cylinder else right-left
    rho = solver.rho if element_rho is None else element_rho
    conductance = rho * (faces if cylinder else 1.) / dx
    lower = np.zeros(n-1, complex)
    upper = np.zeros(n-1, complex)
    if element_rho is None:
        diagonal = 1j*solver.omega*mu*volume
    else:
        mass = .5j * solver.omega * mu * dx * (faces if cylinder else 1.)
        diagonal = np.r_[mass, 0] + np.r_[0, mass]
    diagonal[:-1] += conductance
    diagonal[1:] += conductance
    lower[:] = -conductance
    upper[:] = -conductance
    rhs = np.zeros(n, complex)
    if cylinder:
        diagonal[-1], lower[-1], rhs[-1] = 1., 0., H0
    else:
        diagonal[0], upper[0], rhs[0] = 1., 0., H0
        if not finite:
            diagonal[-1], lower[-1], rhs[-1] = 1., 0., 0.
    scale = np.abs(diagonal)
    lower /= scale[1:]
    upper /= scale[:-1]
    diagonal /= scale
    rhs /= scale
    band = np.zeros((3, n), complex)
    band[0, 1:], band[1], band[2, :-1] = upper, diagonal, lower
    field = solve_banded((1, 1), band, rhs)
    residual = diagonal*field-rhs
    residual[1:] += lower*field[:-1]
    residual[:-1] += upper*field[1:]
    denominator = np.linalg.norm(rhs)
    relative = np.linalg.norm(residual)/max(denominator, np.finfo(float).tiny)
    if not np.all(np.isfinite(field)) or relative > 1e-6:
        raise RuntimeError(f'ESIM algebraic residual failed: {relative:g}')
    solver._last_linear_residual = float(relative)
    return field


class AdaptiveDepth:
    def _configure_depth(self, mesh_tol, max_nodes, max_refinements, cell_max_iter):
        if not np.isfinite(self.sigma) or self.sigma <= 0 or not np.isfinite(self.frequency) or self.frequency <= 0:
            raise ValueError('ESIM diffusion requires positive finite conductivity and frequency')
        if not np.isfinite(mesh_tol) or not 0 < mesh_tol < 1:
            raise ValueError('mesh_tol must be in (0,1)')
        for name, value, minimum in [('max_nodes', max_nodes, 8),
                                     ('max_refinements', max_refinements, 1),
                                     ('cell_max_iter', cell_max_iter, 1)]:
            if isinstance(value, bool) or int(value) != value or value < minimum:
                raise ValueError(f'{name} must be an integer >= {minimum}')
        self.mesh_tol = float(mesh_tol)
        self.max_nodes = int(max_nodes)
        self.max_refinements = int(max_refinements)
        self.cell_max_iter = int(cell_max_iter)

    def Solve(self, H0, tol=1e-6, max_iter=None, relaxation=.5, R_local=None):
        result = self._adaptive_solve(H0, tol, max_iter, relaxation, R_local)
        if hasattr(self, 'half_thickness'):
            return result
        # A half-space needs a second, independent domain-depth check.
        original, original_L = self.mesh_points, self.L
        depth_history = []
        try:
            for _ in range(4):
                self.L *= 2
                self.mesh_points = DepthMesh(self.L, self.delta_initial, self.n_nodes)
                extended = self._adaptive_solve(H0, tol, max_iter, relaxation)
                error = max(abs(extended[k]-result[k])/max(abs(extended[k]), np.finfo(float).tiny)
                            for k in ('Z', 'P_prime', 'Q_prime'))
                depth_history.append(dict(length_m=self.L, relative_error=float(error)))
                if error <= self.mesh_tol:
                    extended.update(depth_converged=True, depth_history=depth_history)
                    return extended
                result = extended
            raise RuntimeError('ESIM half-space depth budget exhausted')
        finally:
            self.mesh_points, self.L = original, original_L

    def _adaptive_solve(self, H0, tol=1e-6, max_iter=None, relaxation=.5, R_local=None):
        if not np.isfinite(H0) or H0 <= 0:
            raise ValueError('ESIM H0 must be finite and positive (peak A/m)')
        max_iter = self.cell_max_iter if max_iter is None else max_iter
        if int(max_iter) != max_iter or max_iter < 1 or not 0 < relaxation <= 1 or not 0 < tol < 1:
            raise ValueError('Invalid ESIM nonlinear iteration controls')
        if R_local is not None:
            if not hasattr(self, 'SetRadius'):
                raise ValueError('R_local requires a finite cell')
            self.SetRadius(float(R_local))
        original, original_n = self.mesh_points, self.n_nodes
        history = []
        try:
            coarse = self._solve_on_mesh(H0, tol, int(max_iter), relaxation)
            for level in range(self.max_refinements):
                if not coarse['converged']:
                    raise RuntimeError(f"ESIM nonlinear iteration limit: iterations={coarse['iterations']}, relative_change={coarse['relative_change']:g}")
                x = self.mesh_points.copy()
                if 2*len(x)-1 > self.max_nodes:
                    raise RuntimeError('ESIM depth node budget exhausted before mesh convergence')
                self.mesh_points = np.sort(np.r_[x, (x[:-1]+x[1:])*.5])
                self.n_nodes = len(self.mesh_points)
                fine = self._solve_on_mesh(H0, tol, int(max_iter), relaxation)
                if not fine['converged']:
                    raise RuntimeError(f"ESIM nonlinear iteration limit on refined mesh: iterations={fine['iterations']}")
                errors = [abs(fine[k]-coarse[k])/max(abs(fine[k]), np.finfo(float).tiny)
                          for k in ('Z', 'P_prime', 'Q_prime')]
                history.append(dict(nodes=self.n_nodes, Z_real=float(fine['Z'].real),
                    Z_imag=float(fine['Z'].imag), P_prime=float(fine['P_prime']),
                    relative_errors=errors, iterations=fine['iterations']))
                if max(errors) <= self.mesh_tol:
                    fine.update(mesh_converged=True, mesh_relative_error=max(errors),
                                mesh_history=history, linear_residual=self._last_linear_residual)
                    return fine
                # Compare local Joule integrals on nested pairs; bulk-mark the
                # dominant depth intervals instead of refining the inert core.
                if 'element_power' in coarse:
                    indicator = abs(fine['element_power'].reshape(-1, 2).sum(axis=1)
                                    - coarse['element_power'])
                else:
                    h = coarse['H_solution']
                    hf = fine['H_solution']
                    q = abs(np.diff(h))**2/np.diff(x)
                    qf = (abs(np.diff(hf))**2/np.diff(self.mesh_points)).reshape(-1, 2).sum(axis=1)
                    weight = (x[1:]+x[:-1])/(2*x[-1]) if getattr(self, 'geometry', '') == 'cylinder' else 1.
                    indicator = abs(qf-q)*weight
                order = np.argsort(indicator)[::-1]
                total = indicator.sum()
                marked = order[:np.searchsorted(np.cumsum(indicator[order]), .75*total)+1] if total else order
                self.mesh_points = np.sort(np.r_[x, (x[marked]+x[marked+1])*.5])
                self.n_nodes = len(self.mesh_points)
                coarse = self._solve_on_mesh(H0, tol, int(max_iter), relaxation)
            raise RuntimeError('ESIM depth refinement budget exhausted before mesh convergence')
        finally:
            # Numerical output owns its mesh; cache identity remains the
            # declared seed/accuracy controls, not last field's adaptive grid.
            self.mesh_points, self.n_nodes = original, original_n
