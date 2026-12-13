"""Pointwise constrained material energy for planar HDiv Newton."""

import ngsolve as ng
import numpy as np
from scipy.interpolate import PPoly

from radia import MU0
from radia.planar_materials import FieldStrengthMagnetizationArrays

from ._nonlinear import _bh_table_funcs, _material_rule_space, _rule_integrator


class _PlanarMaterial:
    """Proximal evaluation of the inverse co-energy on its closed ball."""

    def __init__(self, table):
        h, m, chi = FieldStrengthMagnetizationArrays(table)
        if not (np.isfinite(h).all() and np.isfinite(m).all() and
                m[0] == 0 and np.all(np.diff(m) >= 0) and chi > 0):
            raise ValueError("Planar energy requires a monotone soft-iron magnetization table")
        cap_row = np.searchsorted(m, m[-1])
        h, m = h[:cap_row + 1], m[:cap_row + 1]
        _, flux, _, self.hmax, self.cap = _bh_table_funcs(h, MU0 * (h + m))
        coefficients = flux.c / MU0
        coefficients[-2] -= 1
        coefficients[-1] -= h[:-1]
        self.magnetization = PPoly(coefficients, h)
        self.slope = self.magnetization.derivative()
        self.integral = self.magnetization.antiderivative()
        self.penalty = max(1., 1. / chi)

    def evaluate(self, q, penalty_scale=1.):
        # Minimize U(|z|) + rho |z-q|^2/2 over |z| <= Ms. The local
        # scalar root is monotone in H even when dM/dH vanishes.
        rho = self.penalty * penalty_scale
        radius = np.linalg.norm(q, axis=1)
        target = rho * radius
        saturated = target >= self.hmax + rho * self.cap
        lower = np.zeros_like(radius)
        upper = np.full_like(radius, self.hmax)
        field = np.minimum(target, self.hmax)
        for _ in range(52):
            value = field + rho * self.magnetization(field) - target
            if np.all(saturated | (np.abs(value) <= 8 * np.finfo(float).eps * target)):
                break
            lower = np.where(value < 0, field, lower)
            upper = np.where(value > 0, field, upper)
            candidate = field - value / (1 + rho * self.slope(field))
            field = np.where((candidate >= lower) & (candidate <= upper),
                             candidate, (lower + upper) * 0.5)
        field[saturated] = self.hmax
        amplitude = np.where(saturated, self.cap, self.magnetization(field))
        radial_gradient = np.where(saturated, target - rho * self.cap, field)
        radial_tangent = np.where(saturated, rho, rho / (1 + rho * self.slope(field)))
        secant = np.divide(radial_gradient, radius,
                           out=np.full_like(radius, rho / (1 + rho * self.slope(0))),
                           where=radius > 0)
        direction = np.divide(q, radius[:, None], out=np.zeros_like(q),
                              where=radius[:, None] > 0)
        gradient = direction * radial_gradient[:, None]
        tangent = (secant[:, None, None] * np.eye(2)
                   + (radial_tangent - secant)[:, None, None]
                   * direction[:, :, None] * direction[:, None, :])
        energy = field * amplitude - self.integral(field) + 0.5 * radial_gradient**2 / rho
        return gradient, tangent, energy


class _PlanarEnergy:
    """NGSolve quadrature assembly of the weak gradient and tangent."""

    def __init__(self, fes, table, *, quadrature_order=None):
        self.rule = _material_rule_space(fes)
        if quadrature_order is not None and quadrature_order > self.rule.globalorder:
            self.rule = ng.comp.IntegrationRuleSpace(fes.mesh, order=quadrature_order)
        self.tangent_is_cached = False
        self.measure = ng.dx(intrules=self.rule.GetIntegrationRules())
        self.magnetization = ng.GridFunction(fes)
        self.samples = ng.GridFunction(ng.VectorValued(self.rule, dim=2))
        self.force = ng.GridFunction(self.samples.space)
        self.tensor = ng.GridFunction(ng.VectorValued(self.rule, dim=4))
        npoints = self.rule.ndof
        self.shift = np.zeros((npoints, 2))
        self.penalty_scale = 1.
        self.caps = np.empty(npoints)
        tables = table if isinstance(table, dict) else dict.fromkeys(fes.mesh.GetMaterials(), table)
        missing = set(fes.mesh.GetMaterials()).difference(tables)
        if missing:
            raise ValueError(f"Planar energy B-H table missing regions {sorted(missing)}")
        regions = ng.GridFunction(self.rule)
        regions.Interpolate(fes.mesh.MaterialCF({name: i for i, name in enumerate(tables)}))
        labels = np.rint(regions.vec.FV().NumPy()).astype(int)
        self.materials = []
        self.penalty = np.empty(npoints)
        for i, values in enumerate(tables.values()):
            law = _PlanarMaterial(values)
            points = np.flatnonzero(labels == i)
            self.materials.append((points, law))
            self.caps[points] = law.cap
            self.penalty[points] = law.penalty

        weights = ng.LinearForm(self.rule)
        weights += self.rule.TestFunction() * self.measure
        weights.Assemble()
        self.weights = weights.vec.FV().NumPy().copy()
        trial, test = fes.TnT()
        self.load = ng.LinearForm(fes)
        self.load += self.force * test * self.measure
        self.mass = ng.BilinearForm(fes)
        self.mass += _rule_integrator(test * (self.tensor.Reshape((2, 2)) * trial), self.rule)

    def evaluate(self, coefficients):
        self.magnetization.vec.FV().NumPy()[:] = coefficients
        self.samples.Interpolate(self.magnetization)
        samples = self.samples.vec.FV().NumPy().reshape(2, -1).T
        force = self.force.vec.FV().NumPy().reshape(2, -1).T
        tensor = self.tensor.vec.FV().NumPy().reshape(4, -1).T
        energy = 0.
        for points, law in self.materials:
            gradient, tangent, density = law.evaluate(samples[points] + self.shift[points], self.penalty_scale)
            force[points] = gradient
            tensor[points] = tangent.reshape(-1, 4)
            energy += self.weights[points] @ density
        self.load.Assemble()
        return energy, self.load.vec.FV().NumPy().copy()

    def solve(self, body, rhs, tol, maxit, initial=None, *, tangent_reuse=True, dual_state=None, input_jump=True):
        """Solve the projected KKT equations by augmented Lagrangian Newton."""
        from ._solve import _energy_armijo_line_search, _refresh_energy_tangent

        if not (np.isfinite(tol) and tol > 0 and maxit > 0):
            raise ValueError("Planar energy requires positive tolerance and iteration limit")
        state = np.zeros(body.ndof) if initial is None else np.array(initial, dtype=float, copy=True)
        if state.shape != (body.ndof,) or not np.isfinite(state).all():
            raise ValueError("Planar initial magnetization must match the HDiv space and be finite")
        if dual_state is None:
            self.shift.fill(0.)
            self.penalty_scale = 1.
        else:
            self.shift[:], self.penalty_scale = dual_state
        carry_tangent = self.tangent_is_cached and tangent_reuse and not input_jump
        tangent_ready = carry_tangent
        self.tangent_is_cached = False
        scale = max(np.linalg.norm(rhs), np.finfo(float).tiny)
        iteration = 0
        assemblies = 0
        previous_mismatch = np.inf
        for update in range(maxit):
            previous_residual = None
            force_refresh = False
            while True:
                energy, material = self.evaluate(state)
                demag = body.apply_demag(state)
                residual = rhs - demag - material
                relative = np.linalg.norm(residual) / scale
                if relative <= 0.5 * tol:
                    break
                if iteration >= maxit:
                    raise RuntimeError(f"Planar energy Newton exhausted {maxit} steps (residual {relative:.3g})")
                initial_chord = update == 0 and previous_residual is None and carry_tangent
                rebuild = force_refresh or (not initial_chord and _refresh_energy_tangent(
                    tangent_reuse, previous_residual, relative))
                if rebuild:
                    self.mass.Assemble()
                    assemblies += 1
                    tangent_ready = True
                configured = self.mass.mat if rebuild else None
                direction = body._solve_mass_system(configured, 1., residual)
                change_demag = body.apply_demag(direction)
                weak_tangent = self.mass.mat.CreateColVector()
                direction_vector = self.mass.mat.CreateRowVector()
                direction_vector.FV().NumPy()[:] = direction
                self.mass.mat.Mult(direction_vector, weak_tangent)
                error = np.linalg.norm(change_demag + weak_tangent.FV().NumPy() - residual)
                if error > 1e-6 * np.linalg.norm(residual):
                    raise RuntimeError("Planar Newton tangent solve exceeded the true residual limit")
                norm_direction = float(direction @ direction)

                def trial_energy(trial):
                    value, trial_material = self.evaluate(trial)
                    fraction = float((trial - state) @ direction) / norm_direction
                    remaining = rhs - demag - fraction * change_demag - trial_material
                    return value, 0., np.linalg.norm(remaining) <= 0.5 * tol * scale

                step, _, _ = _energy_armijo_line_search(
                    state, direction, float(direction @ residual), energy,
                    float(direction @ (demag - rhs)), float(direction @ change_demag),
                    trial_energy)
                if step is None and not rebuild:
                    force_refresh = True
                    continue
                if step is None:
                    raise RuntimeError(f"Planar energy Newton line search failed (residual {relative:.3g})")
                previous_residual = relative
                force_refresh = False
                state += step * direction
                iteration += 1

            samples = self.samples.vec.FV().NumPy().reshape(2, -1).T
            force = self.force.vec.FV().NumPy().reshape(2, -1).T
            new_shift = force / (self.penalty_scale * self.penalty[:, None])
            mismatch = np.max(np.linalg.norm(new_shift - self.shift, axis=1) / self.caps)
            overshoot = np.max(np.linalg.norm(samples, axis=1) / self.caps)
            if mismatch <= 0.25 * tol:
                # Make the returned polynomial feasible, including rounding in
                # mapped evaluations. Check the corrected KKT residual again.
                if overshoot >= 1.:
                    fraction = (1. - 16 * np.finfo(float).eps) / overshoot
                    correction = (1. - fraction) * samples
                    corrected_residual = np.linalg.norm(residual + (1. - fraction) * demag) / scale
                    corrected_mismatch = np.max(
                        np.linalg.norm(new_shift - self.shift - correction, axis=1) / self.caps)
                    if max(corrected_residual, corrected_mismatch) <= tol:
                        candidate = state * fraction
                        self.magnetization.vec.FV().NumPy()[:] = candidate
                        self.samples.Interpolate(self.magnetization)
                        projected = self.samples.vec.FV().NumPy().reshape(2, -1).T
                        if np.max(np.linalg.norm(projected, axis=1) / self.caps) <= 1.:
                            body.last_solve_timings["tangent_assemblies"] = assemblies
                            self.shift -= correction
                            self.tangent_is_cached = tangent_ready
                            return candidate, iteration, max(corrected_residual, corrected_mismatch)
                else:
                    body.last_solve_timings["tangent_assemblies"] = assemblies
                    self.tangent_is_cached = tangent_ready
                    return state, iteration, max(relative, mismatch)
            self.shift[:] = new_shift
            if update % 4 == 3:
                if mismatch > 0.2 * previous_mismatch and self.penalty_scale < 1024.:
                    self.penalty_scale *= 4.
                    self.shift *= 0.25
                previous_mismatch = mismatch
        raise RuntimeError(f"Planar energy KKT projection exhausted {maxit} updates (mismatch {mismatch:.3g})")
