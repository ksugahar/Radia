"""Pointwise constrained material energy for planar HDiv Newton."""

import ngsolve as ng
import numpy as np
from scipy.interpolate import PPoly

from radia import MU0
from radia.planar_materials import FieldStrengthMagnetizationArrays

from ._nonlinear import _bh_table_funcs, _material_rule_space, _rule_integrator


class _PlanarMaterial:
    """Canonical inverse co-energy up to the finite-field plateau."""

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

    def evaluate(self, values):
        """Return inverse-law energy, gradient and tangent at magnetization values."""
        radius = np.linalg.norm(values, axis=1)
        target = np.minimum(radius, self.cap)
        lo = np.zeros_like(target)
        hi = np.full_like(target, self.hmax)
        field = self.hmax * target / self.cap
        for _ in range(60):
            error = self.magnetization(field) - target
            if np.all(np.abs(error) <= 4 * np.finfo(float).eps * self.cap):
                break
            lo = np.where(error < 0, field, lo)
            hi = np.where(error > 0, field, hi)
            slope = self.slope(field)
            candidate = field - np.divide(error, slope, out=np.full_like(field, np.inf), where=slope > 0)
            field = np.where((candidate >= lo) & (candidate <= hi), candidate, (lo + hi) * 0.5)
        field = np.where(radius >= self.cap, self.hmax, field)
        slope = self.slope(field)
        radial = np.divide(1., slope, out=np.full_like(slope, np.inf), where=slope > 0)
        radial = np.where(radius >= self.cap, 0., radial)
        secant = np.divide(field, radius, out=radial.copy(), where=radius > 0)
        unit = np.divide(values, radius[:, None], out=np.zeros_like(values), where=radius[:, None] > 0)
        tangent = secant[:, None, None] * np.eye(2) + (
            radial - secant)[:, None, None] * unit[:, :, None] * unit[:, None, :]
        return field[:, None] * unit, tangent, field * radius - self.integral(field)


def _cone(values, caps, barrier):
    normalized = values / caps[:, None]
    slack = 1. - np.einsum("ij,ij->i", normalized, normalized)
    if np.any(slack <= 0.):
        return None
    # Eliminate the positive cone multiplier using lambda * slack = barrier.
    # The gradient supplies stationarity and the tangent differentiates that equation.
    dual = barrier / slack
    diagonal = 2. * dual / caps**2
    gradient = diagonal[:, None] * values
    tangent = diagonal[:, None, None] * (np.eye(2) +
              (2. / slack)[:, None, None] * normalized[:, :, None] * normalized[:, None, :])
    return gradient, tangent, -barrier * np.log(slack)


class _VertexCones:
    """Element-local affine triangular BDM1 values and weak forms."""

    def __init__(self, fes, caps):
        mesh = fes.mesh
        self.scalar = ng.L2(mesh, order=1)
        space = ng.VectorValued(self.scalar, dim=2)
        self.force = ng.GridFunction(space)
        self.tensor = ng.GridFunction(ng.VectorValued(self.scalar, dim=4))
        points = [(0., 0.), (1., 0.), (0., 1.)]
        rule = ng.IntegrationRule(points, [1. / 6.] * 3)
        self.measure = ng.dx(intrules={ng.ET.TRIG: rule})
        self.rule = rule
        cells = list(mesh.Elements(ng.VOL))
        self.dofs = np.array([self.scalar.GetDofNrs(cell) for cell in cells])
        self.shapes = np.array([[self.scalar.GetFE(cell).CalcShape(*point) for point in points]
                                for cell in cells])
        self.shape_inverse = np.linalg.inv(self.shapes)
        self.caps = np.repeat(caps, 3)
        self.weights = np.repeat(np.asarray(list(ng.Integrate(
            ng.CoefficientFunction(1.), mesh, element_wise=True))) / 3., 3)

        self.moments = ng.BilinearForm(trialspace=fes, testspace=space)
        self.moments += (fes.TrialFunction() * space.TestFunction()) * self.measure
        self.moments.Assemble()
        self.moment_values = self.moments.mat.CreateColVector()

    def sample(self, magnetization):
        self.moments.mat.Mult(magnetization.vec, self.moment_values)
        coefficients = self.moment_values.FV().NumPy().reshape(2, -1)
        local = coefficients[:, self.dofs].transpose(1, 2, 0)
        values = self.shape_inverse.transpose(0, 2, 1) @ local
        return values.reshape(-1, 2) / self.weights[:, None]

    def set_values(self, force, tensor):
        for field, values, dim in ((self.force, force, 2), (self.tensor, tensor, 4)):
            coefficients = field.vec.FV().NumPy().reshape(dim, -1)
            local = self.shape_inverse @ values.reshape(-1, 3, dim)
            coefficients[:, self.dofs] = local.transpose(2, 0, 1)


class _PlanarEnergy:
    """NGSolve quadrature assembly of the weak gradient and tangent."""

    def __init__(self, fes, table, *, quadrature_order=None, vertex_constraints=True):
        self.rule = _material_rule_space(fes)
        if quadrature_order is not None and quadrature_order > self.rule.globalorder:
            self.rule = ng.comp.IntegrationRuleSpace(fes.mesh, order=quadrature_order)
        self.barrier = None
        self.measure = ng.dx(intrules=self.rule.GetIntegrationRules())
        self.magnetization = ng.GridFunction(fes)
        self.samples = ng.GridFunction(ng.VectorValued(self.rule, dim=2))
        self.force = ng.GridFunction(self.samples.space)
        self.tensor = ng.GridFunction(ng.VectorValued(self.rule, dim=4))
        npoints = self.rule.ndof
        self.caps = np.empty(npoints)
        tables = table if isinstance(table, dict) else dict.fromkeys(fes.mesh.GetMaterials(), table)
        missing = set(fes.mesh.GetMaterials()).difference(tables)
        if missing:
            raise ValueError(f"Planar energy B-H table missing regions {sorted(missing)}")
        regions = ng.GridFunction(self.rule)
        regions.Interpolate(fes.mesh.MaterialCF({name: i for i, name in enumerate(tables)}))
        labels = np.rint(regions.vec.FV().NumPy()).astype(int)
        self.materials = []
        for i, values in enumerate(tables.values()):
            law = _PlanarMaterial(values)
            points = np.flatnonzero(labels == i)
            self.materials.append((points, law))
            self.caps[points] = law.cap

        weights = ng.LinearForm(self.rule)
        weights += self.rule.TestFunction() * self.measure
        weights.Assemble()
        self.weights = weights.vec.FV().NumPy().copy()
        trial, test = fes.TnT()
        self.load = ng.LinearForm(fes)
        self.load += self.force * test * self.measure
        self.mass = ng.BilinearForm(fes)
        self.mass += _rule_integrator(test * (self.tensor.Reshape((2, 2)) * trial), self.rule)

        self.vertices = None
        if (vertex_constraints and fes.globalorder == 1 and fes.mesh.GetCurveOrder() == 1
                and all(len(cell.vertices) == 3 for cell in fes.mesh.Elements(ng.VOL))):
            vertex_caps = [self.caps[self.rule.GetDofNrs(cell)[0]]
                           for cell in fes.mesh.Elements(ng.VOL)]
            self.vertices = vertex = _VertexCones(fes, vertex_caps)
            self.load += vertex.force * test * vertex.measure
            term = ng.SymbolicBFI(test * (vertex.tensor.Reshape((2, 2)) * trial),
                                  simd_evaluate=False)
            term.SetIntegrationRule(ng.ET.TRIG, vertex.rule)
            self.mass += term

    def sample(self, coefficients):
        self.magnetization.vec.FV().NumPy()[:] = coefficients
        self.samples.Interpolate(self.magnetization)
        return self.samples.vec.FV().NumPy().reshape(2, -1).T

    def evaluate(self, coefficients, barrier=0.):
        samples = self.sample(coefficients)
        cone_sites = samples if self.vertices is None else self.vertices.sample(self.magnetization)
        cone_caps = self.caps if self.vertices is None else self.vertices.caps
        cone_weights = self.weights if self.vertices is None else self.vertices.weights
        self.site_ratio = float(np.max(np.linalg.norm(cone_sites, axis=1) / cone_caps))
        cone = _cone(cone_sites, cone_caps, barrier)
        if cone is None:
            return np.inf, None
        cone_force, cone_tensor, cone_density = cone
        force = self.force.vec.FV().NumPy().reshape(2, -1).T
        tensor = self.tensor.vec.FV().NumPy().reshape(4, -1).T
        energy = float(cone_weights @ cone_density)
        for points, law in self.materials:
            gradient, tangent, density = law.evaluate(samples[points])
            force[points] = gradient
            tensor[points] = tangent.reshape(-1, 4)
            energy += self.weights[points] @ density
        if self.vertices is None:
            force += cone_force
            tensor += cone_tensor.reshape(-1, 4)
        else:
            self.vertices.set_values(cone_force, cone_tensor)
        self.load.Assemble()
        return energy, self.load.vec.FV().NumPy().copy()

    def solve(self, body, rhs, tol, maxit, initial=None, *, tangent_reuse=True, input_jump=True):
        """Follow the cone central path and certify stationarity and complementarity."""
        from ._solve import _energy_armijo_line_search, _refresh_energy_tangent

        if not (np.isfinite(tol) and tol > 0 and maxit > 0):
            raise ValueError("Planar energy requires positive tolerance and iteration limit")
        state = np.zeros(body.ndof) if initial is None else np.array(initial, dtype=float, copy=True)
        if state.shape != (body.ndof,) or not np.isfinite(state).all():
            raise ValueError("Planar initial magnetization must match the HDiv space and be finite")
        scale = np.linalg.norm(rhs)
        if scale == 0.:
            state.fill(0.)
            self.barrier = 0.
            self.evaluate(state)
            body.last_solve_timings["tangent_assemblies"] = 0
            return state, 0, 0.
        self.evaluate(state)
        near_bound = self.site_ratio >= 0.98
        if near_bound:
            interior = 0.98 if input_jump else 0.999
            state *= min(1., interior / self.site_ratio)
        measure = self.weights.sum()
        projected_field = body._mass_riesz(rhs)
        representative_field = np.sqrt(max(float(rhs @ projected_field), 0.) / measure)
        field_samples = self.sample(projected_field)
        mean_field = (self.weights @ field_samples) / measure
        nonuniform = np.max(np.linalg.norm(field_samples - mean_field, axis=1)) > 0.05 * representative_field
        energy_density = float(self.weights @ self.caps) * representative_field / measure
        if not np.isfinite(energy_density) or energy_density <= 0.:
            raise RuntimeError("Planar cone Newton needs a finite positive energy scale")
        target = 0.25 * tol * energy_density
        barrier = max(target, 0.01 * energy_density)
        if not input_jump:
            barrier = max(target, barrier * 0.1) if near_bound else target
        elif (not near_bound and not nonuniform
              and representative_field < 0.05 * min(law.hmax for _, law in self.materials)):
            # Start on the final path when the field is far below the plateau.
            # The line search and final cone tests still bound every iterate.
            barrier = target
        iteration = assemblies = 0
        for _ in range(maxit):
            previous = None
            refresh = True
            energy, force = self.evaluate(state, barrier)
            while True:
                demag = body.apply_demag(state)
                residual = rhs - demag - force
                relative = np.linalg.norm(residual) / scale
                if not np.isfinite(relative):
                    raise RuntimeError("Planar cone Newton produced a nonfinite residual")
                if relative <= max(tol, 0.1 * tol * barrier / target):
                    break
                if iteration >= maxit:
                    raise RuntimeError(f"Planar cone Newton exhausted {maxit} steps (residual {relative:.3g})")
                rebuild = refresh or _refresh_energy_tangent(tangent_reuse, previous, relative)
                if rebuild:
                    self.mass.Assemble()
                    assemblies += 1
                direction = body._solve_cone_tangent(self.mass.mat if rebuild else None, residual,
                                                      nonuniform=nonuniform)
                change_demag = body.apply_demag(direction)
                vector = self.mass.mat.CreateRowVector()
                vector.FV().NumPy()[:] = direction
                image = self.mass.mat.CreateColVector()
                self.mass.mat.Mult(vector, image)
                error = np.linalg.norm(change_demag + image.FV().NumPy() - residual)
                if not np.isfinite(error) or error > 1e-6 * np.linalg.norm(residual):
                    raise RuntimeError("Planar cone tangent solve exceeded the true residual limit")

                def trial_energy(trial):
                    nonlocal trial_force
                    value, trial_force = self.evaluate(trial, barrier)
                    if trial_force is None:
                        return np.inf, np.inf, False
                    fraction = float((trial - state) @ direction) / float(direction @ direction)
                    remaining = rhs - demag - fraction * change_demag - trial_force
                    return value, value, np.linalg.norm(remaining) <= tol * scale

                trial_force = None
                step, trial_value, _ = _energy_armijo_line_search(
                    state, direction, float(direction @ residual), energy,
                    float(direction @ (demag - rhs)), float(direction @ change_demag), trial_energy)
                if step is None:
                    if rebuild:
                        raise RuntimeError(f"Planar cone Newton line search stalled (residual {relative:.3g})")
                    energy, force = self.evaluate(state, barrier)
                    refresh = True
                    continue
                energy, force = trial_value, trial_force
                previous = relative
                refresh = False
                state += step * direction
                iteration += 1
            if barrier == target:
                self.barrier = barrier
                body.last_solve_timings["tangent_assemblies"] = assemblies
                complementarity = barrier / energy_density
                return state, iteration, max(relative, complementarity)
            barrier = max(target, 0.15 * barrier)
        raise RuntimeError("Planar cone Newton exhausted its path-following limit")
