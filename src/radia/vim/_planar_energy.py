"""Pointwise constrained material energy for planar HDiv Newton."""

import ngsolve as ng
import numpy as np
from scipy.sparse import csr_matrix
from scipy.interpolate import PPoly

from radia import MU0
from radia._radia_pybind import _planar_cone, _planar_inverse_material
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
        self.magnetization_knots = m if np.all(np.diff(m) > 0.) else np.empty(0)
        self.coefficients = np.ascontiguousarray(coefficients.T)
        self.integral_coefficients = np.ascontiguousarray(self.integral.c.T)
        self.penalty = max(1., 1. / chi)

    def evaluate(self, values):
        """Return inverse-law energy, gradient and tangent at magnetization values."""
        return _planar_inverse_material(values, self.magnetization.x, self.magnetization_knots, self.coefficients,
                                        self.integral_coefficients, self.cap)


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


class _AffinePlanarAssembly:
    """Cache BDM1 basis values at the fixed material and cone rules."""

    def __init__(self, energy, fes, cells):
        self.dofs = np.array([fes.GetDofNrs(cell) for cell in cells], dtype=np.int32)
        self.rule_dofs = np.array([energy.rule.GetDofNrs(cell) for cell in cells])
        npoints = energy.rule.ndof
        sample_space = energy.samples.space
        moments = ng.BilinearForm(trialspace=fes, testspace=sample_space)
        moments += (fes.TrialFunction() * sample_space.TestFunction()) * energy.measure
        moments.Assemble()
        weak = self._local_basis(moments.mat, self.rule_dofs, npoints)
        weights = energy.weights[self.rule_dofs]
        self.quadrature = weak / weights[None, :, :, None]

        vertex = energy.vertices
        vertex_ndof = vertex.scalar.ndof
        weak = self._local_basis(vertex.moments.mat, vertex.dofs, vertex_ndof)
        vertex_weights = vertex.weights.reshape(len(cells), 3)
        self.vertices = (vertex.shape_inverse.transpose(0, 2, 1) @ weak
                         / vertex_weights[None, :, :, None])
        self.basis = np.concatenate((self.quadrature, self.vertices), axis=2)
        self.weights = np.concatenate((weights, vertex_weights), axis=1)

        shape = len(cells), self.dofs.shape[1], self.dofs.shape[1]
        rows = np.broadcast_to(self.dofs[:, :, None], shape).ravel()
        cols = np.broadcast_to(self.dofs[:, None, :], shape).ravel()
        self.ndof = fes.ndof
        pattern = csr_matrix((np.ones(rows.size, dtype=np.int32), (rows, cols)),
                             shape=(self.ndof, self.ndof))
        row_ids = np.repeat(np.arange(self.ndof, dtype=np.int32), np.diff(pattern.indptr))
        values = np.zeros(pattern.nnz)
        self.mat = ng.la.SparseMatrixdouble.CreateFromCOO(
            row_ids, pattern.indices, values, self.ndof, self.ndof)
        pattern.data[:] = np.arange(pattern.nnz, dtype=np.int32)
        self.slots = np.asarray(pattern[rows, cols]).ravel()
        self.entries = self.mat.AsVector().FV().NumPy()

    def _local_basis(self, matrix, point_dofs, component_size):
        values, cols, rows = (np.asarray(part) for part in matrix.CSR())
        weights = csr_matrix((values, cols, rows), shape=(matrix.height, matrix.width))
        shape = (*point_dofs.shape, self.dofs.shape[1])
        row_ids = np.broadcast_to(point_dofs[:, :, None], shape).ravel()
        col_ids = np.broadcast_to(self.dofs[:, None, :], shape).ravel()
        return np.array([np.asarray(weights[row_ids + component*component_size, col_ids]).reshape(shape)
                         for component in range(2)])

    def sample(self, coefficients, field):
        local = coefficients[self.dofs, None]
        values = (self.quadrature @ local)[..., 0]
        field[:, self.rule_dofs] = values
        return (self.vertices @ local)[..., 0].reshape(2, -1).T

    def force(self, material, cone, material_tensor, cone_tensor):
        values = np.concatenate((material[self.rule_dofs], cone.reshape(len(self.dofs), 3, 2)), axis=1)
        self.tensor = np.concatenate((material_tensor[self.rule_dofs],
                                      cone_tensor.reshape(len(self.dofs), 3, 2, 2)), axis=1)
        material_load = self.weights[..., None] * values
        local = (self.basis.transpose(0, 1, 3, 2) @ material_load.transpose(2, 0, 1)[..., None])
        return np.bincount(self.dofs.ravel(), weights=local.sum(axis=0).ravel(), minlength=self.ndof)

    def Assemble(self):
        tensor = self.weights[..., None, None] * self.tensor
        x, y = self.basis
        x_force = tensor[..., 0, 0, None] * x + tensor[..., 0, 1, None] * y
        y_force = tensor[..., 1, 0, None] * x + tensor[..., 1, 1, None] * y
        local = x.transpose(0, 2, 1) @ x_force + y.transpose(0, 2, 1) @ y_force
        self.entries[:] = np.bincount(self.slots, weights=local.ravel(), minlength=self.entries.size)


class _PlanarEnergy:
    """NGSolve quadrature assembly of the weak gradient and tangent."""

    def __init__(self, fes, table, *, quadrature_order=None, vertex_constraints=True):
        self.rule = _material_rule_space(fes)
        if quadrature_order is not None and quadrature_order > self.rule.globalorder:
            self.rule = ng.comp.IntegrationRuleSpace(fes.mesh, order=quadrature_order)
        self.barrier = None
        self.previous_rhs = None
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
        self.affine = None
        if (vertex_constraints and fes.globalorder == 1 and fes.mesh.GetCurveOrder() == 1
                and all(len(cell.vertices) == 3 for cell in fes.mesh.Elements(ng.VOL))):
            cells = list(fes.mesh.Elements(ng.VOL))
            vertex_caps = [self.caps[self.rule.GetDofNrs(cell)[0]] for cell in cells]
            self.vertices = _VertexCones(fes, vertex_caps)
            self.affine = self.mass = _AffinePlanarAssembly(self, fes, cells)

    def sample(self, coefficients):
        self.magnetization.vec.FV().NumPy()[:] = coefficients
        field = self.samples.vec.FV().NumPy().reshape(2, -1)
        if self.affine is None:
            self.samples.Interpolate(self.magnetization)
        else:
            self.vertex_samples = self.affine.sample(coefficients, field)
        return field.T

    def _cone_sites(self):
        if self.vertices is None:
            return self.samples.vec.FV().NumPy().reshape(2, -1).T, self.caps, self.weights
        return self.vertex_samples, self.vertices.caps, self.vertices.weights

    def evaluate(self, coefficients, barrier=0.):
        samples = self.sample(coefficients)
        cone_sites, cone_caps, cone_weights = self._cone_sites()
        cone = _planar_cone(cone_sites, cone_caps, barrier)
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
            return energy, self.affine.force(force, cone_force, tensor.reshape(-1, 2, 2), cone_tensor)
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
        body.last_solve_timings["tangent_factorizations"] = 0
        if scale == 0.:
            state.fill(0.)
            self.barrier = 0.
            self.previous_rhs = rhs.copy()
            self.evaluate(state)
            body.last_solve_timings["tangent_assemblies"] = 0
            body.last_solve_timings["stationarity"] = 0.
            body.last_solve_timings["complementarity"] = 0.
            return state, 0, 0.
        # Reuse the final barrier while the right-hand side stays in its
        # neighborhood. A larger load change can shift the active cones.
        warm = (not input_jump and self.previous_rhs is not None
                and np.linalg.norm(rhs - self.previous_rhs) <= 1e-3 * scale)
        near_bound = False
        if initial is not None:
            self.sample(state)
            sites, caps, _ = self._cone_sites()
            site_ratio = float(np.max(np.linalg.norm(sites, axis=1) / caps))
            near_bound = site_ratio >= 0.98
            if warm and site_ratio >= 1.:
                state *= (1. - np.sqrt(np.finfo(float).eps)) / site_ratio
            elif not warm and near_bound:
                interior = 0.98 if input_jump else 0.999
                state *= min(1., interior / site_ratio)
        measure = self.weights.sum()
        representative_field = np.sqrt(max(float(rhs @ body._mass_riesz(rhs)), 0.) / measure)
        energy_density = float(self.weights @ self.caps) * representative_field / measure
        if not np.isfinite(energy_density) or energy_density <= 0.:
            raise RuntimeError("Planar cone Newton needs a finite positive energy scale")
        target = 0.25 * tol * energy_density
        barrier = max(target, 0.01 * energy_density)
        if warm:
            barrier = max(target, self.barrier)
        elif not input_jump:
            barrier = max(target, 0.001 * energy_density) if near_bound else target
        iteration = assemblies = 0
        demag = body.apply_demag(state)
        for _ in range(maxit):
            previous = None
            refresh = True
            energy, force = self.evaluate(state, barrier)
            limit = max(tol, 0.1 * tol * barrier / target)
            while True:
                residual = rhs - demag - force
                relative = np.linalg.norm(residual) / scale
                if relative <= limit and barrier == target:
                    demag = body.apply_demag(state)
                    residual = rhs - demag - force
                    relative = np.linalg.norm(residual) / scale
                if not np.isfinite(relative):
                    raise RuntimeError("Planar cone Newton produced a nonfinite residual")
                if relative <= limit:
                    break
                if iteration >= maxit:
                    raise RuntimeError(f"Planar cone Newton exhausted {maxit} steps (residual {relative:.3g})")
                rebuild = refresh or _refresh_energy_tangent(tangent_reuse, previous, relative)
                if rebuild:
                    self.mass.Assemble()
                    assemblies += 1
                direction = body._solve_mass_preconditioned_tangent(
                    self.mass.mat if rebuild else None, residual)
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
                demag += step * change_demag
                iteration += 1
            if barrier == target:
                self.barrier = barrier
                self.previous_rhs = rhs.copy()
                body.last_solve_timings["tangent_assemblies"] = assemblies
                complementarity = barrier / energy_density
                body.last_solve_timings["stationarity"] = relative
                body.last_solve_timings["complementarity"] = complementarity
                return state, iteration, max(relative, complementarity)
            sites, caps, _ = self._cone_sites()
            # A converged stage deep in the interior can go straight to the
            # requested barrier. Near the boundary retain the full path.
            comfortably_interior = np.all(np.einsum("ij,ij->i", sites, sites) <= (0.5 * caps)**2)
            barrier = target if comfortably_interior else max(target, 0.15 * barrier)
        raise RuntimeError("Planar cone Newton exhausted its path-following limit")
