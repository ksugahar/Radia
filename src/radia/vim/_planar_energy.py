"""Pointwise constrained material energy for planar HDiv Newton."""

import ngsolve as ng
import numpy as np
from scipy.sparse import csr_matrix
from scipy.interpolate import PPoly

from radia import MU0
from radia._radia_pybind import _planar_inverse_material
from radia.ngsolve_sparse import RealSparseMatrixType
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

        # The mapped BDM1 basis is affine on each of these triangles.
        # Reconstruct its vertex values from the same reference quadrature.
        points = np.asarray(energy.rule.GetIntegrationRules()[ng.ET.TRIG].points)
        barycentric = np.column_stack((1. - points.sum(axis=1), points))
        at_vertices = np.linalg.pinv(barycentric) @ self.quadrature
        vertex_weights = np.repeat(weights.sum(axis=1, keepdims=True) / 3., 3, axis=1)
        self.caps = np.repeat(energy.caps[self.rule_dofs[:, 0]], 3)
        self.weights = vertex_weights.ravel()
        self.basis = np.concatenate((self.quadrature, at_vertices), axis=2)
        quadrature_count = self.rule_dofs.shape[1]
        self.quadrature = self.basis[:, :, :quadrature_count]
        self.vertex_basis = self.basis[:, :, quadrature_count:]
        self.integration_weights = np.concatenate((weights, vertex_weights), axis=1)

        shape = len(cells), self.dofs.shape[1], self.dofs.shape[1]
        rows = np.broadcast_to(self.dofs[:, :, None], shape).ravel()
        cols = np.broadcast_to(self.dofs[:, None, :], shape).ravel()
        self.ndof = fes.ndof
        pattern = csr_matrix((np.ones(rows.size, dtype=np.int32), (rows, cols)),
                             shape=(self.ndof, self.ndof))
        row_ids = np.repeat(np.arange(self.ndof, dtype=np.int32), np.diff(pattern.indptr))
        values = np.zeros(pattern.nnz)
        self.mat = RealSparseMatrixType().CreateFromCOO(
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

    def interpolate(self, coefficients, field):
        local = coefficients[self.dofs, None]
        values = (self.quadrature @ local)[..., 0]
        field[:, self.rule_dofs] = values
        return (self.vertex_basis @ local)[..., 0].reshape(2, -1).T

    def sample(self, magnetization):
        local = magnetization.vec.FV().NumPy()[self.dofs, None]
        return (self.vertex_basis @ local)[..., 0].reshape(2, -1).T

    def force(self, material, cone, material_tensor, cone_tensor):
        values = np.concatenate((material[self.rule_dofs], cone.reshape(len(self.dofs), 3, 2)), axis=1)
        self.tensor = np.concatenate((material_tensor[self.rule_dofs],
                                      cone_tensor.reshape(len(self.dofs), 3, 2, 2)), axis=1)
        material_load = self.integration_weights[..., None] * values
        local = (self.basis.transpose(0, 1, 3, 2) @ material_load.transpose(2, 0, 1)[..., None])
        return np.bincount(self.dofs.ravel(), weights=local.sum(axis=0).ravel(), minlength=self.ndof)

    def Assemble(self):
        tensor = self.integration_weights[..., None, None] * self.tensor
        x, y = self.basis
        x_force = tensor[..., 0, 0, None] * x + tensor[..., 0, 1, None] * y
        y_force = tensor[..., 1, 0, None] * x + tensor[..., 1, 1, None] * y
        local = x.transpose(0, 2, 1) @ x_force + y.transpose(0, 2, 1) @ y_force
        self.entries[:] = np.bincount(self.slots, weights=local.ravel(), minlength=self.entries.size)


class _RegionalPlanarTangent:
    def __init__(self, tangent, coordinates):
        self.tangent = tangent
        self.coordinates = coordinates

    def Assemble(self):
        self.tangent.Assemble()
        self.mat = self.coordinates.project_matrix(self.tangent.mat)


class _PlanarEnergy:
    """NGSolve quadrature assembly of the weak gradient and tangent."""

    def __init__(self, fes, table, *, vertex_constraints=True, coordinates=None):
        self.coordinates = coordinates
        self.rule = _material_rule_space(fes)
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
        if (vertex_constraints and fes.globalorder == 1 and fes.mesh.GetCurveOrder() == 1
                and all(len(cell.vertices) == 3 for cell in fes.mesh.Elements(ng.VOL))):
            cells = list(fes.mesh.Elements(ng.VOL))
            self.vertices = self.mass = _AffinePlanarAssembly(self, fes, cells)
        if coordinates is not None:
            self.mass = _RegionalPlanarTangent(self.mass, coordinates)

    def sample(self, coefficients):
        if self.coordinates is not None:
            coefficients = self.coordinates.lift @ coefficients
        self.magnetization.vec.FV().NumPy()[:] = coefficients
        field = self.samples.vec.FV().NumPy().reshape(2, -1)
        if self.vertices is None:
            self.samples.Interpolate(self.magnetization)
        else:
            self.vertex_samples = self.vertices.interpolate(coefficients, field)
        return field.T

    def _cone_sites(self):
        if self.vertices is None:
            return self.samples.vec.FV().NumPy().reshape(2, -1).T, self.caps, self.weights
        return self.vertex_samples, self.vertices.caps, self.vertices.weights

    def evaluate(self, coefficients, barrier=0., slack=None):
        samples = self.sample(coefficients)
        cone_sites, cone_caps, cone_weights = self._cone_sites()
        unit = cone_sites / cone_caps[:, None]
        if slack is None:
            radius = np.linalg.norm(unit, axis=1)
            slack = (1. - radius) * (1. + radius)
        if np.any(~np.isfinite(slack) | (slack <= 0.)):
            return np.inf, None
        factor = (2. * barrier / slack) / cone_caps**2
        cone_force = factor[:, None] * cone_sites
        cone_tensor = factor[:, None, None] * (
            np.eye(2) + (2. / slack)[:, None, None] * unit[:, :, None] * unit[:, None, :])
        cone_density = -barrier * np.log(slack)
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
            self.load.Assemble()
            weak = self.load.vec.FV().NumPy().copy()
        else:
            weak = self.vertices.force(force, cone_force, tensor.reshape(-1, 2, 2), cone_tensor)
        if self.coordinates is not None:
            weak = self.coordinates.restrict @ weak
        return energy, weak

    def solve(self, body, rhs, tol, maxit, initial=None, *, tangent_reuse=True, input_jump=True, on_step=None):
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
        # Carry the dimensionless slack along the Newton path. Recomputing it
        # from rounded samples near the cap amplifies their error in the force.
        self.sample(state)
        sites, caps, _ = self._cone_sites()
        unit = sites / caps[:, None]
        norm = np.linalg.norm(unit, axis=1)
        slack = (1. - norm) * (1. + norm)
        armijo = 1e-4
        for _ in range(maxit):
            previous = None
            refresh = True
            energy, force = self.evaluate(state, barrier, slack)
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
                direction, change_demag = body._solve_mass_preconditioned_tangent(
                    self.mass.mat if rebuild else None, residual)

                self.sample(direction)
                delta_sites, _, _ = self._cone_sites()
                delta_unit = delta_sites / caps[:, None]
                linear_slack = -2. * np.einsum("ij,ij->i", unit, delta_unit)
                quadratic_slack = -np.einsum("ij,ij->i", delta_unit, delta_unit)
                decrement = float(direction @ residual)

                def trial_energy(trial, fraction):
                    nonlocal trial_force, trial_slack, trial_relative
                    trial_slack = slack + fraction * (linear_slack + fraction * quadratic_slack)
                    value, trial_force = self.evaluate(trial, barrier, trial_slack)
                    if trial_force is None:
                        return np.inf, np.inf, False
                    remaining = rhs - demag - fraction * change_demag - trial_force
                    norm = np.linalg.norm(remaining)
                    trial_relative = norm / scale
                    resolved = decrement * fraction > np.finfo(float).eps * abs(energy)
                    if norm <= tol * scale:
                        return value, value, True
                    if not resolved:
                        # Below one rounding unit of the material energy, use
                        # sufficient residual decrease with the same forcing.
                        if norm <= (1. - armijo * fraction) * relative * scale:
                            return value, value, True
                        return np.inf, np.inf, False
                    return value, value, False

                trial_force = trial_slack = None
                trial_relative = np.inf
                step, trial_value, backtracks = _energy_armijo_line_search(
                    state, direction, decrement, energy,
                    float(direction @ (demag - rhs)), float(direction @ change_demag),
                    trial_energy, armijo=armijo, with_step=True)
                if step is None:
                    if rebuild:
                        raise RuntimeError(f"Planar cone Newton line search stalled (residual {relative:.3g})")
                    energy, force = self.evaluate(state, barrier, slack)
                    refresh = True
                    continue
                if on_step is not None:
                    total_energy = energy + .5 * float(state @ demag) - float(state @ rhs)
                    on_step(relative, total_energy, step, backtracks, trial_relative <= tol)
                energy, force = trial_value, trial_force
                previous = relative
                refresh = False
                slack = trial_slack
                unit += step * delta_unit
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
