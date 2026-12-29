"""Pointwise constrained material energy for planar HDiv Newton."""

from radia._region_names import exact_keys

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


def _weighted_square(weights, values):
    return float(weights @ np.einsum("ij,ij->i", values, values))


class _ProximalSites:
    """Augmented-Lagrangian response of a radial law with |M| <= cap at a set of sites.

    For the shifted value v = M + multiplier/penalty the response is the proximal
    point p of the capped law, with the field penalty*(v - p) as the next multiplier.
    M itself may leave the ball between stages. Without ``radial`` only the cap acts.
    """

    def __init__(self, sites, caps, weights, multiplier, penalty, margin, radial=None):
        self.sites, self.weights, self.caps, self.radial = sites.copy(), weights, caps, radial
        self.limit = caps * (1. - margin)
        self.multiplier = np.zeros_like(sites) if multiplier is None else multiplier
        self.penalty = penalty
        self.start = self.sites + self.multiplier / penalty
        size = np.linalg.norm(self.start, axis=1)
        # Recomputing the distance from the cap out of rounded samples would
        # multiply their error by the penalty, so carry it along the stage.
        self.square = (size - self.limit) * (size + self.limit)
        self.offset = np.zeros_like(self.sites)
        self.yield_field = np.zeros_like(caps) if radial is None else radial(self.limit, slice(None))[0]

    def shift(self, offset):
        """Shifted value v at M = sites + offset, |v| and |v| - cap; notes the sites on the cap."""
        shifted = self.start + offset
        size = np.linalg.norm(shifted, axis=1)
        over = (self.square + np.einsum("ij,ij->i", 2. * self.start + offset, offset)) / (size + self.limit)
        self.capped = self.penalty * over >= self.yield_field
        self.jump = np.zeros_like(self.capped)
        return shifted, size, over

    def evaluate(self, offset):
        """Store the field at M = sites + offset; return its derivative and energy density."""
        penalty, limit = self.penalty, self.limit
        shifted, size, over = self.shift(offset)
        capped = self.capped
        field = penalty * over
        slope = np.full_like(size, penalty)
        density = np.zeros_like(size)
        inside = np.flatnonzero(~capped)
        if self.radial is None:
            field[inside] = slope[inside] = 0.
        else:
            field[inside], slope[inside], density[inside], self.jump[inside] = self._interior(
                size[inside], inside, np.linalg.norm((self.sites + offset)[inside], axis=1))
            density[capped] = self.radial(limit[capped], capped)[2]
        density += field * field / (2. * penalty)
        across = np.divide(field, size, out=slope.copy(), where=size > 0.)
        unit = np.divide(shifted, size[:, None], out=np.zeros_like(shifted), where=size[:, None] > 0.)
        self.field = field[:, None] * unit
        tensor = across[:, None, None] * np.eye(shifted.shape[1]) + (
            (slope - across)[:, None, None] * unit[:, :, None] * unit[:, None, :])
        return tensor, density

    def _interior(self, size, points, guess):
        """Solve p + H(p)/penalty = size for p below the cap, from |M| as the guess."""
        limit, penalty = self.limit[points], self.penalty
        low, high = np.zeros_like(size), np.minimum(size, limit)
        value = np.minimum(guess, high)
        active = np.arange(size.size)
        for _ in range(100):
            field, slope, _ = self.radial(value[active], points[active])
            error = value[active] + field / penalty - size[active]
            low[active] = np.where(error <= 0., value[active], low[active])
            high[active] = np.where(error >= 0., value[active], high[active])
            trial = value[active] - error / (1. + slope / penalty)
            trial = np.where((trial > low[active]) & (trial < high[active]), trial, .5 * (low[active] + high[active]))
            moved = np.abs(trial - value[active]) > 2. * np.finfo(float).eps * limit[active]
            value[active] = trial
            active = active[moved]
            if not active.size:
                break
        field, slope, density = self.radial(value, points)
        # A flat part of the magnetization curve is a jump of H; the proximal
        # point stays on it and the shifted value alone fixes the field.
        rounding = 64. * np.finfo(float).eps * limit * (1. + slope / penalty)
        jump = np.isinf(slope) | (np.abs(value + field / penalty - size) > rounding)
        with np.errstate(invalid="ignore"):
            slope = np.where(jump, penalty, slope * penalty / (slope + penalty))
        return np.where(jump, penalty * (size - value), field), slope, density, jump

    def excess(self):
        """RMS distance from the proximal point relative to the RMS of M, and the largest |M|/cap."""
        gap = (self.field - self.multiplier) / self.penalty
        size = np.linalg.norm(self.sites + self.offset, axis=1)
        distance = np.sqrt(self.weights @ np.einsum("ij,ij->i", gap, gap))
        scale = np.sqrt(self.weights @ size**2)
        relative = distance / scale if scale > 0. else np.inf if distance > 0. else 0.
        return float(relative), float((size / self.caps).max(initial=0.))

    def at_law(self):
        """The same M with the field H(M) of the law itself below the cap; the stage field elsewhere.

        A steep law turns a small distance from the proximal point into a large field.
        A (nearly) vertical part of the law leaves H open there and keeps the stage field.
        """
        state, field = self.sites + self.offset, self.field.copy()
        vertical = self.jump.copy()
        inside = np.flatnonzero(~(self.capped | self.jump))
        if self.radial is not None and inside.size:
            size = np.linalg.norm(state[inside], axis=1)
            law, slope, _ = self.radial(np.minimum(size, self.limit[inside]), inside)
            secant = np.divide(law, size, out=np.zeros_like(size), where=size > 0.)
            regular = slope <= 1e8
            vertical[inside] = ~regular
            field[inside[regular]] = (secant[:, None] * state[inside])[regular]
        # Where we keep the stage field, a weighted average can hide a
        # displaced site. At a jump or steep segment compare M with its
        # proximal point. On the cap compare with the point in the field
        # direction on the original sphere, charging the margin to tol.
        gap = (field[vertical] - self.multiplier[vertical]) / self.penalty
        active = self.capped & np.any(field != 0., axis=1)
        normal = field[active] / np.linalg.norm(field[active], axis=1)[:, None]
        error = state[active] / self.caps[active, None] - normal
        self.local_error = np.maximum(np.linalg.norm(error, axis=1).max(initial=0.),
                                      (np.linalg.norm(gap, axis=1) / self.caps[vertical]).max(initial=0.))
        # M + H/penalty has M as its proximal point; a small penalty keeps rounding of M out of the field.
        return self._moved(state, field, 1e-6)

    def stationary(self, penalty):
        """The same field at the proximal point itself: the law's own tangent there, ``penalty`` on the cap."""
        return self._moved(self.sites + self.offset + (self.multiplier - self.field) / self.penalty,
                           self.field, penalty)

    def _moved(self, sites, multiplier, penalty):
        result = _ProximalSites(sites, self.caps, self.weights, multiplier, penalty, 0., self.radial)
        result.limit = self.limit
        size = np.linalg.norm(result.start, axis=1)
        result.square = (size - result.limit) * (size + result.limit)
        result.yield_field = self.yield_field
        return result

    def cap_tensor(self):
        """Part of the derivative that only holds |M| at the cap: ``penalty`` along M there, else zero."""
        shifted, size, _ = self.shift(self.offset)
        unit = np.where(self.capped[:, None], shifted / np.where(size > 0., size, 1.)[:, None], 0.)
        return self.penalty * unit[:, :, None] * unit[:, None, :]


class _PlanarEnergy:
    """NGSolve quadrature assembly of the weak gradient and tangent."""

    def __init__(self, fes, table, *, vertex_constraints=True, coordinates=None):
        self.coordinates = coordinates
        self.rule = _material_rule_space(fes)
        self.multiplier = self.previous_rhs = self.accepted = None
        self.penalty = 0.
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
        regions.Interpolate(fes.mesh.MaterialCF(exact_keys({name: i for i, name in enumerate(tables)})))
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

    def _radial(self, amplitude, points):
        """H(|M|), its derivative and the energy density of the rule-point laws."""
        points = np.arange(self.caps.size)[points]
        result = np.empty((3, points.size))
        for region, law in self.materials:
            selected = np.isin(points, region) if len(self.materials) > 1 else slice(None)
            values = amplitude[selected]
            force, tensor, density = law.evaluate(np.column_stack((values, np.zeros_like(values))))
            result[:, selected] = force[:, 0], tensor[:, 0, 0], density
        return result

    def _stage(self, state, multiplier, penalty, margin):
        """Sites of the material law and, on affine elements, of the vertex caps."""
        samples = self.sample(state)
        multiplier = multiplier or (None, None)
        sites = [_ProximalSites(samples, self.caps, self.weights, multiplier[0], penalty, margin, self._radial)]
        if self.vertices is not None:
            sites.append(_ProximalSites(self.vertex_samples, self.vertices.caps, self.vertices.weights,
                                        multiplier[1], penalty, margin))
        return sites

    def _change(self, direction):
        samples = self.sample(direction)
        return [samples.copy()] if self.vertices is None else [samples.copy(), self.vertex_samples.copy()]

    def evaluate(self, coefficients, stage=None, change=None, fraction=0.):
        """Material energy and weak field, of the plain law or of a proximal stage."""
        force = self.force.vec.FV().NumPy().reshape(2, -1).T
        tensor = self.tensor.vec.FV().NumPy().reshape(4, -1).T
        samples = self.sample(coefficients)
        vertex_field, vertex_tensor = None, None
        energy = 0.
        if stage is None:
            for points, law in self.materials:
                gradient, tangent, density = law.evaluate(samples[points])
                force[points] = gradient
                tensor[points] = tangent.reshape(-1, 4)
                energy += float(self.weights[points] @ density)
            if self.vertices is not None:
                vertex_field = np.zeros_like(self.vertex_samples)
                vertex_tensor = np.zeros((*vertex_field.shape, 2))
        else:
            responses = self._respond(stage, change, fraction)
            energy = sum(float(sites.weights @ density) for sites, (_, density) in zip(stage, responses))
            force[:] = stage[0].field
            tensor[:] = responses[0][0].reshape(-1, 4)
            if self.vertices is not None:
                vertex_field, vertex_tensor = stage[1].field, responses[1][0]
        if self.vertices is None:
            self.load.Assemble()
            weak = self.load.vec.FV().NumPy().copy()
        else:
            weak = self.vertices.force(force, vertex_field, tensor.reshape(-1, 2, 2), vertex_tensor)
        if self.coordinates is not None:
            weak = self.coordinates.restrict @ weak
        return energy, weak

    @staticmethod
    def _respond(stage, change, fraction):
        return [sites.evaluate(sites.offset if change is None else sites.offset + fraction * step)
                for sites, step in zip(stage, change or stage)]

    def solve(self, body, rhs, tol, maxit, initial=None, *, tangent_reuse=True, input_jump=True, on_step=None):
        """Minimize the capped material energy with proximal (augmented Lagrangian) Newton stages.

        Each stage is a smooth convex problem without a feasibility limit on the
        Newton step. Its field drives the next multiplier and the penalty may grow.
        The result satisfies stationarity to ``tol`` and |M| stays within the cap at every site.
        Where the law has a slope up to 1e8, H is its value at M. On the cap, at a jump and on a
        steeper part H cannot be computed from M: there the field that holds M is judged, and M lies
        within ``tol`` of the cap from its proximal point. H(M) of the law at such a site can differ from that field.
        The method of multipliers and its proximal form: Hestenes (1969), Rockafellar (1976), see references.bib.
        """
        from ._solve import _energy_armijo_line_search, _refresh_energy_tangent

        if not (np.isfinite(tol) and tol > 0 and maxit > 0):
            raise ValueError("Planar energy requires positive tolerance and iteration limit")
        state = np.zeros(body.ndof) if initial is None else np.array(initial, dtype=float, copy=True)
        if state.shape != (body.ndof,) or not np.isfinite(state).all():
            raise ValueError("Planar initial magnetization must match the HDiv space and be finite")
        scale = np.linalg.norm(rhs)
        timings = body.last_solve_timings
        timings["tangent_factorizations"] = 0
        if scale == 0.:
            state.fill(0.)
            self.multiplier, self.penalty, self.previous_rhs, self.accepted = None, 0., rhs.copy(), None
            self.evaluate(state)
            timings.update(tangent_assemblies=0, stationarity=0., cap_excess=0.)
            return state, 0, 0.
        multiplier, penalty = None, 1.
        if initial is not None and not input_jump and self.multiplier is not None:
            # Follow a changing load from the field of the previous solution.
            near = np.linalg.norm(rhs - self.previous_rhs) <= 1e-3 * scale
            multiplier, penalty = self.multiplier, self.penalty if near else min(self.penalty, 1e3)
        iteration = assemblies = 0
        warm = multiplier is not None
        momentum, previous_field = 0, None
        balance, updates, distance = 1e-2, 0, np.inf
        demag = body.apply_demag(state)
        armijo = 1e-4
        while True:
            previous, refresh = None, True
            stage = self._stage(state, multiplier, penalty, .25 * tol)
            energy, force = self.evaluate(state, stage)
            while True:
                residual = rhs - demag - force
                relative = np.linalg.norm(residual) / scale
                excess, ratio = np.max([sites.excess() for sites in stage], axis=0)
                # Early stages only prepare the multiplier. It converges when
                # their balance tightens from stage to stage.
                final = excess <= tol
                limit = tol if final else max(tol, balance)
                if relative <= limit and final:
                    demag = body.apply_demag(state)
                    residual = rhs - demag - force
                    relative = np.linalg.norm(residual) / scale
                if not np.isfinite(relative):
                    raise RuntimeError("Capped material Newton produced a nonfinite residual")
                if relative <= limit:
                    break
                if iteration >= maxit:
                    raise RuntimeError(f"Capped material Newton exhausted {maxit} steps "
                                       f"(residual {relative:.3g}, cap excess {excess:.3g})")
                # The response is smooth only while the same sites stay on the cap.
                # At maximum penalty even a small rotation of a capped site
                # changes the stiff normal term while the active set stays fixed.
                rebuild = (penalty == 1e8 or refresh or
                           _refresh_energy_tangent(tangent_reuse, previous, relative)
                           or any(not np.array_equal(sites.capped, held) for sites, held in zip(stage, capped)))
                if rebuild:
                    capped = [sites.capped for sites in stage]
                    self.mass.Assemble()
                    assemblies += 1
                direction, change_demag = body._solve_mass_preconditioned_tangent(
                    self.mass.mat if rebuild else None, residual)
                change = self._change(direction)
                decrement = float(direction @ residual)

                def trial_energy(trial, fraction):
                    nonlocal trial_force, trial_relative
                    value, trial_force = self.evaluate(trial, stage, change, fraction)
                    trial_residual = rhs - demag - fraction * change_demag - trial_force
                    norm = np.linalg.norm(trial_residual)
                    trial_relative = norm / scale
                    if norm <= tol * scale:
                        return value, value, True
                    if decrement * fraction <= np.finfo(float).eps * abs(energy):
                        # Below one rounding unit of the material energy, use
                        # sufficient residual decrease with the same forcing.
                        if norm <= (1. - armijo * fraction) * relative * scale:
                            return value, value, True
                        # At a cap crossing the residual can grow even on a
                        # descending step. Convexity bounds the energy change
                        # above by fraction times the endpoint derivative.
                        if (np.isfinite(value) and direction @ trial_residual >= armijo * decrement
                                and any(not np.array_equal(s.capped, held) for s, held in zip(stage, capped))):
                            return value, value, True
                        return np.inf, np.inf, False
                    return value, value, False

                trial_force, trial_relative = None, np.inf
                step, trial_value, backtracks = _energy_armijo_line_search(
                    state, direction, decrement, energy,
                    float(direction @ (demag - rhs)), float(direction @ change_demag),
                    trial_energy, armijo=armijo, with_step=True)
                if step is None:
                    if rebuild:
                        raise RuntimeError(f"Capped material Newton line search stalled (residual {relative:.3g})")
                    energy, force = self.evaluate(state, stage)
                    refresh = True
                    continue
                if on_step is not None:
                    total_energy = energy + .5 * float(state @ demag) - float(state @ rhs)
                    on_step(relative, total_energy, step, backtracks, trial_relative <= tol)
                energy, force = trial_value, trial_force
                previous, refresh = relative, False
                for sites, delta in zip(stage, change):
                    sites.offset += step * delta
                state += step * direction
                demag += step * change_demag
                iteration += 1
            multiplier = [sites.field for sites in stage]
            if not final:
                condition, value = "RMS proximal distance", excess
            elif ratio > 1.:
                condition, value = "|M|/cap - 1", ratio - 1.
            else:
                laws = [sites.at_law() for sites in stage]
                condition, value = "local cap or vertical law distance", np.max([s.local_error for s in stage])
                if value <= tol:
                    difference = sum(_weighted_square(law.weights, law.multiplier - held)
                                     for law, held in zip(laws, multiplier))
                    square = sum(_weighted_square(sites.weights, sites.field) for sites in stage)
                    mismatch = np.sqrt(difference / square) if square > 0. else 0.
                    condition, value = "law mismatch", np.maximum(value, mismatch)
                    if value <= tol:
                        _, force = self.evaluate(state, laws)
                        condition = "law residual"
                        value = np.maximum(value, np.linalg.norm(rhs - demag - force) / scale)
                if value <= tol:
                    self.multiplier, self.penalty, self.previous_rhs = multiplier, penalty, rhs.copy()
                    self.accepted = stage
                    timings.update(tangent_assemblies=assemblies, stationarity=relative, cap_excess=excess)
                    return state, iteration, max(relative, excess, value)
            if updates == 99:
                raise RuntimeError(f"Capped material Newton did not settle after {updates} multiplier updates "
                                   f"and {iteration} Newton steps ({condition} {value:.3g})"
                                   + ("; in strong saturation use the tolerance 1e-6" if tol < 1e-6 else ""))
            updates += 1
            # A low-weight site can still violate the cap after the RMS gap
            # has converged. At fixed maximum penalty accelerate the dual
            # proximal iteration using the last two stage fields. Only the
            # next input is extrapolated, never the field used for acceptance.
            if penalty == 1e8 and final and ratio > 1.:
                momentum += 1
                beta = (momentum - 1) / (momentum + 2)
                if previous_field is not None:
                    multiplier = [s.field + beta * (s.field - old) for s, old in zip(stage, previous_field)]
                previous_field = [s.field for s in stage]
            else:
                momentum, previous_field = 0, None
            balance *= .2
            # Far from saturation the law is smooth and needs no continuation. A warm start is close to its
            # solution and takes the full growth. From a cold start the penalty first ramps to 100, then grows
            # only when the distance of M to the proximal points did not fall to a quarter since the last update:
            # a large penalty makes the Newton steps harder while many sites still change between free and capped.
            if ratio <= .5:
                penalty = 1e8
            else:
                remaining = np.sqrt(sum(_weighted_square(sites.weights, (sites.field - sites.multiplier) / sites.penalty)
                                        for sites in stage))
                if warm or penalty < 100. or remaining > .25 * distance:
                    penalty = min(1e8, 10. * penalty)
                distance = remaining
