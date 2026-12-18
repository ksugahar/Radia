"""Prepared CPU HDiv material and reduced weak forms."""

import ngsolve as ng
import numpy as np
from scipy.sparse import csr_matrix

from radia._residual_gate import RELATIVE_LIMIT
from radia.ngsolve_sparse import RealSparseMatrixType

from ._field_batch import _create_field_evaluator
from ._hdiv_projection import _assemble_initial_material_mass, _project
from ._nonlinear import _EnergyMaterialQuadrature
from ._planar_energy import _PlanarEnergy
from ._solve import _energy_armijo_line_search, _h_solve_auto_prec, _h_solve_mass_riesz
from ._vim import DemagOperator
from ._vim2d import _PlanarDemagBody


def _array(values, shape):
    if (not isinstance(values, np.ndarray) or values.dtype != np.float64
            or values.shape != shape or not np.isfinite(values).all()):
        raise ValueError(f"Expected finite float64 array with shape {shape}")
    return np.ascontiguousarray(values)


def _apply(matrix, values):
    source = matrix.CreateRowVector()
    result = matrix.CreateColVector()
    source.FV().NumPy()[:] = values
    matrix.Mult(source, result)
    return result.FV().NumPy().copy()


class _HDivConeEnergy(_PlanarEnergy):
    """Use the shared cone solver with tetrahedral vertex or 3D rule sites."""

    def __init__(self, space, table, quadrature=None, *, coordinates=None):
        self.coordinates = coordinates
        self.q = q = quadrature if quadrature is not None else _EnergyMaterialQuadrature(space, table)
        self.barrier = self.previous_rhs = None
        capacity = np.asarray(q.capacity, dtype=float)
        if np.any(np.isnan(capacity) | (capacity <= 0.)):
            raise ValueError("Nonlinear HDiv materials require positive finite saturation caps")
        self.point_caps = capacity[q.regions]
        self.bounded = np.isfinite(self.point_caps)
        self.weights = q.weights[self.bounded]
        self.caps = self.point_caps[self.bounded]
        trial, test = space.TnT()
        self.load = ng.LinearForm(space)
        self.load += q.field * test * q.measure
        self.volume_mass = ng.BilinearForm(space, symmetric=True)
        self.volume_mass += q.bilinear_integrator(ng.InnerProduct(q.tangent * trial, test))
        self.mass = self
        self.mat = self.full_mat = None
        self.vertex_maps = None
        mesh = space.mesh
        cells = list(mesh.Elements(ng.VOL))
        if (self.bounded.any() and space.globalorder == 1 and mesh.GetCurveOrder() == 1
                and all(len(c.vertices) == 4 for c in cells)):
            bounded_cells = [c for c in cells if self.bounded[q.space.GetDofNrs(c)[0]]]
            self._prepare_vertices(space, bounded_cells)

    def _prepare_vertices(self, space, cells):
        q = self.q
        point_dofs = np.array([q.space.GetDofNrs(cell) for cell in cells], dtype=np.intp)
        corners = np.vstack((np.eye(3), np.zeros(3)))
        rows, columns, values = [], [], []
        for index, cell in enumerate(cells):
            dofs = np.asarray(space.GetDofNrs(cell))
            active = dofs >= 0
            fe = space.GetFE(cell)
            jacobian = np.asarray(space.mesh.GetTrafo(cell)(0.25, 0.25, 0.25).jacobi)
            determinant = np.linalg.det(jacobian)
            reference = np.array([np.asarray(fe.CalcShape(*corner))[active] for corner in corners])
            physical = (reference @ jacobian.T) / determinant
            rows.append(np.repeat(4 * index + np.arange(4), np.count_nonzero(active)))
            columns.append(np.tile(dofs[active], 4))
            values.append(physical.reshape(-1, 3))
        rows, columns, values = np.concatenate(rows), np.concatenate(columns), np.concatenate(values)
        self.vertex_maps = tuple(csr_matrix((values[:, axis], (rows, columns)), shape=(4 * len(cells), space.ndof))
                                 for axis in range(3))
        self.vertex_caps = np.repeat(self.point_caps[point_dofs[:, 0]], 4)
        self.vertex_weights = np.repeat(q.weights[point_dofs].sum(axis=1) / 4., 4)

    def _set_sites(self, state):
        if self.vertex_maps is None:
            self.sites = self.q.samples.vec.FV().NumPy().reshape(3, -1).T
        else:
            self.sites = np.column_stack([matrix @ state for matrix in self.vertex_maps])

    def sample(self, state):
        q = self.q
        state = state if self.coordinates is None else self.coordinates.lift @ state
        q.m_field.vec.FV().NumPy()[:] = state
        q.samples.Interpolate(q.m_field)
        self._set_sites(state)
        return q.samples.vec.FV().NumPy().reshape(3, -1).T

    def _cone_sites(self):
        if self.vertex_maps is None:
            return self.sites[self.bounded], self.caps, self.weights
        return self.sites, self.vertex_caps, self.vertex_weights

    def evaluate(self, state, barrier=0., slack=None):
        q = self.q
        state = state if self.coordinates is None else self.coordinates.lift @ state
        energy = q.update(state)
        self._set_sites(state)
        sites, caps, weights = self._cone_sites()
        unit = sites / caps[:, None]
        if slack is None:
            radius = np.linalg.norm(unit, axis=1)
            slack = (1. - radius) * (1. + radius)
        if np.any(~np.isfinite(slack) | (slack <= 0.)):
            return np.inf, None
        factor = (2. * barrier / slack) / caps**2
        self.cone_tensor = factor[:, None, None] * (
            np.eye(3) + (2. / slack)[:, None, None] * unit[:, :, None] * unit[:, None, :])
        energy -= float(barrier * (weights @ np.log(slack)))
        if self.vertex_maps is None:
            q.secant.vec.FV().NumPy()[self.bounded] += factor
            q.tensor_samples.vec.FV().NumPy().reshape(9, -1)[:, self.bounded] += self.cone_tensor.reshape(-1, 9).T
        self.load.Assemble()
        force = self.load.vec.FV().NumPy().copy()
        if self.vertex_maps is not None:
            weighted_force = weights[:, None] * factor[:, None] * sites
            for axis, matrix in enumerate(self.vertex_maps):
                force += matrix.T @ weighted_force[:, axis]
        if self.coordinates is not None:
            force = self.coordinates.restrict @ force
        return energy, force

    def solve(self, body, rhs, tol, maxit, initial=None, **options):
        if self.caps.size:
            if initial is not None and self.previous_rhs is not None and not options.get("input_jump", True):
                previous_norm = np.linalg.norm(self.previous_rhs)
                load_norm = np.linalg.norm(rhs)
                if previous_norm > 0. and load_norm > previous_norm:
                    self.sample(initial)
                    sites, caps, _ = self._cone_sites()
                    utilization = float(np.max(np.linalg.norm(sites, axis=1) / caps))
                    # Use a central-path start as a rising load first crosses
                    # the cap instead of jumping straight to final slack.
                    options["input_jump"] = utilization < 0.98 < utilization * load_norm / previous_norm
            return super().solve(body, rhs, tol, maxit, initial, **options)
        state = np.zeros(body.ndof)
        self.evaluate(state)
        self.Assemble()
        body.last_solve_timings["tangent_factorizations"] = 0
        state, demag = body._solve_mass_preconditioned_tangent(self.mat, rhs)
        _, force = self.evaluate(state)
        residual = float(np.linalg.norm(demag + force - rhs) / max(np.linalg.norm(rhs), np.finfo(float).tiny))
        if not np.isfinite(residual) or residual > min(tol, RELATIVE_LIMIT):
            raise RuntimeError(f"Linear HDiv material true residual {residual:.3e}")
        self.barrier = 0.
        body.last_solve_timings.update(tangent_assemblies=1, stationarity=residual, complementarity=0.)
        return state, 1, residual

    def Assemble(self):
        self._assemble_full()
        if self.coordinates is not None:
            self.mat = self.coordinates.project_matrix(self.full_mat)
        else:
            self.mat = self.full_mat

    def _assemble_full(self):
        self.volume_mass.Assemble()
        if self.vertex_maps is None:
            self.full_mat = self.volume_mass.mat
            return

        # The volume discretization already contains the complete element
        # sparsity. Add vertex contributions in its existing numeric slots.
        values, columns, rows = self.volume_mass.mat.CSR()
        rows = np.asarray(rows, dtype=np.intp)
        columns = np.asarray(columns, dtype=np.intp)
        if self.full_mat is None:
            indices = np.repeat(np.arange(len(rows) - 1), np.diff(rows))
            self.full_mat = RealSparseMatrixType().CreateFromCOO(
                indices, columns, np.zeros_like(values), len(rows) - 1, len(rows) - 1)
            self.slots = csr_matrix((np.arange(len(values), dtype=np.intp) + 1, columns, rows))
        target = self.full_mat.AsVector().FV().NumPy()
        target[:] = values
        tangent = self.cone_tensor * self.vertex_weights[:, None, None]
        for i, left in enumerate(self.vertex_maps):
            for j, right in enumerate(self.vertex_maps):
                contribution = (left.T @ right.multiply(tangent[:, i, j, None])).tocoo()
                if not contribution.nnz:
                    continue
                locations = np.asarray(self.slots[contribution.row, contribution.col]).ravel()
                if np.any(locations == 0):
                    raise RuntimeError("Vertex cone tangent escaped the element sparsity pattern")
                target[locations - 1] += contribution.data


class _HDivConeBody:
    """Adapt the shared certified sparsecholesky-PCG action to 3D."""

    _solve_mass_preconditioned_tangent = _PlanarDemagBody._solve_mass_preconditioned_tangent
    _factor_tangent = _PlanarDemagBody._factor_tangent

    def __init__(self, space, matrix, demag, cg_tol, cg_maxit, *, projected_load=None):
        self.fes = space
        self._solve_space = space
        self.ndof = space.ndof
        self.apply_demag = demag
        self.geometry_mass = matrix
        self.cg_tol = min(cg_tol, RELATIVE_LIMIT * .5)
        self.cg_maxit = cg_maxit
        self.last_solve_timings = {}
        self.load_inverse = None
        self.projected_load = projected_load

    def _mass_riesz(self, values):
        if self.projected_load is not None:
            return self.projected_load
        if self.load_inverse is None:
            self.load_inverse = self.geometry_mass.Inverse(self.fes.FreeDofs(), inverse="sparsecholesky")
        return _apply(self.load_inverse, values)


class _DiagonalConeBody(_HDivConeBody):
    """Keep Krylov operator and preconditioner actions inside the native kernel."""

    def __init__(self, space, demag, operator, cg_tol, cg_maxit, projected_load):
        super().__init__(space, None, demag, cg_tol, cg_maxit, projected_load=projected_load)
        self.operator = operator

    def _solve_mass_preconditioned_tangent(self, mass, rhs):
        if mass is not None:
            self._newton_mass = mass
        native = _h_solve_auto_prec(
            self.operator, mass, self.ndof, 1., rhs, max(self.cg_tol, 1e-7), self.cg_maxit)
        result = np.asarray(native["m"])
        demag = self.apply_demag(result)
        error = np.linalg.norm(demag + _apply(self._newton_mass, result) - rhs)
        if not error <= RELATIVE_LIMIT * np.linalg.norm(rhs):
            raise RuntimeError(f"Static cone tangent failed the true residual bound ({error:.3e})")
        counts = self.last_solve_timings
        counts["tangent_krylov_iterations"] = counts.get("tangent_krylov_iterations", 0) + native["iters"]
        return result, demag


class _JacobiTangent:
    def __init__(self, mass):
        values, columns, indptr = mass.CSR()
        diagonal = csr_matrix((values, columns, indptr), shape=mass.shape).diagonal()
        if np.any(~np.isfinite(diagonal) | (diagonal <= 0.)):
            raise RuntimeError("Jacobi cone tangent requires a positive finite diagonal")
        self.inverse = 1. / diagonal

    def Mult(self, source, target):
        target.FV().NumPy()[:] = self.inverse * source.FV().NumPy()


class _RegionalJacobiBody(_HDivConeBody):
    _jacobi_tangent = True

    def _factor_tangent(self, mass):
        return _JacobiTangent(mass)


def _solve_regional_hdiv(space, coordinates, laws, demag, load, cg_tol, cg_maxit, nl_tol,
                         nl_maxit, tangent_reuse, diagonal):
    material = _HDivConeEnergy(space, laws, coordinates=coordinates)
    trial, test = space.TnT()
    mass = ng.BilinearForm(space, symmetric=True)
    mass += (trial * test) * ng.dx
    mass.Assemble()

    def regional_demag(state):
        return coordinates.restrict @ demag(coordinates.lift @ state)

    body_type = _RegionalJacobiBody if diagonal else _HDivConeBody
    body = body_type(coordinates, coordinates.project_matrix(mass.mat), regional_demag,
                     cg_tol, cg_maxit)
    if not diagonal:
        body._factor_retry_steps = 8
    state, iterations, residual = material.solve(
        body, coordinates.restrict @ load, nl_tol, nl_maxit, tangent_reuse=tangent_reuse)
    return coordinates.lift @ state, iterations, _cone_stats(
        material, body, iterations, residual, nl_tol, diagonal)


def _solve_hdiv_cone(material, operator, load, geometry_solution, cg_tol, cg_maxit, nl_tol, nl_maxit,
                     *, initial=None, tangent_reuse=True, diagonal=False):
    """Solve the static cone using the existing load projection and demagnetization matrix."""
    space = material.q.m_field.space
    matrix = operator.demag_matrix()
    source = matrix.CreateRowVector()
    target = matrix.CreateColVector()

    def demag(state):
        source.FV().NumPy()[:] = state
        matrix.Mult(source, target)
        return target.FV().NumPy().copy()

    if diagonal:
        body = _DiagonalConeBody(space, demag, operator, cg_tol, cg_maxit, geometry_solution)
    else:
        body = _HDivConeBody(space, None, demag, max(cg_tol, 5e-7), cg_maxit,
                             projected_load=geometry_solution)
        body._factor_retry_steps = 8
    state, iterations, residual = material.solve(
        body, load, nl_tol, nl_maxit, initial, tangent_reuse=tangent_reuse)
    return state, iterations, _cone_stats(material, body, iterations, residual, nl_tol, diagonal)


def _cone_stats(material, body, iterations, residual, nl_tol, diagonal):
    sites, caps, _ = material._cone_sites()
    assemblies = body.last_solve_timings["tangent_assemblies"]
    stats = {
        "nonlinear_constraint": "closed-ball",
        "nonlinear_constraint_max_ratio": float(np.max(np.linalg.norm(sites, axis=1) / caps, initial=0.)),
        "nonlinear_converged_final_stage": True,
        "nonlinear_final_relative_residual": float(residual),
        "nonlinear_residual_tolerance": float(nl_tol),
        "nonlinear_newton_iters": iterations,
        "nonlinear_tangent_assemblies": assemblies,
        "nonlinear_tangent_reuses": max(0, iterations - assemblies),
        "nonlinear_tangent_factorizations": body.last_solve_timings["tangent_factorizations"],
        "nonlinear_inner_preconditioner": "jacobi" if diagonal else "mass-riesz",
        "nonlinear_stationarity": float(body.last_solve_timings["stationarity"]),
        "nonlinear_complementarity": float(body.last_solve_timings["complementarity"]),
    }
    if "tangent_krylov_iterations" in body.last_solve_timings:
        stats["nonlinear_linear_inner_iters"] = body.last_solve_timings["tangent_krylov_iterations"]
    return stats


class _PreparedHDivMaterialOperator:
    def __init__(self, space, table, gram_backend, memory_mb, gram_eps):
        mesh = space.mesh
        if (mesh.dim != 3 or space.globalorder != 1 or mesh.GetCurveOrder() != 1
                or str(space.type).lower() != "hdivho"
                or any(len(el.vertices) != 4 for el in mesh.Elements(ng.VOL))
                or not all(space.FreeDofs())):
            raise NotImplementedError("Prepared HDiv material requires unconstrained order-1 affine tetrahedral HDiv")
        self.Space = space
        self._table = ({key: np.array(value, dtype=float, copy=True) for key, value in table.items()}
                       if isinstance(table, dict) else np.array(table, dtype=float, copy=True))
        self._quadrature = q = _EnergyMaterialQuadrature(space, self._table)
        self._operator = DemagOperator(space, gram_backend=gram_backend,
                                       exact_dense_memory_mb=memory_mb, eps=gram_eps, nonlinear=True)
        trial, test = space.TnT()
        self._geometry_mass = ng.BilinearForm(space, symmetric=True)
        self._geometry_mass += (trial * test) * ng.dx
        self._geometry_mass.Assemble()
        self._cone = None
        self._initial_mass = _assemble_initial_material_mass(space, q.initial_reluctivity, q.space)
        self._element_points = {el.nr: np.array(q.space.GetDofNrs(el), dtype=np.intp)
                                for el in mesh.Elements(ng.VOL)}
        point_ids = np.concatenate(tuple(self._element_points.values()))
        if not np.array_equal(np.sort(point_ids), np.arange(q.npoints)):
            raise RuntimeError("Material integration rule has invalid element ownership")

    def _law(self, region):
        if isinstance(self._table, dict):
            if region not in self._table:
                raise ValueError("Choose a material region from the prepared table")
            return self._quadrature.laws[list(self._table).index(region)]
        if region is not None and region not in self.Space.mesh.GetMaterials():
            raise ValueError("Unknown material region")
        return self._quadrature.laws[0]

    def EvaluateMaterial(self, magnetization, *, Region=None):
        """Return H, secant and differential reluctivity, and energy density."""
        vector = _vectors(magnetization)
        _, secant, differential, energy = self._law(Region).evaluate(
            np.linalg.norm(vector, axis=1)).T
        return vector * secant[:, None], secant, differential, energy

    def EvaluateMagnetization(self, field, *, Region=None):
        """Invert the same monotone inverse material law used in assembly."""
        vector = _vectors(field)
        target = np.linalg.norm(vector, axis=1)
        if not np.isfinite(target).all():
            raise ValueError("Field magnitude must be finite")
        law = self._law(Region)
        lower = np.zeros_like(target)
        upper = np.maximum(target / law.evaluate(np.zeros(1))[0, 2], 1.)
        for _ in range(128):
            below = law.evaluate(upper)[:, 0] < target
            if not np.any(below):
                break
            upper[below] *= 2.
        else:
            raise RuntimeError("Material inversion could not bracket H")
        for _ in range(64):
            middle = lower + (upper - lower) * .5
            below = law.evaluate(middle)[:, 0] < target
            lower = np.where(below, middle, lower)
            upper = np.where(below, upper, middle)
        amplitude = lower + (upper - lower) * .5
        return vector * np.divide(amplitude, target, out=np.zeros_like(target), where=target > 0)[:, None]

    def SampleMagnetization(self, state):
        """Sample M in the prepared rule-point order."""
        q = self._quadrature
        q.m_field.vec.FV().NumPy()[:] = _array(state, (self.Space.ndof,))
        q.samples.Interpolate(q.m_field)
        return q.samples.vec.FV().NumPy().reshape(3, q.npoints).T.copy()

    def AssembleLoad(self, applied_field):
        """Assemble an applied H coefficient function into a weak load."""
        form = ng.LinearForm(self.Space)
        form += applied_field * self.Space.TestFunction() * ng.dx
        form.Assemble()
        return form.vec.FV().NumPy().copy()

    def AssembleRuleLoad(self, values):
        """Assemble a vector load sampled in SampleMagnetization rule order."""
        q = self._quadrature
        field = ng.GridFunction(q.vector_space)
        field.vec.FV().NumPy()[:] = _array(values, (q.npoints, 3)).T.ravel()
        form = ng.LinearForm(self.Space)
        form += field * self.Space.TestFunction() * q.measure
        form.Assemble()
        return form.vec.FV().NumPy().copy()

    def Field(self, state, points):
        """Evaluate the induced H field in A/m at the requested points."""
        state = _array(state, (self.Space.ndof,))
        points = _vectors(points)
        evaluator, _ = _create_field_evaluator(self._operator._G, state, 1)
        return np.asarray(evaluator.field(points, "direct")) / (4 * np.pi)

    def Solve(self, load, *, Initial=None, Tolerance=1e-6):
        """Solve the production nonlinear equation with an assembled load."""
        load = _array(load, (self.Space.ndof,))
        initial = None if Initial is None else _array(Initial, load.shape)
        if not np.isfinite(Tolerance) or Tolerance <= 0:
            raise ValueError("Solve tolerance must be positive and finite")
        if self._cone is None:
            self._cone = _HDivConeEnergy(self.Space, self._table, self._quadrature)
            self._cone_body = _HDivConeBody(
                self.Space, self._geometry_mass.mat, lambda m: _apply(self._operator.mat, m), 1e-8, 4000)
        state, _, _ = self._cone.solve(
            self._cone_body, load, Tolerance, 300, initial,
            input_jump=initial is None or self._cone.previous_rhs is None)
        return state

    def SolveWithReluctivity(self, load, reluctivity, *, Initial=None, Tolerance=1e-9):
        """Solve one linear step with scalar or rule-point reluctivity."""
        load = _array(load, (self.Space.ndof,))
        initial = None if Initial is None else _array(Initial, load.shape)
        q = self._quadrature
        if np.isscalar(reluctivity):
            reluctivity = np.full(q.npoints, reluctivity, dtype=np.float64)
        reluctivity = _array(reluctivity, (q.npoints,))
        if np.any(reluctivity <= 0) or not np.isfinite(Tolerance) or Tolerance <= 0:
            raise ValueError("Reluctivity and solve tolerance must be positive and finite")
        scale = np.linalg.norm(load)
        if scale == 0:
            return np.zeros_like(load)
        coefficient = ng.GridFunction(q.space)
        coefficient.vec.FV().NumPy()[:] = reluctivity
        mass = _assemble_initial_material_mass(self.Space, coefficient, q.space)
        result = _h_solve_mass_riesz(self._operator._G, mass, self.Space.ndof, 1.,
                                    load, Tolerance, 10000, x0=initial)
        state = np.asarray(result["m"])
        relative = np.linalg.norm(_apply(self._operator.mat, state) + _apply(mass, state) - load) / scale
        if not np.isfinite(relative) or relative > RELATIVE_LIMIT:
            raise RuntimeError(f"Frozen reluctivity true residual {relative:.3e}")
        return state

    def ApplyDemagnetization(self, state):
        """Apply the production demagnetizing operator to HDiv coefficients."""
        return _apply(self._operator.mat, _array(state, (self.Space.ndof,)))

    def ApplyEnergyMetric(self, state):
        """Apply demagnetization plus the zero-field material tangent."""
        return self.ApplyDemagnetization(state) + _apply(self._initial_mass, state)

    def ProjectDemagnetization(self, basis):
        """Return the projected demagnetizing matrix and projection statistics."""
        return _project(self._operator, basis)

    def ProjectEnergyMetric(self, basis):
        """Return the projected initial energy metric and projection statistics."""
        return _project(self._operator, basis, material_mass=self._initial_mass)

    def PrepareReducedAssembly(self, basis, *, Elements=None, Weights=None):
        """Prepare a full rule or a weighted subset of complete volume elements."""
        demag, _ = self.ProjectDemagnetization(basis)
        return _ReducedAssembly(self, basis.copy(), demag, Elements, Weights)


def _vectors(values):
    if not isinstance(values, np.ndarray) or values.ndim != 2:
        raise ValueError("Expected a float64 array of three-component vectors")
    return _array(values, (len(values), 3))


class _ReducedAssembly:
    def __init__(self, owner, basis, demag, elements, weights):
        self._owner = owner
        self._basis = basis
        self._demag = demag
        if (elements is None) != (weights is None):
            raise ValueError("Element indices and weights must be provided together")
        q = owner._quadrature
        if elements is None:
            indices = np.arange(q.npoints)
            factors = 1.
        else:
            groups = self._point_groups(elements)
            weights = _array(weights, (len(groups),))
            if np.any(weights < 0) or not np.any(weights > 0):
                raise ValueError("Element weights must be nonnegative with some positive weight")
            indices = np.concatenate(groups)
            factors = np.repeat(weights, [len(group) for group in groups])
        self._rule = self._prepare_points(indices, q.weights[indices] * factors)

    def _point_groups(self, elements):
        ids = np.asarray(elements)
        lookup = self._owner._element_points
        if (ids.ndim != 1 or not ids.size or ids.dtype.kind not in "iu"
                or len(np.unique(ids)) != len(ids) or any(el not in lookup for el in ids)):
            raise ValueError("Expected distinct volume element indices on the prepared mesh")
        return [lookup[el] for el in ids]

    def _prepare_points(self, indices, weights):
        q = self._owner._quadrature
        samples = np.empty((len(indices), 3, self._basis.shape[1]))
        for j, column in enumerate(self._basis.T):
            samples[:, :, j] = self._owner.SampleMagnetization(column)[indices]
        return samples, np.ascontiguousarray(weights), np.ascontiguousarray(q.regions[indices], dtype=np.uintp)

    def _material(self, rule, coordinates, tangent):
        from radia._radia_pybind import _assemble_hdiv_reduced_material

        samples, weights, ids = rule
        return _assemble_hdiv_reduced_material(samples, coordinates, weights, ids,
                                               self._owner._quadrature.laws, tangent)

    def ProjectLoad(self, load):
        """Project an assembled full-space weak load onto the basis."""
        return self._basis.T @ _array(load, (self._basis.shape[0],))

    def EvaluateMaterial(self, coordinates, *, Tangent=True):
        """Return weighted material energy, residual and optional tangent."""
        coords = _array(coordinates, (self._basis.shape[1],))
        energy, residual, tangent = self._material(self._rule, coords, Tangent)
        return energy, residual, tangent if Tangent else None

    def Evaluate(self, coordinates, *, Tangent=True, ReducedLoad=None):
        """Return energy, residual and optional tangent for one reduced state."""
        coords = _array(coordinates, (self._basis.shape[1],))
        load = np.zeros_like(coords) if ReducedLoad is None else _array(ReducedLoad, coords.shape)
        energy, residual, tangent = self.EvaluateMaterial(coords, Tangent=Tangent)
        demag_state = self._demag @ coords
        return (float(energy + coords @ (.5 * demag_state - load)),
                residual + demag_state - load, tangent + self._demag if Tangent else None)

    def Solve(self, load, *, Initial=None, Tolerance=1e-6, MaxIterations=60):
        """Solve from a projected weak load and return the reduced coefficients."""
        from radia._radia_pybind import _solve_hdiv_reduced_spd

        rank = self._basis.shape[1]
        load = _array(load, (rank,))
        coords = np.zeros(rank) if Initial is None else _array(Initial, (rank,)).copy()
        if (not np.isfinite(Tolerance) or Tolerance <= 0
                or not isinstance(MaxIterations, (int, np.integer)) or MaxIterations < 0):
            raise ValueError("Expected positive finite tolerance and nonnegative integer iteration limit")

        def evaluate(state, tangent):
            material_energy, force, jacobian = self.EvaluateMaterial(state, Tangent=tangent)
            linear = self._demag @ state - load
            total = material_energy + state @ (.5 * (linear - load))
            return material_energy, total, force + linear, jacobian

        energy, _, residual, tangent = evaluate(coords, True)
        scale = np.linalg.norm(load) or np.linalg.norm(residual)
        threshold = Tolerance * scale
        if not np.isfinite(threshold):
            raise RuntimeError("Reduced Newton residual scale is not finite")

        def trial(state):
            material, total, force, _ = evaluate(state, False)
            return material, total, np.linalg.norm(force) <= threshold

        for iteration in range(MaxIterations + 1):
            jacobian = tangent + self._demag
            symmetric = np.ascontiguousarray(.5 * (jacobian + jacobian.T))
            # Check definiteness even when the initial coordinates are stationary.
            step = _solve_hdiv_reduced_spd(symmetric, -residual)
            norm = np.linalg.norm(residual)
            defect = np.linalg.norm(jacobian @ step + residual)
            if not np.isfinite(defect) or defect > RELATIVE_LIMIT * norm:
                raise RuntimeError("Reduced Newton linear solve failed its true residual check")
            if norm <= threshold:
                return coords
            if iteration == MaxIterations:
                break
            step_size, _, _ = _energy_armijo_line_search(
                coords, step, -float(residual @ step), energy,
                float(step @ (self._demag @ coords - load)),
                float(step @ self._demag @ step), trial)
            if step_size is None:
                raise RuntimeError("Reduced Newton energy line search did not converge")
            coords += step_size * step
            energy, _, residual, tangent = evaluate(coords, True)
        raise RuntimeError("Reduced Newton did not converge within the iteration limit")

    def ProjectMaterialByElement(self, state, elements):
        """Return material energy and projected force rows at a full state."""
        q = self._owner._quadrature
        groups = self._point_groups(elements)
        points = np.concatenate(groups)
        samples, weights, _ = self._prepare_points(points, q.weights[points])
        q.update(_array(state, (self._basis.shape[0],)))
        values = q.samples.vec.FV().NumPy().reshape(3, q.npoints).T[points]
        energy = np.empty(len(points))
        for i, law in enumerate(q.laws):
            mask = q.regions[points] == i
            energy[mask] = law.evaluate(np.linalg.norm(values[mask], axis=1))[:, 3]
        force = (weights * q.secant.vec.FV().NumPy()[points])[:, None] * values
        starts = np.r_[0, np.cumsum([len(group) for group in groups[:-1]])]
        rows = np.einsum("pcr,pc->pr", samples, force)
        return np.add.reduceat(weights * energy, starts), np.add.reduceat(rows, starts, axis=0)

    def EvaluateMaterialByElement(self, coordinates, elements):
        """Return original material energies and residuals in input element order."""
        coords = _array(coordinates, (self._basis.shape[1],))
        groups = self._point_groups(elements)
        points = np.concatenate(groups)
        rule = self._prepare_points(points, self._owner._quadrature.weights[points])
        energy, residual = np.empty(len(groups)), np.empty((len(groups), len(coords)))
        offset = 0
        for i, group in enumerate(groups):
            stop = offset + len(group)
            energy[i], residual[i], _ = self._material(tuple(x[offset:stop] for x in rule), coords, False)
            offset = stop
        return energy, residual


def PrepareHDivMaterialOperator(space, bh_table, *, Backend, GramBackend="hmat",
                                ExactDenseMemoryMB=None, GramEps=1e-12):
    """Prepare HDiv material assembly and projection on the selected backend."""
    if Backend != "cpu":
        raise NotImplementedError("Prepared HDiv material currently requires Backend='cpu'")
    if not np.isfinite(GramEps) or GramEps <= 0:
        raise ValueError("GramEps must be positive and finite")
    return _PreparedHDivMaterialOperator(space, bh_table, GramBackend, ExactDenseMemoryMB, GramEps)
