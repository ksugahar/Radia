"""Prepared CPU HDiv material and reduced weak forms."""

import ngsolve as ng
import numpy as np

from radia._residual_gate import RELATIVE_LIMIT

from ._field_batch import _create_field_evaluator
from ._hdiv_projection import _assemble_initial_material_mass, _project
from ._nonlinear import _EnergyMaterialQuadrature
from ._solve import _h_solve_mass_riesz, _solve_nonlinear_energy_cpp
from ._vim import DemagOperator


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


class _PreparedHDivMaterialOperator:
    def __init__(self, space, table, gram_backend, memory_mb):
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
                                       exact_dense_memory_mb=memory_mb, eps=1e-12)
        trial, test = space.TnT()
        self._geometry_mass = ng.BilinearForm(space, symmetric=True)
        self._geometry_mass += (trial * test) * ng.dx
        self._geometry_mass.Assemble()
        self._load_inverse = None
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

    def Field(self, state, points):
        """Evaluate the induced H field in A/m at the requested points."""
        state = _array(state, (self.Space.ndof,))
        points = _vectors(points)
        evaluator, _ = _create_field_evaluator(self._operator._G, state, 1)
        return np.asarray(evaluator.field(points, "direct")) / (4 * np.pi)

    def Solve(self, load, *, Initial=None):
        """Solve the production nonlinear equation with an assembled load."""
        load = _array(load, (self.Space.ndof,))
        initial = None if Initial is None else _array(Initial, load.shape)
        mass = self._geometry_mass.mat
        if self._load_inverse is None:
            self._load_inverse = mass.Inverse(self.Space.FreeDofs(), inverse="sparsecholesky")
        representative = _apply(self._load_inverse, load)
        if np.linalg.norm(_apply(mass, representative) - load) > RELATIVE_LIMIT * np.linalg.norm(load):
            raise RuntimeError("Weak load Riesz solve failed the true-residual limit")
        state, _ = _solve_nonlinear_energy_cpp(
            self.Space.mesh, self.Space, self._table, self._operator._G, self.Space.ndof,
            representative, 1e-8, 4000, 300, 1e-6, m0=initial,
            inner_tol="fixed", warmstart="none")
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

    def Evaluate(self, coordinates, *, Tangent=True, ReducedLoad=None):
        """Return energy, residual and optional tangent for one reduced state."""
        coords = _array(coordinates, (self._basis.shape[1],))
        load = np.zeros_like(coords) if ReducedLoad is None else _array(ReducedLoad, coords.shape)
        energy, residual, tangent = self._material(self._rule, coords, Tangent)
        demag_state = self._demag @ coords
        return (float(energy + coords @ (.5 * demag_state - load)),
                residual + demag_state - load, tangent + self._demag if Tangent else None)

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
                                ExactDenseMemoryMB=None):
    """Prepare HDiv material assembly and projection on the selected backend."""
    if Backend != "cpu":
        raise NotImplementedError("Prepared HDiv material currently requires Backend='cpu'")
    return _PreparedHDivMaterialOperator(space, bh_table, GramBackend, ExactDenseMemoryMB)
