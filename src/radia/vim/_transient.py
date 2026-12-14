"""Fixed-geometry backward-Euler HDiv-MMM transient eddy current."""

from __future__ import annotations

import json
import re
from pathlib import Path

import ngsolve as ng
import numpy as np
from scipy.sparse import csr_matrix

from radia.ngsolve_sparse import RealSparseMatrixType

from radia import MU0
from radia._residual_gate import RELATIVE_LIMIT
from ._eddy_current import CurrentStepOperator, TetrahedralCurrentSpace
from ._hdiv_material_operator import _HDivConeBody, _HDivConeEnergy, _apply
from ._vim import DemagOperator, _material_interface


def _load(space, field):
    form = ng.LinearForm(space)
    form += field * space.TestFunction() * ng.dx
    form.Assemble()
    values = form.vec.FV().NumPy().copy()
    if not np.isfinite(values).all():
        raise ValueError("Applied field must produce a finite weak load")
    return values


def _field(value):
    if not isinstance(value, ng.CoefficientFunction):
        value = ng.CF(tuple(value))
    if value.dim != 3 or value.is_complex:
        raise ValueError("Expected a real three-component applied field")
    return value


class _RegionalCoordinates:
    """Identify broken BDM1 trace coefficients inside each constitutive region."""

    def __init__(self, conforming, broken, region):
        cells = broken.mesh.Elements(ng.VOL)
        indices = np.full(broken.ndof, -1, dtype=np.intp)
        columns = {}
        for cell in cells:
            if cell.mat not in region:
                continue
            # NGSolve supplies the same oriented cell basis in both spaces.
            for local, shared in zip(broken.GetDofNrs(cell), conforming.GetDofNrs(cell), strict=True):
                key = (region[cell.mat], shared)
                indices[local] = columns.setdefault(key, len(columns))
        if np.any(indices < 0):
            raise RuntimeError("Incomplete regional HDiv trace ownership")
        self.ndof = len(columns)
        self.lift = csr_matrix((np.ones(broken.ndof), (np.arange(broken.ndof), indices)),
                               shape=(broken.ndof, self.ndof))
        self.restrict = self.lift.T.tocsr()

    def FreeDofs(self):
        free = ng.BitArray(self.ndof)
        free.Set()
        return free

    def project_matrix(self, matrix):
        from ._eddy_current import _csr

        projected = (self.restrict @ _csr(matrix) @ self.lift).tocoo()
        return RealSparseMatrixType().CreateFromCOO(
            projected.row.tolist(), projected.col.tolist(), projected.data.tolist(), self.ndof, self.ndof)


class _HDivTransientEddy:
    """Own the resident operators and the last accepted BDF1 state."""

    def __init__(self, mesh, materials, step, backend, initial_h, initial_a):
        if backend != "cpu":
            raise ValueError("Fixed-step HDiv transient requires Backend='cpu'")
        if (mesh.dim != 3 or mesh.GetCurveOrder() != 1
                or any(len(cell.vertices) != 4 for cell in mesh.Elements(ng.VOL))):
            raise ValueError("Fixed-step HDiv transient requires affine tetrahedra")
        if not np.isfinite(step) or step <= 0:
            raise ValueError("TimeStep must be finite and positive")
        if set(materials) != set(mesh.GetMaterials()):
            raise ValueError("Materials must cover exactly the mesh labels")
        if any(set(properties) != {"magnetic", "conductivity"} for properties in materials.values()):
            raise ValueError("Each material requires magnetic and conductivity entries")

        self._step = float(step)
        conductivity = {name: float(row["conductivity"]) for name, row in materials.items()}
        laws = {}
        magnetic = []
        for name, row in materials.items():
            law = np.asarray(row["magnetic"], dtype=float)
            air = law.ndim == 0 and float(law) == 1.
            if not air:
                magnetic.append(name)
            # Excluded cells have zero M and contribute no material energy.
            laws[name] = 2. if air else law.copy()

        self.CurrentSpace = current = TetrahedralCurrentSpace(mesh, conductivity)
        self._inductance = current.Inductance(Backend=backend, Compression="hmatrix")
        self._step_operator = CurrentStepOperator(current, self._inductance, self.TimeStep)
        self._j = np.zeros(len(current.ActiveDofs))
        self._a = _load(current.Space, _field(initial_a))[current.ActiveDofs]
        self._steps = 0
        self.MagneticSpace = None
        self._m = np.empty(0)
        self._stored = 0.
        self._labels = tuple(laws)
        self._resistance_by_region = self._regional_resistance(mesh, conductivity)
        self._energy = None
        initial_h = _field(initial_h)

        if magnetic:
            self._prepare_magnetization(mesh, laws, magnetic, backend, initial_h)

    @property
    def TimeStep(self):
        """The fixed time increment in seconds."""
        return self._step

    def _regional_resistance(self, mesh, conductivity):
        from ._eddy_current import _csr

        space = self.CurrentSpace.Space
        active = self.CurrentSpace.ActiveDofs
        u, v = space.TnT()
        result = {}
        for name, sigma in conductivity.items():
            if sigma:
                form = ng.BilinearForm(space)
                measure = ng.dx(definedon=mesh.Materials(re.escape(name)))
                form += ng.InnerProduct(u, v) / sigma * measure
                form.Assemble()
                result[name] = _csr(form.mat)[active][:, active]
        return result

    def _prepare_magnetization(self, mesh, laws, labels, backend, initial_h):
        conforming = ng.HDiv(mesh, order=1)
        interfaces = len(labels) != len(laws) or _material_interface(mesh, laws) is not None
        self._coordinates = None
        space = conforming
        if interfaces:
            broken = ng.HDiv(mesh, order=1, discontinuous=True)
            active = ng.BitArray(broken.ndof)
            active.Clear()
            for cell in mesh.Elements(ng.VOL):
                if cell.mat in labels:
                    for dof in broken.GetDofNrs(cell):
                        active[dof] = True
            space = ng.Compress(broken, active_dofs=active)
            representatives = []
            region = {}
            for label in labels:
                group = next((i for i, law in enumerate(representatives)
                              if np.array_equal(law, laws[label])), len(representatives))
                if group == len(representatives):
                    representatives.append(laws[label])
                region[label] = group
            self._coordinates = _RegionalCoordinates(conforming, space, region)
        self.MagneticSpace = space
        self._energy = _HDivConeEnergy(space, laws, coordinates=self._coordinates)
        self._demag = DemagOperator(space, intorder=7, eps=1e-10,
                                    internal_interfaces=interfaces)
        self._coupling = self.CurrentSpace.MagnetizationCoupling(
            space, Backend=backend, quadrature_order=3)
        trial, test = space.TnT()
        self._mass = ng.BilinearForm(space, symmetric=True)
        self._mass += (trial * test) * ng.dx
        self._mass.Assemble()
        coordinates = self._coordinates
        solve_space = coordinates if coordinates is not None else space
        solve_mass = coordinates.project_matrix(self._mass.mat) if coordinates is not None else self._mass.mat
        self._field_inverse = None
        body = _HDivConeBody(solve_space, solve_mass, self._bare_demag, 1e-10, 4000)
        self._m, _, _ = self._energy.solve(body, self._restrict(_load(space, initial_h)), 1e-8, 300)
        energy, _ = self._energy.evaluate(self._m)
        self._stored = MU0 * (energy + .5 * self._m @ self._bare_demag(self._m))
        self._body = _HDivConeBody(solve_space, solve_mass, self._schur, 1e-10, 4000)

    def _induce(self, current):
        return np.asarray(self._inductance.Apply(current)).real

    def _lift(self, state):
        return state if self._coordinates is None else self._coordinates.lift @ state

    def _restrict(self, weak):
        return weak if self._coordinates is None else self._coordinates.restrict @ weak

    def _bare_demag(self, state):
        return self._restrict(_apply(self._demag.mat, self._lift(state)))

    def _c(self, current):
        return self._restrict(np.asarray(self._coupling.Apply(current)))

    def _ct(self, state):
        return np.asarray(self._coupling.Apply(self._lift(state), transpose=True))

    def _schur(self, state):
        response, stats = self._step_operator.Solve(self._ct(state), tolerance=self._inner_tolerance)
        self._inner_iterations += stats["iterations"]
        self._inner_actions += 1
        return self._bare_demag(state) + (MU0 / self.TimeStep) * self._c(response)

    def _material_energy(self):
        q = self._energy.q
        amplitude = np.linalg.norm(q.samples.vec.FV().NumPy().reshape(3, -1), axis=0)
        result = {}
        for region, (name, law) in enumerate(zip(self._labels, q.laws)):
            use = q.regions == region
            result[name] = MU0 * float(q.weights[use] @ law.evaluate(amplitude[use])[:, 3])
        return result

    def Advance(self, AppliedH, AppliedA, *, Tolerance=1e-6, MaxIterations=300,
                InputJump=False, TangentReuse=True, MagneticFluxDensity=False):
        """Advance by one fixed step from the accepted magnetization and flux.

        Strong changes in the eliminated magnetic load recenter the cone
        path. InputJump can force recentring for a declared discontinuity.
        """

        if not 0 < Tolerance <= RELATIVE_LIMIT or int(MaxIterations) != MaxIterations or MaxIterations < 1:
            raise ValueError("Invalid transient nonlinear tolerance or iteration limit")
        if MagneticFluxDensity and self.MagneticSpace is None:
            raise ValueError("Magnetic flux-density recovery requires an active HDiv magnetic region")
        h = self.TimeStep
        currents = self.CurrentSpace
        new_a = _load(currents.Space, _field(AppliedA))[currents.ActiveDofs]
        electric = (self._a - new_a) / h
        rhs = electric + self._induce(self._j) / h
        applied_h = _field(AppliedH)
        magnetic, iterations, original = self._m, 0, 0.
        stored_m, magnetic_work, magnetic_bdf = 0., 0., 0.
        material_energy = dict.fromkeys(self._labels, 0.)
        self._inner_tolerance = min(1e-10, Tolerance * 1e-3)
        self._inner_iterations = self._inner_actions = 0
        if self._energy is None:
            current, current_stats = self._step_operator.Solve(rhs, tolerance=self._inner_tolerance)
            solver_stats = {}
        else:
            old_barrier, old_rhs = self._energy.barrier, self._energy.previous_rhs
            try:
                (magnetic, current, current_stats, iterations, original, stored_m, magnetic_work,
                 magnetic_bdf, material_energy) = self._advance_magnetic(
                    rhs, applied_h, Tolerance, MaxIterations, InputJump, TangentReuse)
                solver_stats = dict(self._body.last_solve_timings)
            except Exception:
                self._energy.barrier, self._energy.previous_rhs = old_barrier, old_rhs
                raise

        old_lj, new_lj = self._induce(self._j), self._induce(current)
        stored_j = .5 * float(current @ new_lj)
        old_stored_j = .5 * float(self._j @ old_lj)
        joule_by_region = {name: float(current @ (resistance @ current))
                           for name, resistance in self._resistance_by_region.items()}
        joule = float(current @ (currents.Resistance @ current))
        bdf = magnetic_bdf + .5 * float((current - self._j) @ (new_lj - old_lj)) / h
        power = magnetic_work + float(electric @ current)
        rate = (stored_m - self._stored + stored_j - old_stored_j) / h
        balance = power - rate - joule - bdf
        scale = max(abs(power), abs(rate), joule, abs(bdf))
        limit = 1e-9 + 4 * RELATIVE_LIMIT * scale
        if not (abs(balance) <= limit and bdf >= -limit and joule >= 0.):
            if self._energy is not None:
                self._energy.barrier, self._energy.previous_rhs = old_barrier, old_rhs
            raise RuntimeError(f"Transient energy audit failed, closure={balance:.3e}, BDF={bdf:.3e}")

        field_j = ng.GridFunction(currents.Space)
        field_j.vec.FV().NumPy()[currents.ActiveDofs] = current
        field_m = ng.CF((0., 0., 0.))
        if self.MagneticSpace is not None:
            field_m = ng.GridFunction(self.MagneticSpace)
            field_m.vec.FV().NumPy()[:] = self._lift(magnetic)
        physical_m = magnetic if self.MagneticSpace is None else self._lift(magnetic)
        field_b = None
        if MagneticFluxDensity:
            if self._field_inverse is None:
                self._field_inverse = self._mass.mat.Inverse(self.MagneticSpace.FreeDofs(), inverse="sparsecholesky")
            field_b = ng.GridFunction(self.MagneticSpace)
            weak = (_load(self.MagneticSpace, applied_h) + np.asarray(self._coupling.Apply(current))
                    - _apply(self._demag.mat, physical_m))
            field_b.vec.FV().NumPy()[:] = MU0 * (physical_m + _apply(self._field_inverse, weak))
        self._m, self._j, self._a, self._stored = magnetic, current, new_a, stored_m
        self._steps += 1

        return {
            "time_s": self._steps * h, "m": physical_m.copy(), "j": current.copy(), "M": field_m, "J": field_j, "B": field_b,
            "current": current_stats, "magnetic_relative_residual": original,
            "magnetic_iterations": iterations, "magnetic_solver": solver_stats,
            "schur_current_iterations": self._inner_iterations, "schur_current_actions": self._inner_actions,
            "magnetic_energy_j": stored_m, "inductive_energy_j": stored_j,
            "regional_material_energy_j": material_energy, "regional_joule_loss_w": joule_by_region,
            "joule_loss_w": joule, "source_power_w": power, "bdf_dissipation_w": bdf,
            "energy_balance_residual_w": balance, "energy_balance_mixed_norm": abs(balance) / limit,
        }

    def _advance_magnetic(self, rhs, applied_h, tolerance, maxit, jump, reuse):
        h = self.TimeStep
        rhs = rhs + MU0 * self._ct(self._m) / h
        free, _ = self._step_operator.Solve(rhs, tolerance=self._inner_tolerance)
        load = self._restrict(_load(self.MagneticSpace, applied_h))
        drive = load + self._c(free)
        previous = self._energy.previous_rhs
        # A large change can shift the active cones even if the old iterate
        # is already at the cap. Recenter before solving that step.
        if previous is not None and not jump:
            scale = max(np.linalg.norm(previous), np.linalg.norm(drive))
            jump = np.linalg.norm(drive - previous) > .25 * scale
        m, iterations, _ = self._energy.solve(
            self._body, drive, tolerance * .5, maxit, self._m, input_jump=jump,
            tangent_reuse=reuse)
        j, stats = self._step_operator.Solve(
            rhs - MU0 * self._ct(m) / h, tolerance=self._inner_tolerance * .1)
        _, material_force = self._energy.evaluate(m, self._energy.barrier)
        demag = self._bare_demag(m)
        induced = self._c(j)
        original = float(np.linalg.norm(material_force + demag - load - induced)
                         / max(np.linalg.norm(drive), np.finfo(float).tiny))
        if not original <= tolerance:
            raise RuntimeError(f"Transient magnetic original-row residual {original:.3e}")
        material, _ = self._energy.evaluate(m)
        stored = MU0 * (material + .5 * float(m @ demag))
        delta = m - self._m
        work = MU0 * float(load @ delta) / h
        bdf = (MU0 * float((material_force + demag) @ delta) - (stored - self._stored)) / h
        return m, j, stats, iterations, original, stored, work, bdf, self._material_energy()


def PrepareHDivTransientEddy(mesh, Materials, *, TimeStep, Backend,
                            InitialH=(0., 0., 0.), InitialA=(0., 0., 0.)):
    """Prepare BDF1 on an affine tetrahedral mesh under ngsolve.TaskManager.

    Each material label supplies relative permeability or a B-H table as
    magnetic, and conductivity in S/m. Relative permeability one excludes the
    label from the magnetic space. The initial state is the DC equilibrium at
    InitialH with zero current and applied vector potential InitialA.
    """
    return _HDivTransientEddy(mesh, Materials, TimeStep, Backend, InitialH, InitialA)


def SaveTransientArtifact(result: dict, path, *, metadata=None) -> None:
    """Write the numerical step receipt as JSON."""
    def encode(value):
        if isinstance(value, np.ndarray):
            return value.tolist()
        if isinstance(value, (np.floating, np.integer, np.bool_)):
            return value.item()
        if isinstance(value, dict):
            return {key: encode(item) for key, item in value.items() if key not in ("M", "J", "B")}
        if isinstance(value, (list, tuple)):
            return [encode(item) for item in value]
        return value

    record = {"schema": "cae-ai-lab.radia-vim.hdiv-transient-eddy.v2", "result": encode(result)}
    if metadata:
        record["metadata"] = encode(metadata)
    Path(path).write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")
