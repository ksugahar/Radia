"""Experimental planar transient magnetization and eddy-current coupling."""

import ngsolve as ng
import numpy as np
from scipy.linalg import cho_factor, cho_solve, null_space
from scipy.sparse.linalg import LinearOperator, cg

from radia import MU0
from ._planar_energy import _PlanarEnergy
from ._vim import _change_of_basis_ref, _ngsolve_affine
from ._vim2d import _PlanarDemagBody


class _CurrentTriangle:
    def __init__(self, mesh, element, space, rule, order):
        self.dofs = np.array(space.GetDofNrs(element))
        fe = space.GetFE(element)
        origin, matrix = _ngsolve_affine(mesh.GetTrafo(element), ng.TRIG, 2)
        self.origin = origin[:2]
        self.matrix = matrix[:2, :]
        self.inverse = np.linalg.inv(self.matrix)
        self.jacobian = abs(np.linalg.det(self.matrix))
        self.points = self.origin + np.asarray(rule.points) @ self.matrix.T
        self.weights = np.asarray(rule.weights) * self.jacobian
        monomials = [(i, j) for i in range(order + 1) for j in range(order + 1 - i)]
        self.degrees = np.asarray(monomials)
        self.transform = _change_of_basis_ref(fe, monomials, np.asarray(rule.points),
                                              np.asarray(rule.weights), dim=2)
        self.shapes = self.shape(rule.points)
        self.vertices = self.origin + np.array([[0., 0.], [1., 0.], [0., 1.]]) @ self.matrix.T
        self.diameter = np.max(np.linalg.norm(self.vertices - np.roll(self.vertices, 1, axis=0), axis=1))

    def shape(self, ref):
        coordinates = np.asarray(ref)
        monomials = np.prod(coordinates[:, None, :] ** self.degrees[None, :, :], axis=2)
        return monomials @ self.transform

    def kernels(self, target, duffy):
        difference = target - self.points
        if np.min(np.linalg.norm(difference, axis=1)) > 2 * self.diameter:
            return _integrate_kernel(difference, self.weights, self.shapes)

        # Fan around the target if it lies in the source triangle, or around
        # the nearest boundary point for near-disjoint element interactions.
        ref = self.inverse @ (target - self.origin)
        if np.min(ref) >= 0. and ref.sum() <= 1.:
            anchor = target
        else:
            edges = np.roll(self.vertices, -1, axis=0) - self.vertices
            t = np.einsum("ij,ij->i", target - self.vertices, edges) / np.sum(edges**2, axis=1)
            closest = self.vertices + np.clip(t, 0., 1.)[:, None] * edges
            anchor = closest[np.argmin(np.sum((closest - target)**2, axis=1))]
        r, t, w = duffy
        value = np.zeros((3, len(self.dofs)))
        for left, right in zip(self.vertices - anchor, np.roll(self.vertices, -1, axis=0) - anchor):
            area = abs(left[0] * right[1] - left[1] * right[0])
            if area <= 16 * np.finfo(float).eps * self.jacobian:
                continue
            vectors = r[:, None] * ((1. - t[:, None]) * left + t[:, None] * right)
            refs = (vectors + (anchor - self.origin)) @ self.inverse.T
            value += _integrate_kernel(target - anchor - vectors, area * w, self.shape(refs))
        return value


def _integrate_kernel(displacement, weights, shapes):
    distance2 = np.sum(displacement**2, axis=1)
    if np.any(distance2 == 0):
        raise RuntimeError("Transient current quadrature hit the log-kernel singularity")
    # A_z / mu0 and the two components of curl(A_z e_z) / mu0.
    kernels = np.vstack((-0.5 * np.log(distance2),
                         -displacement[:, 1] / distance2, displacement[:, 0] / distance2))
    return (kernels * (weights / (2 * np.pi))) @ shapes


def _duffy_rule(order):
    points, weights = np.polynomial.legendre.leggauss(order)
    points = (points + 1.) * 0.5
    weights *= 0.5
    u, t = np.meshgrid(points, points, indexing="ij")
    # Cubic radial map resolves the weak logarithmic endpoint.
    return u.ravel()**3, t.ravel(), (3 * u**5 * np.outer(weights, weights)).ravel()


class _TransientDemagBody(_PlanarDemagBody):
    def apply_demag(self, m):
        return super().apply_demag(m) + self.schur @ m

    def _solve_mass_system(self, mass, inv_chi, rhs, x0=None):
        if mass is not None:
            self._newton_mass = mass
            self._newton_factor = mass.Inverse(self.fes.FreeDofs(), inverse="sparsecholesky")
        mass = self._newton_mass
        inverse = self._newton_factor
        vector = mass.CreateRowVector()
        image = mass.CreateColVector()

        def tangent(state):
            vector.FV().NumPy()[:] = state
            mass.Mult(vector, image)
            return self.apply_demag(state) + image.FV().NumPy()

        def precondition(state):
            vector.FV().NumPy()[:] = state
            image.data = inverse * vector
            return image.FV().NumPy().copy()

        shape = (self.ndof, self.ndof)
        result, status = cg(LinearOperator(shape, matvec=tangent, dtype=float), rhs,
                            M=LinearOperator(shape, matvec=precondition, dtype=float),
                            rtol=self.cg_tol, maxiter=self.cg_maxit)
        if status != 0:
            raise RuntimeError(f"Planar transient tangent CG failed with status {status}")
        return result


class _PlanarTransientEddy:
    """Fixed-geometry BDF1 solve with exact dense current elimination."""

    def __init__(self, mesh, table, conductivity, step, order, current_order):
        if (mesh.dim != 2 or mesh.GetCurveOrder() != 1
                or any(len(element.vertices) != 3 for element in mesh.Elements(ng.VOL))):
            raise ValueError("Planar transient eddy current requires an affine triangular mesh")
        if not (np.isfinite(step) and step > 0 and int(current_order) == current_order and current_order >= 0):
            raise ValueError("Planar transient eddy current needs a positive step and a nonnegative current order")
        if not (np.isfinite(conductivity) and conductivity > 0):
            raise ValueError("Planar transient eddy current requires finite positive conductivity")
        self.body = body = _TransientDemagBody(mesh, order=order)
        self.energy = energy = _PlanarEnergy(body.fes, table, quadrature_order=2 * int(current_order) + 2)
        self.step = float(step)
        self.current_space = space = ng.L2(mesh, order=int(current_order))
        cells = list(mesh.Elements(ng.VOL))
        # Union conducting cells that share an edge. Each electrical component
        # has exactly one globally constant current constraint.
        parent = list(range(len(cells)))
        edges = {}

        def find(cell):
            while parent[cell] != cell:
                parent[cell] = parent[parent[cell]]
                cell = parent[cell]
            return cell

        for cell in cells:
            for edge in cell.edges:
                if edge.nr in edges:
                    parent[find(cell.nr)] = find(edges[edge.nr])
                else:
                    edges[edge.nr] = cell.nr
        component_ids = {find(cell.nr) for cell in cells}
        components = {component: i for i, component in enumerate(sorted(component_ids))}
        constraints = np.zeros((len(components), space.ndof))
        resistance = np.zeros((space.ndof, space.ndof))
        test = space.TestFunction()
        induction = np.zeros_like(resistance)
        current_field = ng.GridFunction(energy.samples.space)
        load = ng.LinearForm(body.fes)
        load += current_field * body.fes.TestFunction() * energy.measure
        coupling = np.zeros((body.ndof, space.ndof))
        rule = energy.rule.GetIntegrationRules()[ng.ET.TRIG]
        source_rule = ng.IntegrationRule(ng.ET.TRIG, max(8, 2 * current_order + 4))
        triangles = [_CurrentTriangle(mesh, cell, space, rule, current_order) for cell in cells]
        sources = [_CurrentTriangle(mesh, cell, space, source_rule, current_order) for cell in cells]
        duffy = _duffy_rule(max(12, current_order + 5))
        for cell, target in zip(cells, triangles):
            rows = target.dofs
            weak = target.shapes.T * target.weights
            resistance[np.ix_(rows, rows)] = weak @ target.shapes / conductivity
            constraints[components[find(cell.nr)], rows] = weak.sum(axis=1)
        for source in sources:
            samples = np.zeros((2, energy.rule.ndof, len(source.dofs)))
            for cell, target in zip(cells, triangles):
                values = np.array([source.kernels(point, duffy) for point in target.points])
                weak = target.shapes.T * target.weights
                induction[np.ix_(target.dofs, source.dofs)] = MU0 * weak @ values[:, 0]
                samples[:, np.asarray(energy.rule.GetDofNrs(cell)), :] = values[:, 1:].transpose(1, 0, 2)
            for index, col in enumerate(source.dofs):
                current_field.vec.FV().NumPy()[:] = samples[:, :, index].ravel()
                load.Assemble()
                coupling[:, col] = load.vec.FV().NumPy()
        self.null_basis = null_space(constraints)
        if not self.null_basis.shape[1]:
            raise ValueError("Current space has no independent zero-net-current modes")
        self.constraints = constraints
        self.resistance = self.null_basis.T @ resistance @ self.null_basis
        sym_induction = 0.5 * (induction + induction.T)
        self.induction = self.null_basis.T @ sym_induction @ self.null_basis
        self.coupling = coupling @ self.null_basis
        self.matrix = self.resistance + self.induction / self.step
        self.factor = cho_factor(self.matrix)
        eliminated = cho_solve(self.factor, self.coupling.T)
        schur = (MU0 / self.step) * self.coupling @ eliminated
        body.schur = 0.5 * (schur + schur.T)
        self._current_test = test
        self._previous_current = np.zeros(self.null_basis.shape[1])
        self._previous_m = np.zeros(body.ndof)
        self._previous_load = np.zeros(self.null_basis.shape[1])
        self._previous_dual = None

    def Advance(self, AppliedH, AppliedAz, *, Tolerance=1e-6, MaxIterations=1000, InputJump=False):
        """Advance from the last accepted state and return magnetization and J_z."""
        load = ng.LinearForm(self.current_space)
        load += AppliedAz * self._current_test * self.energy.measure
        load.Assemble()
        applied = self.null_basis.T @ load.vec.FV().NumPy()
        current_rhs = (self.induction @ self._previous_current
                       + MU0 * self.coupling.T @ self._previous_m
                       - (applied - self._previous_load)) / self.step
        free_current = cho_solve(self.factor, current_rhs)
        magnetic_load = self.body.Mm @ self.body.project(AppliedH)
        rhs = magnetic_load + self.coupling @ free_current
        starts_from_rest = not (np.any(self._previous_m) or np.any(self._previous_current))
        m, iters, residual = self.energy.solve(
            self.body, rhs, Tolerance, MaxIterations, self._previous_m,
            dual_state=self._previous_dual, input_jump=InputJump or starts_from_rest)
        coupled_rhs = current_rhs - (MU0 / self.step) * (self.coupling.T @ m)
        j = cho_solve(self.factor, coupled_rhs)
        error = np.linalg.norm(self.matrix @ j - coupled_rhs)
        if error > 1e-6 * np.linalg.norm(coupled_rhs):
            self.energy.tangent_is_cached = False
            raise RuntimeError("Planar eddy current lost its true linear residual")
        _, material = self.energy.evaluate(m)
        demag = _PlanarDemagBody.apply_demag(self.body, m)
        magnetic_error = np.linalg.norm(demag + material - magnetic_load - self.coupling @ j)
        if magnetic_error > Tolerance * np.linalg.norm(rhs):
            self.energy.tangent_is_cached = False
            raise RuntimeError("Planar transient magnetization lost its coupled residual")
        coefficients = self.null_basis @ j
        result = ng.GridFunction(self.current_space)
        result.vec.FV().NumPy()[:] = coefficients
        self._previous_current = j
        self._previous_m = m.copy()
        self._previous_load = applied.copy()
        self._previous_dual = self.energy.shift.copy(), self.energy.penalty_scale
        return {"m": m, "M": self.body.M_elem(m), "Jz": result, "net_current": self.constraints @ coefficients,
                "iterations": iters, "residual": residual,
                "joule_power_per_length": float(j @ self.resistance @ j)}


def PreparePlanarTransientEddy(mesh, bh_table, *, Conductivity, TimeStep, Order=1, CurrentOrder=1):
    """Prepare the experimental fixed-step transverse-field transient solver."""
    return _PlanarTransientEddy(mesh, bh_table, Conductivity, TimeStep, Order, CurrentOrder)
