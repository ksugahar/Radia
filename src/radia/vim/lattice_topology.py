"""Experimental two-stage magnetostatic topology workflow."""
import hashlib
import json
from pathlib import Path
from time import perf_counter

import numpy as np


def _shape_digest(design):
    shape = {key: design[key] for key in ("occupancy", "origin_m", "pitch_m")}
    return hashlib.sha256(json.dumps(shape, sort_keys=True).encode("utf-8")).hexdigest()


def _lattice_mesh(occupancy, origin, pitch):
    from netgen import meshing
    from ngsolve import Mesh

    mesh = meshing.Mesh(dim=3)
    mesh.SetMaterial(1, "iron")
    skin = mesh.Add(meshing.FaceDescriptor(surfnr=1, domin=1, bc=1))
    mesh.SetBCName(0, "skin")
    corners = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0),
               (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
    faces = ((0, -1, (3, 0, 4, 7)), (0, 1, (1, 2, 6, 5)),
             (1, -1, (0, 1, 5, 4)), (1, 1, (2, 3, 7, 6)),
             (2, -1, (0, 3, 2, 1)), (2, 1, (4, 5, 6, 7)))
    cells = {tuple(cell) for cell in np.argwhere(occupancy)}
    vertices = {}
    for cell in sorted(cells):
        nodes = []
        for offset in corners:
            key = tuple(a + b for a, b in zip(cell, offset, strict=True))
            if key not in vertices:
                vertices[key] = mesh.Add(meshing.MeshPoint(meshing.Pnt(*(origin + pitch * np.asarray(key)))))
            nodes.append(vertices[key])
        mesh.Add(meshing.Element3D(1, nodes))
        for axis, step, face in faces:
            neighbor = list(cell)
            neighbor[axis] += step
            if tuple(neighbor) not in cells:
                mesh.Add(meshing.Element2D(skin, [nodes[i] for i in face]))
    return Mesh(mesh)


def _field_problem(mesh, probes, applied, bh_table, solve):
    import ngsolve as ng
    from ._field_batch import field_from_solution

    if any(mesh(*point).nr >= 0 for point in probes):
        raise ValueError("All probes must be exterior to the solved magnetic body")
    result = solve(mesh, H_ext=ng.CoefficientFunction(tuple(applied)), bh_table=bh_table)
    induced = (4e-7 * np.pi) * field_from_solution(result, probes, algorithm="direct")
    return induced, induced + (4e-7 * np.pi) * applied



class _LatticeTopologyProblem:
    """Fixed broken-HDiv state space with exact zero constraints for removed cells."""

    def __init__(self, occupied, origin, pitch, probes, applied, table, byte_limit):
        import ngsolve as ng

        from ..isochronous_topopt import FieldFunctionalLoad, UniformFieldLoad
        from ..topology_optimization import NGSolveDiscontinuousElementDegreeOfFreedomBlocks
        from ._lattice import _build_lattice_charge_gram
        from ._nonlinear import _EnergyMaterialQuadrature

        self.cells = np.flatnonzero(occupied)
        self.mesh = _lattice_mesh(occupied, origin, pitch)
        self.space = ng.HDiv(self.mesh, order=1, RT=False, discontinuous=True)
        self.cell_dofs = np.asarray(
            NGSolveDiscontinuousElementDegreeOfFreedomBlocks(self.space), dtype=np.int32,
        )
        _, self.gram, _ = _build_lattice_charge_gram(
            self.space, byte_limit, configured=True, internal_interfaces=True,
        )
        self.load = UniformFieldLoad(self.space, applied).vec.FV().NumPy().copy()
        self.projected_load = np.asarray(self.gram.apply_configured_mass_riesz(self.load))
        self.material = _EnergyMaterialQuadrature(self.space, table)
        self.table = table
        self.probe_loads = np.empty((len(probes), 3, self.space.ndof))
        for index, point in enumerate(probes):
            for axis in range(3):
                functional = FieldFunctionalLoad(self.space, [point], [1.0], axis=axis)
                self.probe_loads[index, axis] = functional.vec.FV().NumPy()

    def evaluate(self, occupied, target, previous_state=None, previous_adjoint=None, *, gradient=True):
        """Return the state, adjoint, probe fields, and active-cell density derivatives."""
        import ngsolve as ng

        from . import _solve

        active = occupied.flat[self.cells]
        inactive_dofs = self.cell_dofs[~active].ravel()
        self.gram.set_configured_constraints(inactive_dofs)

        def restricted(vector):
            if vector is None:
                return None
            result = vector.copy()
            result[inactive_dofs] = 0.0
            return result

        tol, maxiter = 1e-8, 4000
        forward_started = perf_counter()
        state, forward_iterations = _solve._solve_static_material(
            self.mesh, self.space, self.table, self.gram, self.space.ndof,
            restricted(self.projected_load), tol, maxiter, 100, tol,
            m0=restricted(previous_state), tangent_reuse=True,
            inner_preconditioner="mass-riesz",
        )
        self.timings = {
            "forward_s": perf_counter() - forward_started,
            "forward_iterations": forward_iterations,
            "forward_cg_iterations": _solve._LAST_NONLINEAR_SOLVE_STATS.get(
                "nonlinear_linear_inner_iters", 0,
            ),
        }
        induced = self.probe_loads @ state
        if not gradient:
            return induced, None, state, None, forward_iterations, 0
        # At an active saturation constraint the adjoint also needs the cone
        # multiplier and its linearized constraint; an unconstrained tangent
        # would report the wrong sensitivity there.
        max_ratio = _solve._LAST_NONLINEAR_SOLVE_STATS.get("nonlinear_constraint_max_ratio", 0.0)
        if max_ratio >= 1.0 - 32 * np.finfo(float).eps:
            raise RuntimeError("Lattice topology adjoint requires an interior material state")
        adjoint_started = perf_counter()
        adjoint_load = restricted(2.0 * np.einsum(
            "pi,pid->d", induced - target, self.probe_loads,
        ))

        self.material.update(state)
        trial, test = self.space.TnT()
        tangent = ng.BilinearForm(self.space)
        tangent += self.material.bilinear_integrator(
            ng.InnerProduct(self.material.tangent * trial, test),
        )
        tangent.Assemble()
        solved = _solve._h_solve_mass_riesz(
            self.gram, tangent.mat, self.space.ndof, 1.0, adjoint_load, tol, maxiter,
            x0=restricted(previous_adjoint),
        )
        adjoint = np.asarray(solved["m"], dtype=float)
        response = self.gram.apply_configured_linear_material_operator(
            1.0, adjoint, respect_constraints=True,
        )
        field = ng.GridFunction(self.space)
        field.vec.FV().NumPy()[:] = adjoint
        residual = np.linalg.norm(response - adjoint_load)
        if not np.isfinite(residual) or residual > 1e-6 * np.linalg.norm(adjoint_load):
            raise RuntimeError("Lattice topology adjoint failed its true residual bound")

        self.timings.update(
            adjoint_s=perf_counter() - adjoint_started,
            adjoint_iterations=int(solved["iters"]),
        )
        sensitivity_started = perf_counter()
        # The material energy at density rho is rho * W(M / rho). At rho=1
        # the mixed residual derivative is -W''(M) M on that cell.
        gradient = np.asarray(ng.Integrate(
            ng.InnerProduct(field, self.material.tangent * self.material.m_field)
            * self.material.measure, self.mesh, element_wise=True,
        ))
        self.timings["sensitivity_s"] = perf_counter() - sensitivity_started
        return induced, gradient[active], state, adjoint, forward_iterations, int(solved["iters"])


def _remove_lattice_cell(occupied, gradient):
    from ..topology_optimization import SolveLinearProgramUpdate

    active = np.flatnonzero(occupied)
    ones = np.ones(len(active))
    goal = len(active) - 1
    # HiGHS uses an absolute objective tolerance; normalization preserves the minimizer.
    scale = max(float(np.max(np.abs(gradient))), np.finfo(float).tiny)
    update = SolveLinearProgramUpdate(ones, gradient / scale, ones, goal,
                                      move_limit=1, A_ub=-ones, b_ub=[-goal])
    removed, = np.flatnonzero(update.density < 0.5)
    index = int(active[removed])
    occupied.flat[index] = False
    return index


def OptimizeLatticeShape(Occupancy, *, Origin, Pitch, TargetCells, Probes,
                         AppliedField, BHTable, TargetInducedField, Backend, ByteLimit):
    """Remove cells using the adjoint derivative of squared probe misfit.

    A broken HDiv space on the initial lattice carries active-cell states.
    Removed cells have zero coefficients. Each LP update uses the material
    density derivative at the current state and tangent. All fields use SI
    units and probes must be exterior. The caller owns the NGSolve TaskManager.
    """

    if Backend != "cpu":
        raise ValueError("OptimizeLatticeShape requires explicit Backend='cpu'")
    raw = np.asarray(Occupancy)
    origin, applied = (np.asarray(value, dtype=float) for value in (Origin, AppliedField))
    probes, target = (np.asarray(value, dtype=float) for value in (Probes, TargetInducedField))
    if raw.ndim != 3 or not np.all((raw == 0) | (raw == 1)):
        raise ValueError("Occupancy must be a binary three-dimensional array")
    if (origin.shape != (3,) or applied.shape != (3,) or probes.ndim != 2
            or probes.shape[1] != 3 or not len(probes) or target.shape != probes.shape
            or not all(np.isfinite(array).all() for array in (origin, applied, probes, target))
            or not np.isfinite(Pitch) or Pitch <= 0):
        raise ValueError("Invalid lattice pitch, origin, field, probes or target")
    occupied = raw.astype(bool)
    count = int(occupied.sum())
    if isinstance(TargetCells, bool) or not isinstance(TargetCells, (int, np.integer)) or not 1 <= TargetCells <= count:
        raise ValueError("TargetCells must be an integer between one and the initial cell count")

    problem = _LatticeTopologyProblem(occupied, origin, Pitch, probes, applied, BHTable, ByteLimit)
    history = []
    state = adjoint = None
    while True:
        induced, gradient, state, adjoint, _, _ = problem.evaluate(
            occupied, target, state, adjoint, gradient=count > TargetCells,
        )
        history.append({
            "cells": count,
            "squared_probe_misfit_t2": float(np.linalg.norm(induced - target) ** 2),
        })
        if count == TargetCells:
            break
        _remove_lattice_cell(occupied, gradient)
        count -= 1
    total = induced + (4e-7 * np.pi) * applied
    design = dict(occupancy=occupied.astype(int).tolist(), origin_m=origin.tolist(),
                  pitch_m=float(Pitch), probes_m=probes.tolist(), applied_field_a_m=applied.tolist(),
                  bh_table=np.asarray(BHTable, dtype=float).tolist(),
                  induced_field_t=induced.tolist(), total_field_t=total.tolist(), history=history)
    return dict(design, shape_sha256=_shape_digest(design))


def VerifyLatticeShape(Design, BodyFittedVol, *, LabelContract, ShapeSHA256):
    """Solve the independently meshed body selected by the supplied shape identity.

    The mesh producer supplies the identity from the shape handoff.
    The caller owns the NGSolve TaskManager. Probe differences are informational.
    """
    from radia import Solve
    from radia.vol_check import LoadCheckedMesh

    if ShapeSHA256 != Design.get("shape_sha256") or ShapeSHA256 != _shape_digest(Design):
        raise ValueError("Body-fitted mesh provenance must identify the exported lattice shape")
    if not LabelContract:
        raise ValueError("A body-fitted label contract is required")
    vol = Path(BodyFittedVol)
    digest = hashlib.sha256(vol.read_bytes()).hexdigest()
    mesh, report = LoadCheckedMesh(vol, contract=LabelContract, strict_labels=True)
    if not report["passed"]:
        raise ValueError(f"Body-fitted mesh failed check-vol: {report.get('warnings', [])}")
    if len(set(mesh.GetMaterials())) != 1:
        raise ValueError("The body-fitted route requires one magnetic material")
    if hashlib.sha256(vol.read_bytes()).hexdigest() != digest:
        raise RuntimeError("Body-fitted mesh changed during check-vol")
    induced, total = _field_problem(
        mesh, np.asarray(Design["probes_m"]), np.asarray(Design["applied_field_a_m"]),
        np.asarray(Design["bh_table"]), Solve,
    )
    return dict(shape_sha256=ShapeSHA256, mesh_sha256=digest, body_fitted_induced_t=induced.tolist(),
                body_fitted_total_t=total.tolist(),
                induced_vector_difference_t=np.linalg.norm(induced - Design["induced_field_t"], axis=1).tolist(),
                total_vector_difference_t=np.linalg.norm(total - Design["total_field_t"], axis=1).tolist())
