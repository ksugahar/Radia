"""Experimental two-stage magnetostatic topology workflow."""
import hashlib
import json
from pathlib import Path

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


def OptimizeLatticeShape(Occupancy, *, Origin, Pitch, TargetCells, Probes,
                         AppliedField, BHTable, TargetInducedField, Backend, ByteLimit):
    """Remove one occupied cell at a time using native nonlinear lattice solves.

    One-sided cell differences of the squared probe misfit feed the existing
    bounded material-distribution LP. Occupancy is in indexed Cartesian
    coordinates. All fields use SI units and probes must be exterior.
    The caller owns the NGSolve TaskManager.
    """
    from ..topology_optimization import SolveLinearProgramUpdate
    from . import LatticeSolve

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

    def evaluate(mask):
        mesh = _lattice_mesh(mask, origin, Pitch)
        return _field_problem(mesh, probes, applied, BHTable, lambda mesh, **kwargs: LatticeSolve(
            mesh, Backend=Backend, ByteLimit=ByteLimit, **kwargs))

    induced, total = evaluate(occupied)
    objective = lambda field: float(np.linalg.norm(field - target) ** 2)
    history = [{"cells": count, "squared_probe_misfit_t2": objective(induced)}]
    while count > TargetCells:
        active = np.flatnonzero(occupied)
        trials = []
        for index in active:
            candidate = occupied.copy()
            candidate.flat[index] = False
            trials.append(evaluate(candidate))
        scores = np.array([objective(field) for field, _ in trials])
        ones = np.ones(count)
        update = SolveLinearProgramUpdate(ones, objective(induced) - scores, ones, count - 1,
                                          move_limit=1, A_ub=-ones, b_ub=[1 - count])
        removed, = np.flatnonzero(update.density < 0.5)
        occupied.flat[active[removed]] = False
        induced, total = trials[removed]
        count -= 1
        history.append({"cells": count, "squared_probe_misfit_t2": objective(induced)})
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
