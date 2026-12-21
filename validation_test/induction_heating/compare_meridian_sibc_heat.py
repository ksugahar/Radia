"""Compare the meridian route on the public 25 mm copper SIBC cylinder.

Compare a 3D constant-impedance surface source with the finite-depth
axisymmetric volume source under the same prescribed ring current.
"""

import argparse
import json
from pathlib import Path
import time
from types import SimpleNamespace

import netgen.geom2d as geo2d
from netgen.occ import Cylinder, OCCGeometry, Pnt, Z
import ngsolve as ng
import numpy as np
from scipy.constants import mu_0

from radia import ih_thermal
from radia.bem_sibc_solver import (
    ScalarBIESIBCSolver, _project_sibc_surface_heat,
    ComputePhiIncidentSurfacePoisson,
)
from radia.bem_loop_extension import VectorPotentialFromFilaments, SolveLoopExtended
from radia.biot_savart import EvaluateSegmentMagneticFieldBatch
from radia.em_material import CurieScaledBH, EMMaterial
from radia.ih_axisym_esim import SolvePEECAxisymmetricESIMHeat
from radia.panels.calc_heat import SolveHeat
from radia.panels.calc_inductance import _save_weak_heat_fields
from radia.vol_check import LoadCheckedMesh


def compare(work, maxh, current=1.0, bore=0.0):
    if bore:
        raise ValueError("ESIM-T requires a solid round bar. Use axisymmetric FEM-BEM for bored bars.")
    timing = {}
    clock = time.perf_counter()
    radius, half_height, frequency, sigma = 0.025, 0.0125, 1000, 5.8e7
    omega = 2 * np.pi * frequency
    impedance = (1 + 1j) * np.sqrt(omega * mu_0 / (2 * sigma))
    body = Cylinder(Pnt(0, 0, -half_height), Z, radius, 2 * half_height)
    if bore:
        body -= Cylinder(Pnt(0, 0, -2*half_height), Z, bore, 4*half_height)
    body.mat("workpiece")
    body.faces.name = "surface"
    source = str(work / "copper.vol")
    OCCGeometry(body).GenerateMesh(maxh=maxh).Save(source)
    contract = {"schema": "radia.vol-label-contract.v1",
                "required": {"materials": ["workpiece"],
                             "boundaries": ["surface"]}}
    mesh, audit = LoadCheckedMesh(source, contract=contract, strict_labels=True)
    if not audit["passed"]:
        raise RuntimeError(audit["warnings"])
    geo = geo2d.SplineGeometry()
    geo.AddRectangle((bore, -half_height), (radius, half_height),
                     bcs=["surface", "surface", "surface", "surface" if bore else "axis"])
    geo.SetMaterial(1, "workpiece")
    target = str(work / "copper_rz.vol")
    geo.GenerateMesh(maxh=maxh).Save(target)
    timing["mesh_generation_and_source_check_s"] = time.perf_counter() - clock

    from radia.panels.surface_mesh_extract import _extract_surface_mesh_filtered

    clock = time.perf_counter()
    interface, new_to_old = _extract_surface_mesh_filtered(
        mesh, keep_label="workpiece", return_vertex_map=True)
    vertex_map = np.asarray([new_to_old[i] for i in range(interface.nv)])
    timing["surface_extraction_s"] = time.perf_counter() - clock
    clock = time.perf_counter()
    points = ih_thermal.MeshVertices(interface)
    triangles = np.asarray([[v.nr for v in el.vertices]
                            for el in interface.Elements(ng.BND)])
    # The public linear closure compares with a 0.5 mm disk coil cubature.
    angle = np.linspace(0, 2*np.pi, 721)
    offsets = [(0., 0., .25)] + [
        (.0005*np.sqrt(2/3)*np.cos(t), .0005*np.sqrt(2/3)*np.sin(t), .125)
        for t in np.arange(6)*np.pi/3
    ]
    h_inc = np.zeros_like(points)
    paths, currents = [], []
    for dr, dz, weight in offsets:
        loop = np.column_stack([(.03+dr)*np.cos(angle), (.03+dr)*np.sin(angle),
                                np.full_like(angle, dz)])
        paths.append(np.stack([loop[:-1], loop[1:]], axis=1))
        currents.append(current * weight)
        h_inc += currents[-1] * EvaluateSegmentMagneticFieldBatch(paths[-1], points)
    psi, gradient_residual = ComputePhiIncidentSurfacePoisson(
        points, triangles, h_inc, max_grad_residual=.2)
    timing["coil_and_incident_projection_s"] = time.perf_counter() - clock
    clock = time.perf_counter()
    bem = ScalarBIESIBCSolver(
        interface, order=1, assemble_dense=True, use_intree_bem=True,
        intree_geom_order=1, intree_singular_n_q=6, intree_regular_quad_degree=7)
    timing["bem_3d_setup_s"] = time.perf_counter() - clock
    clock = time.perf_counter()
    linkage = None
    if bore:
        a_inc = lambda points: VectorPotentialFromFilaments(points, paths, currents)
        anchor = [(bore + radius)/2, 0.]
        solved = SolveLoopExtended(bem, psi, impedance, omega, a_inc,
                                     section_anchor=anchor)
        heat, power = _project_sibc_surface_heat(
            bem.fes, solved["phi_u"], impedance, element_heat=solved["q_tri"])
        a = a_inc(points)
        linkage = 2*np.pi*(points[:, 0]*a[:, 1] - points[:, 1]*a[:, 0]), anchor
    else:
        solved = bem.Solve(psi.astype(complex), impedance, omega)
        heat, power = _project_sibc_surface_heat(bem.fes, solved["phi_vec"], impedance)
    timing["bem_3d_solve_and_projection_s"] = time.perf_counter() - clock
    clock = time.perf_counter()
    q_values = heat.vec.FV().NumPy()
    args = SimpleNamespace(vol=source, msh_output="", frequency=frequency,
                           current=current, impedance_model="sibc")
    q_path, _, _, paths = _save_weak_heat_fields(
        args, mesh, interface, new_to_old, q_values,
        np.sqrt(np.maximum(2*q_values/impedance.real, 0)), power,
        panel_impedance=False, incident_potential=psi, incident_linkage=linkage)
    timing["em_artifact_export_s"] = time.perf_counter() - clock

    material = CurieScaledBH(EMMaterial("copper", sigma, 1.), [[20, sigma]], [[1000, 1.]])

    common = dict(material="copper", heat_flux_boundaries="surface", h_conv=0,
                  fes_order=2, dt=0.5, t_end=5, _write_solution=False)
    clock = time.perf_counter()
    heat3 = SolveHeat(source, qsurf_sol=q_path, em_vol=source,
                       probe_point=(.020, 0., .008), **common)
    timing["heat_3d_s"] = time.perf_counter() - clock
    if "error" in heat3:
        raise RuntimeError(heat3["error"])
    clock = time.perf_counter()
    heat2 = SolvePEECAxisymmetricESIMHeat(
        target, workpiece_contract=contract, source_vol=source,
        source_contract=contract, incident_real_sol=paths["real"],
        incident_imag_sol=paths["imag"], material=material,
        incident_flux_real_sol=paths.get("flux_real"),
        incident_flux_imag_sol=paths.get("flux_imag"),
        esim_tolerance=1e-6, power_tolerance=1e-6, max_esim_iterations=30,
        probe_point=(.020, .008), **common)
    timing["combined_meridian_s"] = time.perf_counter() - clock
    audit2 = heat2["qsurf_projection"]["meridian_esim"]
    timing.update(meridian_setup_s=audit2["setup_seconds"],
                  meridian_em_updates_s=audit2["update_seconds"])
    return {"mesh_size_m": maxh, "current_A_peak": current, "bore_radius_m": bore,
            "incident_gradient_relative_residual": gradient_residual,
            "power_3d_W": float(power), "power_meridian_W": heat2["q_volume_int_W"],
            "relative_power_difference": heat2["q_volume_int_W"] / power - 1,
            "probe_rz_m": [.020, .008], "time_s": heat2["t_history_s"],
            "probe_3d_C": heat3["T_probe_history_C"],
            "probe_meridian_C": heat2["T_probe_history_C"], "wall_time_s": timing}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--maxh", type=float, default=.003)
    parser.add_argument("--current", type=float, default=1.)
    parser.add_argument("--bore", type=float, default=0.)
    args = parser.parse_args()
    args.work.mkdir(exist_ok=True)
    ng.SetNumThreads(1)
    with ng.TaskManager():
        result = compare(args.work, args.maxh, args.current, args.bore)
    (args.work / "comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
