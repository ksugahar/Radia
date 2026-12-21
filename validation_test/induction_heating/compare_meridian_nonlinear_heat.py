"""Compare 3D panel ESIM and meridian ESIM on the public Curie-cylinder geometry.

Both routes use the documented illustrative temperature table, a nonlinear
magnetic cell law shaped by the bundled CEFC example B-H curve, and the
same prescribed coil current. Report-only diagnostic, not an acceptance gate.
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
from scipy.interpolate import RegularGridInterpolator

from coupled_curie_cylinder import (
    COIL_H, COIL_R0, COIL_R1, CP, H_WP, K, R_WP, RHO, T0, em_material,
)
from radia import ih_thermal
from radia.bem_sibc_solver import (ScalarBIESIBCSolver, _project_sibc_surface_heat,
                                   ComputePhiIncidentSurfacePoisson)
from radia.biot_savart import EvaluateSegmentMagneticFieldBatch
from radia.em_material import CurieScaledBH, EMMaterial
from radia.esim_cell_problem import ESIMCellProblemSolver, RequireESIMConverged
from radia.esim_panel_evaluator import SolvePanelESIM
from radia.ih_axisym_esim import SolvePEECAxisymmetricESIMHeat
from radia.ih_heat_transient import HeatBoundaryTerms, NonlinearHeatStepper
from radia.ih_thermal_material import ThermalMaterial
from radia.panels.calc_inductance import _save_weak_heat_fields
from radia.panels.surface_mesh_extract import _extract_surface_mesh_filtered
from radia.surface_impedance import PanelTangentialFieldRootMeanSquare
from radia.vol_check import LoadCheckedMesh


class DirectCells:
    def __init__(self, cells):
        self.cells = cells

    def evaluate(self, field):
        return np.array([
            RequireESIMConverged(cell.Solve(max(float(h), 1e-12)),
                                   "3D comparison cell")["Z"]
            for cell, h in zip(self.cells, field)])

    certify = evaluate

    def diagnostics(self):
        return {"mode": "direct"}


def compare(work, *, maxh, current, frequency, dt, steps):
    started = time.perf_counter()
    solid = Cylinder(Pnt(0, 0, -H_WP/2), Z, R_WP, H_WP)
    solid.mat("workpiece")
    solid.faces.name = "surface"
    source = str(work / "steel.vol")
    OCCGeometry(solid).GenerateMesh(maxh=maxh).Save(source)
    contract = {"schema": "radia.vol-label-contract.v1",
                "required": {"materials": ["workpiece"], "boundaries": ["surface"]}}
    mesh, check = LoadCheckedMesh(source, contract=contract, strict_labels=True)
    if not check["passed"]:
        raise RuntimeError(check["warnings"])
    geo = geo2d.SplineGeometry()
    geo.AddRectangle((0, -H_WP/2), (R_WP, H_WP/2),
                     bcs=["surface", "surface", "surface", "axis"])
    geo.SetMaterial(1, "workpiece")
    target = str(work / "steel_rz.vol")
    geo.GenerateMesh(maxh=maxh/2).Save(target)
    surface, mapping = _extract_surface_mesh_filtered(
        mesh, keep_label="workpiece", return_vertex_map=True)
    vertex_map = np.array([mapping[i] for i in range(surface.nv)])
    points = ih_thermal.MeshVertices(surface)
    tris = np.array([[v.nr for v in el.vertices] for el in surface.Elements(ng.BND)])
    centres = points[tris].mean(axis=1)
    stamped = time.perf_counter()
    timing = {"mesh_and_surface_s": stamped - started}
    gauss, weights = np.polynomial.legendre.leggauss(3)
    azimuth = np.linspace(0, 2*np.pi, 257)
    incident_field = np.zeros_like(points)
    for a, wa in zip(gauss, weights):
        r = (COIL_R0 + COIL_R1 + a*(COIL_R1 - COIL_R0))/2
        for b, wb in zip(gauss, weights):
            z = b*COIL_H/2
            loop = np.column_stack([r*np.cos(azimuth), r*np.sin(azimuth),
                                    np.full_like(azimuth, z)])
            incident_field += (current*wa*wb/4
                               * EvaluateSegmentMagneticFieldBatch(np.stack([loop[:-1], loop[1:]], axis=1),
                                                  points))
    incident, gradient_error = ComputePhiIncidentSurfacePoisson(
        points, tris, incident_field, max_grad_residual=.2)
    timing["shared_coil_s"] = time.perf_counter() - stamped
    stamped = time.perf_counter()
    bem = ScalarBIESIBCSolver(
        surface, order=1, assemble_dense=True, use_intree_bem=True,
        intree_geom_order=1, intree_singular_n_q=6, intree_regular_quad_degree=7)
    timing["bem_3d_setup_s"] = time.perf_counter() - stamped

    samples = Path(__file__).resolve().parents[2] / "src/radia/panels/samples"
    room_bh = np.loadtxt(samples / "em_sample_bh.txt")
    excess = room_bh[:, 1] - mu_0*room_bh[:, 0]
    initial_excess_slope = excess[1]/room_bh[1, 0]
    material = em_material()

    def direct_cell(temperature, freq):
        sigma, relative_mu = material.evaluate(np.array([temperature]))
        bh = room_bh.copy()
        bh[:, 1] = (mu_0*bh[:, 0]
                    + excess*(relative_mu[0]-1)*mu_0/initial_excess_slope)
        return ESIMCellProblemSolver(sigma=float(sigma[0]), frequency=freq, bh_curve=bh)

    # Use the same bounded constitutive table on both discretizations.
    # Direct cells at off-grid points quantify interpolation separately.
    stamped = time.perf_counter()
    t_knots = np.array([0., 20., 80., 200., 400., 700.])
    conductivity, relative_mu = material.evaluate(t_knots)
    factor = (relative_mu - 1) * mu_0 / initial_excess_slope
    scale = max(float(np.max(factor)), 1.)
    reference_bh = np.column_stack((room_bh[:, 0],
                                   mu_0 * room_bh[:, 0] + scale * excess))
    depth_material = CurieScaledBH(
        EMMaterial("synthetic", float(conductivity[0]), 1., reference_bh),
        np.column_stack((t_knots, conductivity)), np.column_stack((t_knots, factor / scale)))
    h_knots = np.array([1e-2, 1., 10., 50., 150., 500., 1500., 5000.,
                        15000., 50000., 150000., 500000., 1e6])
    table = np.array([
        DirectCells([direct_cell(t, frequency)]*len(h_knots)).evaluate(h_knots)
        for t in t_knots
    ])
    lookup = RegularGridInterpolator((t_knots, np.log(h_knots)), table)
    table_checks = []
    for temperature, field in ((40., 9000.), (125., 30000.), (250., 80000.)):
        exact = DirectCells([direct_cell(temperature, frequency)]).evaluate([field])[0]
        fitted = lookup((temperature, np.log(field))).item()
        table_checks.append({"T_C": temperature, "H_A_per_m": field,
                             "relative_error": float(abs(fitted/exact - 1))})
    timing["common_esim_table_s"] = time.perf_counter() - stamped
    print(f"Shared ESIM table ready in {timing['common_esim_table_s']:.1f} s", flush=True)

    class TableCell:
        def __init__(self, temperature):
            self.temperature = temperature

        def Solve(self, field):
            z = lookup((self.temperature, np.log(max(field, h_knots[0])))).item()
            return {"converged": True, "Z": z}

    def make_cell(temperature, freq):
        if freq != frequency:
            raise ValueError("ESIM table frequency mismatch")
        return TableCell(temperature)

    tfield = ng.GridFunction(ng.H1(mesh, order=2))
    tfield.Set(T0)
    qfield = ng.GridFunction(ng.H1(mesh, order=1))
    state = {"impedance": None}
    omega = 2*np.pi*frequency
    esim_tolerance = .005
    power_tolerance = .005
    max_iterations = 30

    def refresh(temperature):
        temperatures = temperature(mesh(*centres.T)).reshape(-1)
        cells = DirectCells([make_cell(float(t), frequency) for t in temperatures])
        seed = state["impedance"]
        if seed is None:
            seed = cells.evaluate(np.linalg.norm(incident_field[tris].mean(axis=1), axis=1))

        def solve_at(impedance):
            solved = bem.Solve(incident.astype(complex), impedance, omega)
            amplitude = PanelTangentialFieldRootMeanSquare(bem.fes, solved["phi_vec"])
            solved["wp_H_t_tri"] = np.column_stack((amplitude, np.zeros((len(amplitude), 2))))
            return solved

        held, solved, _ = SolvePanelESIM(
            cells, solve_at, seed, tolerance=esim_tolerance, max_iter=max_iterations)
        heat, power = _project_sibc_surface_heat(bem.fes, solved["phi_vec"], held)
        qfield.vec[:] = 0
        qfield.vec.FV().NumPy()[vertex_map] = heat.vec.FV().NumPy()
        state["previous_power"] = state.get("power")
        state.update(impedance=held.values, power=float(power), heat=heat,
                     solved=solved)

    def converged_power():
        p, p0 = state["power"], state["previous_power"]
        return p0 is not None and abs(p-p0) <= power_tolerance*max(p, p0)

    stamped = time.perf_counter()
    refresh(tfield)
    timing["esim_3d_initial_s"] = time.perf_counter() - stamped
    stamped = time.perf_counter()
    args = SimpleNamespace(vol=source, msh_output="", current=current,
                           frequency=frequency, impedance_model="esim")
    amplitude = state["solved"]["wp_H_t_tri"][:, 0]
    half_h2, _ = _project_sibc_surface_heat(
        bem.fes, state["solved"]["phi_vec"], 1.0, element_heat=.5*amplitude**2)
    h0 = np.sqrt(np.maximum(2*half_h2.vec.FV().NumPy(), 0))
    _, _, _, files = _save_weak_heat_fields(
        args, mesh, surface, mapping, state["heat"].vec.FV().NumPy(), h0,
        state["power"], panel_impedance=True, incident_potential=incident)
    timing["handoff_s"] = time.perf_counter() - stamped

    probe = (.015, .008)
    stepper = NonlinearHeatStepper(
        tfield, ThermalMaterial.Constant(RHO, CP, K),
        HeatBoundaryTerms(heat_flux="surface"), q_source=qfield,
        q_update=refresh, q_converged=converged_power)
    probe3 = [float(tfield(mesh(probe[0], 0, probe[1])))]
    power3, times3 = [], []
    for i in range(steps):
        stamp = time.perf_counter()
        stepper.Advance(dt)
        times3.append(time.perf_counter() - stamp)
        power3.append(stepper.last_heat_input_W)
        probe3.append(float(tfield(mesh(probe[0], 0, probe[1]))))
        print(f"3D step {i+1}/{steps}: {probe3[-1]:.6f} C, {power3[-1]:g} W", flush=True)
    stepper.CheckEnergy()
    stamped = time.perf_counter()
    heat2 = SolvePEECAxisymmetricESIMHeat(
        target, workpiece_contract=contract, source_vol=source,
        source_contract=contract, incident_real_sol=files["real"],
        incident_imag_sol=files["imag"], material=depth_material,
        esim_tolerance=esim_tolerance, power_tolerance=power_tolerance,
        max_esim_iterations=max_iterations, probe_point=probe,
        heat_flux_boundaries="surface", dt=dt, t_end=dt*steps, h_conv=0,
        t_initial=T0, rho=RHO, cp=CP, k=K, _write_solution=False)
    timing["combined_meridian_s"] = time.perf_counter() - stamped
    if heat2["n_steps"] != steps:
        raise RuntimeError("3D and meridian comparison time grids differ")
    return {"case": "public Curie-cylinder geometry, illustrative nonlinear B-H",
            "frequency_Hz": frequency, "current_A_peak": current,
            "maxh_3d_m": maxh, "maxh_meridian_m": maxh/2,
            "incident_gradient_relative_residual": gradient_error,
            "esim_table_direct_checks": table_checks,
            "probe_rz_m": probe, "t_s": heat2["t_history_s"],
            "power_3d_W": power3, "power_meridian_W": heat2["heat_input_history_W"],
            "probe_3d_C": probe3, "probe_meridian_C": heat2["T_probe_history_C"],
            "step_wall_3d_s": times3, "step_wall_meridian_s": heat2["step_wall_seconds"],
            "stage_wall_time_s": timing, "meridian_esim": heat2["qsurf_projection"]["meridian_esim"]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--maxh", type=float, default=.008)
    parser.add_argument("--current", type=float, default=3000.)
    parser.add_argument("--frequency", type=float, default=7000.)
    parser.add_argument("--dt", type=float, default=.2)
    parser.add_argument("--steps", type=int, default=2)
    args = parser.parse_args()
    args.work.mkdir(exist_ok=True)
    ng.SetNumThreads(1)
    with ng.TaskManager():
        result = compare(args.work, maxh=args.maxh, current=args.current,
                         frequency=args.frequency, dt=args.dt, steps=args.steps)
    (args.work / "comparison.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
