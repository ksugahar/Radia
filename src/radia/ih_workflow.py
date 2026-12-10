"""Regular induction-heating workflow for rotating workpieces of revolution."""

import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import time

import numpy as np


def _complex_esim_factory(path):
    """Read the complex impedance grid produced by calc_em_table."""
    from scipy.interpolate import RegularGridInterpolator

    with np.load(path, allow_pickle=False) as table:
        h = np.asarray(table["H_grid"], float)
        temperature = np.asarray(table["T_grid"], float)
        z = np.asarray(table["Zs_re"], float) + 1j*np.asarray(table["Zs_im"], float)
        frequency = float(json.loads(str(table["meta"]))["frequency"])
    if (h.ndim != 1 or temperature.ndim != 1 or min(len(h), len(temperature)) < 2
            or not np.isfinite(h).all() or not np.isfinite(temperature).all()
            or min(h) <= 0 or np.any(np.diff(h) <= 0)
            or np.any(np.diff(temperature) <= 0)
            or z.shape != (len(h), len(temperature)) or not np.isfinite(z).all()
            or np.any(z.real < 0) or not np.isfinite(frequency) or frequency <= 0):
        raise ValueError("invalid complex ESIM table")
    lookup = RegularGridInterpolator((np.log(h), temperature), z)

    class Cell:
        def __init__(self, surface_temperature):
            self.temperature = surface_temperature

        def solve(self, amplitude):
            # Approaching a field node uses the first tabulated impedance.
            z_s = lookup((np.log(max(float(amplitude), h[0])), self.temperature)).item()
            return {"Z": z_s, "converged": True}

    def evaluate_impedance(temperatures, amplitudes, excitation_frequency):
        if not np.isclose(excitation_frequency, frequency, rtol=1e-8, atol=0):
            raise ValueError("ESIM table frequency differs from the coil frequency")
        return lookup((np.log(np.maximum(amplitudes, h[0])), temperatures))

    def factory(surface_temperature, excitation_frequency):
        if not np.isclose(excitation_frequency, frequency, rtol=1e-8, atol=0):
            raise ValueError("ESIM table frequency differs from the coil frequency")
        return Cell(surface_temperature)

    factory.evaluate_impedance = evaluate_impedance
    return factory


def _coil_arguments(case):
    from radia.panels.calc_inductance import build_argparser

    try:
        args = build_argparser().parse_args(["--coil-solver", "peec", *case["coil_arguments"]])
    except SystemExit as exc:
        raise ValueError("invalid coil_arguments in the IH case") from exc
    if not np.isfinite(args.frequency) or args.frequency <= 0:
        raise ValueError("IH requires a positive coil frequency")
    args.vol = case["source_vol"]
    return args


def _prepared_surface(case):
    from radia import ih_thermal
    from radia.ih_axisym_esim import _checked_mesh
    from radia.panels.surface_mesh_extract import orient_surface_triangles

    source = _checked_mesh(case["source_vol"], case["source_contract"], 3)
    triangles = ih_thermal.boundary_triangles(source, case["source_boundaries"])
    vertices, inverse = np.unique(triangles, return_inverse=True)
    points = ih_thermal.mesh_vertices(source)[vertices]
    triangles, _ = orient_surface_triangles(points, inverse.reshape(triangles.shape))
    return source, vertices, points, triangles


def _write_incident(case, folder, surface):
    from ngsolve import GridFunction, H1

    from radia import ih_thermal
    from radia.bem_loop_extension import _auto_material_ring
    from radia.bem_sibc_solver import compute_phi_inc_surface_poisson
    from radia.biot_savart import h_segments_batch
    from radia.panels.calc_inductance import (_coil_vector_potential,
        _PHI_INC_POISSON_MAX_RESIDUAL, _solve_coil_peec)

    args = _coil_arguments(case)
    if args.coil_solver != "peec" or not args.coil_step or args.backend != "cpu":
        raise ValueError("the regular IH route requires CPU PEEC and --coil-step")
    source, indices, points, triangles = surface
    coil = _solve_coil_peec(args)
    field = np.zeros_like(points, dtype=complex)
    for segments, current in zip(coil["paths"], coil["I_fil"]):
        field += current*h_segments_batch(segments, points)
    potential, residual = compute_phi_inc_surface_poisson(
        points, triangles, field, max_grad_residual=_PHI_INC_POISSON_MAX_RESIDUAL)
    fields = [("", potential, ih_thermal.INCIDENT_POTENTIAL_QUANTITY, "A", {})]

    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]],
                                    triangles[:, [2, 0]]]), axis=1)
    unique_edges, counts = np.unique(edges, axis=0, return_counts=True)
    if np.any(counts != 2):
        raise ValueError("coil excitation requires a closed workpiece boundary")
    chi = len(points) - len(unique_edges) + len(triangles)
    if chi == 0:
        anchor, _ = _auto_material_ring(points, triangles)
        a = _coil_vector_potential(args, coil)(points)
        flux = 2*np.pi*(points[:, 0]*a[:, 1] - points[:, 1]*a[:, 0])
        fields.append(("flux_", flux, ih_thermal.INCIDENT_FLUX_QUANTITY, "Wb",
                       {"carrier_anchor_rz": list(anchor)}))
    elif chi != 2:
        raise ValueError("meridian IH supports a connected workpiece with at most one bore")

    digest = hashlib.sha256()
    for _, values, _, _, _ in fields:
        digest.update(np.asarray(values, dtype="<c16").tobytes())
    gf = GridFunction(H1(source, order=1))
    files = {}
    for prefix, values, quantity, unit, metadata in fields:
        for component in ("real", "imag"):
            gf.vec[:] = 0
            gf.vec.FV().NumPy()[indices] = getattr(values, component)
            name = prefix + component
            path = folder / f"{name}.sol"
            gf.Save(str(path))
            ih_thermal.write_field_sidecar(
                path, mesh_path=case["source_vol"], mesh=source, fes_order=1,
                quantity=quantity, unit=unit, boundaries=case["source_boundaries"],
                extra={"producer": "calc_inductance", "frequency_Hz": args.frequency,
                       "geometry": "3d", "component": component,
                       "phasor_pair": digest.hexdigest(), "workflow": "calc_ih",
                       **metadata})
            files[name] = str(path)
    return files, residual


def _run_meridian(case, cell_factory):
    from radia import ih_thermal
    from radia.ih_axisym_esim import (_checked_mesh, _ordered_boundary,
                                     solve_peec_axisym_esim_heat)

    try:
        target = _checked_mesh(case["workpiece_vol"], case["workpiece_contract"], 2)
        names = set(case["thermal"]["heat_flux_boundaries"].split("|"))
        rz, _, _ = _ordered_boundary(target, names)
        surface = _prepared_surface(case)
        _, _, points, triangles = surface
        profile = ih_thermal.AxisymmetricSurfaceProfile(
            points, triangles, np.zeros(len(points)),
            bin_width=case["esim"].get("bin_width"),
            axisymmetry_tolerance=case["esim"].get("geometry_tolerance"))
        profile.evaluate(rz, what="declared meridian boundary")
    except ValueError as exc:
        raise ValueError(f"{exc}. Use --route 3d for a non-axisymmetric workpiece.") from exc

    factory = cell_factory
    if factory is None and "esim_cells" in case:
        from radia.esim_lazy_table import LazyESIMTable

        factory = LazyESIMTable(**case["esim_cells"])
    if factory is None:
        factory = _complex_esim_factory(case["esim_table"])

    def solve(files):
        return solve_peec_axisym_esim_heat(
            case["workpiece_vol"], source_vol=case["source_vol"],
            workpiece_contract=case["workpiece_contract"],
            source_contract=case["source_contract"],
            incident_real_sol=files["real"], incident_imag_sol=files["imag"],
            incident_flux_real_sol=files.get("flux_real"),
            incident_flux_imag_sol=files.get("flux_imag"),
            cell_factory=factory, **case["esim"], **case["thermal"])

    if "incident_potential_sol" in case:
        return solve(case["incident_potential_sol"])
    started = time.perf_counter()
    with TemporaryDirectory(prefix="radia-ih-incident-") as folder:
        files, residual = _write_incident(case, Path(folder), surface)
        coil_seconds = time.perf_counter() - started
        result = solve(files)
    result.update(incident_gradient_relative_residual=residual,
                  coil_and_incident_seconds=coil_seconds)
    return result


def _run_3d(case):
    from radia.ih_axisym_esim import _checked_mesh
    from radia.panels.calc_heat import solve_heat
    from radia.panels.calc_inductance import run_inductance

    source = case["source_vol"]
    workpiece = case["workpiece_vol"]
    _checked_mesh(source, case["source_contract"], 3)
    mesh = _checked_mesh(workpiece, case["workpiece_contract"], 3)
    args = _coil_arguments(case)
    if args.impedance_model != "esim":
        raise ValueError("explicit 3D heating requires --impedance-model esim")
    em = run_inductance(args)
    if "error" in em or not em.get("qsurf_sol"):
        raise RuntimeError(em.get("error", "3D ESIM produced no heat field"))
    return solve_heat(workpiece, qsurf_sol=em["qsurf_sol"], em_vol=source,
                      _wp_mesh=mesh, **case["thermal"])


def solve_ih_esim_heat(case, *, route="meridian", cell_factory=None):
    """Run the regular PEEC–ESIM heating workflow.

    The case supplies checked source and workpiece meshes, the coil arguments,
    an ESIM table or cell grid, and thermal controls. The meridian assumes circumferentially
    averaged excitation for a rotating workpiece of revolution. Python callers
    can supply a cell factory taking temperature in Celsius and frequency in Hz.
    Python callers own the NGSolve TaskManager region.
    Select ``route="3d"`` explicitly for a non-axisymmetric workpiece.
    """
    started = time.perf_counter()
    if route == "meridian":
        result = _run_meridian(case, cell_factory)
    elif route == "3d":
        if cell_factory is not None:
            raise ValueError("the explicit 3D route uses the coil arguments to select ESIM")
        result = _run_3d(case)
    else:
        raise ValueError(f"unknown IH route {route!r}")
    if "error" in result:
        raise RuntimeError(result["error"])
    result.update(ih_route=route, ih_wall_seconds=time.perf_counter() - started)
    return result
