"""Regular induction-heating workflow for rotating workpieces of revolution."""

import json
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


def _write_incident(case, surface, rz, closed):
    from radia.bem_loop_extension import _auto_material_ring
    from radia.ih_meridian_coil import _meridian_drive

    _, _, points, triangles = surface
    edges = np.sort(np.concatenate([triangles[:, [0, 1]], triangles[:, [1, 2]],
                                    triangles[:, [2, 0]]]), axis=1)
    unique_edges, counts = np.unique(edges, axis=0, return_counts=True)
    chi = len(points) - len(unique_edges) + len(triangles)
    if np.any(counts != 2) or chi != (0 if closed else 2):
        raise ValueError("source topology must match the closed workpiece surface")
    anchor = _auto_material_ring(points, triangles)[0] if closed else None
    args = _coil_arguments(case)
    potential, flux, audit = _meridian_drive(args, rz, closed, case.get("coil_cache_dir"))
    return (potential, args.frequency, flux, anchor), audit


def _run_meridian(case, cell_factory):
    from radia import ih_thermal
    from radia.ih_axisym_esim import (_checked_mesh, _ordered_boundary,
                                     solve_peec_axisym_esim_heat)

    try:
        target = _checked_mesh(case["workpiece_vol"], case["workpiece_contract"], 2)
        names = set(case["thermal"]["heat_flux_boundaries"].split("|"))
        rz, closed, _ = _ordered_boundary(target, names)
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

    files = case.get("incident_potential_sol")
    if files is None:
        drive, audit = _write_incident(case, surface, rz, closed)
        files = {}
    else:
        drive, audit = None, {}
        if not files.get("real") or not files.get("imag"):
            raise ValueError("both incident potential components are required")
    result = solve_peec_axisym_esim_heat(
        case["workpiece_vol"], source_vol=case["source_vol"],
        workpiece_contract=case["workpiece_contract"],
        source_contract=case["source_contract"],
        incident_real_sol=files.get("real"), incident_imag_sol=files.get("imag"),
        incident_flux_real_sol=files.get("flux_real"),
        incident_flux_imag_sol=files.get("flux_imag"),
        cell_factory=factory, _meridian_drive=drive, _workpiece_mesh=target,
        **case["esim"], **case["thermal"])
    result.update(audit)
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
