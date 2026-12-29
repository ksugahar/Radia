"""Regular induction-heating workflow for rotating workpieces of revolution."""

import time

import numpy as np


def _coil_arguments(case):
    from radia.panels.calc_inductance import BuildArgumentParser

    try:
        args = BuildArgumentParser().parse_args(["--coil-solver", "peec", *case["coil_arguments"]])
    except SystemExit as exc:
        raise ValueError("invalid coil_arguments in the IH case") from exc
    if not np.isfinite(args.frequency) or args.frequency <= 0:
        raise ValueError("IH requires a positive coil frequency")
    args.vol = case["source_vol"]
    return args


def _prepared_surface(case):
    from radia import ih_thermal
    from radia._region_names import _resolve_boundary_patterns
    from radia.ih_axisym_esim import _checked_mesh
    from radia.panels.surface_mesh_extract import OrientSurfaceTriangles

    source = _checked_mesh(case["source_vol"], case["source_contract"], 3)
    triangles = ih_thermal.BoundaryTriangles(source, case["source_boundaries"])
    vertices, inverse = np.unique(triangles, return_inverse=True)
    points = ih_thermal.MeshVertices(source)[vertices]
    triangles, _ = OrientSurfaceTriangles(points, inverse.reshape(triangles.shape))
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


def _run_meridian(case, material, *, method):
    from radia import ih_thermal
    from radia._region_names import _resolve_boundary_patterns
    from radia.ih_axisym_esim import (_checked_mesh, _ordered_boundary,
                                     SolvePEECAxisymmetricESIMHeat)

    controls = case.get("fem_bem", {}) if method == "fem-bem" else case["esim"]
    try:
        target = _checked_mesh(case["workpiece_vol"], case["workpiece_contract"], 2)
        names = _resolve_boundary_patterns(
            target, case["thermal"]["heat_flux_boundaries"], "--heat-flux-boundaries")
        rz, closed, _ = _ordered_boundary(target, set(names))
        surface = _prepared_surface(case)
        _, _, points, triangles = surface
        profile = ih_thermal.AxisymmetricSurfaceProfile(
            points, triangles, np.zeros(len(points)),
            bin_width=controls.get("bin_width"),
            axisymmetry_tolerance=controls.get("geometry_tolerance"))
        profile.Evaluate(rz, what="declared meridian boundary")
    except ValueError as exc:
        raise ValueError(f"{exc}. Use --route 3d for a non-axisymmetric workpiece.") from exc

    if material is None:
        from radia.em_material import CurieScaledBH, EMMaterial

        if "esim_cells" in case or "esim_table" in case:
            raise ValueError("meridian ESIM-T requires esim_material instead of a scalar ESIM table")
        options = dict(case["esim_material"])
        reference = EMMaterial(**options.pop("reference"))
        material = CurieScaledBH(reference, **options)

    files = case.get("incident_potential_sol")
    if files is None:
        drive, audit = _write_incident(case, surface, rz, closed)
        files = {}
    else:
        drive, audit = None, {}
        if not files.get("real") or not files.get("imag"):
            raise ValueError("both incident potential components are required")
    result = SolvePEECAxisymmetricESIMHeat(
        case["workpiece_vol"], source_vol=case["source_vol"],
        workpiece_contract=case["workpiece_contract"],
        source_contract=case["source_contract"],
        incident_real_sol=files.get("real"), incident_imag_sol=files.get("imag"),
        incident_flux_real_sol=files.get("flux_real"),
        incident_flux_imag_sol=files.get("flux_imag"),
        material=material, _meridian_drive=drive, _workpiece_mesh=target,
        method=method, _heat_flux_labels=names, **controls, **case["thermal"])
    result.update(audit)
    return result


def _run_3d(case):
    from radia.ih_axisym_esim import _checked_mesh
    from radia.panels.calc_heat import SolveHeat
    from radia.panels.calc_inductance import RunInductance

    source = case["source_vol"]
    workpiece = case["workpiece_vol"]
    _checked_mesh(source, case["source_contract"], 3)
    mesh = _checked_mesh(workpiece, case["workpiece_contract"], 3)
    args = _coil_arguments(case)
    if args.impedance_model != "esim":
        raise ValueError("explicit 3D heating requires --impedance-model esim")
    em = RunInductance(args)
    if "error" in em or not em.get("qsurf_sol"):
        raise RuntimeError(em.get("error", "3D ESIM produced no heat field"))
    return SolveHeat(workpiece, qsurf_sol=em["qsurf_sol"], em_vol=source,
                      _wp_mesh=mesh, **case["thermal"])


def SolveIHESIMHeat(case, *, route="meridian", material=None):
    """Run the regular PEEC–ESIM heating workflow.

    The case supplies checked source and workpiece meshes, the coil arguments,
    an ESIM-T material and thermal controls. The meridian uses circumferentially
    averaged excitation for a rotating solid round bar. Python callers
    can supply a CurieScaledBH material.
    Python callers own the NGSolve TaskManager region.
    Select ``route="fem-bem"`` for axisymmetric FEM-BEM coupling with
    coil-only excitation. Select ``route="3d"`` for a non-axisymmetric workpiece.
    """
    started = time.perf_counter()
    if route == "meridian":
        result = _run_meridian(case, material, method="esim-t")
    elif route == "fem-bem":
        result = _run_meridian(case, material, method="fem-bem")
    elif route == "3d":
        if material is not None:
            raise ValueError("the explicit 3D route uses the coil arguments to select ESIM")
        result = _run_3d(case)
    else:
        raise ValueError(f"unknown IH route {route!r}")
    if "error" in result:
        raise RuntimeError(result["error"])
    result.update(ih_route=route, ih_wall_seconds=time.perf_counter() - started)
    return result
