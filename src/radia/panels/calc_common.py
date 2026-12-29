"""
Shared utilities for panel calc scripts (BEM + FEM).

Provides:
  - Cubit initialization with path cleanup
  - OCC fallback mesh generation (no Cubit required)
  - ESIM/SIBC solver creation
  - BH curve constants and loading
  - Subprocess output protocol (progress / ComputeMain)
"""

from radia._residual_gate import RELATIVE_LIMIT
import io
import json
import math
import os
import sys
import traceback

import numpy as np

MU_0 = 4e-7 * np.pi
NU_0 = 1.0 / MU_0


def ResolveImpedanceBoundary(mesh, label):
    """Resolve an existing label using the historical Robin selector semantics."""
    boundaries = mesh.GetBoundaries()
    if label not in boundaries:
        raise ValueError(f"Unknown impedance boundary {label!r}; available: {sorted(set(boundaries))}")
    # radia-lint: allow region-name-regex-mismatch: the public selector preserves historical Robin expansion.
    region = mesh.Boundaries(label)
    if not any(region.Mask()):
        raise ValueError(f"Impedance boundary {label!r} selects no faces")
    return region


def ImpedanceBoundaryNames(mesh, region):
    return tuple(sorted({name for name, selected in
                         zip(mesh.GetBoundaries(), region.Mask()) if selected}))


def SurfaceImpedanceHCurl(mesh, order, region, **kwargs):
    """Build an HCurl space with higher-order gradients on the impedance trace."""
    from ngsolve import HCurl

    if order <= 1 or region is None:
        return HCurl(mesh, order=order, nograds=True, **kwargs)
    # The Robin form controls these trace gradients. Volume gradients would
    # introduce additional curl-free directions into the existing gauges.
    return HCurl(
        mesh, order=order, gradientdomains=[0] * len(mesh.GetMaterials()),
        gradientboundaries=[int(selected) for selected in region.Mask()],
        **kwargs,
    )


def ApplyFiniteElementInverse(matrix, inverse, rhs, solution, free_dofs, reference_norm=None):
    """Apply a Dirichlet correction and check the original free-row residual.

    ``reference_norm`` is the load scale for an increment solve: a Newton
    correction's right-hand side is the current nonlinear residual, which
    vanishes near convergence, so its residual is measured against the
    system's own load (the same quantity a full solve is measured against).
    """
    from ngsolve import Projector

    projector = Projector(free_dofs, True)
    correction_rhs = rhs.CreateVector()
    correction_rhs.data = projector * (rhs - matrix * solution)
    boundary_lift = solution.CreateVector()
    boundary_lift.data = solution - projector * solution
    effective_rhs = rhs.CreateVector()
    effective_rhs.data = projector * (rhs - matrix * boundary_lift)
    scale = effective_rhs.Norm()
    if reference_norm is not None:
        scale = float(reference_norm)
        if not (math.isfinite(scale) and scale > 0.0):
            raise ValueError("reference_norm must be a finite positive load norm")
    elif scale == 0.0:
        scale = correction_rhs.Norm()
    solution.data += inverse * correction_rhs
    residual = rhs.CreateVector()
    residual.data = projector * (rhs - matrix * solution)
    relative = residual.Norm() / max(scale, 1e-300)
    if not math.isfinite(relative) or relative > RELATIVE_LIMIT:
        raise RuntimeError(f"Direct FE solve failed true residual check: {relative:.3e}")
    return relative

# BH curve data and material presets are canonical in em_material.py.
# Re-export here for backward compatibility.
_radia_src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
if os.path.abspath(_radia_src) not in sys.path:
    sys.path.insert(0, os.path.abspath(_radia_src))
from em_material import STEEL_BH, EMMaterial, AddMaterialArguments  # noqa: E402


def SetupPaths():
    """Add radia src to sys.path (for esim_cell_problem, etc.)."""
    radia_src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
    abs_src = os.path.abspath(radia_src)
    if abs_src not in sys.path:
        sys.path.insert(0, abs_src)


def SetupCubit(cub5_path=None, load_plugins=False):
    """Initialize Cubit and optionally open a .cub5 file.

    Handles path cleanup to avoid scipy/numpy DLL conflicts.

    Args:
        cub5_path: Optional .cub5 file to open after init.
        load_plugins: If True, set CUBIT_PLUGIN_DIR to Cubit's own
            plugins folder before cubit.init().

    Returns:
        cubit module (or None if Cubit unavailable)
    """
    SetupPaths()
    from radia.cubit_locator import FindCubitBinary

    cubit_path = FindCubitBinary()
    if not cubit_path:
        return None

    if cubit_path not in sys.path:
        sys.path.append(cubit_path)

    # Set CUBIT_PLUGIN_DIR before cubit.init() so command plugins are loaded
    if load_plugins:
        plugin_dir = os.path.join(cubit_path, "plugins")
        if os.path.isdir(plugin_dir):
            os.environ["CUBIT_PLUGIN_DIR"] = plugin_dir

    # Remove Cubit's bundled site-packages (scipy/numpy conflicts)
    _clean_cubit_paths()

    import contextlib
    import cubit
    with contextlib.redirect_stderr(io.StringIO()):
        try:
            cubit.init(["cubit", "-nojournal", "-batch", "-noinit"])
        except Exception:
            pass  # Already initialized

    _clean_cubit_paths()

    if cub5_path:
        cubit.cmd(f'open "{cub5_path}"')

    return cubit


def _clean_cubit_paths():
    """Remove Cubit's bundled site-packages from sys.path."""
    for p in list(sys.path):
        if "site-packages" in p and ("cubit" in p.lower() or "Cubit" in p):
            sys.path.remove(p)


def ExportMesh(cubit_mod, order=2, surface_only=False, split_quads=None):
    """Convert the Cubit mesh to NGSolve in memory with radia.cubit_to_netgen.

    Args:
        cubit_mod: Cubit module (already initialized with model open)
        order: Curve order (1-5)
        surface_only: Unused (kept for API compatibility)
        split_quads: Unused (kept for API compatibility)

    Returns:
        ngsolve.Mesh
    """
    SetupPaths()
    from ngsolve import Mesh as NGMesh  # load NGSolve before the converter
    from radia import cubit_to_netgen
    return NGMesh(cubit_to_netgen.Build(order=int(order), refit=int(order) >= 3))


# ============================================================
# OCC Fallback Mesh Generation (no Cubit required)
# ============================================================

def BuildOCCIHMeshThreeDimensional(R_coil=0.030, a_coil=0.003, gap_deg=5,
                         R_wp=0.010, H_wp=0.020,
                         a_kelvin=0.060, kelvin_offset=0.300,
                         maxh_coil=0.005, maxh_air=0.015,
                         order=2):
    """Build 3D IH mesh via OCC with Periodic Kelvin (no Cubit required).

    Creates gapped torus coil + workpiece cylinder + air sphere
    + exterior Kelvin sphere (periodic identification).
    Source/sink faces on coil gap.

    The 2-sphere Periodic Kelvin approach:
      - Interior sphere at origin (radius a_kelvin): physical domain
      - Exterior sphere at (kelvin_offset, 0, 0) (same radius): mapped domain
      - Periodic BC on sphere surfaces (Identify)
      - Connected scalar GND gauge near exterior center (no HCurl constraint)
      - nu_kelvin = nu0 * (a/r')^2, r' from exterior center

    Args:
        R_coil, a_coil: Coil major/minor radius [m]
        gap_deg: Gap angle [degrees]
        R_wp, H_wp: Workpiece radius/height [m]
        a_kelvin: Kelvin boundary sphere radius [m]
        kelvin_offset: Exterior sphere center offset [m]
        maxh_coil, maxh_air: Mesh sizes [m]
        order: Mesh curve order

    Returns:
        (ngsolve.Mesh, dict) where dict contains:
            'a_kelvin': Kelvin radius
            'kelvin_center': (offset, 0, 0) exterior sphere center
            'R_coil', 'a_coil', 'R_wp', 'H_wp': geometry params
    """
    from ngsolve import Mesh, TaskManager
    from netgen.occ import (WorkPlane, Axes, Axis, Pnt, Dir, Sphere,
                             Cylinder, OCCGeometry, Glue,
                             IdentificationType)

    # Gapped torus coil
    wp_plane = WorkPlane(Axes(p=Pnt(R_coil, 0, 0),
                              n=Dir(0, 1, 0), h=Dir(0, 0, 1)))
    circle = wp_plane.Circle(a_coil).Face()
    torus = circle.Revolve(Axis(Pnt(0, 0, 0), Dir(0, 0, 1)), 360 - gap_deg)
    torus.name = "coil"
    torus.maxh = maxh_coil

    # Label gap faces as source/sink
    expected_gap_area = math.pi * a_coil**2
    for f in torus.faces:
        area = f.mass
        if abs(area - expected_gap_area) / expected_gap_area < 0.3:
            angle = math.atan2(f.center.y, f.center.x)
            if abs(angle) < math.radians(gap_deg):
                f.name = "source"
            else:
                f.name = "sink"

    # Workpiece cylinder (hole: subtracted from air, NOT meshed)
    wp_cyl = Cylinder(Pnt(0, 0, -H_wp / 2), Dir(0, 0, 1), R_wp, H_wp)

    # Interior sphere (physical domain)
    inner_sphere = Sphere(Pnt(0, 0, 0), a_kelvin)

    # Boolean: air = inner_sphere - coil - wp (wp is a hole)
    air = inner_sphere - torus - wp_cyl
    air.name = "air"

    # Label cavity faces (from wp subtraction) as "sibc"
    # These are the faces whose area matches the workpiece surface
    wp_lateral_area = 2 * math.pi * R_wp * H_wp
    wp_cap_area = math.pi * R_wp**2
    for f in air.faces:
        area = f.mass
        if (abs(area - wp_lateral_area) / wp_lateral_area < 0.3 or
                abs(area - wp_cap_area) / wp_cap_area < 0.3):
            f.name = "sibc"
            f.maxh = min(R_wp / 3, maxh_coil)

    # Exterior sphere (Kelvin-mapped domain, same radius, offset center)
    ext_sphere = Sphere(Pnt(kelvin_offset, 0, 0), a_kelvin)
    ext_sphere.name = "kelvin"
    ext_sphere.maxh = maxh_air * 2

    # A scalar gauge is attached to a connected vertex after meshing.

    # Periodic identification: match sphere surfaces
    # After boolean, air has multiple faces; the sphere surface is the one
    # with area close to 4*pi*a^2
    expected_sphere_area = 4 * math.pi * a_kelvin**2
    int_face = None
    for f in air.faces:
        if abs(f.mass - expected_sphere_area) / expected_sphere_area < 0.1:
            f.name = "kelvin_int"
            int_face = f
            break

    ext_face = None
    for f in ext_sphere.faces:
        if abs(f.mass - expected_sphere_area) / expected_sphere_area < 0.1:
            f.name = "kelvin_ext"
            ext_face = f
            break

    if int_face is not None and ext_face is not None:
        int_face.Identify(ext_face, "kelvin", IdentificationType.PERIODIC)

    # Hole approach: wp_cyl is NOT included (it's just a hole in air)
    shape = Glue([air, torus, ext_sphere])
    geo = OCCGeometry(shape)
    with TaskManager():
        ngmesh = geo.GenerateMesh(maxh=maxh_air, grading=0.3)
    mesh = Mesh(ngmesh)
    from radia.kelvin_geometry import GroundKelvinScalarMesh
    mesh = GroundKelvinScalarMesh(mesh, (kelvin_offset, 0, 0))
    mesh.Curve(order)

    info = {
        'a_kelvin': a_kelvin,
        'kelvin_center': (kelvin_offset, 0, 0),
        'R_coil': R_coil, 'a_coil': a_coil,
        'R_wp': R_wp, 'H_wp': H_wp,
    }
    return mesh, info


def _add_kelvin_point_idents_manual(mesh, kelvin_offset, idnr=1,
                                     point_tolerance=None):
    """Compatibility shim -- delegates to `kelvin_identify_ngsolve`.

    The full implementation lives in
    `radia.kelvin_identify_ngsolve.AddKelvinIdentification`.  This
    function is preserved only because it appears as a private
    helper name in older docstrings / code review threads.  New code
    should use the public API.
    """
    from radia.kelvin_identify_ngsolve import AddKelvinIdentification
    info = AddKelvinIdentification(
        mesh, kelvin_offset=kelvin_offset, idnr=idnr,
        point_tolerance=point_tolerance, skip_if_existing=False)
    return info["n_pairs"]


def AddPeriodicKelvin(mesh, kelvin_offset):
    """Ensure Kelvin Periodic identification exists on the mesh.

    Thin compatibility shim around the public
    `radia.kelvin_identify_ngsolve.AddKelvinIdentification`.  Kept here
    so existing panel code (`calc_fem_kelvin.py`, `calc_accel_magnet.py`,
    ...) continues to work without import changes.  New callers should
    prefer the public API:

        from radia import AddKelvinIdentification
        info = AddKelvinIdentification(mesh)   # auto-detects offset

    Behaviour matches the pre-2026-05-13 implementation:
      - returns True iff some identification ended up on the mesh
      - skips silently when kelvin_int / kelvin_ext labels are missing
      - skips silently when ngmesh already has identifications
      - delegates the actual point-pair matching + AddPointIdentification
        calls to the public module
    """
    from radia.kelvin_identify_ngsolve import (
        AddKelvinIdentification, HasKelvinIdentification,
    )

    boundaries = mesh.GetBoundaries()
    if "kelvin_int" not in boundaries or "kelvin_ext" not in boundaries:
        return False

    if HasKelvinIdentification(mesh):
        return True

    info = AddKelvinIdentification(
        mesh, kelvin_offset=kelvin_offset, skip_if_existing=False)
    if info["n_pairs"] > 0:
        print(f"[AddPeriodicKelvin/manual] {info['n_pairs']} point pairs "
              f"(max_dist={info['max_dist']:.2e}, "
              f"unmatched={info['n_unmatched']}, "
              f"tol={info['point_tolerance']:.2e})")
    return info["n_pairs"] > 0


def DetectKelvinOffset(mesh):
    """Compatibility shim -- delegates to `kelvin_identify_ngsolve`.

    The full implementation lives in
    `radia.kelvin_identify_ngsolve.DetectKelvinOffset`.  Kept here for
    backward compatibility with existing panel callers
    (`calc_fem_kelvin.py`, `calc_fem_coilmesh.py`, `calc_kelvin_benchmark.py`,
    `calc_accel_magnet.py`).  New code should `from radia import
    DetectKelvinOffset` directly.
    """
    from radia.kelvin_identify_ngsolve import DetectKelvinOffset as _impl
    return _impl(mesh)


# ============================================================
# ESIM / SIBC Solver
# ============================================================

def GetBHCurve(material="steel", bh_file=None):
    """Get BH curve data for material.

    Delegates to :class:`EMMaterial`.  Kept for backward compatibility.
    """
    mat = EMMaterial.FromName(material, bh_file=bh_file or "")
    return mat.GetBHCurve()


def CreateESIMSolver(material="steel", frequency=7000, sigma=2e6,
                       half_thickness=0.010, geometry='cylinder',
                       bh_file=None):
    """Create ESIMFiniteSlabSolver with appropriate material settings.

    Delegates to :class:`EMMaterial`.  Kept for backward compatibility.
    """
    mat = EMMaterial.FromName(material, bh_file=bh_file or "")
    # Override sigma if the caller passed an explicit value (legacy API).
    if sigma != 2e6 or material not in ("steel", "legacy_steel"):
        mat = EMMaterial(name=mat.name, sigma=sigma, mu_r=mat.mu_r,
                         bh_curve=mat.bh_curve, hys_file=mat.hys_file)
    return mat.CreateESIMSolver(frequency, half_thickness, geometry)


def SigmaForMaterial(material):
    """Default conductivity [S/m] for common materials.

    Delegates to :class:`EMMaterial`.  Kept for backward compatibility.
    """
    try:
        return EMMaterial.FromName(material).sigma
    except ValueError:
        return 2e6


# ============================================================
# Subprocess Output Protocol
# ============================================================

def ReportProgress(tag, msg):
    """Write progress message to stderr AND the panel debug log file.

    Protocol: stderr lines matching ``TAG:detail`` are parsed by
    register_toolbar.py ``_on_stderr`` handlers.  Tags should be
    short uppercase identifiers.

    History (2026-05-23): historically this only wrote to stderr.
    Keiko's 27-minute BEM-A + BEM run on historical_cpu_worker finished cleanly but the
    panel log file had ZERO intermediate progress lines between start
    and end.  For long runs the user had no post-hoc record of WHERE
    the time was spent.  Mirror every ``progress()`` call to
    ``panel_log`` so successful long runs leave the same timeline in
    the file that the notebook/workbench shows live.  panel_log gates
    the file write through its own
    handle (only opens once per process), so the cost is one
    formatted write per progress line -- negligible vs the work
    those lines are summarising.

    Examples::

        progress("MESH_READY", "42 elements exported")
        progress("BEM-SIBC", "wp R=10.0mm, sigma=2e6")
        progress("FEM", "354 DOFs, solving...")
    """
    sys.stderr.write(f"{tag}:{msg}\n")
    sys.stderr.flush()
    _progress_to_panel_log(f"{tag}:{msg}")


# Cached panel_log function -- resolved lazily on first progress() call
# so we don't pay the import cost on every line, and so calc_*.py
# modules that import this file BEFORE ComputeMain() runs still work
# (panel_log's _init_panel_log is called from ComputeMain).  When
# panel_log is unavailable (e.g. pytest direct import without going
# through ComputeMain), the no-op shim keeps progress() side-effect-free.
_progress_panel_log_fn = None


def _progress_to_panel_log(line):
    """Mirror a single progress line to the shared panel debug log."""
    global _progress_panel_log_fn
    if _progress_panel_log_fn is None:
        try:
            from panel_log import PanelLog as _pl
            _progress_panel_log_fn = _pl
        except Exception:
            # No-op shim: panel_log unreachable from this subprocess.
            _progress_panel_log_fn = lambda _msg: None  # noqa: E731
    try:
        _progress_panel_log_fn(line)
    except Exception:
        # Log writes must never break the actual computation.
        pass


def ComputeMain(solve_func, parser):
    """Common main() wrapper for all calc_*.py scripts.

    Handles:
      - stdout suppression (NGSolve/Cubit banners)
      - Exception -> ``{"error": ...}`` JSON
      - ``--output FILE`` JSON dump + stdout JSON print
      - Traceback on stderr for debugging

    Usage in calc_*.py::

        def main():
            parser = argparse.ArgumentParser(...)
            parser.add_argument(...)

            def run(args):
                return solve_something(args.cub5, args.order, ...)

            ComputeMain(run, parser)

    Args:
        solve_func: callable(args) -> dict.  Receives parsed argparse
            Namespace; must return a JSON-serializable dict.
        parser: argparse.ArgumentParser (must include ``--output``
            argument if file output is desired; added automatically
            if missing).
    """
    # Ensure --output is available
    known_dests = {a.dest for a in parser._actions}
    if "output" not in known_dests:
        parser.add_argument("--output", default="",
                            help="JSON output file (optional)")

    args = parser.parse_args()

    # Tag this subprocess in the shared panel debug log so its lines
    # are interleaved with Cubit / IH window lines under one Cubit
    # session.
    try:
        from panel_log import _init_panel_log, PanelLog
        # Use the entry-point script name (e.g. calc_inductance.py)
        # as the component tag, truncated to 12 chars.
        _entry = os.path.basename(sys.argv[0])
        _tag = os.path.splitext(_entry)[0].replace("calc_", "")
        _init_panel_log(_tag, truncate=False, banner=False)
        PanelLog(f"ComputeMain: {_entry} args={vars(args)}")
    except Exception:
        def PanelLog(_msg):
            pass

    import time as _time
    _t0 = _time.perf_counter()

    real_stdout = sys.stdout
    sys.stdout = io.StringIO()
    exception_caught = False
    try:
        result = solve_func(args)
    except Exception as e:
        result = {"error": str(e)}
        exception_caught = True
        sys.stderr.write(traceback.format_exc())
        sys.stderr.flush()
        try:
            PanelLog(f"ComputeMain: EXCEPTION {e}")
            for line in traceback.format_exc().rstrip().splitlines():
                PanelLog(f"  {line}")
        except Exception:
            pass
    sys.stdout = real_stdout

    # Stamp the radia version that actually ran this calc into the
    # result dict (auditability: the persisted <base>_<suffix>.json
    # next to the geometry records which radia produced the numbers).
    # Prefer the already-imported module's __version__ (authoritative,
    # free if solve_func imported radia); fall back to dist metadata.
    if isinstance(result, dict) and "radia_version" not in result:
        _rv = None
        try:
            _m = sys.modules.get("radia")
            _rv = getattr(_m, "__version__", None) if _m is not None else None
            if not _rv:
                from importlib.metadata import version as _pkgver
                _rv = _pkgver("radia")
        except Exception:
            _rv = None
        if _rv:
            result["radia_version"] = _rv

    _elapsed = _time.perf_counter() - _t0
    try:
        if isinstance(result, dict):
            keys = sorted(result.keys())[:15]
            PanelLog(f"ComputeMain: done {_elapsed:.2f}s keys={keys}")
            if "error" in result:
                PanelLog(f"  ERROR: {result['error']}")
    except Exception:
        pass

    output_path = getattr(args, "output", "")
    if output_path:
        with open(output_path, "w", encoding="utf-8") as f:
            json.dump(result, f)
    print(json.dumps(result))

    # CLAUDE.md "No Fallbacks -- Fail Fast, Fail Loud": a calc_*.py run
    # that caught an exception OR returned {"error": ...} / {"status":
    # "error"} MUST exit non-zero so subprocess callers (sweep scripts,
    # panel UI, CI) see the failure unambiguously.  The error JSON is
    # still written for audit (panel Output window + sweep_results.json
    # error entry) but exit code reflects success / failure.
    if exception_caught or (
        isinstance(result, dict)
        and ("error" in result or result.get("status") == "error")
    ):
        sys.exit(1)
