# Radia Python package
# This module re-exports all symbols from the C++ extension module (_radia_pybind.pyd)
# so that 'import radia' works correctly when installed via pip
#
# Module naming: The C++ extension is named '_radia_pybind' (with underscore) so that
# 'import radia' uses this Python package with __init__.py, which then imports
# from _radia_pybind. This follows NGSolve's pattern.
#
# pybind11 Migration Complete (2026-01):
# All bindings now use pybind11 exclusively.

__version__ = "5.5.2"

# DLL loader for Windows
# MKL DLLs are installed via pip dependency (mkl>=2026,<2027)
# at {sys.prefix}/Library/bin/ (following NGSolve pattern)
import os
import sys
from ._constants import MU0

from ._fe_sdk_identity import verify_fork_distributions as _verify_fork_distributions

_verify_fork_distributions()
del _verify_fork_distributions

_package_dir = os.path.dirname(os.path.abspath(__file__))

if sys.platform == 'win32':
    # oneMKL otherwise selects Intel OpenMP, while PyTorch bundles a separate
    # libiomp5md.dll. Loading both aborts the process with OMP Error #15. TBB
    # is a supported threaded oneMKL backend and is installed by the mkl wheel.
    # Preserve an explicit application-level choice when one is already set.
    os.environ.setdefault('MKL_THREADING_LAYER', 'TBB')

    _dirs_to_add = []

    # 1. Package directory (for _radia_pybind.pyd and other .pyd files)
    _dirs_to_add.append(_package_dir)

    # 2. NGSolve DLLs (ngcore.dll, libngsolve.dll, etc.)
    #    _radia_pybind links against ngstd, so NGSolve DLLs must be loadable.
    #    Detect via ngsolve Python package location → install_root/bin/
    try:
        import ngsolve as _ngsolve_mod
        _ngsolve_pkg_dir = os.path.dirname(_ngsolve_mod.__file__)
        # pip-installed: site-packages/ngsolve/ → bin/ is at ../../Library/bin/
        # source-installed: .../Lib/site-packages/ngsolve/ → bin/ is at ../../../bin/
        for _up in [
            os.path.join(_ngsolve_pkg_dir, '..', '..', '..', 'bin'),     # source install
            os.path.join(_ngsolve_pkg_dir, '..', '..', 'Library', 'bin'),# pip install
        ]:
            _ng_bin = os.path.normpath(_up)
            if os.path.isdir(_ng_bin) and os.path.isfile(os.path.join(_ng_bin, 'ngcore.dll')):
                _dirs_to_add.append(_ng_bin)
                break
        del _ngsolve_mod, _ngsolve_pkg_dir
    except ImportError:
        pass

    # 3. MKL 2026 DLLs from pip install mkl (mkl_rt.3.dll, etc.)
    _mkl_bin = os.path.join(sys.prefix, "Library", "bin")
    if os.path.isdir(_mkl_bin):
        _dirs_to_add.append(_mkl_bin)

    # 4. Explicit external MKL override. There is deliberately no machine-wide
    #    oneAPI fallback: the selected Python environment is the runtime owner.
    _mklroot_bin = os.path.join(os.environ.get("MKLROOT", ""), "bin")
    if os.path.isdir(_mklroot_bin):
        _dirs_to_add.append(_mklroot_bin)

    # Register directories with OS DLL loader
    for _d in _dirs_to_add:
        if hasattr(os, 'add_dll_directory'):
            os.add_dll_directory(_d)
        if _d not in os.environ.get('PATH', ''):
            os.environ['PATH'] = _d + os.pathsep + os.environ.get('PATH', '')

    del _dirs_to_add, _mkl_bin, _mklroot_bin
else:
    # Other platforms: _radia_pybind links NGSolve's shared libraries, which
    # need the NGSolve runtime (and its OpenBLAS) loaded by `import ngsolve`.
    # The Windows branch above also imports ngsolve before _radia_pybind.
    import ngsolve as _ngsolve_mod  # noqa: F401
    del _ngsolve_mod

# High-order mesh curving is handled by the Cubit C++ plugin (ACIS kernel).
# Netgen fork (SetGeomInfo) is no longer required.

# Import all symbols from the pybind11 C++ extension module (_radia_pybind.pyd)
try:
    from ._radia_pybind import *
except ImportError as e:
    raise ImportError(
        "Failed to import radia pybind11 module (_radia_pybind.pyd). "
        "Ensure the package was built correctly with Build.ps1 before installation. "
        f"Package directory: {_package_dir}"
    ) from e

# ESIM (Effective Surface Impedance Method) for induction heating analysis
# Import convenience functions for ESIM workpiece creation
from .esim_cell_problem import (
    ESIMCellProblemSolver,
    BHCurveInterpolator,
    ComplexPermeabilityInterpolator,
    ESITable,
    GenerateEffectiveSurfaceImpedanceTableFromFluxDensityFieldStrengthCurve,
)
from .esim_workpiece import (
    ESIMWorkpiece,
    SurfacePanel,
    CreateESIMBlock,
    CreateESIMCylinder,
)
from .esim_coupled_solver import (
    InductionHeatingCoil,
    ESIMCoupledSolver,
    # WPT (Wireless Power Transfer) analysis
    WPTCoupledSolver,
    ComputeMutualInductance,
    ComputeCouplingCoefficient,
)

# NOTE: Old conductor API (CndLoop, CndRecBlock, CplMag*, Rwg*) removed (2026-02-13).
# Use the PEEC topology solver for conductor-only PEEC. Magnetic-material
# coupling is handled through the HDiv-VIM / reduced-FEM route.

# NOTE: FldVTS() and the old in-tree beam_tracking engine were removed
# (2026-03-22). Use NGSolve + GmshPostExport for visualization and the thin
# radia.xsuite_bridge adapter to CERN Xsuite for magnetic-field tracking.

# Analysis Framework: Static, Frequency Response, Transient (PRIMA)
# Unified interface for electromagnetic analysis
from .analysis import (
    # Analysis types
    AnalysisType,
    SolverType,
    # Result classes
    AnalysisResult,
    StaticResult,
    FrequencyResult,
    TransientResult,
    # PEEC solver classes
    PEECAnalysisSolver,
    UnifiedAnalysis,
)

from .kelvin_source import KelvinPermeabilityFactor, KelvinReluctivityFactor

# Post-hoc Kelvin Periodic identification on an NGSolve mesh (no Cubit /
# OCC needed).  See `radia.kelvin_identify_ngsolve` for full docs.
from .kelvin_identify_ngsolve import (
    AddKelvinIdentification,
    DetectKelvinOffset,
    HasKelvinIdentification,
)


# ---------------------------------------------------------------------------
# Demag backend: soft iron is HDiv-VIM only in Radia.
#
# DEFAULT = "auto":
#   - mesh-BACKED pure TET / HEX / WEDGE soft iron
#     (radia.SoftIron(mesh, mu_r=/bh_table=, order=1|2) + rad.Solve) -> HDiv-VIM (BDM1/BDM2).
#   - mesh-BACKED unsupported element mixes fail loud until HDiv coverage is added.
#   - mesh-LESS surface-charge soft iron is retired; build a mesh and use SoftIron.
#   - permanent-magnet field objects and legacy non-soft-iron C++ operations are unchanged.
# SetDemagnetizationBackend("hdiv") is accepted for explicitness.
# SetDemagnetizationBackend("auto"/None) restores the split.
# ---------------------------------------------------------------------------

_demag_backend = None   # None/"auto" = default; "hdiv" = explicit HDiv-VIM


_BACKEND_MISSING = object()


def SetDemagnetizationBackend(name):
    """Select the soft-iron demag backend.

    Accepted values are ``"hdiv"`` and ``"auto"``/``None``.
    """
    global _demag_backend
    if name in (None, "auto"):
        _demag_backend = None
    elif name == "hdiv":
        _demag_backend = name
    else:
        raise ValueError("demag_backend must be 'hdiv' or 'auto'/None (got %r)" % (name,))
    return _demag_backend or "auto"


def GetDemagnetizationBackend():
    """The selected soft-iron demag backend: "hdiv" or "auto"."""
    return _demag_backend or "auto"


def _normalize_demag_backend(name):
    """Normalize a per-call demag backend without mutating the global default."""
    if name in (None, "auto"):
        return None
    if name == "hdiv":
        return name
    raise ValueError("demag_backend must be 'hdiv' or 'auto'/None (got %r)" % (name,))


if "LinearMaterial" in globals():
    _cpp_LinearMaterial = LinearMaterial

    def LinearMaterial(mu_r, easy_axis=None):
        """Build a linear material. A two-component easy axis selects the planar tensor."""
        if easy_axis is not None and len(easy_axis) == 2:
            from .planar_materials import _PlanarLinearMaterial
            return _PlanarLinearMaterial(mu_r, easy_axis)
        return _cpp_LinearMaterial(mu_r, easy_axis)


if "Solve" in globals():
    _cpp_Solve = globals()["Solve"]

    def Solve(*args, B_r=None, leaf=64, **kwargs):   # noqa: F811
        """Solve on a mesh, an owning SoftIron body, or a native Radia source.

        For a Netgen/NGSolve mesh, B_r selects a linear recoil material and
        leaf controls HDiv charge-Gram compression.

        Native Radia relaxation with the HDiv-VIM soft-iron backend:
          - mesh-BACKED pure TET / HEX / WEDGE soft iron (radia.SoftIron)
            -> FEEC HDiv-VIM (BDM1, default);
          - mesh-BACKED unsupported element mixes fail loud until HDiv support lands;
          - mesh-LESS surface-charge soft iron is retired and rejected by the C++ relaxation layer;
          - permanent magnets and legacy non-soft-iron operations stay on the C++ path.
        A per-call demag_backend=('hdiv'|'auto') overrides the global SetDemagnetizationBackend choice."""
        from ngsolve import Mesh

        geometry = args[0] if args else kwargs.get("mesh")
        if isinstance(geometry, Mesh):
            from radia.vim._solve import hdiv_demag_solve

            if any(name.startswith("_") for name in kwargs):
                raise TypeError("Solve does not accept private operator-cache arguments; use SoftIron for repeated solves")
            return hdiv_demag_solve(*args, B_r=B_r, leaf=leaf, **kwargs)
        if args and isinstance(geometry, SoftIron) and geometry._spatial_solver is not None:
            if leaf != 64:
                raise TypeError("Set leaf when constructing a reusable SoftIron body")
            if any(name.startswith("_") for name in kwargs):
                raise TypeError("Solve does not accept private operator-cache arguments")
            return geometry._solve_reusable(*args[1:], B_r=B_r, **kwargs)
        if B_r is not None or leaf != 64:
            raise TypeError("B_r and leaf apply to a mesh solve")
        if args and isinstance(args[0], SoftIron):
            iron, *solve_args = args
            if iron._dimension == 2:
                if solve_args:
                    raise TypeError("Planar Solve takes one positional SoftIron argument")
                return iron._solve_planar(**kwargs)
            return iron._solve_spatial(*solve_args, **kwargs)
        backend_arg = kwargs.pop("demag_backend", _BACKEND_MISSING)
        backend = _demag_backend if backend_arg is _BACKEND_MISSING else _normalize_demag_backend(backend_arg)
        top = args[0] if args else None
        registered = False
        if top is not None:
            try:
                from radia.vim import _radsolve
                registered = _radsolve.is_registered(top)
            except Exception:
                registered = False
        if registered:
            from radia.vim import _radsolve
            if not _radsolve.is_hdiv_eligible(top):
                raise ValueError(
                    "rad.Solve(auto): every mesh-backed soft iron must be HDiv-VIM eligible "
                    "(pure tet/hex/wedge only).")
            return _radsolve.dispatch(*args, **kwargs)      # auto tet/hex/wedge / explicit hdiv -> FEEC HDiv-VIM
        if backend == "hdiv":
            raise ValueError(
                "demag_backend='hdiv' needs a mesh-backed soft iron built via "
                "radia.SoftIron(mesh, mu_r=/bh_table=); this body is mesh-less.  "
                "Build it via radia.SoftIron or radia.SoftIron.")
        if "method" not in kwargs and len(args) < 4:
            # The legacy C++ relaxation path retained only its symmetric LU
            # method.  Supply that default here as well as in the native ABI so
            # an older extension binary cannot reintroduce the retired method=1.
            kwargs["method"] = 0
        return _cpp_Solve(*args, **kwargs)                  # PM / legacy non-soft-iron C++ path


if "Field" in globals():
    _cpp_Field = globals()["Field"]

    def Field(obj, *args, **kwargs):   # noqa: F811  (HDiv BDM1/BDM2 field dispatch)
        """Evaluate Radia fields.

        Solved mesh-backed HDiv-VIM objects are evaluated from their full
        BDM1/BDM2 fields by persistent C++ charge-field kernels.  A multi-body
        container sums every registered body plus its ordinary Radia sources.
        Other Radia objects call the ordinary C++ ``Field`` unchanged.

        Wrap large batches in ``ngsolve.TaskManager()`` for parallel evaluation.
        Calls outside a task region run serially.
        """
        if isinstance(obj, SoftIron):
            return obj.field(*args, **kwargs)
        if isinstance(obj, MagnetizationSource):
            return obj._evaluate(*args, **kwargs)
        if isinstance(obj, dict):
            from radia.vim._field_batch import field_from_result
            return field_from_result(obj, *args, **kwargs)
        try:
            from radia.vim import _radsolve
            record = _radsolve.field_solution_for(obj)
        except Exception:
            record = None
        if record is not None:
            if kwargs or len(args) != 2:
                raise TypeError("rad.Field(HDiv): expected Field(obj, field_type, points)")
            import numpy as _np
            from radia.vim._field_batch import field_from_solution, magnetization_from_solution
            field_type, points = args
            field_type = str(field_type).lower()
            pts = _np.asarray(points, dtype=float)
            single = pts.ndim == 1
            pts2 = pts.reshape(-1, 3)
            results = record.get("results")
            if results is None:
                results = (record["result"],)
            h_iron = field_from_solution(results[0], pts2)
            for result in results[1:]:
                h_iron = h_iron + field_from_solution(result, pts2)
            source_obj = record.get("source_object")
            if field_type in ("h", "hx", "hy", "hz"):
                value = h_iron
                if source_obj is not None:
                    value = value + _np.asarray(_cpp_Field(source_obj, "h", pts2), float).reshape(-1, 3)
            elif field_type in ("b", "bx", "by", "bz"):
                magnetization = magnetization_from_solution(results[0], pts2)
                for result in results[1:]:
                    magnetization = magnetization + magnetization_from_solution(result, pts2)
                value = (4.0e-7 * _np.pi) * (h_iron + magnetization)
                if source_obj is not None:
                    value = value + _np.asarray(_cpp_Field(source_obj, "b", pts2), float).reshape(-1, 3)
            elif field_type == "m":
                value = magnetization_from_solution(results[0], pts2)
                for result in results[1:]:
                    value = value + magnetization_from_solution(result, pts2)
            else:
                raise NotImplementedError(
                    "rad.Field on an HDiv-VIM solution supports b/h/m and Cartesian components; "
                    f"{field_type!r} has no BDM1/BDM2 field contract"
                )
            if len(field_type) == 2 and field_type[1] in "xyz":
                value = value[:, "xyz".index(field_type[1])]
            if single:
                return float(value[0]) if value.ndim == 1 else value[0]
            return value
        return _cpp_Field(obj, *args, **kwargs)


if "FieldCoefficient" in globals():
    _cpp_FieldCoefficient = FieldCoefficient

    def FieldCoefficient(radia_obj, field_type="b", *args, **kwargs):
        """Build an NGSolve coefficient from a Radia field source."""
        if isinstance(radia_obj, MagnetizationSource):
            if args or kwargs:
                raise TypeError("A prescribed magnetization coefficient takes a field selector")
            return radia_obj._coefficient(field_type)
        if isinstance(radia_obj, dict):
            from radia.vim._field_batch import coefficient_from_result
            return coefficient_from_result(radia_obj, field_type, *args, **kwargs)
        if isinstance(radia_obj, SoftIron):
            if radia_obj._dimension == 2:
                if args or kwargs:
                    raise TypeError("Planar field coefficients do not accept mapping options")
                return radia_obj._coefficient_planar(field_type)
            if radia_obj._spatial_solver is not None:
                if radia_obj.result is None:
                    raise ValueError("Solve SoftIron before building a field coefficient")
                selector = str(field_type).lower()
                solved = radia_obj.result
                coefficient = FieldCoefficient(solved, selector, *args, **kwargs)
                applied = radia_obj._cached_applied_field
                if applied is not None and selector in {"h", "hx", "hy", "hz"}:
                    from ngsolve import CoefficientFunction
                    if not isinstance(applied, CoefficientFunction):
                        applied = CoefficientFunction(tuple(applied))
                    coefficient = coefficient + (applied if selector == "h" else applied["xyz".index(selector[1])])
                return coefficient
            from radia.vim import _radsolve
            from radia.vim._field_batch import field_coefficient_from_solution

            record = _radsolve.field_solution_for(radia_obj._solved_object)
            if record is None:
                raise ValueError("Solve SoftIron before building a field coefficient")
            selector = str(field_type).lower()
            if selector not in {"h", "hx", "hy", "hz"}:
                raise NotImplementedError("3D SoftIron coefficients support H and its components")
            coefficients = iter(record["results"])
            result = field_coefficient_from_solution(next(coefficients), *args, **kwargs)
            for body in coefficients:
                result = result + field_coefficient_from_solution(body, *args, **kwargs)
            if source := record.get("source_object"):
                result = result + _cpp_FieldCoefficient(source, "h")
            for source in radia_obj._spatial_magnets:
                result = result + FieldCoefficient(source, "h")
            return result if selector == "h" else result["xyz".index(selector[1])]
        return _cpp_FieldCoefficient(radia_obj, field_type, *args, **kwargs)


if "SolverConfig" in globals():
    _cpp_SolverConfig = globals()["SolverConfig"]

    def SolverConfig(**kwargs):   # noqa: F811  (adds demag_backend on top of the C++ SolverConfig)
        """Unified solver config.  Adds the demag_backend selector ("hdiv" | "auto", see
        SetDemagnetizationBackend); nonlinear LU-state options such as relax_param,
        newton_method, and keep_magnetization pass through to the C++ SolverConfig.
        HDiv, PEEC, and BEM compression settings belong to their solver APIs."""
        if "demag_backend" in kwargs:
            SetDemagnetizationBackend(kwargs.pop("demag_backend"))
        if kwargs:
            _cpp_SolverConfig(**kwargs)


from ._radia_pybind import _test_delete_registry_object, _test_reset_registry as _reset_native_registry


def _test_reset_registry():
    """Reset the native registry and its Python-owned solve state in tests."""
    from .vim import _radsolve

    _radsolve.clear_registry()
    _reset_native_registry()


# Intent-based user-facing API (2-layer API; see CLAUDE.md "Reduce Proprietary API Surface").
# radia.SoftIron("yoke.vol", mu_r=) exposes the HDiv-VIM soft-iron path behind one
# .vol-driven object; the Hexahedron/... primitives become an internal representation detail.
from .soft_iron import SoftIron  # noqa: E402,F401
from .magnet import MagnetBox  # noqa: E402,F401
from .planar_charges import Circle as Circle  # noqa: E402,F401

if "Force" in globals():
    _cpp_Force = Force

    def Force(obj, surface, *, time_average=False):
        """Integrate Maxwell stress on a rectangular or planar circular surface."""
        if isinstance(surface, Circle):
            from .planar_charges import _circle_stress, _maxwell_force
            return _circle_stress(_maxwell_force, obj, surface, time_average=time_average)
        if time_average:
            raise NotImplementedError("Time-averaged stress requires a planar Circle")
        return _cpp_Force(obj, surface)


def Torque(obj, surface, *, time_average=False, samples=1440):
    """Integrate torque per unit length about a circle in the xy plane.

    A callable source supplies H in A/m at the sampled points. Set
    time_average=True for peak-amplitude phasors.
    """
    from .planar_charges import _circle_stress, _maxwell_torque
    if callable(obj) and not isinstance(obj, MagnetizationSource):
        if not isinstance(surface, Circle):
            raise NotImplementedError("A field callback requires a planar Circle")
        from .vim._vim2d import _integrate_circle_torque

        sample_count = int(samples)
        if sample_count != samples or sample_count < 8:
            raise ValueError("Torque requires at least eight circle samples")
        return _integrate_circle_torque(obj, surface.radius, sample_count,
                                        surface.center, time_average=time_average)
    if samples != 1440:
        raise NotImplementedError("Explicit sample count requires an H field callback")
    return _circle_stress(_maxwell_torque, obj, surface, time_average=time_average)


from .force_ngsolve import AirGapTorque  # noqa: E402,F401
from .lamination import LaminatedEffectivePermeability  # noqa: E402,F401

# Register the HYPRE-free H1 AMG name in every fresh NGSolve process.
from . import _preconditioners  # noqa: E402,F401


from .planar_materials import PrandtlIshlinskiiMaterial


def SolveHysteresis(mesh, h_steps, play=None, material=None, *, leaf=64, **kwargs):
    """Solve a magnetic field history on a planar or 3D mesh."""
    if any(name.startswith("_") for name in kwargs):
        raise TypeError("SolveHysteresis cannot accept private solver options")
    if isinstance(mesh, SoftIron):
        if leaf != 64:
            raise TypeError("Set leaf when constructing a reusable SoftIron body")
        return mesh._solve_history(h_steps, play, material, **kwargs)
    if mesh.dim == 2:
        from .planar_hysteresis import _solve_hysteresis_demag
        if play is not None or not isinstance(material, PrandtlIshlinskiiMaterial):
            raise NotImplementedError("Planar hysteresis requires a uniaxial PrandtlIshlinskiiMaterial")
        if leaf != 64:
            raise ValueError("The planar dense solver does not use leaf size")
        return _solve_hysteresis_demag(mesh, material, h_steps, **kwargs)
    if mesh.dim != 3:
        raise NotImplementedError("Hysteresis requires a planar or 3D mesh")
    from .vim._hysteresis import SolveHysteresis as solve_hdiv
    return solve_hdiv(mesh, h_steps, play, material, leaf=leaf, **kwargs)


from .vim._magnetization_source import MagnetizationSource  # noqa: E402,F401
