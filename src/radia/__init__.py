# Radia Python package
# This module re-exports all symbols from the C++ extension module (_radia_pybind.pyd)
# so that 'import radia' works correctly when installed via pip
#
# Module naming: The C++ extension is named '_radia_pybind' (with underscore) so that
# 'import radia' uses this Python package with __init__.py, which then imports
# from _radia_pybind. This follows NGSolve's pattern.
#
# Native bindings:
# All bindings use nanobind and share the runtime of the installed NGSolve.

__version__ = "6.0.0"

# DLL loader for Windows
# MKL DLLs are installed via pip dependency (mkl>=2026,<2027)
# at {sys.prefix}/Library/bin/ (following NGSolve pattern)
import os
import sys
from ._constants import MU0
from ._region_names import exact_pattern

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

# Import all symbols from the nanobind C++ extension module (_radia_pybind.pyd)
try:
    from ._radia_pybind import *
except ImportError as e:
    raise ImportError(
        "Failed to import radia nanobind module (_radia_pybind.pyd). "
        "Ensure the package was built correctly with Build.ps1 before installation. "
        f"Package directory: {_package_dir}"
    ) from e

from . import _object_state

_object_state.install(Object, Compound)

# ESIM (Effective Surface Impedance Method) for induction heating analysis
# Import convenience functions for ESIM workpiece creation
from .esim_cell_problem import (
    ESIMCellProblemSolver,
    BHCurveInterpolator,
    ComplexPermeabilityInterpolator,
    ESITable,
    GenerateEffectiveSurfaceImpedanceTableFromBHCurve,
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

        if "obj" in kwargs:
            if args:
                raise TypeError("Solve got the object twice")
            args = (kwargs.pop("obj"),)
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
        from radia.vim import _radsolve
        registered = _radsolve.is_registered(top)
        if registered:
            if not _radsolve.is_hdiv_eligible(top):
                raise ValueError(
                    "rad.Solve(auto): every mesh-backed soft iron must be HDiv-VIM eligible "
                    "(pure tet/hex/wedge only).")
            for name in ("prec", "max_iter", "method"):     # options of the native relaxation, unused here
                kwargs.pop(name, None)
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
        _object_state.values_changed()
        return _cpp_Solve(*args, **kwargs)                  # PM / legacy non-soft-iron C++ path


def _radsolve_module():
    """The HDiv dispatcher when it is loaded. No soft iron can be registered before that."""
    return sys.modules.get("radia.vim._radsolve")


def _solved_parts(obj):
    solver = _radsolve_module()
    return solver.solved_parts(obj) if solver is not None and isinstance(obj, Object) else None


def _check_classic_source(value, name):
    import operator

    solver = _radsolve_module()
    if solver is not None:
        solver.reject_solved_iron(value, name)
    if not isinstance(value, Object):
        try:
            operator.index(value)
        except TypeError:
            raise TypeError(f"radia.{name} requires a radia.Object or an integer object handle") from None


_cpp_ExportFieldSources = ExportFieldSources


def ExportFieldSources(obj):
    """Capture an immutable classic B/H source snapshot."""
    _check_classic_source(obj, "ExportFieldSources")
    return _cpp_ExportFieldSources(obj)


def _kelvin_coefficient(native):
    class Coefficient(native):
        def __new__(cls, *args, **kwargs):
            if args:
                _check_classic_source(args[0], native.__name__)
            elif "radia_obj" in kwargs:
                _check_classic_source(kwargs["radia_obj"], native.__name__)
            return super().__new__(cls, *args, **kwargs)
    Coefficient.__name__ = Coefficient.__qualname__ = native.__name__
    Coefficient.__module__ = __name__
    Coefficient.__doc__ = native.__doc__
    return Coefficient


KelvinRadiaVectorPotential = _kelvin_coefficient(KelvinRadiaVectorPotential)
KelvinRadiaFluxDensity = _kelvin_coefficient(KelvinRadiaFluxDensity)
KelvinRadiaFieldStrength = _kelvin_coefficient(KelvinRadiaFieldStrength)
KelvinRadiaScalarPotential = _kelvin_coefficient(KelvinRadiaScalarPotential)


if "Field" in globals():
    _cpp_Field = globals()["Field"]

    def Field(obj, *args, **kwargs):   # noqa: F811  (HDiv BDM1/BDM2 field dispatch)
        """Evaluate Radia fields.

        Solved soft iron is evaluated from its full BDM1/BDM2 solution, on its
        own or at any depth inside a Compound. A Compound sums the fields of
        what it holds now. The magnetization of each iron stays as solved: a
        source added or changed later, or another iron solved separately, does
        not act on it until they are solved together. Moving, copying or
        changing a solved iron raises an error until the new body is solved.
        Other Radia objects call the ordinary C++ ``Field`` unchanged.

        For uniformly magnetized tetrahedra, hexahedra, prisms and pyramids,
        the local magnetization at a face is the average of the two traces.
        A warped quadrilateral represents the two triangles along its
        shorter diagonal. At a numerical tie it represents the four
        triangles joining its edges to the mean of its vertices.
        At edges and vertices, each element contributes in proportion to
        the solid angle it occupies around the point.

        Wrap large batches in ``ngsolve.TaskManager()`` for parallel evaluation.
        Calls outside a task region run serially.
        """
        if isinstance(obj, SoftIron):
            return obj.Field(*args, **kwargs)
        if isinstance(obj, MagnetizationSource):
            return obj._evaluate(*args, **kwargs)
        if isinstance(obj, dict):
            from radia.vim._field_batch import field_from_result
            return field_from_result(obj, *args, **kwargs)
        parts = _solved_parts(obj)
        if parts is not None:
            def evaluate(field_type, points):
                return _radsolve_module().evaluate_field(parts, field_type, points, _cpp_Field)
            return evaluate(*args, **kwargs)
        return _cpp_Field(obj, *args, **kwargs)


    from .field_derivatives import FieldDerivatives  # noqa: E402,F401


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
            parts = _solved_parts(radia_obj._solved_object)
            if parts is None:
                raise ValueError("Solve SoftIron before building a field coefficient")
            result = _radsolve_module().field_coefficient(
                parts, field_type, _cpp_FieldCoefficient, *args, **kwargs)
            for source in radia_obj._spatial_magnets:
                result = result + FieldCoefficient(source, field_type)
            return result
        parts = _solved_parts(radia_obj)
        if parts is not None:
            return _radsolve_module().field_coefficient(
                parts, field_type, _cpp_FieldCoefficient, *args, **kwargs)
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

from .field_integral import ForceSurface, IntegrateField  # noqa: E402,F401


def Force(obj, surface, *, time_average=False):
    """Integrate Maxwell stress on a rectangular or planar circular surface."""
    if isinstance(surface, Circle):
        from .planar_charges import _circle_stress, _maxwell_force
        return _circle_stress(_maxwell_force, obj, surface, time_average=time_average)
    if time_average:
        raise NotImplementedError("Time-averaged stress requires a planar Circle")
    from .field_integral import Force as integrate
    return integrate(obj, surface)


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
