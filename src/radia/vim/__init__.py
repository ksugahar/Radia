"""radia.vim -- HDiv-type VIM demag operator.

The FEEC H(div) BDM production demag path: a SYMMETRIC demag
operator N = B^T G B whose loop modes are field-null by construction (de Rham), giving mu_r-independent
convergence with no hand-crafted loop-star.

This is the PRODUCTION home for the validated HDiv-VIM core.  Canonical docs:
docs/hdiv_vim/README.md; roadmap:
docs/hdiv_vim/PRODUCTIONIZATION.md.

Public API (NGSolve-aligned validated solve primitives):
  Solve(mesh, mu_r=/bh_table=, H_ext=.., B_r=..)
      -> the production one-call HDiv-VIM demag solve.  This is the preferred method-level entry,
         matching the NGSolve convention that solve/operator objects use short CamelCase names inside
         their owning namespace.  Scalar recoil mu_r plus a constant/spatial B_r selects the level-2
         linear permanent-magnet law.
  radia.SoftIron(mesh, order=1|2, ...) for repeated loads
      -> persistent 3D solve object for load sweeps, history, and coupled
         bodies.  It owns the HDiv space and geometry-only ChargeGram; result
         dictionaries contain no reusable-operator handle.
  SolveHysteresis(mesh, h_steps, play=(K, eta, f_k_tables), order=1|2)
      -> quasi-static B-input hysteresis stepping on the SAME BDM charge Gram: the chi-free
         H-matrix is built ONCE and reused by every step / nonlinear iteration.  BDM1 keeps
         element-average states; BDM2 uses NGSolve IntegrationRuleSpace quadrature states.
         Committed material states advance only after each converged step.
         EnergyStopMaterial supplies the production C++ vector B-input Stop law for hard magnets;
         explicit state supports irreversible demagnetization, recoil, restart, and persistent
         final-field evaluation.
  DemagOperator(HDiv(mesh, order=1), intorder=, eps=)
      -> an ngsolve.bem-style operator.  `.mat` is the H-matrix-backed NGSolve BaseMatrix
         N = B^T G B, which composes with NGSolve solvers / BlockMatrix exactly like ngsolve.bem's
         SingleLayerPotentialOperator.  `.DemagFactor(M_cf)` -> the demag factor (~1/3).
  ChargeGram(HDiv(mesh, order=1), ...)
      -> (B, G, M_mass), the charge map, charge-Gram H-matrix, and HDiv mass used by DemagOperator.
         For a broken-HDiv cyclic material sector, pass
         internal_interfaces=True, cyclic_periodic_boundaries=(min,max), and
         the rotational image arrays.  This pairs Q1 or curved-Q2 HEX
         surface-charge jumps; it is deliberately different from Solve's
         conforming Periodic(HDiv) trace.
  radia.MagnetizationSource(mesh, M_given, order=1)
      -> a fixed/given magnetization L2-projected into its own HDiv space, with a persistent native C++
         H-field CoefficientFunction for coupling to a separate soft-iron Solve.
  SolveCoupled([CoupledBody(...), ...])
      -> block Gauss-Seidel coupling for independent linear-recoil PM and linear/nonlinear
         iron spaces.  Each geometry-only ChargeGram is built once and reused.
  SolveCoupledHysteresis(history_bodies, bodies, h_steps)
      -> one or more stateful EnergyStop/Play PMs plus independent
         linear/nonlinear bodies.  Each outer trial restarts every body from
         its committed history; only the converged all-body state commits.

Permanent-magnet levels are canonical: (1) MagnetizationSource fixed/given M,
(2) Solve with recoil mu_r+B_r, (3) PlayHysteresisMaterial, and
(4) EnergyStopMaterial.  They are physical model levels, not compatibility aliases.
  radia.SoftIron(mesh_or_path, mu_r=/bh_table=, order=1|2)
      -> method-layer constructors for mesh-backed Radia soft iron.  For ordinary user code prefer the
         user-intent API `rad.SoftIron(geometry, mu_r=...).solve(...)`.  When `rad.Solve(..., image=...)`
          is used on a SoftIron, `rad.Field(iron, ...)` evaluates the solved BDM field and its reflected
          IMA contributions directly; `M_avg_reduced` is the
         reduced-domain diagnostic and `M_avg` is the physical full-domain average.  Unconstrained explicit
         full-solve `rad.Field` parity is a separate 10-eps validation target, not a percent-level tolerance.
  radia.Solve(...) on a 2D mesh
      -> the 2D planar tri/quad layer.

NOTE: the production HDiv-VIM solve requires Radia's C++/pybind core for the
charge Gram, persistent matrix/solvers, prescribed-source field CF, and batch
field evaluator; Python declares the NGSolve spaces and forms.
"""
import inspect as _inspect

from . import _nonlinear  # noqa: F401
from ._vim import (  # noqa: F401  (ngsolve.bem-style operator + .mat)
    DemagOperator,
    H1HodgeDemagOperator,
    build_charge_gram as _charge_gram_impl,
    MeshConformityReport,
)
from ._periodic_seam import CheckPeriodicSeamOrientation, RenumberPeriodicSeam  # noqa: F401  (Periodic(HDiv) seam contract)
from ._hysteresis import (  # noqa: F401  (B-input hysteresis stepping: ONE Gram build, per-step W-CG)
    EnergyStopMaterial,
)
from ._envelope_stop import EnvelopeStopVector3D  # noqa: F401
from ._coupled import (  # noqa: F401
    CoupledBody,
    CoupledHistoryBody,
    solve_coupled_hysteresis as _solve_coupled_hysteresis_impl,
    solve_coupled as _solve_coupled_impl,
)
from ._capabilities import HDivCapability, HDivCapabilities  # noqa: F401
from ._eddy_hybrid import (  # noqa: F401  (reduced HCurl/T + surface-Omega/SIBC eddy-current VIM primitives)
    SkinDepth,
    EddySIBCApplicability,
    EddyTracePolynomialDim,
    EddyParentOrderLedger,
    SampledCurrentBasis,
    SampledCurrentMagneticField,
    SampledMagnetizationBasis,
    VolumeCurrentBasis,
    MagnetizationBasis,
    SurfaceOmegaBasis,
    EddyFaceTopology,
    EddyConductorGraphEdge,
    EddyConductorCycle,
    EddyConductorGraph,
    EddyMeshTopology,
    EddyDofPolicy,
    EddyReductionPlan,
    EddyBubbleDecomposition,
    EddyBubbleHCurlBasis,
    HCurlCellFamilyInventory,
    EddyBubbleReduction,
    NgsolveHCurlCellFamilies,
    ClassifyNgsolveEddyTopology,
    NgsolveEddyDofPolicy,
    NgsolveEddyBubbleReduction,
    NgsolveEddyBubbleHCurlBasis,
    NgsolveBridgeCycleCurrentBasis,
    SampleNgsolveVectorCFs,
    NgsolveVolumeCurrentBasis,
    NgsolveHCurlVectorPotentialPort,
    NgsolveMagnetizationBasis,
    NgsolveHDivMagnetizationBasis,
    HDivMultipolePortSet,
    HDivLocalPolynomialPortSet,
    PlanarHarmonicPortSet,
    HarmonicPorts,
    NgsolveHDivLocalPolynomialTrainingPorts,
    NgsolveHDivExternalFieldRHS,
    HDivMMMReducedSolution,
    HDivMMMReducedModel,
    NgsolveHDivMMMReduction,
    HDivMMMResponseReduction,
    NgsolveHCurlCurlBasis,
    NgsolveSurfaceOmegaBasis,
    NgsolveMatrixToDense,
    NgsolveVectorToArray,
    NgsolveCouplingDofMasks,
    ResponseBasis,
    EVRSBasis,
    CompressHCurlResponseInCurrentGram,
    BlockKrylovBasis,
    NgsolveBlockKrylovBasis,
    NgsolveOperatorBlockKrylovBasis,
    NgsolveStaticCondensedBlockKrylovBasis,
    SampledLaplaceInteraction,
    HACApKSampledInteraction,
    SampledHACApKOperator,
    ReducedInteractionMatrix,
    NGSolveProjectedOperator,
    NGSolveProjectedInteraction,
    CoupledReducedOperator,
    CurrentMagneticFluxDensitySamples,
    MagnetizationCurrentCoupling,
    EVRSTMethodAlgebra,
    ReducedPortAdmittance,
    ReducedPortImpedance,
    SharedMeshMaterialModel,
    HCurlVIMHDivMMMSolution,
    CoupledHDivEVRSSystem,
    CoupledHDivHybridVIMSystem,
    MixedGalerkinHDivHybridVIMSystem,
    HCurlVIMHDivMMMSystem,
    CoupleHDivMagnetizationToEVRS,
    CoupleHCurlVIMWithHDivMMM,
    CoupleHybridVIMWithHDivMMM,
    CoupleEddyBubbleHCurlBasisWithHDivMMM,
    MixedGalerkinOrthogonalization,
    SurfaceImpedanceGram,
    LocalESIMSurfaceLUT,
    LocalESIMSurfaceModel,
    LocalESIMSurfaceSolution,
    CoupledHDivHCurlLocalESIMSolution,
    HybridVIMSystem,
    AssembleHybridVIM,
    AssembleSurfaceImpedanceGram,
    BuildLocalESIMSurfaceLUT,
    ValidateLocalESIMSurfaceLUT,
    SolveLocalESIMSurfaceVIM,
    SolveCoupledLocalESIMSurfaceVIM,
    TopologyAwareHybridVIM,
    NgsolveTopologyAwareHybridVIM,
    NgsolveEddyBubbleHybridVIM,
    NgsolveHCurlVIMHDivMMM,
    NgsolveBDMEddyBubbleVIM,
    SkinImpedance,
    SIBCAdmittanceTail,
    SIBCSchurTerminationImpedance,
    SIBCSchurTerminationAdmittance,
    ExternalVectorPotentialRHS,
)
from ._hcurl_tet_interaction import (  # noqa: F401
    HCurlHMatrixOperator,
    HCurlTetVolumeInteraction,
    HCurlCellVolumeInteraction,
    HCurlVolumeInteraction,
    SampleNgsolveHCurlCellSubtetVelocities,
)
from ._hcurl_planar_interaction import (  # noqa: F401
    HCurlPlanarVolumeInteraction,
)
from ._eddy_foster import (  # noqa: F401
    HCurlEddyFosterModel,
    HCurlEddyFosterModelFromVIM,
)
from ._slab_eddy import (  # noqa: F401  (exact 1-D HDiv-MMM/HCurl-eddy validation reduction)
    ConductiveSlab,
    ParallelSlabExactResponse,
    RefineParallelSlabReduced,
    SlabSurfaceModel,
    SolveParallelSlabReduced,
)


def ChargeGram(*args, **kwargs):
    """NGSolve-style charge-Gram builder for an HDiv finite element space.

    Returns ``(B, G, M_mass)``.
    """
    return _charge_gram_impl(*args, **kwargs)


def LatticeChargeGram(fes, *, Backend, ByteLimit, Precision=None):
    """Prepare the symmetric order-one Cartesian HEX charge Gram.

    The caller owns the NGSolve TaskManager. The result is (B, G, M_mass).
    G applies the physical charge operator through matvec_sym.
    ``Precision`` is "fp32" (default) or "fp64" on the GPU. The CPU is always FP64.
    """
    import operator

    from ._lattice import _build_lattice_charge_gram

    if Backend not in ("cpu", "gpu"):
        raise ValueError("LatticeChargeGram Backend must be 'cpu' or 'gpu'")
    bytes_available = operator.index(ByteLimit)
    if bytes_available <= 0:
        raise ValueError("LatticeChargeGram ByteLimit must be positive")
    if Backend == "gpu":
        from radia.backends import LoadGPUBackend

        return LoadGPUBackend("hdiv_gpu").LatticeChargeGram(
            fes, ByteLimit=bytes_available, Precision="fp32" if Precision is None else Precision)
    if Precision not in (None, "fp64"):
        raise ValueError("LatticeChargeGram Backend='cpu' supports Precision='fp64' only")
    return _build_lattice_charge_gram(fes, bytes_available)


def LatticeSolve(mesh, *, Backend, ByteLimit, **kwargs):
    """Solve the order-one Cartesian HDiv material problem using the lattice Gram."""
    import operator

    from ._solve import hdiv_demag_solve

    if Backend != "cpu":
        raise ValueError("LatticeSolve currently supports Backend='cpu'")
    byte_limit = operator.index(ByteLimit)
    if byte_limit <= 0:
        raise ValueError("LatticeSolve ByteLimit must be positive")
    if mesh.dim != 3 or kwargs.get("order", 1) != 1:
        raise ValueError("LatticeSolve requires a 3D order-one Cartesian HDiv space")
    unsupported = {
        "image", "image_cyclic", "image_cyclic_alternating", "cyclic_periodic_boundaries",
        "curve_order", "far_quad", "hex_glpair_n", "hex_glpair_affine_n",
        "newton_compensated_memory_mb", "exact_dense_memory_mb", "gram_backend",
        "_operator_cache", "_lattice_byte_limit",
    } & kwargs.keys()
    if unsupported:
        raise ValueError(f"LatticeSolve does not accept {', '.join(sorted(unsupported))}")
    return hdiv_demag_solve(
        mesh, gram_backend="lattice-fft", _lattice_byte_limit=byte_limit, **kwargs,
    )


def SolveCoupled(*args, **kwargs):
    """Mutually coupled independent HDiv bodies with cached ChargeGrams."""
    return _solve_coupled_impl(*args, **kwargs)


def SolveCoupledHysteresis(*args, **kwargs):
    """Stateful PM plus independently meshed linear/nonlinear HDiv bodies."""
    return _solve_coupled_hysteresis_impl(*args, **kwargs)


for _new, _old in [
    (ChargeGram, _charge_gram_impl),
    (SolveCoupled, _solve_coupled_impl),
    (SolveCoupledHysteresis, _solve_coupled_hysteresis_impl),
]:
    _signature = _inspect.signature(_old)
    _new.__signature__ = _signature.replace(parameters=[
        parameter for parameter in _signature.parameters.values()
        if not parameter.name.startswith("_")
    ])

from ._hdiv_material_operator import PrepareHDivMaterialOperator
from .lattice_topology import OptimizeLatticeShape, VerifyLatticeShape

__all__ = [
    "PrepareHDivMaterialOperator", "OptimizeLatticeShape", "VerifyLatticeShape",
    "MeshConformityReport",
    "DemagOperator", "H1HodgeDemagOperator", "ChargeGram", "LatticeChargeGram", "LatticeSolve",
    "EnergyStopMaterial",
    "EnvelopeStopVector3D",
    "CoupledBody", "SolveCoupled",
    "CoupledHistoryBody", "SolveCoupledHysteresis",
    "HDivCapability", "HDivCapabilities",
    "SkinDepth", "EddySIBCApplicability",
    "EddyTracePolynomialDim", "EddyParentOrderLedger",
    "SampledCurrentBasis", "SampledCurrentMagneticField",
    "SampledMagnetizationBasis",
    "VolumeCurrentBasis", "MagnetizationBasis", "SurfaceOmegaBasis",
    "EddyFaceTopology", "EddyConductorGraphEdge", "EddyConductorCycle",
    "EddyConductorGraph", "EddyMeshTopology", "EddyDofPolicy",
    "EddyReductionPlan", "EddyBubbleDecomposition", "EddyBubbleHCurlBasis",
    "HCurlCellFamilyInventory",
    "EddyBubbleReduction",
    "ClassifyNgsolveEddyTopology", "NgsolveEddyDofPolicy", "NgsolveEddyBubbleReduction",
    "NgsolveHCurlCellFamilies",
    "NgsolveEddyBubbleHCurlBasis",
    "NgsolveBridgeCycleCurrentBasis", "SampleNgsolveVectorCFs", "NgsolveVolumeCurrentBasis",
    "NgsolveHCurlVectorPotentialPort",
    "NgsolveMagnetizationBasis", "NgsolveHDivMagnetizationBasis",
    "HDivMultipolePortSet", "HDivLocalPolynomialPortSet", "PlanarHarmonicPortSet",
    "HarmonicPorts", "NgsolveHDivLocalPolynomialTrainingPorts",
    "NgsolveHDivExternalFieldRHS", "HDivMMMReducedSolution", "HDivMMMReducedModel", "NgsolveHDivMMMReduction",
    "HDivMMMResponseReduction",
    "NgsolveHCurlCurlBasis", "NgsolveSurfaceOmegaBasis",
    "NgsolveMatrixToDense", "NgsolveVectorToArray", "NgsolveCouplingDofMasks",
    "ResponseBasis", "EVRSBasis", "CompressHCurlResponseInCurrentGram",
    "BlockKrylovBasis", "NgsolveBlockKrylovBasis",
    "NgsolveOperatorBlockKrylovBasis", "NgsolveStaticCondensedBlockKrylovBasis",
    "SampledLaplaceInteraction", "HACApKSampledInteraction",
    "SampledHACApKOperator", "ReducedInteractionMatrix", "HybridVIMSystem",
    "SurfaceImpedanceGram", "AssembleSurfaceImpedanceGram",
    "LocalESIMSurfaceLUT", "LocalESIMSurfaceModel", "LocalESIMSurfaceSolution",
    "CoupledHDivHCurlLocalESIMSolution",
    "BuildLocalESIMSurfaceLUT", "ValidateLocalESIMSurfaceLUT",
    "SolveLocalESIMSurfaceVIM", "SolveCoupledLocalESIMSurfaceVIM",
    "NGSolveProjectedOperator",
    "NGSolveProjectedInteraction", "CoupledReducedOperator",
    "HCurlHMatrixOperator", "HCurlTetVolumeInteraction", "HCurlCellVolumeInteraction",
    "HCurlVolumeInteraction",
    "SampleNgsolveHCurlCellSubtetVelocities",
    "HCurlPlanarVolumeInteraction",
    "HCurlEddyFosterModel", "HCurlEddyFosterModelFromVIM",
    "CurrentMagneticFluxDensitySamples", "MagnetizationCurrentCoupling",
    "EVRSTMethodAlgebra", "ReducedPortAdmittance", "ReducedPortImpedance",
    "SharedMeshMaterialModel", "HCurlVIMHDivMMMSolution",
    "CoupledHDivEVRSSystem", "CoupledHDivHybridVIMSystem",
    "MixedGalerkinHDivHybridVIMSystem",
    "HCurlVIMHDivMMMSystem",
    "CoupleHDivMagnetizationToEVRS", "CoupleHCurlVIMWithHDivMMM",
    "CoupleHybridVIMWithHDivMMM",
    "CoupleEddyBubbleHCurlBasisWithHDivMMM",
    "AssembleHybridVIM", "TopologyAwareHybridVIM", "NgsolveTopologyAwareHybridVIM",
    "NgsolveEddyBubbleHybridVIM", "NgsolveHCurlVIMHDivMMM",
    "NgsolveBDMEddyBubbleVIM",
    "SkinImpedance", "SIBCAdmittanceTail",
    "SIBCSchurTerminationImpedance", "SIBCSchurTerminationAdmittance",
    "ExternalVectorPotentialRHS",
    "ConductiveSlab", "ParallelSlabExactResponse",
    "SlabSurfaceModel", "SolveParallelSlabReduced",
    "RefineParallelSlabReduced",
    "_nonlinear", "_vim", "_solve", "_radsolve", "_hysteresis",
]
