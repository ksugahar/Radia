"""Analytical formulas for electromagnetic field computation.

This package collects closed-form analytical expressions taken from the
review series

    若尾真治, 五十嵐一, 藤原耕二, 野口聡, 松尾哲司, 亀有昭久,
    "Useful Formulas of Analytical Integration in Electromagnetic Field
    Computations (Part 1..5)", IEE Japan Joint Technical Meeting on
    Static Apparatus and Rotating Machinery (SA / RM), 2002-2004.

Each module pins the corresponding equation numbers from the original
PDF series in its docstring so that future contributors can locate the
derivation. The formulas are reference implementations: priority is
correctness and traceability, not raw speed.

Modules
-------

Closed-form fields and global quantities:

ellipsoid          Rotational ellipsoid demag factor + torque
                   (Part 5, eq 39-44)
ac_locus           Major / minor axis of an AC vector locus
                   (Part 5, eq 29-37)
shielding          Static shielding factor of a magnetic shell
                   (Part 1, eq 23-24)
rect_magnet_2d     2D rectangular bar A_z, B_x, B_y (Part 2, eq 2-3)
plate_eddy         Thin rectangular-plate eddy current
                   (Part 1, eq 26-27)
cuboid_magnet_force  Force between two z-magnetised cuboid magnets
                   (Akoun & Yonnet, IEEE Trans. Magn. 20:1962, 1984)
spm_slotless_airgap  Slotless surface-magnet machine air-gap field
                   (Zhu, Howe, Bolte, Ackermann, IEEE Trans. Magn. 29:124, 1993)

Coil and line geometries:

solenoid_central   Rectangular cross-section solenoid central /
                   axial field via Fabri's form factor
                   (Part 4, eq 26-27)
three_phase_line   Three-phase straight-line and helical-line field;
                   triangle, planar, hexagon arrangements + far-field
                   asymptotes (Part 4 §5, Part 5 §3)

Eddy-current and AC analysis:

plate_eddy           Plate eddy current T_z, J + total dissipation P
                     (Part 1 §6.1 + Part 6 §3)
shielding            Static + thin-shell AC shielding factor; spherical
                     shell internal field (Part 1 §5, Part 6 §2,
                     Part 8 §2)
conductor_impedance  Planar surface impedance and full Bessel cylinder
                     AC impedance (Part 6 §4 + §5)
sphere_eddy          Complex magnetic polarizability of a solid conducting
                     permeable sphere in a uniform AC field (BVP closed
                     form; Wait 1951, Landau-Lifshitz sec. 59)

Numerics and special functions:

elliptic_integrals   K(k), E(k) Hastings polynomial approximations
                     (Part 3 §3, Tables 1-2)
gauss_legendre       Gauss-Legendre nodes and weights and convenience
                     integrators on a general interval (Part 3 §4)
adaptive_quadrature  Adaptive Gauss-Patterson with node reuse
                     (Part 9 §2, n=0..3)

Field averaging:

cuboid_average_field  Average B over a target box from a uniform-M
                      source box (Part 6 §7; closed-form C++ kernel
                      from sympy-derived G1, G2 antiderivatives,
                      v4.22.0+; method="numerical" fallback kept)

induction_heating     Canonical AC eddy-current Joule-loss formulas
                      from textbook references (Smythe, Landau-
                      Lifshitz, Jackson) -- not the Stafl 1967
                      transcription, see commit history (v4.23.0+)

rectangular_prism     Aharoni magnetometric demagnetization factors
                      and low-susceptibility average internal flux
"""

from .ellipsoid import (
    DemagnetizingFactorProlate,
    DemagnetizingFactorOblate,
    DemagnetizingFactorRotational,
    EllipsoidInternalField,
    EllipsoidTorque,
)
from .ac_locus import (
    AlternatingCurrentLocusAxes,
    AlternatingCurrentLocusAxesBatch,
)
from .shielding import (
    ShieldingFactorCylinder,
    ShieldingFactorSphere,
)
from .rect_magnet_2d import (
    RectangularMagnetTwoDimensionalVectorPotential,
    RectangularMagnetTwoDimensionalFluxDensity,
)
from .plate_eddy import (
    ComputePlateEddyCurrentVectorPotential,
    PlateEddyCurrentDensity,
)
from .solenoid_central import (
    ComputeFabriFormFactor,
    CentralField as SolenoidCentralField,
    ComputeSolenoidAxialField as SolenoidAxialField,
)
from .three_phase_line import (
    VectorPotentialZ,
    FieldXYPlane,
    TriangleFarFieldAmplitude,
    PlanarFarFieldAmplitude,
    HelicalNearFieldAmplitude,
    HelicalFarFieldAmplitude,
    TrianglePositions,
    PlanarPositions,
    HexagonPositions,
    BalancedThreePhaseCurrents,
    BalancedSixPhaseCurrents,
)
from .elliptic_integrals import (
    ComputeFirstKindEllipticIntegralHastingsP2,
    ComputeSecondKindEllipticIntegralHastingsP2,
    ComputeFirstKindEllipticIntegralHastingsP4,
    ComputeSecondKindEllipticIntegralHastingsP4,
)
from .gauss_legendre import (
    NodesWeights as GaussLegendreNodesWeights,
    integrate as GaussLegendreIntegrate,
    IntegrateTwoDimensional as GaussLegendreIntegrateTwoDimensional,
)
from .plate_eddy import PlateEddyDissipation
from .shielding import (
    ShieldingFactorSphereThinAlternatingCurrent,
    ShieldingFactorCylinderThinAlternatingCurrent,
    SphericalShellInternalField,
)
from .conductor_impedance import (
    skin_depth,
    PlanarSurfaceImpedance,
    DowellRectangularAlternatingCurrentImpedance,
    CylinderAlternatingCurrentImpedance,
    CylinderDirectCurrentResistance,
    CylinderInternalInductance,
)
from .sphere_eddy import SphereComplexPolarizability
from .adaptive_quadrature import (
    PattersonNodesWeights,
    AdaptiveIntegrate,
)
from .cuboid_average_field import AverageFluxDensityInBox, AverageDemagnetizingTensor
from .induction_heating import (
    CylinderAxialEddyLoss,
    ComputeCylinderAxialEddyLossAtSmallWaveNumberRadiusProduct,
    CylinderAxialEddyLossThinSkin,
)
from .rectangular_prism import (
    RectangularPrismDemagnetizingFactors,
    LinearPrismAverageFluxDensity,
)

__all__ = [
    # ellipsoid
    "DemagnetizingFactorProlate",
    "DemagnetizingFactorOblate",
    "DemagnetizingFactorRotational",
    "EllipsoidInternalField",
    "EllipsoidTorque",
    # ac_locus
    "AlternatingCurrentLocusAxes",
    "AlternatingCurrentLocusAxesBatch",
    # shielding
    "ShieldingFactorCylinder",
    "ShieldingFactorSphere",
    # rect_magnet_2d
    "RectangularMagnetTwoDimensionalVectorPotential",
    "RectangularMagnetTwoDimensionalFluxDensity",
    # plate_eddy
    "ComputePlateEddyCurrentVectorPotential",
    "PlateEddyCurrentDensity",
    # solenoid_central
    "ComputeFabriFormFactor",
    "SolenoidCentralField",
    "SolenoidAxialField",
    # three_phase_line
    "VectorPotentialZ",
    "FieldXYPlane",
    "TriangleFarFieldAmplitude",
    "PlanarFarFieldAmplitude",
    "HelicalNearFieldAmplitude",
    "HelicalFarFieldAmplitude",
    "TrianglePositions",
    "PlanarPositions",
    "HexagonPositions",
    "BalancedThreePhaseCurrents",
    "BalancedSixPhaseCurrents",
    # elliptic_integrals
    "ComputeFirstKindEllipticIntegralHastingsP2",
    "ComputeSecondKindEllipticIntegralHastingsP2",
    "ComputeFirstKindEllipticIntegralHastingsP4",
    "ComputeSecondKindEllipticIntegralHastingsP4",
    # gauss_legendre
    "GaussLegendreNodesWeights",
    "GaussLegendreIntegrate",
    "GaussLegendreIntegrateTwoDimensional",
    # plate_eddy (extension)
    "PlateEddyDissipation",
    # shielding (extensions)
    "ShieldingFactorSphereThinAlternatingCurrent",
    "ShieldingFactorCylinderThinAlternatingCurrent",
    "SphericalShellInternalField",
    # conductor_impedance (Part 6 §4-§5)
    "skin_depth",
    "PlanarSurfaceImpedance",
    "DowellRectangularAlternatingCurrentImpedance",
    "CylinderAlternatingCurrentImpedance",
    "CylinderDirectCurrentResistance",
    "CylinderInternalInductance",
    # sphere_eddy (conducting permeable sphere in a uniform AC field)
    "SphereComplexPolarizability",
    # adaptive_quadrature (Part 9 §2)
    "PattersonNodesWeights",
    "AdaptiveIntegrate",
    # cuboid_average_field (Part 6 §7 -- closed-form C++ kernel + numerical fallback)
    "AverageFluxDensityInBox",
    "AverageDemagnetizingTensor",
    # induction_heating (canonical AC cylinder eddy-loss formulas, v4.23.0+)
    "CylinderAxialEddyLoss",
    "ComputeCylinderAxialEddyLossAtSmallWaveNumberRadiusProduct",
    "CylinderAxialEddyLossThinSkin",
    # rectangular_prism (Aharoni magnetometric reference)
    "RectangularPrismDemagnetizingFactors",
    "LinearPrismAverageFluxDensity",
]
