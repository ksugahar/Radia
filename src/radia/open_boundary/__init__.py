# -*- coding: utf-8 -*-
"""radia.open_boundary -- exact exterior DtN open boundaries.

A radia CORE method (ships in the radia wheel; pure Python on numpy/scipy).  For a
SEPARABLE truncation (sphere / circle) `dtn_exact` evaluates the EXACT exterior
Dirichlet-to-Neumann symbol per multipole -- a reverse-Bessel rational function in
s (wave) or q = sqrt(s) (magneto-quasistatic eddy / diffusion) -- together with its
reverse-Bessel roots in the appropriate frequency variable and a passive
pole-residue (Foster-form) fit of the sqrt(s) diffusion memory. `kelvin_dtn` BUILDS the
DtN of a non-separable or material exterior by Kelvin-transformed FEM and reduces
it over a band with a low-degree rational fit.

Read the `dtn_exact` module docstring for the SCOPE (where this beats a CFS-PML and
where it does NOT) and the prior art (Grote-Keller / Hagstrom-Warburton).  See
docs/open_boundary/OPEN_BOUNDARY_MAP.md for the open-boundary selector.

Quick start::

    import radia.open_boundary as ob
    # exact eddy/diffusion DtN of multipole n=2 at a sphere R0, s = i*omega
    g = ob.EddyDirichletToNeumann(2, 1j * 50.0, R0=0.1, mu_sigma=4e-7 * 3.14159 * 1e6)
    # Reverse-Bessel q-plane roots; not diffusion physical-time ODE rates:
    poles = ob.CompanionPoles(2)

"""
from .dtn_exact import (  # noqa: F401
    ReverseBesselTheta,
    ReverseBesselRoots,
    EddyDirichletToNeumann,
    ComputeEddyDirichletToNeumannRationalCoefficients,
    WaveDirichletToNeumann,
    CompanionPoles,
    FitPassivePolesForSquareRootLaplaceResponse,
    EvaluateSquareRootPoles,
)
from .kelvin_dtn import (  # noqa: F401
    KelvinFiniteElementRadialDirichletToNeumann,
    KelvinDirichletToNeumannMatrix,
    SteklovSpectrum,
    BandRationalFit,
)

__all__ = [
    # dtn_exact -- exact closed-form separable DtN
    "ReverseBesselTheta",
    "ReverseBesselRoots",
    "EddyDirichletToNeumann",
    "ComputeEddyDirichletToNeumannRationalCoefficients",
    "WaveDirichletToNeumann",
    "CompanionPoles",
    "FitPassivePolesForSquareRootLaplaceResponse",
    "EvaluateSquareRootPoles",
    # kelvin_dtn -- Kelvin-built material-aware / non-separable DtN
    "KelvinFiniteElementRadialDirichletToNeumann",
    "KelvinDirichletToNeumannMatrix",
    "SteklovSpectrum",
    "BandRationalFit",
]

from .dtn_continued_fraction import ContinuedFractionStages, EvaluateContinuedFraction
__all__ += ["ContinuedFractionStages", "EvaluateContinuedFraction"]
