"""Radia's NGSolve-based acoustic application and validation lane.

Acoustic Helmholtz scattering is an APPLICATION lane built on ngsolve.bem (the
Helmholtz kernel), NOT part of the Laplace-only radia core (see the "Green's
Function: Laplace Kernel Only" policy).  This subpackage holds the analytic
partial-wave sphere-scattering references ported from the readable MATLAB
acoustic FEM/BEM teaching lane (matlab-acoustic-fembem), used as the gold
standard for validating numerical acoustic BEM (ngsolve.bem) solves -- the
"Complement NGSolve" strategy: NGSolve/ngsolve.bem provide the numerical
Helmholtz FEM/BEM, radia.acoustics provides the analytic truth to check them.

Validated 3-way (validation_test/acoustics/): Python analytic == MATLAB analytic
to ~1e-14, and analytic == ngsolve.bem numerical (soft sphere) to ~2e-5.

Public API (readable SciPy analytical references, intentionally not native):
  SoftSphereScattering     -- sound-soft (p = 0)
  RigidSphereScattering    -- sound-hard (dp/dn = 0)
  FluidSphereScattering    -- penetrable fluid sphere (Anderson 1950)
  ElasticSphereScattering  -- solid elastic sphere (Faran 1951)

Submodules (need NGSolve / ngsolve.bem, import explicitly):
  radia.acoustics.fsi        -- elastic fluid-structure interaction coupled solve
                                (NGSolve VectorH1(order=p) interior + spherical DtN
                                exterior); fsi.FluidStructureInteractionDirichletToNeumannSolve, fsi.BuildSphereMesh.
  radia.acoustics.cq         -- Lubich convolution-quadrature time-domain sound-soft
                                BEM (ngsolve.bem Helmholtz single layer at complex
                                kappa); cq.ConvolutionQuadratureSoftSphereScattering,
                                cq.ComputeSoftSphereScatteringAtComplexWaveNumber.

The analytical references remain outside Radia's C++/pybind11/MEX kernels so
they provide an implementation-independent check of the numerical solvers.
"""

from .scattering import (
    SoftSphereScattering,
    RigidSphereScattering,
    FluidSphereScattering,
    ElasticSphereScattering,
)

__all__ = [
    "SoftSphereScattering",
    "RigidSphereScattering",
    "FluidSphereScattering",
    "ElasticSphereScattering",
]
