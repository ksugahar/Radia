# Netgen and NGSolve fork lanes

Each fork qualifies and releases its own artifacts before Radia takes a new
dependency. Build and validate Netgen first. The NGSolve source records the exact
Netgen commit and its Python package requires the corresponding published
Netgen wheel. Radia changes its pins only after both releases are available.

## Standalone lifecycle

1. Develop and run scoped CPU checks on the CPU development host.
2. Develop CUDA on the Windows GPU validation host. Netgen reuses its CPU
   native artifact for NGSolve CUDA when the compiler, architecture and ABI
   match. Only builds with CUDA code require a separate CUDA build.
3. Run CPU and applicable GPU CI on the validation host at the exact fork
   source commit. Record build, test and artifact identity.
4. Independently verify the receipts before publishing the standalone
   `netgen-mesher-radia` and `ngsolve-radia` distributions and release assets.
5. Deploy the released dependencies to the CPU development host. Build Flow2
   lab wheels from the released sources. Flow2 results inform development and
   lab deployment and do not gate publication.

Keep upstream fixes reviewable with minimal reproductions and regression
tests. Drop the fork implementation when the corresponding upstream change
passes those tests. Rebuild Radia after any dependency pin move because its
native extensions link the NGSolve C++ ABI.

## Wheel SDK

Use the headers, libraries and CMake exports installed by the matching Netgen
and NGSolve wheels. Record the wheel hashes when staging the environment and
build from that environment. Validate OCC meshing, pickle, native numerical
contracts and relocatable build consumers against the installed wheels.

Keep Radia's explicit sparsecholesky selection. Fork wheels use NGSolve's
upstream default inverse and enable UMFPACK. Use GCC for Linux fork builds,
with the BLAS/LAPACK provider and integer ABI declared in the build profile.

## TaskManager

Radia-owned MEX kernels never include, link or use TaskManager directly.
NGSolve consumers inherit TaskManager through the installed wheel libraries.
Keep the NGSolve dependency and the Radia-owned kernels separate when
checking the final link.

## Windows profiles

- **win-cpu-dev**: MSVC 14.44 and the MSVC C++ runtime, oneMKL LP64 for
  Radia, sequential MKL with one thread, wheel-selected SIMD, no CUDA target,
  matching CPU fork wheels, and the native CPU test tier.
- **win-gpu**: MSVC 14.44 for host code and CUDA 12.8 for device code, oneMKL
  LP64 for Radia's CPU operations, sequential MKL for CPU validation,
  wheel-selected host SIMD, explicitly selected CUDA architecture, matching
  CUDA fork wheels, and CPU plus GPU validation tiers.
