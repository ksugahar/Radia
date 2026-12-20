# Netgen and NGSolve fork lanes

Each fork qualifies and releases its own artifacts before Radia takes a new
dependency. Build and validate Netgen first. The NGSolve source records the exact
Netgen commit and its Python package requires the corresponding published
Netgen wheel. Radia changes its pins only after both releases are available.

## Standalone lifecycle

1. Develop and run scoped CPU checks on the CPU development host.
2. After access approval, develop and validate CUDA on Wisteria-A outside CI using a
   source- and ABI-matched Linux SDK.
3. Build and test CPU wheels on GitHub-hosted `windows-2022` with MSVC 14.44
   and record build, test and artifact identity at the exact fork commit.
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

Radia explicitly selects sparsecholesky. Every fork wheel disables UMFPACK
and PARDISO. Use Intel icx/icpx with oneMKL on Linux x86_64 and MSVC
on Windows. The Wisteria-A GPU toolchain is to be confirmed after access approval.
Declare the BLAS/LAPACK provider and integer ABI in the build profile. For
user-ordered large upstream changes, use GCC on Type I for compatibility
builds only. These builds are excluded from distribution.

## TaskManager

Radia-owned MEX kernels never include, link or use TaskManager directly.
NGSolve consumers inherit TaskManager through the installed wheel libraries.
Keep the NGSolve dependency and the Radia-owned kernels separate when
checking the final link.

## Windows profiles

- **win-cpu-dev**: MSVC 14.44 and the MSVC C++ runtime, oneMKL LP64 for
  Radia, sequential MKL with one thread, wheel-selected SIMD, no CUDA target,
  matching CPU fork wheels, and the native CPU test tier.
