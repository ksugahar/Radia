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

## Shared native SDK

For each supported Windows flavor, compile the OCC-enabled native DLLs once,
then use those DLLs in both the Python distribution and MATLAB SDK. Python
bindings link as adapters. Require matching shared DLL SHA-256 and full export
tables, no direct or delay-loaded Python imports in SDK DLLs and MEX, and a
relocated CMake consumer. Validate pickle, OCC meshing, native numerical
contracts and MATLAB payloads against the packaged artifacts.

## MEX + CUDA build

The MEX GPU lane is a **MEX + CUDA build**. MSVC builds the MEX through
`matlab_add_mex`. The MEX links the SDK's `ngscudalib`, which links the CUDA
runtime and NVRTC bundled with MATLAB (`cudart`, `nvrtc`) and the NVIDIA
driver library (`nvcuda`), which comes with the driver, not with MATLAB.
Kernels are compiled at run time by NVRTC. MATLAB's `mexcuda` command is not
used.

A MEX initialises the GPU backend itself, without Python:
`ngs_cuda::InitCUDA`, `ngs_cuda::InitCudaDevice` and `ngla::InitCuLinalg`.

## TaskManager

Radia-owned MEX kernels never include, link or use TaskManager directly.

The four fork lanes above are the only exception. Their CPU lanes need
NGSolve's TaskManager, so `libngsolve`, `ngscudalib` and every MEX linked to
them carry it as an inherited dependency (TaskManager symbols come from
`ngcore`). This does not allow a Radia-owned kernel to call TaskManager.

## BLAS and LAPACK

Use the declared oneMKL LP64 interface for the shared Windows fork build.
Keep the compiler definitions, import libraries and headers from that build
with the SDK. Recheck the integer ABI when linking a MATLAB consumer.

## Evidence

Record exact source commits, dependency versions, build and validation run
IDs, wheel and SDK hashes, and test results. Preserve build and link checks
as separate evidence. Record a GPU result for the binding, artifact and device
used by the test.
