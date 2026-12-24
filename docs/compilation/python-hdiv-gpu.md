# Experimental Python HDiv-MMM CUDA build preparation

`radia._gpu.hdiv_gpu.PreparedHDivNonlinear` owns the Python GPU workflow. The shared
numerical sources live once in `packages/radia-gpu/native/hdiv`. The plain
`radia_hdiv_device` MEX links the nvcc object compiled for `_hdiv_cuda` at the
same commit, without mexcuda; `packages/radia-simulink/tools/build_hdiv_mex.py`
builds it and the radia-simulink wheel stages it. Python never imports
`radia_simulink`. `prepare_hdiv_device_setup` returns primitive NGSolve tables
and vectors, and every Gram, charge, evaluation and mass operator is built on
the device for the affine, curved P2 and hex families.

This is a development build route, not a release or numerical acceptance.
HDiv-MMM development changes require a new build of the exact source commit;
previous binaries and acceptance records do not qualify a new revision.
No performance testing is part of this preparation.

## Isolated Linux/aarch64 build

This section documents the historical aarch64 route. The Wisteria-A
GPU toolchain is to be confirmed after access approval.

Use an isolated clean checkout and job environment with the package metadata's
exact NGSolve/Netgen pins and CUDA 12.8 pip runtime dependencies. Build the CPU
modules for that same commit first with `tools/build_linux.py`. The optional
GPU builder uses the installed SDK's CMake package and ABI for its **host-only**
material staging; nvcc compiles the device translation unit separately, without
NGSolve TaskManager or MEX headers.

Only an explicitly admitted resource frame may execute these commands. The
admission JSON names the exact `source_sha`, nonempty `owner`, and
`gpu_build_approved: true`; supply its independently recorded SHA256.

```sh
python packages/radia-gpu/build_python_gpu.py --components _hdiv_cuda \
  --cuda-root "$CUDA_ROOT" --host-compiler "$HOST_CXX" --architectures 100 \
  --output "$JOB_ROOT/hdiv-gpu" --admission "$ADMISSION" \
  --admission-sha256 "$ADMISSION_SHA256"
```

For the historical aarch64 route the reviewed host compiler is GCC
11.5, nvcc is CUDA 12.8, and the target is sm_100. Use the installed Netgen
wheel's headers rather than another pybind11 SDK. Missing or ambiguous SDK
metadata fails. CMake and Ninja are required; nothing installs or downloads
packages. Runtime libraries are exact-pin pip-owned files; the toolkit supplies
compile headers/tools, not a runtime fallback.

Outputs include the ABI-suffixed `_hdiv_cuda` module, a minimal `.build.json`,
and private command/SDK receipts. Stage the module and public receipt under the
isolated checkout's `src/radia` for an admitted smoke. CPU and GPU provenance
must identify the same clean source and hash-correct binary. No shared editable
installation is replaced. A build receipt is not evidence of GPU execution.

## Before a later basic GPU smoke

Supply a checked `.vol`, its label contract, a checked-mesh receipt, its externally
approved SHA256 and the approved provenance manifest. On the build role,
`tools/prepare_hdiv_mesh_receipt.py` executes the installed
`radia.vol_check` with strict labels and default quality checks. It binds
the installed checker's version and RECORD hash, exact argv, NGSolve version,
mesh and contract bytes, and the exact emitted report bytes. Its proposed
provenance file requires independent approval before consumption.

The consumer requires no checker installation and has no live-check fallback.
It verifies the approved receipt and snapshots the mesh and contract before any
workflow-owned NGSolve import, FE staging, GPU native import or construction,
CUDA context creation, or mesh-dependent operation. Later operations reuse the
identical snapshotted bytes. Importing the parent `radia` package may already
initialize CPU libraries; this is not a pre-import validation guarantee.
Unbound sibling CAD, changed options, failed checks, warnings, or mismatched
artifact/provenance/runtime identities fail before workflow initialization.
NGSolve owns FE preparation under the caller's `TaskManager`. Select
`backend="gpu"` explicitly; unsupported state or CUDA failures raise without a
CPU fallback. Reuse the existing small component input, independent CPU oracle
and unchanged thresholds. Kernel execution, CPU/GPU numerical parity, full GPU,
whole-package HDiv-MMM, topology optimization and performance remain separate
unverified steps for this source revision.

See the [targeted API ownership audit](../api_inventory/API_SURFACE_2026-10-29_HDIV_GPU.md).


The Windows distribution ships a CPU wheel built on GitHub-hosted
`windows-2022`. The Windows build host can compile and link CUDA for sm_80 with
MATLAB-bundled nvcc 12.8. GPU development and validation run on Wisteria-A after
access approval. Linux GPU wheels await access approval and build qualification on Wisteria-A. Build receipts record the target
architectures. Runtime acceptance requires separate execution evidence.
