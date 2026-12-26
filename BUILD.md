# Radia Build Guide

Radia's production native build targets Windows x64 and Python 3.12.
The Linux HPC source-build paths use x86 Intel LLVM/MKL or aarch64 GCC/NVPL; see
[Linux HPC builds](docs/compilation/linux-hpc.md) for setup and verification status. The Windows build
uses MSVC, the exact NGSolve/Netgen versions pinned in `pyproject.toml`, and the
Intel MKL files installed into the selected Python environment by `mkl-devel`.

## Quick Start

Create or activate a Python 3.12 virtual environment, then install the native
build inputs into that environment:

```powershell
python -m pip install --upgrade pip
python -m pip install ngsolve-radia==6.2.2608.post2003 netgen-mesher-radia==6.2.2608.post2003 `
  "mkl-devel>=2026,<2027" pybind11==3.0.2 nanobind==3.1.0 ninja cmake build wheel
pwsh -NoProfile -ExecutionPolicy Bypass -File .\Build.ps1 -Rebuild -Test -BuildJobs 1
```

`Build.ps1` uses the `python` selected on `PATH`. Do not point CMake at one
Python installation while importing the result from another.

## Build Targets

| Command | Purpose |
|---|---|
| `.\Build.ps1` | Incremental native build |
| `.\Build.ps1 -Rebuild` | Clean configure and build |
| `.\Build.ps1 -RadiaOnly` | Main `_radia_pybind` extension only |
| `.\Build.ps1 -AxiFemOnly` | Fast axifem C++ iteration |
| `.\Build.ps1 -CudaMexOnly` | Explicit CUDA MEX bridge (independent radia-simulink toolchain) |
| `.\Build.ps1 -Test` | Build, source import check, and focused pytest |

The listed `*Only` switches select separate build paths. `-InstallToSitePackages` is
for an intentional local installation test; editable development normally
loads the extensions from this checkout.

Radia consumes checked `.vol` files without requiring Cubit. The optional
Cubit-to-Netgen converter is built from `src/cubit_to_netgen` (see its
`README.md`) and ships as `radia.cubit_to_netgen`; the external export worker
imports it after initializing headless Cubit. Nothing is installed into Cubit.

## Toolchain Contract

- Visual Studio Build Tools 2022 / MSVC 14.44 with the x64 toolchain are required.
- Python 3.12 is the supported wheel ABI.
- NGSolve and Netgen must match the exact pins in `pyproject.toml`.
- The checked adapter toolchain uses `pybind11==3.0.2` and `nanobind==3.1.0`.
- `mkl-devel>=2026,<2027` provides headers, import libraries, and runtime DLLs.
- MATLAB is required only for MEX and Simulink native targets.

The selected Python environment's `Library` directory is the first MKL search
location. An explicitly set `MKLROOT` is a fallback for a controlled external
installation. There is no hard-coded oneAPI installation path.

On Windows, the official NGSolve wheel owns its OpenBLAS dependency; Radia's
dense kernels independently use MKL. Radia does not replace that wheel dependency.
This Windows arrangement does not define the Linux source-build provider policy.

Linux dependency source builds must use the same selected MKL/NVPL provider as Radia; resolve each version
from the pinned NGSolve package metadata.
Radia's HACApK and dense native kernels use MKL on x86 or NVPL on aarch64; direct FE solves explicitly
use NGSolve SparseCholesky, with no PARDISO fallback. These are separate native
dependencies; Radia does not replace or bundle the user's NumPy implementation.

## MATLAB and MEX

Reusable numerical kernels are exported as independently callable MEX
functions. Level-2 MATLAB S-Functions provide readable Simulink ports,
lifecycle, sample-time behavior, and diagnostics on top of those kernels.
A complete C/C++ MEX S-Function is reserved for a measured real-time,
zero-copy, generated-code, or native-lifecycle requirement.

Use checked `uint64` handles for long-lived native objects. The registry must
validate type, generation, ownership, and liveness; public APIs never expose a
raw pointer. Test the standalone MEX ABI independently before the Simulink
lifecycle tests.

## Wheel Build

Build a local wheel without publishing it:

```powershell
pwsh -NoProfile -ExecutionPolicy Bypass -File .\Build_Wheel.ps1
```

Wheel creation fails on the first packaging error and preserves the log tail.
Retries belong at the infrastructure/job level only after the failure has been
classified as transient.

Native outputs are not committed or copied directly to another machine. CI and
release workflows retain artifacts built from the exact checked commit; wheels
and versioned GitHub Release packages are the distribution boundary.

## CI Build

Windows CPU wheel CI runs on GitHub-hosted `windows-2022`. Each job creates an
isolated virtual environment, installs the repository pins and `mkl-devel`, and
builds from the checked commit. The Windows build host runs scoped CPU builds
and tests before push. Its CUDA checks compile and link with MATLAB-bundled
nvcc 12.8 targeting sm_80.

Normal source CI runs only compact regression tests affected by changed paths.
Solver benchmarks, machine comparisons, convergence studies, and publication
evidence belong to `validation_test/` and run explicitly on development/build host or compute-host.

## Troubleshooting

### Wrong Python ABI

```powershell
python --version
python -c "import sys,struct; print(sys.executable); print(struct.calcsize('P')*8)"
```

Confirm Python 3.12 x64, remove `build-msvc`, and rebuild with that interpreter
active.

### NGSolve or Netgen mismatch

```powershell
python -c "import importlib.metadata as m; print(m.version('ngsolve-radia')); print(m.version('netgen-mesher-radia'))"
```

Both versions must match `pyproject.toml`. Rebuild every extension that links
their C++ ABI after either pin changes.

### MKL not found

```powershell
$mklVersion = python -c "from importlib.metadata import version; print(version('mkl'))"
python -m pip install --force-reinstall "mkl-devel==$mklVersion"
python -c "import pathlib,sys; print(pathlib.Path(sys.prefix) / 'Library')"
```

That `Library` directory must contain `lib\mkl_rt.lib` and
`bin\mkl_rt.3.dll`. Set `MKLROOT` only when deliberately using another checked
MKL installation.

### Native import failure

Inspect the imported path and dependency versions before copying files:

```powershell
python -c "import radia; print(radia.__file__)"
python -m pip show radia ngsolve-radia netgen-mesher-radia mkl
```

For an editable-source mismatch, use the `verify-deploy` skill. For a release,
use `release-quad`; do not repair an ABI mismatch with a direct `.pyd` drop.
