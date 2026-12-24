---
name: build
description: Build Radia Python or standalone MATLAB MEX artifacts from the selected checkout using current Build.ps1, without changing running editable installations.
---

# Build Radia

## Select the source and environment

- The build host builds and tests the Python CPU route (pybind11) as the
  pre-push check, and the MEX CPU route in the Simulink phase. CUDA is compiled
  there (MATLAB-bundled nvcc 12.8: sm_80, sm_75 for its workstation GPU, and sm_100 compile-only);
  small CPU/GPU result-agreement tests may run on that GPU in an isolated venv
  with the pinned pip NVIDIA CUDA 12.8 runtime. Workstation GPU-only tuning timings are permitted (variants of the same GPU route
  against each other, never against CPU; radia-gpu release notes may show them). No scale runs there.
  Hosted CI builds and tests the Windows (`windows-2022`) and manylinux x86_64 CPU wheels. From
  5.8.0 the Windows wheel bundles the CUDA parts (sm_75 + PTX); the exact wheel passes CPU/GPU
  agreement on the build host's workstation GPU before release. After access approval, Wisteria-A runs can provide
  development and performance evidence. The CUDA MEX
  release build is paused; the build host builds the CUDA MEX for its
  workstation GPU only for small CPU/GPU agreement tests (never released). Transfer reviewed source to an isolated checkout; recover
  artifacts/provenance to durable storage; never replace user runtimes.
- Read the selected checkout's AGENTS.md, Build.ps1 parameters, and relevant
  CMake targets. Do not redirect a clean worktree build into the shared WIP tree.
- Use PowerShell 7 (`pwsh`), not Windows PowerShell 5. Scratch belongs in
  `C:\temp`; build outputs remain in the chosen checkout's standard build dirs.
- For release verification, use a dedicated Python venv. Put its Scripts
  directory first on PATH for this invocation, and verify `python` resolves
  there. Install exact NGSolve/Netgen pins from that checkout's pyproject.toml,
  plus its current build dependencies. Obtain MKL headers/libraries from
  `mkl-devel`; do not bundle or replace the user's NumPy.
- Inspect CMakeCache.txt before reusing a build directory: source path,
  Python, NGSolve/Netgen and MKL must match this checkout and environment.
  Do not copy a cache or native binary from another branch to make it pass.
- Coordinate heavy compilation with active performance measurements. Use only
  the existing runner labels; do not create a runner or stop another task to
  free resources.

## Choose the narrow target

Run from the selected repository root:

```powershell
pwsh -NoProfile -File ./Build.ps1 -RadiaOnly
pwsh -NoProfile -File ./Build.ps1 -AxiFemOnly
# CUDA MEX: release build paused; build-host sm_75 build only for small agreement tests
```

Radia CPU execution uses Python/pybind11. Python GPU release qualification uses
small agreement tests on the build host workstation GPU. Wisteria-A is planned for GPU development, profiling, scale agreement and
timing outside CI, pending access approval. While access is pending, use the workstation GPU for small CPU/GPU agreement
checks and GPU-only tuning timings.
These switches are mutually exclusive. Use the one needed by the change.
Omitting them invokes the full build. Read current implementation before using
`-Rebuild` or `-Test`; neither is the default for a focused maintenance fix.
Use Build.ps1's current propagation paths, not historical .ccl/plugin recipes.

## Protect development installs

- Do not pass `-InstallToSitePackages` during isolated verification. Build
  success is not authorization to repoint editable sources or replace verified
  wheels on any host.
- Never bulk-kill Python, MCP, MATLAB or Cubit to unlock artifacts. Build into
  an isolated checkout and defer replacement of an in-use file.
- Check import origin, version and native ABI in a fresh process from the
  selected source. A plain global `import radia` may load another worktree.
- Run focused regression tests for the changed boundary. Native numerical and
  performance evidence belongs in validation_test with result JSON; do not
  launch the entire suite merely because compilation finished.
- Record source SHA, interpreter/runtime versions, target and artifact hashes.
  Follow release-quad for deployment; the build host runs a non-editable
  radia wheel rebuilt automatically from `main`, every other runtime consumes
  verified release wheels, and only radia-mcp stays editable on the build host.
  MCP client reconnection is separate from file installation.

## Other distributions

- MATLAB Optuna and Cubit export are built and released from their standalone
  repositories; this checkout consumes them only as pinned dependencies.
- EqnEdit64 is maintained and released in its independent repository.
- For ams inspect the current in-repository CMake integration. Do not
  use the retired standalone repository or copy DLLs into global site-packages.
