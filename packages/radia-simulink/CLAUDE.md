# Claude Code - radia-simulink Package Policy

Package rules for `packages/radia-simulink` (radia-simulink distribution, MATLAB/Simulink and MEX). They extend the repository root policy (`AGENTS.md`/`CLAUDE.md`), which still applies in full.

## Build and execution
- radia first: build C++/.cu kernels and shared host control once with CMake/nvcc; develop via pybind11 and link the same objects/library from plain mex/matlab_add_mex. mexcuda is retired; no fallback. Share domain data, validation/errors and lifecycle; bindings adapt ABI/types/memory/handles. `radia` owns EM; `radia-simulink` depends one-way; no MATLAB runtime in `radia`. Preserve same-kernel pybind11/MEX bitwise and CPU/GPU user-tolerance parity with independent physical validation. See [CUDA policy](docs/induction_heating/CUDA_VALIDATION.md).
- MEX may use NGSolve-inherited DLLs, host control; Radia-owned MEX kernels never include, link or use TaskManager; MATLAB schedules host, CUDA device; judge bounded OpenMP by parity, transfer-inclusive time. [Forks](docs/operations/ngsolve-fork-lanes.md). The MEX gateway, as caller, may own NGSolve TaskManager regions around NGSolve-owned assembly, matrix application and AMS calls, and may call shared Radia C++ kernels that open their own region, as Python does, with the thread count set by the MEX and recorded; code written only for MEX never includes, links or uses TaskManager.
- `radia-simulink` is Windows-only: its CPU MEX is built, reviewed, accepted and deployed from the build host; there is no GPU build until an affordable GPU host exists (user 2026-12-08; the CUDA MEX route is paused, not deleted). Prove CPU/GPU agreement on small publishable cases before scaling; backend names are not speedup evidence. Data is HDF5 only (schema/version, SI units, index base, labels, dtypes, UTF-8) plus NGSolve `.vol`/`.sol`; no MAT. Validate readers/writers above 2 GB, never split. Claim GPU portability only after validated architecture/PTX compatibility and a rebuild per OS/MATLAB ABI.

## MATLAB And Simulink
- Use MathWorks' official MATLAB MCP Server and Simulink Agentic Toolkit; record stable tool versions and regression-test upgrades. MATLAB Engine sessions never waive Toolkit model-edit, check, save/reopen or diagnostic gates. Close only owned sessions.
- A tracked production `.slx` passes read, edit, check, save, close and reopen on the exact path; never patch SLX ZIP/XML directly. Public model-authored UI text is English; mojibake, broken wiring or unresolved blocks block release.
- Production blocks are readable, user-customizable Level-2 MATLAB S-Functions; reusable kernels remain independently callable standalone MEX functions. Native objects use checked `uint64` handles; never expose raw pointers.
- radia-simulink ports radia and NGSolve routes to thin CPU/CUDA MEX wherever the MEX route is not slower than Python (2026-12-01); Python remains through one explicit bridge where MEX would be slower, where third-party Python packages are required, or until a port lands. Netgen is not exposed to MATLAB. Backend selection is explicit and recorded, and failures raise.
- Production models require typed ports, masks, sample-time semantics, dependency checks, lifecycle tests, numerical checks and durable `run.log`/`result.json`. Spatial runs emit checked Gmsh `.msh` v4.2 artifacts.

## CI
MATLAB-capable runners use a MATLAB-authenticated interactive account and pass an Engine startup/calculation/shutdown check in the actual runner context; never a MATLAB runner service.
