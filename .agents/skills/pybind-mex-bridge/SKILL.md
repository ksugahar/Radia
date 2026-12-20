---
name: pybind-mex-bridge
description: Port Radia and NGSolve pybind11 interfaces to the shared MATLAB MEX and translate orchestration to MATLAB while preserving native kernels and numerical parity.
---

# pybind11 to MEX

MATLAB exposes no Netgen API through MEX or the Python bridge. Generate or edit meshes externally (Cubit via radia_mcp.cubit or build123d + Netgen in Python), run check-vol with the label contract, and load the checked .vol via NGSolve. nglib remains an internal SDK/NGSolve dependency.

MEX required on CPU and CUDA for matrix assembly, the assembled matrix and the solve that consumes it. Use thin wrappers and keep H-matrices, sparse matrices, factors and preconditioners resident on the selected backend behind checked handles. No Python round trip or CPU/GPU matrix transfer. Test parity against the Python route; timing is diagnostic for these units. For remaining routes, including model setup, pre/post-processing and ROM construction outside this matrix chain, apply the measured route-selection rule and retain explicit Python for third-party packages.

For routes outside the matrix chain, default to MEX wherever feasible and no slower than Python on the same workload. Record cold start, warmed median, transfer costs and end-to-end MATLAB/Simulink timings for both routes in the plan. Use the single explicit Python bridge where MEX measures slower, a third-party Python package is required, or the port is pending. Allow minimal shared C++ changes where a port requires them. Keep Netgen unexposed and the approved 0.1.5 scope and criteria intact.

A MEX entry is a thin wrapper over shared C++/CUDA and the fork SDK. It marshals arguments, manages checked uint64 handles, translates errors and selects the explicit backend. Keep solver logic in the shared implementation and avoid duplicating it in MEX or MATLAB.

Use the Python bridge explicitly at initialization, update or batch boundaries. Record the backend and raise on failure. Choose in-process or out-of-process by measuring cold start, warm execution and transfers. The four approved 0.1.5 routes retain their existing backends.

1. Inventory each public Python entry. Identify its CPU and CUDA kernels and
   the Python orchestration separately. Establish the CPU port and its parity
   first, then port CUDA through the same `radia_mex(command, backend, ...)`
   gateway. The CUDA MEX release stage is paused (2026-12-08) until an
   affordable GPU host exists. Since 2026-12-10 the build host builds the
   CUDA MEX for its workstation GPU (sm_75) for small agreement tests
   against the CPU MEX and the Python CPU oracle and, after Wisteria-A access approval, for GPU-only tuning timings
   (never against CPU); never released.
   The Python GPU route validated in the historical GB200 campaign is its port source. Feed portable lessons back to the
   Flow2 skills.
   An unavailable CUDA kernel blocks only the CUDA stage. If a kernel
   or Python-free SDK entry is missing, record the affected stage.
   Apply the same timing rule to FOM construction and forms. Reuse existing
   native kernels for MEX adapters.
2. Keep bindings thin. Adapt types, shapes, sparse layout, errors and
   checked `uint64` lifetimes. Use versioned HDF5 for exchange and checked
   `.vol` or `.sol` for NGSolve data. NGSolve owns FE semantics and native
   state. CPU calls use the approved thread policy and create no CUDA context.
   CUDA calls run explicitly and never fall back to CPU or Python.
3. Build the release CPU MEX and toolbox on the build host with the approved
   Python-free fork SDK (no released CUDA MEX while its release stage is paused). Link the shared core objects once per
   build; if both adapters are built together, verify their linker inputs.
   Record source, SDK, artifact and loaded DLL paths and hashes in private
   receipts. Scan for private paths.
4. Compare identical inputs with the pinned, verified public Radia Python
   5.5.x wheel in isolated CI; record the exact version and wheel SHA-256. CPU results from the same kernel
   must agree bitwise at one thread. When a MATLAB rewrite changes floating-
   point operation order, propose a case-specific tolerance for user approval.
   Apply the user-approved CUDA criteria,
   including true residual for solves and fixture-specific error limits for
   FMM. When an oracle is missing, record the gap and the independent check
   used; the 3x3 CSR-PCG CPU case has an analytic reference. In fresh MATLAB,
   collect GPU context evidence for each backend.
5. Test bad arity, type and shape, wrong/stale handles, repeated lifecycle,
   failure cleanup and unload. A failed call must preserve valid state and
   release only its owned resources. Reuse the standalone command from the
   Simulink block. Record timings separately for cold and warm runs, including
   transfers. Timings are diagnostic.

Use CSR-PCG for explicit dispatch and cleanup, complex filament fields for CPU
bitwise parity, IC for CUDA handle and residual checks, and Fld for checked
CPU/CUDA field parity and FMM work evidence. Keep fast contracts in `tests/`
and source-bound numerical evidence in `validation_test/`.

Next build: keep large state native behind checked handles and generate the C Matrix API boundary from one definition; audit R2018a, in-place outputs, allowed copy/callback calls, and one layout-conversion boundary.
