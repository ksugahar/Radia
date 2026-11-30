# radia-simulink

Breaking source migration, not a published or accepted new-name wheel.
Historical 0.1.x releases and measurements below belong to the retired
distribution and do not certify this distribution. CPU mexcuda execution and direct Python GPU
bindings are separate implementation/acceptance work, not completed by renaming.
The experimental CSR adapter now has explicit CPU/GPU source routes and bounded
component tests; this does not certify a release wheel or the other solvers.
No old-name package, import or CLI compatibility is provided.

Independent GPU distribution from the Radia monorepo: MATLAB CUDA MEX
kernels and readable Simulink blocks.
Python CPU electromagnetic execution remains in `radia` (pybind11/NGSolve).
Explicit CPU/GPU routes and optional direct Python GPU bindings now have
bounded component validation. Each distributed native payload still requires
its own qualification; renaming alone does not establish acceptance.
`radia-mcp` is the AI operation interface. Neither package is required merely
to locate and use the installed GPU MATLAB files.

The 0.1.5 release adds experimental GPU IC(0)-PCG with retained factors
and `radia.gpu.HCurlICSystem`. CUDA performs the fixed-shift numerical
factorization; cuSPARSE performs the forward and transpose triangular solves.
CUDA performs symbolic factor analysis. Host code controls iteration. The published 0.1.4
wheel remains unchanged. A100 comparison is pending while that host is shut
down; build-host measurements are numerical diagnostics, not formal timing.
See `validation_test/ic_cuda` for accuracy, lifecycle and scaling evidence.

Version 0.1.4 contains FP64 CUDA CSR Jacobi-PCG, a Simulink block for the same
kernel and experimental FP64 assembled-operator AMS and its versioned
HDF5 exchange, bounded HDiv-MMM and Laplace FMM operators. This does not certify
arbitrary production AMS, ICCG, general HDiv-MMM, or migration of the older CPU
MEX application models.
The experimental AMS also includes sparse nonlinear affine-tetrahedron assembly
and a resident CUDA AMS hierarchy. Its
manufactured monotone-material verification does not certify measured steel or
arbitrary nonlinear devices. See the sparse study in validation_test/ams_cuda.
There is no CPU solver fallback.

`radia.gpu.HCurlSystem` retains the affine linear HCurl matrix, source vector,
and AMS hierarchy across solves. Geometry, boundary labels,
reluctivity and gauge mass remain fixed; `CurrentScale` changes only the
source amplitude. Construct a new system when any fixed input changes.
Nonlinear materials continue to use `radia.gpu.solveHCurl` and its resident
hierarchy updates. Supported HCurl geometry is first-order affine tetrahedra.
The AMS iteration keeps curvature control on the GPU and caches bounded
small coarse actions. Independent CPU comparisons, true residuals and
transfer-inclusive tuning evidence are documented in
[the FEM tuning study](../../validation_test/ams_cuda/FEM_TUNING.md).

FMM accuracy depends on the geometry and selected settings. The candidate's
independent scalar/dipole check uses `Order=8, Separation=2`; its measured
relative error is 1.64e-9. The same case at separation 1.5 gave 2.42e-8 and
does not meet the stable publication gate of 1e-8. Defaults are unchanged.
These bounds apply to the declared case, not arbitrary inputs; the separation-2
setting has no formal speed acceptance yet.

## Python solver ABI environments

The CPU `radia` distribution retains its exact NGSolve and Netgen 6.2.2607
pins. The optional `radia-simulink[gpu]` Python HDiv route requires NGSolve
6.2.2608 and native payloads built for that ABI. These two dependency sets
cannot coexist in one Python environment: use separate virtual environments
and explicit artifact boundaries for independent CPU validation. Do not force
installation with `--no-deps`, replace a solver DLL, or load both solver ABIs
in one process. The GPU user route does not require a CPU `radia` solve.
The base MATLAB/MEX distribution has no Python solver dependency; selecting
`[coupling]` adds `radia` and does not make it compatible with `[gpu]`.

This HDiv candidate does not migrate the CPU `radia` release to 2608.
Existing CPU validation artifacts built with 2608 remain evidence of their
recorded ABI only; they do not certify a CPU release with 2607 metadata.
A CPU ABI migration requires its own dependency, exporter compatibility,
native rebuild and release validation review.

## Install

Install the verified `.mltbx` in MATLAB R2026a. Use
`install_radia_simulink` to configure the bundled shared MEX and open the
library. CUDA execution requires Parallel Computing Toolbox and a compatible
NVIDIA driver. Check the SHA-256 published alongside the toolbox.

Call `radia.gpu.csrPCG` with zero-based int32 CSR row pointers/columns and FP64
GPU values, RHS and positive inverse diagonal for a symmetric positive-definite
system. The caller owns FE assembly
and the GPU arrays. The solver verifies the true residual and raises on invalid
inputs, unsupported state, breakdown or nonconvergence.

`radia.simulink.buildCudaPCGBlock` builds a typed Level-2 MATLAB S-Function
block. Matrix upload occurs at Start; each RHS upload and solution download
is explicit in the block. Simulink is optional for standalone MEX use.

## Removed capabilities

Standalone circuit-simulator parsing, conversion, execution, measurement, and
verification moved to a standalone repository at commit `bc9cce259dfd96409587452b97930e7208877738`.
Its migration map lists destination paths for the Python and MATLAB
implementations, tests, and fixtures.

| Capability | Disposition |
| --- | --- |
| Simulink–circuit co-simulation block and interval and closed-loop runners | Intentionally dropped. The runners require Radia's Simulink coupling. |
| Hysteretic circuit coupling | Intentionally dropped. Its block and state updates require the Radia coupling implementation. |
| PID and Optuna example | Intentionally dropped. The model requires the removed co-simulation block and Radia Optuna integration. |
| RLC resonance and coil-shape optimization demo | Intentionally dropped. Its objective uses the removed circuit coupling and Radia optimization. |
| KiCad circuit block | Intentionally dropped. It targets the retired co-simulation interface. Generic KiCad SPICE netlist export remains available. |
| MATLAB circuit conversion and gate adapters | Intentionally dropped. They launched the former package-local Python circuit integration. |

## Build and release

The 0.1.5 release artifact is one Windows MATLAB toolbox (`.mltbx`) built
on A100 from a fixed source commit. It contains the shared CPU/CUDA MEX,
MATLAB entry points, and the Simulink library. The release scope is CSR-PCG,
complex filament fields, CUDA IC, and exterior cuboid Fld (CPU direct and
CUDA FMM).

The candidate uses the approved Python-free fork SDK and MATLAB's bundled
CUDA runtime. The A100 acceptance workflow verifies the toolbox SHA-256,
installs the toolbox in fresh MATLAB sessions, checks both backends, and
uninstalls it. The isolated public Radia Python wheel supplies CI comparison
results. The release workflow promotes the same verified toolbox to GitHub
Release after independent verification and approval.

See [the toolbox acceptance inputs](../../validation_test/radia_simulink/releases/README.md).
Older wheel-related records below document previous development runs.

GPU AMS is developed separately. HDiv-MMM is a subsequent evaluation target,
after solver/preconditioner parity: preserve NGSolve's FE ownership and validate
the electromagnetic formulation, nonlinear convergence and optimization outcome
against the Python CPU route. Report transfer-inclusive timing and peak memory;
neither successful PCG nor AMS alone certifies HDiv-MMM support.

## Experimental AMS and large numeric exchange

The HCurl production entry points assemble sparse matrices on the GPU.
`radia.gpu.HCurlSystem` builds its AMS hierarchy once for the affine operator.
`radia.gpu.solveHCurl` refreshes hierarchy values on the GPU as the Newton
tangent changes. `radia.gpu.HCurlICSystem` retains the GPU IC(0) factor for
multiple current scales. NGSolve supplies geometry and mapped basis data.
The separate AMS validation MEX contains CPU setup and matrix export for
independent comparisons. See [AMS validation](../../validation_test/ams_cuda/README.md).

All AMS file exchange uses `radia.ams-hdf5.v1` plain HDF5. Install optional
`radia-simulink[exchange]` dependencies for the Python writer, and read the result
with `radia.gpu.readAMSExchange`. Values stay FP64 and CSR indices stay
zero-based int32. Shapes and array dimension order are explicit. HDF5 supports
the project's >2 GB exchange requirement; it does not bypass int32 kernel
capacity checks or the GPU working-memory budget. See
[AMS validation](../../validation_test/ams_cuda/README.md) for numerical gates,
transfer-inclusive timing and current limitations. Small-case A100 numerical
and timing evidence is recorded in that validation; it does not certify
A100 scaling or the exact artifact of a future release.

The optional `coupling` extra requires Radia 5.3.1 or later with the CPU thermal-operator API.

# 0.1.3 common scope

This candidate combines bounded HDiv-MMM, native affine lowest-order HCurl
FEM/Newton/AMS, and experimental Laplace FMM in one exact-source wheel.
Set `RADIA_HDIV_DEVICE_BUILD` and `RADIA_FMM_BUILD` to accepted clean builds of
the wheel commit. Stale artifacts
are rejected even when their earlier numerical evidence passed.

FMM boundary maps are flat P1; the
independently measured direct-sum speedup is not a comparison with CPU FMM.
Small workloads can be slower on GPU. IH preview modules are not distributed.
Compatible user-installed native dependencies remain required; no implicit
CPU/Python solver fallback is provided. Separate historical performance
results do not substitute for installed common-wheel acceptance.


## Exact-wheel acceptance and performance

The main CI artifact from `88049e809` has SHA-256
`76a1b64ed290194a95aba755eb83ad6781538839012948c5adee1495259554ba`.
The same wheel passed isolated installed acceptance on the build GPU and an
A100, including independent CPU comparisons, original-equation residuals,
actual loaded MEX identity, repeated Simulink runs and failure cleanup.
The build-machine check also passed the official Toolkit model check.

Fresh idle same-machine measurements used two ABBA cycles. GPU whole time
includes construction, all transfers, solve/application, result recovery and
context destruction. FMM input-file reads and output serialization are excluded.
The HDiv measurements of 0.1.3 described a host-upload route that has been
removed ([inventory](../../validation_test/hmatrix_cuda/RETIRED_ROUTE_INVENTORY.md))
and stay only in the release JSON below.

| Bounded public case | CPU median | GPU median | CPU/GPU |
| --- | ---: | ---: | ---: |
| FMM, 8192 sources, 2048 targets, 3 channels, order 8, separation 2 | 4.4744 s | 0.99416 s | 4.50 |

The FMM CPU route is a single-threaded NumPy direct sum, not CPU FMM.
The FMM measured relative difference from direct sum remained below `1e-8`.

These cases do not establish large-model scaling or a universal GPU speedup.
The first numerical payload and MATLAB/GPU initialization are recorded
separately; complete process-cold solver time is not certified. FMM native buffer
counters and 50 ms process samples are distinct measures; samples include
runtime/baseline memory and may miss short allocation spikes.

Machine-readable qualification is in
`validation_test/radia_simulink/releases/0.1.3.json`; measured samples, input/source/
binary hashes and memory limits are in
`validation_test/radia_simulink/results/0.1.3-performance.json`.


## Experimental explicit CSR execution

`radia.csrPCG(..., "cpu")` accepts full host int32 CSR indices and FP64 arrays;
`radia.csrPCG(..., "gpu")` accepts the corresponding gpuArrays. Both use the
same mexcuda-built module. The current CPU kernel is serial and reports one
host thread. No thread pool is created and no route fallback is performed.
The dedicated `radia.gpu.csrPCG` entry remains an explicit GPU request.

For an assembled NGSolve real SPD matrix with constrained degrees of freedom
already handled by the caller, the optional direct Python adapter is:

```python
from radia_simulink.csr import solve_spd
solution, info = solve_spd(matrix, rhs, backend="gpu")
```

The GPU binding shares the CSR CUDA implementation with MEX, but uses a pybind11
ABI with explicit host/device transfers. GPU calls do not import MATLAB Engine.
A configured CUDA runtime and a separately qualified native extension are
required. Missing GPU support raises. The independent Python CPU selection is
`backend="cpu"`; it uses NGSolve `sparsecholesky` inside the caller's TaskManager
region. CPU accuracy validation is a release responsibility, not a GPU-user
initialization step.

Build the candidate with `Build.ps1 -CudaMexOnly -CsrPythonBindings` under an
explicit build admission. The binding is compiled with NGSolve/Netgen's pybind11
headers and the approved MATLAB-bundled CUDA/MSVC toolchain. A wheel containing
the extension carries its CPython ABI tag. No CUDA DLL is bundled. Runtime
redistribution and complete distribution qualification remain separate gates.
These CSR results do not establish HDiv, AMS, nonlinear or large-model parity.

The Python HDiv GPU solver and pybind build belong to `radia.hdiv_gpu`; see the Radia [development build preparation](../../docs/compilation/python-hdiv-gpu.md). This distribution owns mexcuda and the thin MATLAB host publisher only. The Python workflow uses `radia.vol_check` (`check-vol`) for strict validation; Cubit itself is not required.

HDiv solves take a checked setup in one of two ways, and neither builds a matrix on the host:

- In a MATLAB session with a Python that has `radia[gpu]`, `radia-simulink` and `h5py` (from `PythonExecutable` or `pyenv`), `prepareHDivDeviceSetup` runs the staging process below and loads its result.
- Without Python in MATLAB, run `python -m radia_simulink.hdiv request.json setup.h5` once beforehand with those same packages, then `setup = radia.gpu.loadHDivDeviceSetup('setup.h5')`. Only that step needs Python. It loads the pip CUDA runtime; running it on a machine without a GPU has not been tested.

Either way the request names a checked mesh: a versioned label contract, a `check-vol` receipt and its provenance.

RT0 is `prepareHDivDeviceSetup(mesh, 0, ...)`; curved P2 tetrahedra pass `CurveOrder=2`. Meshes of pyramids, or of tetrahedra, pyramids and hexahedra together, run at orders 1 and 2 on straight geometry, without images or internal interfaces; a cell whose map changes sign is refused. Caller-supplied leaves, mass or charge maps are no longer accepted: the former `HMatrixOperator`, `solveHDivRT0` and `solveCurvedHDiv` are removed.

`radia.gpu.prepareHDivDeviceSetup(meshPath, order, LabelContract=..., MeshCheckReceipt=..., MeshCheckReceiptSha256=..., MeshCheckProvenance=...)` runs `radia_simulink.hdiv.prepare_hdiv_device_setup` once at the initialization boundary and returns a checked `radia.hdiv-device-setup.v1` struct of primitive NGSolve tables and vectors. No matrix is built on the host. `PreparedHDivNonlinear(setup, H, bhTable)` then builds the Gram, charge map, evaluation map and reference mass on the device through the plain `radia_hdiv_device` MEX, for the affine tet, curved P2 tet and hex families at orders 1 and 2; order 0 (RT0) is linear only.

`radia.gpu.AnalyticChargeGram(cells, faces)` applies the Gram of constant-density linear tetrahedra and triangles, filled on the device from flat row-major coordinates (at most 128 charges, no images, no charge map or material solve). `radia_cuda_projection` remains a standalone field-projection MEX.

## License

Owner-authored code is licensed under Apache-2.0 from the next releases.
See LICENSE, NOTICE and THIRD_PARTY_NOTICES.md. Third-party code and assets
retain their original licenses; previously published artifacts are unchanged.
