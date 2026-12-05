# Radia Simulink

Radia Simulink ships as a Windows MATLAB toolbox. Install the verified .mltbx
in MATLAB R2026a, then run `install_radia_simulink` to open the library.
Verify the SHA-256 published with the toolbox. CUDA requires Parallel
Computing Toolbox and a compatible NVIDIA driver.

| 0.1.5 capability | MATLAB entry | Route |
| --- | --- | --- |
| CSR-PCG | `radia.csrPCG` and the CSR-PCG blocks | Shared MEX, CPU or CUDA |
| Complex filament fields | `radia.hFromSegmentsComplex` | Shared MEX, CPU |
| Incomplete Cholesky | `radia.gpu.ICContext` | Shared MEX, CUDA |
| Object field | `radia.Fld` | CPU via MEX |
| Exterior cuboid Fld | `radia.gpu.cuboidField` and the Fld blocks | CPU direct or CUDA FMM via MEX |

Select the backend explicitly. The Fld CUDA defaults are order 8, separation
3 and leaf capacity 64. See [the MATLAB entry points](matlab/README.md).

The development entry `radia.pythonBridge("prima.response", request,
Backend="python", RunDirectory=dir)` calls the Radia 5.5.x Python
descriptor response once per batch request. Configure MATLAB's Python
environment explicitly. The request supplies real double matrices E, A, B,
C, D, port names, input quantity, and the real and imaginary parts of the
complex frequency. The bridge writes its backend and outcome to a fresh
run directory. Missing dependencies or failed calculations raise. The
0.1.5 library blocks use their explicit native routes.

Mesh authoring runs outside MATLAB. Use checked .vol files with their label
contracts; FE-space and material setup may use Python. For future native FE
routes, assembly through solve stays resident on the selected MEX backend.
Offline ROM workflows and experimental solvers are outside the 0.1.5 inventory.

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

## License

Owner-authored code is licensed under Apache-2.0 from the next releases.
See LICENSE, NOTICE and THIRD_PARTY_NOTICES.md. Third-party code and assets
retain their original licenses; previously published artifacts are unchanged.
