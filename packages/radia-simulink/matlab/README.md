# Radia MATLAB and Simulink

Install the verified Windows `.mltbx` in MATLAB R2026a, then run
`install_radia_simulink` to open the library. It resolves the bundled
`radia_mex` gateway. CUDA calls require Parallel Computing Toolbox and a
compatible driver.

| Capability | MATLAB entry | Backend |
|---|---|---|
| CSR-PCG | `radia.csrPCG` and the library CSR-PCG blocks | CPU or CUDA |
| Complex filament field | `radia.hFromSegmentsComplex` | CPU |
| Incomplete Cholesky | `radia.gpu.ICContext` | CUDA |
| Radia object field | `radia.Fld` | CPU via MEX |
| Exterior cuboid magnetic flux density | `radia.gpu.cuboidField` and the library Fld blocks | CPU direct or CUDA FMM |

Choose the backend explicitly. The Fld CUDA defaults are order 8,
separation 3, and leaf capacity 64. Toolbox installation and execution
require MATLAB and the native runtime; the separate CI comparison uses
the published Radia 5.5.x wheel.

Development mesh workflows that use `validateVolFiles` consume existing
`<mesh-stem>.vol-check.json` reports. The offline checker must report
`passed: true` and bind the report to the mesh via `mesh_sha256`. When
a strict label contract is supplied, include its `contract_sha256`.
Place the report next to the mesh or specify `ReportDirectory`.
