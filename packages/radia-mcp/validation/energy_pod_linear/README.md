# Energy-based POD for linear diffusion: records

These studies support the `conductor_surface_snapshots` topic of
`mor_systematic`. They were first published in
[CLN-mcp at 82a5b05](https://github.com/ksugahar/CLN-mcp/tree/82a5b058eda278c1f33c38293940c63f0d415428)
(BSD-3-Clause) and moved here without new calculations. Measured values are
unchanged. Paths, links and a few explaining sentences were adapted.

| Study | Report | Record | Scripts |
| --- | --- | --- | --- |
| Bulk Krylov and surface-envelope snapshots: cylinder, sphere, square, cube, L-shape, rectangle, and the cube in time | [surface.md](surface.md) | [surface.json](surface.json) | `run_surface.py`, `pencil.py`, `time_domain.py`, `render_surface.py`, `surface_*.wls` |
| Snapshot choice for skin ratios from 0.03 to 300: slab and rectangle | [skin_band.md](skin_band.md) | [skin_band.json](skin_band.json) | `skin_band.py` |
| Snapshot choice by Bayesian acquisition: slab and cylinder | [snapshot_choice.md](snapshot_choice.md) | [snapshot_choice.json](snapshot_choice.json), [pencils.json](pencils.json) | [In CLN-mcp at 82a5b05](https://github.com/ksugahar/CLN-mcp/tree/82a5b058eda278c1f33c38293940c63f0d415428/research/energy_pod_wls) |

The relation between POD and the Cauer ladder network stays in
[CLN-mcp](https://github.com/ksugahar/CLN-mcp). This folder has no ladder code.

## Running

`python check_surface.py` checks in a few seconds that the study code works
with the installed NGSolve. `run_surface.py` needs NGSolve, SciPy 1.15 or
newer and Wolfram Language, and writes its intermediate files to the folder
given by `--scratch`. `tests/test_mor_linear_pod_records.py` checks the
records without a field solver.
