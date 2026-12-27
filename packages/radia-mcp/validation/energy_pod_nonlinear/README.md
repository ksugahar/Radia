# Energy-based POD for nonlinear magnetostatics: records

These studies support the `nonlinear_magnetostatics_pod` topic of
`mor_systematic`. They were first published in
[CLN-mcp at 82a5b05](https://github.com/ksugahar/CLN-mcp/tree/82a5b058eda278c1f33c38293940c63f0d415428)
(BSD-3-Clause) and moved here without new calculations. Measured values and
acceptance limits are unchanged. Only paths and links in scripts and reports
were adapted. Reports state the runs as they were made.

| Study | Report | Record | Scripts | Runtime |
| --- | --- | --- | --- | --- |
| Secant, full-state and linear snapshots, ESRF Example 6 | [esrf_kh.md](esrf_kh.md) | [esrf_kh.json](esrf_kh.json) | `esrf_kh_pod.py`, `render_kh.py` | Radia 5.4.3, NGSolve 6.2.2608, 8 threads |
| The same case with two Radia versions | [esrf_kh_runtimes.md](esrf_kh_runtimes.md) | In the report | `esrf_kh_pod.py` | Radia 5.3.3 and 5.6.0 |
| Element sampling on seven meshes of Example 6 | [esrf_ecsw.md](esrf_ecsw.md) | [esrf_ecsw.json](esrf_ecsw.json) | `esrf_ecsw.py`, `reduced_ecsw.py` | Radia 5.6.0, see the record for each mesh |
| Choice of training points, Example 6 | [greedy.md](greedy_report/greedy.md) | [comparison.json](greedy_report/comparison.json) | `esrf_greedy.py`, `render_greedy.py` | Commit and wheel hash in the record |
| Residual bound used by that choice | [greedy_bound.md](greedy_bound.md) | In the report | `greedy_bound.py` | |
| Six POD inner products, one-dimensional slab | [slab/README.md](slab/README.md) | [slab/results.json](slab/results.json) | `slab/study.wls` | Wolfram Language |

Radia's history was rewritten after these runs. The commit `b320d7834` in
`comparison.json` is now `5834734db`. The other Radia commits named in the
reports cannot be looked up in the current history; use the recorded versions
and hashes.

Times are from single runs under the stated settings and are not speed claims.

## Running

Run the scripts from this folder. `python validate_secant_step.py` checks in
under a minute that the study code works with the installed Radia. The full
studies take minutes to hours and write to the folder given by `--scratch`.
`tests/test_mor_nonlinear_pod_records.py` checks the records without a field
solver.
