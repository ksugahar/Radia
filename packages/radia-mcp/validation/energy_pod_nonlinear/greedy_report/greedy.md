# Snapshot selection for nonlinear HDiv-MMM

Example 6 uses 12,093 HDiv degrees of freedom and 30 held-out solutions. Each method has a budget of 12 nonlinear training solves. Reported errors are holdout maxima.
The bound check and full holdout solutions are shared setup for the comparison.

A adds points in a fixed order from one Latin hypercube. B uses posterior GP variance in energy POD coordinates. C selects the largest unsampled residual bound. D also adds linearized sensitivity snapshots. [BayPOD prototype](https://github.com/ksugahar/CLN-mcp/blob/82a5b058eda278c1f33c38293940c63f0d415428/research/energy_pod_wls/bayesian.wl)
The residual estimator covered all 30 combinations of tested holdout and rank. [Bound derivation and verification](../greedy_bound.md)
Drive scales both coil packs over 0.5–32 on a logarithmic axis. An independent factor from 0.8 to 1.2 scales the inner pack.
A dash marks a threshold outside the measured rank series.

| Method | Error metric | Rank (solves) at 5% | Rank (solves) at 2% | Rank (solves) at 1% |
|---|---|---:|---:|---:|
| A | Total field | 6 (5) | 7 (6) | 8 (7) |
| A | Reaction field | 7 (6) | 7 (6) | 8 (7) |
| A | Magnetization energy norm | 11 (10) | 11 (10) | – |
| B | Total field | 4 (3) | 8 (7) | 12 (11) |
| B | Reaction field | 4 (3) | 10 (9) | – |
| B | Magnetization energy norm | 12 (11) | – | – |
| C | Total field | 5 (4) | 5 (4) | 11 (10) |
| C | Reaction field | 5 (4) | 5 (4) | 11 (10) |
| C | Magnetization energy norm | 11 (10) | 12 (11) | – |
| D | Total field | 13 (4) | 13 (4) | 13 (4) |
| D | Reaction field | 13 (4) | 13 (4) | 13 (4) |
| D | Magnetization energy norm | 13 (4) | 28 (9) | – |

| Method | Final rank | Total field error | Reaction field error | Magnetization energy error |
|---|---:|---:|---:|---:|
| A | 13 | 0.408% | 0.440% | 1.767% |
| B | 13 | 0.957% | 1.043% | 4.716% |
| C | 13 | 0.122% | 0.145% | 1.129% |
| D | 37 | 0.271% | 0.290% | 1.462% |

| Method | Full solves (s) | Tangent solves (s) | Candidate sweeps (s) | Holdout evaluation (s) |
|---|---:|---:|---:|---:|
| A | 487.41 | 0.00 | 0.00 | 829.69 |
| B | 409.40 | 0.00 | 1.32 | 611.66 |
| C | 550.40 | 0.00 | 2956.84 | 704.12 |
| D | 599.35 | 98.25 | 5608.59 | 1585.82 |

Full-solve times use the original checkpoint duration when methods share a candidate.
Holdout timing includes either direct field evaluation or construction and application of the projected field map, as recorded for each row.
The JSON records the worker count used for each holdout evaluation. A checkpointed candidate sweep can span stages.

![Holdout errors versus basis rank](rank-error.png)

![Holdout errors versus nonlinear training solves](solves-error.png)
