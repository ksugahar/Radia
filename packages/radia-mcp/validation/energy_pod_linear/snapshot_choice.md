# Snapshot choice by Bayesian acquisition

Frequency snapshots for an energy-based POD of two linear diffusion problems
were chosen by Gaussian-process acquisition and compared with simple rules.
The acquisition follows the idea of BayPOD
([Sato, IEEE Transactions on Magnetics](https://doi.org/10.1109/TMAG.2026.3734293)):
separate Gaussian processes for the real and imaginary parts of each POD
coefficient, with the next snapshot at the largest uncertainty of the output.
The version here adds a Matérn 5/2 kernel beside the RBF kernel and scales the
coefficients by the port gain divided by the measured response at each sample.
An unscaled form sampled repeatedly next to the upper end for the cylinder.
This is therefore not a test of the published BayPOD.

## Setting

The slab is a 24-cell linear finite-element pencil and the output is the
reciprocal of its port compliance. The cylinder is a graded 12-cell cubic
pencil in mass-orthonormal modes and the output is its normalized admittance.
Both use 151 log-spaced frequencies, from 0.001 to 10000 for the slab in
units of its slowest decay rate and from 0.1 to 80000 for the cylinder. The two ends are
the first snapshots, except for uniform and Krylov choices. Real and imaginary
parts of each snapshot enter a real basis, and directions with singular values
below 1e-12 of the largest are dropped. The Euclidean rows apply that SVD to
the physical coordinates. The projected pencil gives the response. The error
is the largest relative impedance error over the whole sweep.

The Gaussian processes use normalized log frequency, a nugget of 1e-7 and the
length scale with the largest marginal likelihood among eight values from 1/64
to 2. Scores tied within 1e-12 go to the candidate farthest from the samples.
Residual greedy takes the largest normalized residual in energy coordinates.

## Snapshots needed

| Method | Slab at 1e-3 | Slab at 1e-6 | Cylinder at 1e-3 | Cylinder at 1e-6 |
|---|---:|---:|---:|---:|
| Energy RBF | 5 | 9 | 8 | — |
| Energy Matérn 5/2 | 5 | 9 | 8 | — |
| Euclidean RBF | 5 | 9 | 8 | — |
| Euclidean Matérn 5/2 | 5 | 8 | 8 | — |
| Uniform | — | — | — | — |
| Log-uniform | 5 | 9 | 8 | — |
| Zero-shift Krylov | — | — | — | — |
| Residual greedy | 5 | 6 | 6 | 9 |

A dash means that ten snapshots did not reach the target. The Krylov row counts
vectors. The Bayesian score spread the samples almost evenly in log frequency
and needed about as many snapshots as log-uniform sampling. Residual greedy
needed the fewest for the tight target in both cases. The choice between
energy and Euclidean SVD made no consistent difference.

[snapshot_choice.json](snapshot_choice.json) holds the chosen indices, ranks
and errors, and [pencils.json](pencils.json) the matrices.
`tests/test_mor_linear_pod_records.py` recomputes the errors of every row from
these two files, and the choices of residual greedy. The acquisition code
itself is in [CLN-mcp at 82a5b05](https://github.com/ksugahar/CLN-mcp/tree/82a5b058eda278c1f33c38293940c63f0d415428/research/energy_pod_wls).

## Surface snapshots on the cylinder, computed twice

Two bulk vectors and one frequency-dependent surface profile, for 12 skin
ratios from 50 to 200. NGSolve with NumPy and Wolfram Language gave the same
values to the digits shown.

| Quantity | With the surface profile | Without it |
|---|---:|---:|
| Slope of log admittance over log frequency | -0.501816 | -8.67e-5 |
| Largest relative impedance error | 0.004920 | 0.955902 |
