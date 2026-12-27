# Energy POD from six H-form secant steps

ESRF Example 6 uses an order-1 HDiv magnetostatic volume integral
discretization. Netgen builds the iron mesh from Radia's public CAD.
The charge Gram operator uses hierarchical compression. The eight coil
pack currents are scaled together. The observation points lie in the
gap and their coordinates are recorded in the data receipt.

The mesh has 2,114 elements and 15,075 DOFs.
Maximum element size input was 0.02 m.
Nominal pack currents in amperes were [-1560.0, 1560.0, -1560.0, 1560.0, -960.0, 960.0, -960.0, 960.0].

The exact initial linear response is the first basis vector in each
family. kH6 starts from that response scaled to the training current.
At each quadrature point it computes H = |M|/χ and refreshes χ = M(H)/H.
Each step solves the linear problem with reluctivity 1/χ. Six steps
at each of five drives provide 30 increment snapshots. The energy
metric is the demagnetizing operator plus the mass matrix weighted
by the initial material reluctivity. Two prefix projection passes and
Cholesky reorthonormalization enforce basis orthogonality. The POD
uses unit-energy snapshots after removing the linear prefix.

The h6 control uses H polarization with a fixed susceptibility and
six linear solves per drive. Family c uses five full nonlinear Newton
solutions. Family a uses the linear response alone. Every online
model solves the projected nonlinear equations with Newton and an
energy line search and reuse of the next smaller rank as a starting
point. Full references use Radia's production Newton.

The training drives are g0, g2, g4, g6 and g8. The held-out
drives are g3, g5 and g7. The extrapolation row has a drive 1.5
times g8. Total and reaction field errors use separate denominators.
Projection error is the best achievable relative M energy error in
each subspace. Any gap above that floor includes the effect of the
reduced solve. The extrapolation result applies to the measured drive.

## Training costs

| Family | Training solves | Solve seconds | Basis seconds |
|---|---:|---:|---:|
| a | 0 | 0.00 | 0.03 |
| c | 5 | 322.51 | 0.16 |
| kH6 | 30 | 59.66 | 1.14 |
| h6 | 30 | 45.46 | 1.13 |

The common linear setup took 154.25 s.
Reference timings include evaluation of the full residual and reaction
field. Training timings include residual checks. Times are wall-clock
measurements on the same CPU thread budget.

## Minimum ranks and full-rank errors

Each rank triple corresponds to 5%, 2% and 1%. A dash marks an
unreached threshold. Full-rank errors are percentages. A failed
full-rank reduced solve is marked explicitly.

| Drive multiplier | Family | Total ranks | Reaction ranks | M energy ranks | Total % | Reaction % | M energy % | Projection % |
|---:|---|---|---|---|---:|---:|---:|---:|
| 0.5 | a | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 | 0.00732 | 0.00784 | 0.152 | 0.152 |
| 0.5 | c | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 | 1.01e-05 | 1.08e-05 | 0.000235 | 1.77e-13 |
| 0.5 | kH6 | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 | 1.19e-05 | 1.27e-05 | 0.000323 | 4.79e-05 |
| 0.5 | h6 | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 | 1.25e-05 | 1.34e-05 | 0.000322 | 6.74e-05 |
| 0.8409 | a | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 | 0.0301 | 0.0323 | 0.441 | 0.441 |
| 0.8409 | c | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 | 7.15e-05 | 7.66e-05 | 0.00617 | 0.00617 |
| 0.8409 | kH6 | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 | 1.24e-05 | 1.33e-05 | 0.000241 | 0.000241 |
| 0.8409 | h6 | 1 / 1 / 1 | 1 / 1 / 1 | 1 / 1 / 1 | 8.09e-05 | 8.66e-05 | 0.00133 | 0.00132 |
| 1.414 | a | — / — / — | — / — / — | — / — / — | 12.5 | 13.4 | 13.4 | 1.5 |
| 1.414 | c | 2 / 2 / 2 | 2 / 2 / 2 | 2 / 3 / 3 | 2.33e-07 | 2.5e-07 | 4.6e-06 | 9.03e-14 |
| 1.414 | kH6 | 2 / 2 / 2 | 2 / 2 / 2 | 2 / 2 / 2 | 0.00648 | 0.00694 | 0.0935 | 0.0588 |
| 1.414 | h6 | 2 / 3 / 3 | 2 / 3 / 3 | 3 / 3 / 3 | 0.00887 | 0.0095 | 0.148 | 0.0899 |
| 2.378 | a | — / — / — | — / — / — | — / — / — | 29.2 | 31.6 | 31.6 | 9.62 |
| 2.378 | c | 3 / 3 / 3 | 3 / 3 / 3 | — / — / — | 0.733 | 0.795 | 7.53 | 4.05 |
| 2.378 | kH6 | 5 / 8 / 9 | 5 / 8 / 9 | 10 / — / — | 0.176 | 0.191 | 2.19 | 1.75 |
| 2.378 | h6 | 12 / 24 / — | 14 / 27 / — | — / — / — | 1.52 | 1.64 | 6.5 | 4.62 |
| 4 | a | — / — / — | — / — / — | — / — / — | 29.9 | 33.6 | 37.3 | 24 |
| 4 | c | 3 / 4 / 4 | 3 / 4 / 4 | 4 / 4 / 6 | 6.41e-08 | 7.21e-08 | 4.94e-07 | 1.29e-13 |
| 4 | kH6 | 8 / 8 / 8 | 8 / 8 / 8 | 23 / — / — | 0.344 | 0.387 | 4.24 | 2.99 |
| 4 | h6 | 28 / — / — | 30 / — / — | — / — / — | 4.23 | 4.76 | 15.7 | 10.1 |
| 6.727 | a | — / — / — | — / — / — | — / — / — | 28.6 | 34.1 | 41.8 | 33.5 |
| 6.727 | c | 3 / 3 / 5 | 3 / 4 / 6 | 6 / — / — | 0.285 | 0.339 | 3.93 | 3.57 |
| 6.727 | kH6 | 8 / 10 / 10 | 8 / 10 / 10 | 22 / — / — | 0.279 | 0.332 | 3.45 | 3.14 |
| 6.727 | h6 | — / — / — | — / — / — | — / — / — | 6.67 | 7.96 | 21.4 | 14.7 |
| 11.31 | a | — / — / — | — / — / — | — / — / — | 27 | 35 | 49.1 | 44.2 |
| 11.31 | c | 3 / 4 / 4 | 3 / 4 / 4 | 6 / 6 / 6 | 4.19e-08 | 5.43e-08 | 1.96e-07 | 2.38e-13 |
| 11.31 | kH6 | 10 / 12 / 12 | 10 / 12 / 12 | — / — / — | 0.651 | 0.844 | 5.27 | 3.71 |
| 11.31 | h6 | — / — / — | — / — / — | — / — / — | 8.85 | 11.5 | 31.2 | 21.7 |
| 19.03 | a | — / — / — | — / — / — | — / — / — | 25.3 | 36.7 | 58.6 | 55.7 |
| 19.03 | c | 4 / 4 / 4 | 4 / 4 / 4 | 4 / — / — | 0.719 | 1.04 | 3.48 | 3.09 |
| 19.03 | kH6 | 12 / 12 / 19 | 12 / 16 / — | — / — / — | 0.712 | 1.03 | 5.3 | 3.83 |
| 19.03 | h6 | — / — / — | — / — / — | — / — / — | 10.4 | 15.2 | 43 | 30.2 |
| 32 | a | — / — / — | — / — / — | — / — / — | 22.9 | 38.7 | 67.5 | 65.4 |
| 32 | c | 4 / 4 / 6 | 4 / 6 / 6 | 6 / 6 / 6 | 4.08e-07 | 6.89e-07 | 1.9e-06 | 3.47e-13 |
| 32 | kH6 | 12 / 16 / 20 | 12 / 20 / 24 | 20 / — / — | 0.0874 | 0.148 | 2.47 | 2.05 |
| 32 | h6 | — / — / — | — / — / — | — / — / — | 10.4 | 17.6 | 53.1 | 37.2 |
| 48 | a | — / — / — | — / — / — | — / — / — | 20.5 | 40.2 | 72.6 | 70.8 |
| 48 | c | 4 / 5 / 6 | 4 / 6 / — | — / — / — | 0.577 | 1.13 | 8.06 | 5.94 |
| 48 | kH6 | 12 / 16 / 20 | 16 / 20 / 24 | — / — / — | 0.319 | 0.628 | 7.39 | 5.4 |
| 48 | h6 | — / — / — | — / — / — | — / — / — | 9.07 | 17.8 | 58.1 | 40.8 |

kH6 used 60.81 s for training and basis construction, lower than the 322.66 s for family c.
Its full-rank total-field error was lower than family a on 3 of 3 held-out drives and lower than h6 on 3 held-out drives.
At matched converged ranks, kH6 had lower total-field error than family c on the following fractions of held-out drives (rank 1 0/3, rank 2 0/3, rank 3 0/3, rank 4 0/3, rank 5 0/3, rank 6 0/3).
The rank sweep records 0 failed reduced Newton solves.

## Reproduce

The run used Radia 5.4.3 and NGSolve 6.2.2608.
Set the OMP and MKL limits to the NGSolve thread count. The run used
one OpenBLAS thread for the online sweep.
Use a fresh scratch directory for a changed mesh or runtime.
The report stage restores completed checkpoints and runs missing stages.

```text
python esrf_kh_pod.py report --scratch scratch/esrf --maxh 0.02 --threads 8 --radia-source-sha bf98542832b60fd865950c819f29f6ae82eece4d
python render_kh.py
```

The full rank-by-rank measurements, residuals and mesh identity are in
[the JSON receipt](esrf_kh.json).
