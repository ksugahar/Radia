# ESRF Example 6 element ECSW

One fused-iron, order-one HDiv mesh generated with `maxh=0.08` m had 1,686
tetrahedra and 12,093 DOFs. Radia 5.6.0 and the matched
Netgen/NGSolve 6.2.2608.post2003 wheels ran on Windows CPU with six NGSolve
threads. This mesh differs from the migration mesh (1,733 elements and
12,378 DOFs). Its SHA-256 is
`73d5ae2641a1ceb742f7390e65e7f82b0f499d3f4372fbc92ba45c98719cb138`.
The reference set was computed on this mesh for this study. All reference
solves used an internal Newton tolerance of 1e-7 and passed the existing
1e-6 true relative residual guard.
The full nonlinear training drives were 0.5, 1.414, 4, 11.314 and 32.
The holdout drives were 2.378, 6.727 and 19.027.

The family-c energy POD uses the existing linear direction and nonlinear
training states. The sweep used ranks 4, 5.
No unsampled rank from 1 through 6 met the study's joint 5% rule on
total field, reaction field and magnetization energy across all three
holdouts. Worst-case unsampled magnetization energy errors at ranks 4
and 5 were 8.8% and 7.8%. These ranks were selected for measurement.
The same-rank unsampled comparisons quantify the extra error from ECSW.

Following [Farhat, Chapman and Avery (2015)](https://doi.org/10.1002/nme.4820),
the training matrix stacks projected element material forces from all five
training states. The target is the sum over elements. Greedy positive
residual correlation selects candidate elements, with an NNLS refit after
each addition. The reported residual is relative to the Euclidean norm
of that target. The sweep records tolerance crossings and reached
candidate budgets of 1%, 3%, 10% and 30%, rounded up. The sample count
counts strictly positive weights after each refit.

Each element weight multiplies its material energy, residual and tangent.
The projected demagnetization operator and applied load are exact within
the reduced model. The damped Newton relative residual criterion is 1e-6.
The solver checks the tangent at every Newton iterate, including the
converged iterate. An unsuccessful solve reports its failure and uses
no regularization. The tangent minimum is the smallest eigenvalue of the
symmetrized reduced tangent in basis coordinates over all Newton iterates
and holdouts. The stored basis is orthonormal in the initial linear
energy metric to roundoff, so the unsampled initial linear stiffness
has unit eigenvalues in these coordinates.

The three error columns in each group are total field, reaction field
and magnetization in the existing energy norm. Each number is the
maximum across the three holdouts. Online seconds are the median across
holdouts and include Newton and tangent checks. They are diagnostic for
this mesh and run. The experiment establishes no general speed or
accuracy result for other meshes, load paths or material laws.

| Rank | Samples / elements | Relative NNLS residual | Errors vs FOM [%] | Errors vs unsampled ROM [%] | Converged | Newton steps (max) | Tangent minimum | Online [s] |
| ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: |
| 4 | 1686/1686 | — | 1.4 / 1.52 / 8.77 | — | 3/3 | 5 | 1.03 | 1.57 |
| 4 | 3/1686 | 0.0557 | 2.62 / 3.12 / 6.99 | 1.55 / 1.85 / 5.44 | 3/3 | 6 | 0.991 | 0.0017 |
| 4 | 5/1686 | 0.0231 | 2.71 / 3.23 / 12.1 | 1.65 / 1.97 / 4.08 | 3/3 | 5 | 1 | 0.00387 |
| 4 | 7/1686 | 0.00813 | 2.54 / 3.03 / 11.2 | 1.48 / 1.76 / 3.79 | 3/3 | 6 | 1.01 | 0.0053 |
| 4 | 8/1686 | 0.00264 | 2.29 / 2.72 / 11.9 | 1.21 / 1.45 / 3.53 | 3/3 | 6 | 1 | 0.00486 |
| 4 | 10/1686 | 0.000792 | 2.01 / 2.4 / 11.5 | 0.934 / 1.12 / 3.08 | 3/3 | 6 | 1.01 | 0.00586 |
| 4 | 15/1686 | 6.1e-05 | 1.3 / 1.55 / 10.5 | 0.634 / 0.922 / 2.03 | 3/3 | 5 | 1.03 | 0.0098 |
| 4 | 14/1686 | 2.81e-05 | 1.45 / 1.59 / 10.6 | 0.66 / 0.959 / 2.12 | 3/3 | 4 | 1.03 | 0.0101 |
| 4 | 20/1686 | 3e-16 | 1.6 / 1.73 / 10.1 | 0.445 / 0.647 / 1.5 | 3/3 | 4 | 1.02 | 0.0129 |
| 5 | 1686/1686 | — | 0.81 / 1.05 / 7.79 | — | 3/3 | 5 | 1.03 | 1.58 |
| 5 | 5/1686 | 0.057 | 2.82 / 3.37 / 7.19 | 2.19 / 2.62 / 4.89 | 3/3 | 6 | 1.01 | 0.00253 |
| 5 | 5/1686 | 0.024 | 2.69 / 3.2 / 10.1 | 2.05 / 2.45 / 4.87 | 3/3 | 5 | 1 | 0.0034 |
| 5 | 8/1686 | 0.00577 | 1.94 / 2.32 / 9.41 | 1.31 / 1.56 / 3.19 | 3/3 | 5 | 1.01 | 0.0051 |
| 5 | 11/1686 | 0.00132 | 1.64 / 1.95 / 9.43 | 0.997 / 1.19 / 2.51 | 3/3 | 5 | 1.01 | 0.00814 |
| 5 | 12/1686 | 0.000673 | 1.55 / 1.85 / 9.3 | 0.914 / 1.09 / 2.34 | 3/3 | 6 | 1.01 | 0.0086 |
| 5 | 15/1686 | 0.000202 | 1.22 / 1.46 / 9.23 | 0.582 / 0.811 / 1.75 | 3/3 | 5 | 1.07 | 0.0107 |
| 5 | 15/1686 | 6.99e-05 | 1.1 / 1.32 / 8.89 | 0.523 / 0.761 / 1.55 | 3/3 | 6 | 1.04 | 0.0107 |
| 5 | 22/1686 | 7.18e-07 | 0.749 / 0.84 / 8.55 | 0.191 / 0.278 / 1.07 | 3/3 | 6 | 1.01 | 0.012 |

The [results JSON](esrf_ecsw.json) contains every tolerance crossing,
element ID and weight, holdout error, convergence status, tangent
eigenvalue minimum at each Newton iterate and online timing.

The training matrix has rank × 5 rows: 20 at rank 4 and 25 at rank 5. A nonnegative least-squares fit needs at most that many elements, so the sample counts here are bounded by the number of training rows, not by the mesh. At rank 4 the 20-element set reproduces the training rows to rounding, and the greedy selection then stops because no positive correlation remains. Candidate budgets of 3%, 10% and 30% were therefore not reached at either rank. The remaining difference from the unsampled model at the largest sets is holdout generalization error from five training states. A tighter tolerance cannot reduce it. More training rows can, by permitting a larger support (see the ten-state section). The errors against the full model combine truncation and sampling errors and are not monotonic in the sample count: at rank 4 the magnetization error is 7.0% with 3 elements and 10.1% with 20, against 8.8% unsampled. Only the comparison with the unsampled model measures the ECSW error.

## Ten full-order training states

The five additional drive factors were approximately 0.841, 2, 5.657,
16 and 24. All were more than 1% away from every holdout drive.
The mesh, original holdouts and archived family-c basis were reused.
The five new full-order snapshots enter only the ECSW force fit.
The unsampled holdout errors reproduced the five-state baseline.
All added reference solves used an internal Newton tolerance of 1e-7
and passed the existing 1e-6 true relative residual guard.

When greedy NNLS reached its iteration limit, a column-scaled
bounded-variable least-squares refit solved the same nonnegative problem.
The reported residuals come directly from the refitted force vectors. The results JSON combines two runs of the script: the five-state record and, under `extended_training`, the ten-state record. The combination was made after the runs and is not written by the script.

The ten-state fit has 40 training rows at rank 4 and 50 at rank 5.
Those are support bounds, while the measured support depends on the fit.
The table uses the same error and timing definitions as the five-state
table. It includes the strictest recorded fit for each rank and
the sampled sets from the same tolerance and candidate-budget sweep.

| Rank | Samples / elements | Relative NNLS residual | Errors vs FOM [%] | Errors vs unsampled ROM [%] | Converged | Newton steps (max) | Tangent minimum | Online [s] |
| ---: | ---: | ---: | --- | --- | ---: | ---: | ---: | ---: |
| 4 | 3/1686 | 0.0552 | 2.59 / 3.09 / 6.98 | 1.53 / 1.82 / 5.44 | 3/3 | 6 | 0.991 | 0.00161 |
| 4 | 6/1686 | 0.0228 | 2.5 / 2.99 / 8.9 | 1.44 / 1.72 / 3.35 | 3/3 | 6 | 1.01 | 0.00458 |
| 4 | 9/1686 | 0.00773 | 2.19 / 2.61 / 11.9 | 1.12 / 1.33 / 3.52 | 3/3 | 6 | 1 | 0.00549 |
| 4 | 15/1686 | 0.00163 | 1.68 / 2 / 8.89 | 0.598 / 0.802 / 2.01 | 3/3 | 4 | 1.02 | 0.00981 |
| 4 | 16/1686 | 0.00156 | 1.58 / 1.85 / 8.91 | 0.573 / 0.834 / 2.01 | 3/3 | 5 | 1.02 | 0.0109 |
| 4 | 18/1686 | 0.00098 | 1.69 / 2 / 9.52 | 0.593 / 0.709 / 1.77 | 3/3 | 5 | 1.02 | 0.0161 |
| 4 | 27/1686 | 5.82e-05 | 1.45 / 1.57 / 9.51 | 0.112 / 0.134 / 0.857 | 3/3 | 4 | 1.04 | 0.017 |
| 4 | 34/1686 | 5.35e-07 | 1.35 / 1.46 / 9.26 | 0.0829 / 0.0991 / 0.765 | 3/3 | 5 | 1.01 | 0.0294 |
| 5 | 5/1686 | 0.0561 | 2.79 / 3.33 / 7.13 | 2.16 / 2.58 / 4.83 | 3/3 | 6 | 1.01 | 0.00335 |
| 5 | 8/1686 | 0.018 | 2.07 / 2.47 / 7.25 | 1.44 / 1.72 / 3.53 | 3/3 | 5 | 1.01 | 0.00507 |
| 5 | 12/1686 | 0.00542 | 1.28 / 1.53 / 9.5 | 0.865 / 1.26 / 2.95 | 3/3 | 5 | 1.01 | 0.00907 |
| 5 | 14/1686 | 0.00258 | 0.969 / 1.16 / 9.02 | 0.548 / 0.797 / 1.82 | 3/3 | 5 | 1.01 | 0.0112 |
| 5 | 16/1686 | 0.0023 | 1.06 / 1.27 / 9.08 | 0.458 / 0.666 / 1.57 | 3/3 | 6 | 1.01 | 0.0168 |
| 5 | 21/1686 | 0.000876 | 1.07 / 1.27 / 8.79 | 0.426 / 0.509 / 1.34 | 3/3 | 5 | 1.01 | 0.0158 |
| 5 | 29/1686 | 8.3e-05 | 0.819 / 0.977 / 8.55 | 0.174 / 0.208 / 0.96 | 3/3 | 4 | 1.02 | 0.0227 |
| 5 | 41/1686 | 2.94e-06 | 0.706 / 1.02 / 7.97 | 0.22 / 0.239 / 0.536 | 3/3 | 5 | 1.01 | 0.0331 |
| 5 | 43/1686 | 7.28e-07 | 0.736 / 1.04 / 8.04 | 0.14 / 0.167 / 0.819 | 3/3 | 5 | 1.01 | 0.0331 |

At rank 4, the largest observed support changed from 20 to 34 elements. Comparing the lowest-residual fits (20 and 34 elements), the worst errors against the unsampled model changed from 0.445 / 0.647 / 1.5% to 0.0829 / 0.0991 / 0.765%.
Candidate budgets not reached were 3%, 10%, 30%.

At rank 5, the largest observed support changed from 22 to 43 elements. Comparing the lowest-residual fits (22 and 43 elements), the worst errors against the unsampled model changed from 0.191 / 0.278 / 1.07% to 0.14 / 0.167 / 0.819%.
Candidate budgets not reached were 10%, 30%.

The lowest-residual fits improved all three same-rank holdout errors with ten states and used more elements at both ranks. The measured supports remained below the 40- and 50-row bounds. This comparison changes both the training data and the support size. At similar support sizes the two fits agree within the scatter: at rank 4 with 15 elements the worst errors were 0.63 / 0.92 / 2.03% with five states and 0.60 / 0.80 / 2.01% with ten, and at rank 5 with 22 and 21 elements they were 0.19 / 0.28 / 1.07% and 0.43 / 0.51 / 1.34%. In this record the holdout error follows the number of sampled elements; the added states help because more training rows permit a larger support. At the largest supports the worst magnetization error is similar at both ranks (0.77% and 0.82%) and occurs at the lowest holdout drive. The scatter is visible within the ten-state sweep: rank 5 had a lower magnetization error at 41 elements (0.54%) than at 43 (0.82%), although its training residual was higher. The 3% budget at rank 5 counts 51 candidates; 41 retained positive weights. The record does not store why the greedy selection ended before the next budget.

## Training on lifted ROM states

F uses the full-order snapshots from the earlier tables. R solves the
unsampled ROM at the same training drives and lifts the converged states
into full-order coefficient space. F+R stacks the two sets of force rows. The
mesh, rank-specific basis, holdouts, tolerances and candidate budgets
are shared. The unsampled holdout errors reproduce the archived baseline.
This comparison reuses the archived full-order states. The script writes the `rom_training` block of the results JSON and carries the two earlier blocks over unchanged.

The table matches each lowest-training-residual F set to the R and
F+R sets with the nearest positive-weight support count. Ties use the
smaller training residual. Error and drive triples are ordered as total
field, reaction field and magnetization energy. The JSON contains the
same matching for every historical F set under `matched_support`.

| Drives | Rank | Training | Elements | NNLS residual | Worst vs ROM [%] | Worst drives vs ROM | Worst vs FOM [%] | Converged | Tangent minimum |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: | ---: |
| 5 | 4 | F | 20 | 3e-16 | 0.445 / 0.647 / 1.5 | 19.027 / 19.027 / 2.378 | 1.6 / 1.73 / 10.1 | 3/3 | 1.021 |
| 5 | 4 | R | 18 | 2.21e-07 | 0.884 / 1.29 / 2.88 | 19.027 / 19.027 / 19.027 | 1.66 / 1.8 / 10.2 | 3/3 | 1.01 |
| 5 | 4 | F+R | 19 | 0.000965 | 0.634 / 0.922 / 2.17 | 19.027 / 19.027 / 19.027 | 1.96 / 2.13 / 10.4 | 3/3 | 1.006 |
| 5 | 5 | F | 22 | 7.18e-07 | 0.191 / 0.278 / 1.07 | 19.027 / 19.027 / 2.378 | 0.749 / 0.84 / 8.55 | 3/3 | 1.01 |
| 5 | 5 | R | 24 | 1.86e-07 | 0.0464 / 0.0503 / 0.781 | 2.378 / 2.378 / 2.378 | 0.845 / 1.07 / 8.37 | 3/3 | 1.01 |
| 5 | 5 | F+R | 22 | 0.000961 | 0.214 / 0.311 / 1.96 | 19.027 / 19.027 / 2.378 | 0.889 / 1.01 / 9.3 | 3/3 | 1.006 |
| 10 | 4 | F | 34 | 5.35e-07 | 0.0829 / 0.0991 / 0.765 | 6.727 / 6.727 / 2.378 | 1.35 / 1.46 / 9.26 | 3/3 | 1.01 |
| 10 | 4 | R | 34 | 3.92e-07 | 0.032 / 0.0346 / 0.241 | 2.378 / 2.378 / 2.378 | 1.37 / 1.48 / 8.57 | 3/3 | 1.022 |
| 10 | 4 | F+R | 31 | 0.000965 | 0.188 / 0.224 / 0.515 | 6.727 / 6.727 / 6.727 | 1.3 / 1.53 / 8.91 | 3/3 | 1.014 |
| 10 | 5 | F | 43 | 7.28e-07 | 0.14 / 0.167 / 0.819 | 6.727 / 6.727 / 2.378 | 0.736 / 1.04 / 8.04 | 3/3 | 1.008 |
| 10 | 5 | R | 43 | 8.49e-07 | 0.0426 / 0.0462 / 0.177 | 2.378 / 2.378 / 2.378 | 0.768 / 1.05 / 7.67 | 3/3 | 1.033 |
| 10 | 5 | F+R | 41 | 0.000453 | 0.106 / 0.115 / 0.238 | 2.378 / 2.378 / 2.378 | 0.72 / 1.05 / 7.88 | 3/3 | 1.021 |

Lowest-training-residual sets from the R and F+R sweeps.

| Drives | Rank | Training | Elements | NNLS residual | Worst vs ROM [%] | Worst drives vs ROM | Worst vs FOM [%] | Converged | Tangent minimum |
| ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: | ---: |
| 5 | 4 | R | 18 | 2.21e-07 | 0.884 / 1.29 / 2.88 | 19.027 / 19.027 / 19.027 | 1.66 / 1.8 / 10.2 | 3/3 | 1.01 |
| 5 | 4 | F+R | 35 | 5.53e-07 | 0.329 / 0.478 / 1.12 | 19.027 / 19.027 / 19.027 | 1.2 / 1.3 / 9.18 | 3/3 | 1.017 |
| 5 | 5 | R | 24 | 1.86e-07 | 0.0464 / 0.0503 / 0.781 | 2.378 / 2.378 / 2.378 | 0.845 / 1.07 / 8.37 | 3/3 | 1.01 |
| 5 | 5 | F+R | 40 | 8.2e-07 | 0.11 / 0.131 / 0.633 | 6.727 / 6.727 / 2.378 | 0.777 / 1.09 / 8.2 | 3/3 | 1.027 |
| 10 | 4 | R | 34 | 3.92e-07 | 0.032 / 0.0346 / 0.241 | 2.378 / 2.378 / 2.378 | 1.37 / 1.48 / 8.57 | 3/3 | 1.022 |
| 10 | 4 | F+R | 66 | 9.37e-07 | 0.0284 / 0.0308 / 0.0824 | 2.378 / 2.378 / 2.378 | 1.37 / 1.49 / 8.76 | 3/3 | 1.023 |
| 10 | 5 | R | 43 | 8.49e-07 | 0.0426 / 0.0462 / 0.177 | 2.378 / 2.378 / 2.378 | 0.768 / 1.05 / 7.67 | 3/3 | 1.033 |
| 10 | 5 | F+R | 84 | 7.04e-07 | 0.0917 / 0.0993 / 0.104 | 2.378 / 2.378 / 2.378 | 0.731 / 1.06 / 7.8 | 3/3 | 1.032 |

With ten drives, R reduced the worst magnetization-energy error at equal element counts from 0.765% to 0.241% at rank 4 (34 elements) and from 0.819% to 0.177% at rank 5 (43 elements). The element sets differ; only the counts are equal. The worst drive remained 2.378. In the stored matching, ten-drive R is also lower than F in every pair with 12 or more elements at both ranks, so the difference exceeds the scatter of about 0.3% seen in the earlier sweeps. This supports training-state mismatch as a contributor on this mesh; the finer levels below do not show it consistently. With five drives the result is mixed: at rank 4 R was worse than F at the three largest supports (2.88% against 1.50% at 18 and 20 elements), and at rank 5 it was better (0.781% against 1.07% at 24 and 22 elements). Five lifted states are therefore not sufficient here; whether this is a matter of drive coverage was not tested. The F+R rows in the matched table are intermediate-tolerance sets with training residuals near 1e-3, because F+R has twice the training rows and needs 66 and 84 elements to reach 1e-6 with ten drives. They compare F+R at nearby element counts; the second table gives the F+R sets that reached the tightest training tolerance. All ten-drive R and F+R sweeps ended because no positive correlation remained; the five-drive R sweeps ended at a roundoff residual. Errors against the full-order model still include the ROM truncation error and change little.

## Mesh refinement at fixed rank and training drives

Each distinct finer mesh uses the original five full-order training
snapshots plus the linear direction to build its own energy-POD basis.
At ranks 4 and 5, F and R use the same ten training drives and three
holdouts as the coarse experiment. The 13 references per finer mesh
use the 1e-7 internal Newton tolerance and 1e-6 true-residual guard.
The 0.06 m and 0.04 m probes reproduced the 0.08 m mesh byte for byte.
The 0.03 m probe (1,716 elements) also gave a distinct mesh; it was generated only and no ECSW run was made on it. The tables compare the two finer levels with the coarse baseline. The 0.08 m mesh is limited by the geometry, so the three levels differ by only 6% and 27% in element count.

Each row uses the smallest recorded relative NNLS residual for that
level, rank and training variant. Error triples give worst total-field,
reaction-field and magnetization-energy errors across the holdouts.

| Maxh [m] | Mesh elements | DOFs | Rank | Training | Samples [% of mesh] | NNLS residual | Worst vs ROM [%] | Worst vs FOM [%] | Converged | Tangent minimum | Greedy stop |
| ---: | ---: | ---: | ---: | --- | ---: | ---: | --- | --- | ---: | ---: | --- |
| 0.08 | 1686 | 12093 | 4 | F | 34 [2.02%] | 5.35e-07 | 0.0829 / 0.0991 / 0.765 | 1.35 / 1.46 / 9.26 | 3/3 | 1.01 | not recorded |
| 0.08 | 1686 | 12093 | 5 | F | 43 [2.55%] | 7.28e-07 | 0.14 / 0.167 / 0.819 | 0.736 / 1.04 / 8.04 | 3/3 | 1.008 | not recorded |
| 0.08 | 1686 | 12093 | 4 | R | 34 [2.02%] | 3.92e-07 | 0.032 / 0.0346 / 0.241 | 1.37 / 1.48 / 8.57 | 3/3 | 1.022 | no positive correlation |
| 0.08 | 1686 | 12093 | 5 | R | 43 [2.55%] | 8.49e-07 | 0.0426 / 0.0462 / 0.177 | 0.768 / 1.05 / 7.67 | 3/3 | 1.033 | no positive correlation |
| 0.025 | 1792 | 12849 | 4 | F | 34 [1.9%] | 9.05e-07 | 0.0699 / 0.0819 / 0.492 | 1.12 / 1.24 / 8.25 | 3/3 | 1.02 | no positive correlation |
| 0.025 | 1792 | 12849 | 5 | F | 44 [2.46%] | 5.62e-07 | 0.0766 / 0.0914 / 0.768 | 0.808 / 1.11 / 8.17 | 3/3 | 1.029 | no positive correlation |
| 0.025 | 1792 | 12849 | 4 | R | 35 [1.95%] | 7.34e-07 | 0.453 / 0.49 / 0.542 | 1.07 / 1.28 / 8.12 | 3/3 | 1.024 | no positive correlation |
| 0.025 | 1792 | 12849 | 5 | R | 43 [2.4%] | 8.37e-07 | 0.0695 / 0.0753 / 0.104 | 0.744 / 1.08 / 7.55 | 3/3 | 1.025 | no positive correlation |
| 0.02 | 2141 | 15240 | 4 | F | 34 [1.59%] | 3.3e-07 | 0.359 / 0.389 / 0.513 | 1.1 / 1.31 / 7.91 | 3/3 | 1.02 | no positive correlation |
| 0.02 | 2141 | 15240 | 5 | F | 47 [2.2%] | 3.58e-07 | 0.219 / 0.237 / 0.46 | 1.2 / 1.43 / 7.57 | 3/3 | 1.013 | no positive correlation |
| 0.02 | 2141 | 15240 | 4 | R | 35 [1.63%] | 7.32e-07 | 0.106 / 0.154 / 0.349 | 1.02 / 1.21 / 8.13 | 3/3 | 1.024 | no positive correlation |
| 0.02 | 2141 | 15240 | 5 | R | 44 [2.06%] | 9.05e-07 | 0.26 / 0.282 / 0.394 | 1.18 / 1.28 / 7.68 | 3/3 | 1.016 | roundoff residual after tolerances |

In order of decreasing maxh, the counts and worst additional
magnetization-energy errors were as follows.

- F, rank 4 (row bound 40): 34, 34, 34 elements; 0.765%, 0.492%, 0.513%.
- F, rank 5 (row bound 50): 43, 44, 47 elements; 0.819%, 0.768%, 0.46%.
- R, rank 4 (row bound 40): 34, 35, 35 elements; 0.241%, 0.542%, 0.349%.
- R, rank 5 (row bound 50): 43, 43, 44 elements; 0.177%, 0.104%, 0.394%.

Across these meshes, rank 4 used 34–35 of the 40-row bound and rank 5 used 43–47 of the 50-row bound as the mesh grew from 1,686 to 2,141 elements. The counts stayed close to the row bounds, which is consistent with the support being set by the training rows. The element range is a factor of 1.27, so this does not establish independence of the sample count from the mesh. Each level has its own POD basis and its own selected elements, so differences between levels mix mesh, basis and selection effects. The worst extra magnetization-energy error varied with mesh and training variant and shows no common trend. Neighbouring sets within one sweep differ by 0.2–0.3%. Against that scatter, R was clearly lower than F on the coarse mesh at both ranks and at 0.025 m at rank 5 (0.104% against 0.768%), and indistinguishable from F in the other three cases (0.542% against 0.492%, 0.349% against 0.513%, 0.394% against 0.46%). The advantage of lifted-state training found on the coarse mesh is therefore not consistent across these levels. The F error at rank 4 was about 0.5% on both finer meshes at the same element count, so the earlier value near 0.8% is specific to the coarse mesh.

## ACA tolerance in the projected demagnetization operator

The coarse 1,686-element mesh, archived POD basis and ten-drive
reference record are reused. The reduced Newton sweep uses ranks 4
and 5 and the same three holdouts. The comparison includes unsampled
Newton and the fixed ten-drive R ECSW sets with 34 and 43 elements.
Only the projected demagnetization operator is varied. The field
functional, material metric for error evaluation and full-order
references are held at the original setup. No full-order nonlinear
references are recomputed for the ACA sweep.

The operator reference is an exact dense Gram on 5,640 charges.
The error and asymmetry below are relative spectral norms of the projected rank-4 and rank-5 matrices; they are not bounds on the error of the full operator. The asymmetry is measured before symmetrization. The backend stores one triangle of the block structure and applies it symmetrically, so the asymmetry column shows roundoff only and does not test the ACA approximation. Eigenvalues use the
symmetric part. Newton uses that part, with no eigenvalue correction.
Storage is the backend-reported Gram storage in MiB and its fraction of full dense storage. With 5,640 charges the problem is too small for these fractions to indicate H-matrix efficiency, and the symmetric backend makes them not directly comparable with a full dense matrix. Build times exclude the one-time experiment setup.

| ACA eps / backend | Build [s] | Storage [MiB] | Stored / dense |
| --- | ---: | ---: | ---: |
| 0.0001 | 18.79 | 106.40 | 0.438 |
| 1e-06 | 15.89 | 117.47 | 0.484 |
| 1e-08 | 21.38 | 133.57 | 0.55 |
| 1e-10 | 9.25 | 149.57 | 0.616 |
| Exact dense | 24.77 | 242.69 | 1 |

| ACA eps / backend | Rank | Projected relative error | Relative asymmetry | Minimum demag eigenvalue | Minimum metric eigenvalue | Negative eigenvalue |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 0.0001 | 4 | 1.69e-06 | 8.56e-16 | 0.00341944 | 0.999998 | no |
| 0.0001 | 5 | 1.96e-06 | 9.53e-16 | 0.00341755 | 0.999998 | no |
| 1e-06 | 4 | 3.61e-08 | 5.02e-16 | 0.00341944 | 1 | no |
| 1e-06 | 5 | 3.7e-08 | 7.59e-16 | 0.00341755 | 1 | no |
| 1e-08 | 4 | 9.13e-11 | 1.74e-15 | 0.00341944 | 1 | no |
| 1e-08 | 5 | 1.25e-10 | 1.75e-15 | 0.00341755 | 1 | no |
| 1e-10 | 4 | 1.18e-12 | 7.18e-16 | 0.00341944 | 1 | no |
| 1e-10 | 5 | 2.4e-12 | 1.01e-15 | 0.00341755 | 1 | no |
| Exact dense | 4 | 0 | 2.84e-15 | 0.00341944 | 1 | no |
| Exact dense | 5 | 0 | 2.87e-15 | 0.00341755 | 1 | no |

Error triples are worst total-field, reaction-field and magnetization-energy
errors across the holdouts. The change budget requires each metric's
worst change to stay within 0.1% of the corresponding worst unsampled
ROM error against FOM at the same rank and eps=1e-10. The condition
must hold for both Newton variants at both ranks.

| ACA eps / backend | Rank | Newton | Change vs eps=1e-10 [%] | Error vs FOM [%] | Converged |
| --- | ---: | --- | --- | --- | ---: |
| 0.0001 | 4 | unsampled | 3.34e-05 / 3.99e-05 / 9.16e-05 | 1.4 / 1.52 / 8.77 | 3/3 |
| 0.0001 | 4 | ecsw_r | 3.37e-05 / 4.03e-05 / 9.28e-05 | 1.37 / 1.48 / 8.57 | 3/3 |
| 0.0001 | 5 | unsampled | 3.07e-05 / 3.66e-05 / 0.000101 | 0.81 / 1.05 / 7.79 | 3/3 |
| 0.0001 | 5 | ecsw_r | 3.12e-05 / 3.73e-05 / 9.83e-05 | 0.768 / 1.05 / 7.67 | 3/3 |
| 1e-06 | 4 | unsampled | 3.49e-07 / 3.77e-07 / 6.32e-07 | 1.4 / 1.52 / 8.77 | 3/3 |
| 1e-06 | 4 | ecsw_r | 3.26e-07 / 3.53e-07 / 6.1e-07 | 1.37 / 1.48 / 8.57 | 3/3 |
| 1e-06 | 5 | unsampled | 3.45e-07 / 3.74e-07 / 7.84e-07 | 0.81 / 1.05 / 7.79 | 3/3 |
| 1e-06 | 5 | ecsw_r | 3.35e-07 / 3.63e-07 / 8.07e-07 | 0.768 / 1.05 / 7.67 | 3/3 |
| 1e-08 | 4 | unsampled | 4.31e-09 / 4.67e-09 / 6.1e-09 | 1.4 / 1.52 / 8.77 | 3/3 |
| 1e-08 | 4 | ecsw_r | 4.18e-09 / 4.52e-09 / 6.05e-09 | 1.37 / 1.48 / 8.57 | 3/3 |
| 1e-08 | 5 | unsampled | 4.67e-09 / 5.06e-09 / 7.12e-09 | 0.81 / 1.05 / 7.79 | 3/3 |
| 1e-08 | 5 | ecsw_r | 4.62e-09 / 5e-09 / 7.07e-09 | 0.768 / 1.05 / 7.67 | 3/3 |
| 1e-10 | 4 | unsampled | 0 / 0 / 0 | 1.4 / 1.52 / 8.77 | 3/3 |
| 1e-10 | 4 | ecsw_r | 0 / 0 / 0 | 1.37 / 1.48 / 8.57 | 3/3 |
| 1e-10 | 5 | unsampled | 0 / 0 / 0 | 0.81 / 1.05 / 7.79 | 3/3 |
| 1e-10 | 5 | ecsw_r | 0 / 0 / 0 | 0.768 / 1.05 / 7.67 | 3/3 |
| Exact dense | 4 | unsampled | 5.73e-12 / 6.73e-12 / 1.62e-11 | 1.4 / 1.52 / 8.77 | 3/3 |
| Exact dense | 4 | ecsw_r | 5.76e-12 / 6.88e-12 / 1.66e-11 | 1.37 / 1.48 / 8.57 | 3/3 |
| Exact dense | 5 | unsampled | 8.16e-12 / 1.19e-11 / 3.55e-11 | 0.81 / 1.05 / 7.79 | 3/3 |
| Exact dense | 5 | ecsw_r | 8.66e-12 / 1.26e-11 / 3.74e-11 | 0.768 / 1.05 / 7.67 | 3/3 |

Every tested tolerance from 1e-10 to 1e-4 met the change budget, so the sweep did not find the tolerance at which the budget fails.
All projected demagnetization and reduced metric eigenvalues were positive.
These observations are specific to this basis, mesh and holdout set. The full-order references, the snapshots and the basis all come from the eps=1e-10 Gram. The result therefore concerns only the projected operator of a fixed, smooth low-rank basis and does not support a looser ACA tolerance in the full-order solve or in snapshot generation.

At eps=1e-4 the largest projected error versus the dense Gram was
1.96e-6, and the largest change in the returned solution used
0.003855% of the corresponding POD truncation error. The
reported timings are diagnostic single builds.

## Wider mesh refinement

Each level uses its own POD basis from five training snapshots and the linear direction. The F and R variants use the same ten training drives and three holdouts as the smaller meshes.

Error triples are the worst total-field, reaction-field and magnetization-energy errors over converged holdouts. Each row uses the set with the lowest NNLS residual.

| maxh [m] | Elements | HDiv DOFs | Rank | Training | Samples | Fraction | Row bound | NNLS residual | Extra vs ROM [%] | Error vs FOM [%] | Converged | Min tangent | Stop reason |
| ---: | ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- | --- | ---: | ---: | --- |
| 0.08 | 1686 | 12093 | 4 | F | 34 | 2.017% | 40 | 5.35e-07 | 0.0829 / 0.0991 / 0.765 | 1.35 / 1.46 / 9.26 | 3/3 | 1.0101 | unrecorded |
| 0.08 | 1686 | 12093 | 5 | F | 43 | 2.550% | 50 | 7.28e-07 | 0.14 / 0.167 / 0.819 | 0.736 / 1.04 / 8.04 | 3/3 | 1.0078 | unrecorded |
| 0.08 | 1686 | 12093 | 4 | R | 34 | 2.017% | 40 | 3.92e-07 | 0.032 / 0.0346 / 0.241 | 1.37 / 1.48 / 8.57 | 3/3 | 1.0217 | no positive correlation |
| 0.08 | 1686 | 12093 | 5 | R | 43 | 2.550% | 50 | 8.49e-07 | 0.0426 / 0.0462 / 0.177 | 0.768 / 1.05 / 7.67 | 3/3 | 1.0334 | no positive correlation |
| 0.025 | 1792 | 12849 | 4 | F | 34 | 1.897% | 40 | 9.05e-07 | 0.0699 / 0.0819 / 0.492 | 1.12 / 1.24 / 8.25 | 3/3 | 1.02 | no positive correlation |
| 0.025 | 1792 | 12849 | 5 | F | 44 | 2.455% | 50 | 5.62e-07 | 0.0766 / 0.0914 / 0.768 | 0.808 / 1.11 / 8.17 | 3/3 | 1.029 | no positive correlation |
| 0.025 | 1792 | 12849 | 4 | R | 35 | 1.953% | 40 | 7.34e-07 | 0.453 / 0.49 / 0.542 | 1.07 / 1.28 / 8.12 | 3/3 | 1.0237 | no positive correlation |
| 0.025 | 1792 | 12849 | 5 | R | 43 | 2.400% | 50 | 8.37e-07 | 0.0695 / 0.0753 / 0.104 | 0.744 / 1.08 / 7.55 | 3/3 | 1.0252 | no positive correlation |
| 0.02 | 2141 | 15240 | 4 | F | 34 | 1.588% | 40 | 3.3e-07 | 0.359 / 0.389 / 0.513 | 1.1 / 1.31 / 7.91 | 3/3 | 1.0197 | no positive correlation |
| 0.02 | 2141 | 15240 | 5 | F | 47 | 2.195% | 50 | 3.58e-07 | 0.219 / 0.237 / 0.46 | 1.2 / 1.43 / 7.57 | 3/3 | 1.0132 | no positive correlation |
| 0.02 | 2141 | 15240 | 4 | R | 35 | 1.635% | 40 | 7.32e-07 | 0.106 / 0.154 / 0.349 | 1.02 / 1.21 / 8.13 | 3/3 | 1.024 | no positive correlation |
| 0.02 | 2141 | 15240 | 5 | R | 44 | 2.055% | 50 | 9.05e-07 | 0.26 / 0.282 / 0.394 | 1.18 / 1.28 / 7.68 | 3/3 | 1.0159 | roundoff residual after tolerances |
| 0.007 | 11090 | 76119 | 4 | F | 35 | 0.316% | 40 | 8.37e-07 | 0.135 / 0.146 / 0.413 | 1.76 / 1.9 / 8.42 | 3/3 | 1.0281 | no positive correlation |
| 0.007 | 11090 | 76119 | 5 | F | 44 | 0.397% | 50 | 8.93e-07 | 0.211 / 0.228 / 0.529 | 1.84 / 1.99 / 8.6 | 3/3 | 1.0257 | no positive correlation |
| 0.007 | 11090 | 76119 | 4 | R | 37 | 0.334% | 40 | 2.15e-07 | 0.0548 / 0.0593 / 0.328 | 1.57 / 1.7 / 7.85 | 3/3 | 1.0118 | no positive correlation |
| 0.007 | 11090 | 76119 | 5 | R | 48 | 0.433% | 50 | 8.56e-07 | 0.092 / 0.0995 / 0.229 | 1.72 / 1.86 / 8.01 | 3/3 | 1.0099 | no positive correlation |
| 0.006 | 15395 | 104625 | 4 | F | 36 | 0.234% | 40 | 2.4e-07 | 0.218 / 0.236 / 0.62 | 2.08 / 2.25 / 8.77 | 3/3 | 1.0115 | no positive correlation |
| 0.006 | 15395 | 104625 | 5 | F | 44 | 0.286% | 50 | 8.87e-07 | 0.378 / 0.409 / 0.669 | 1.46 / 1.58 / 7.98 | 3/3 | 1.009 | no positive correlation |
| 0.006 | 15395 | 104625 | 4 | R | 36 | 0.234% | 40 | 5.37e-07 | 0.116 / 0.126 / 0.407 | 1.98 / 2.14 / 8.2 | 3/3 | 1.0161 | no positive correlation |
| 0.006 | 15395 | 104625 | 5 | R | 44 | 0.286% | 50 | 8.78e-07 | 0.234 / 0.254 / 0.337 | 2.08 / 2.25 / 8.39 | 3/3 | 1.0097 | no positive correlation |

Across the 9.13× element range, from 1,686 to 15,395 elements, rank 4 used 85%–92% of its row bound and rank 5 used 86%–96% of its row bound. The counts stayed nearly constant while the sampled fraction fell from 2.0%–2.6% to 0.23%–0.29%. For this model this is consistent with the support being set by the training rows and not by the mesh. The bases and selected elements vary with mesh, so the comparison combines mesh, basis and sampling effects. On the two finer levels the worst extra magnetization-energy error was 0.413%–0.669% for F and 0.229%–0.407% for R. R was lower than F in all four cases, by 0.09 to 0.33 percentage points, against a scatter of 0.2–0.3% between neighbouring sets. Within those sweeps R was also lower than F at every comparable count of 17 or more elements. Over all five levels R was lower than F in nine of ten cases at the lowest-residual set, by 0.3 percentage points or more in five; the one reversal (0.542% against 0.492%) is within the scatter.

The two finer sweeps ran on Linux with the pinned x86-64 CPU wheels of the same versions and six solver threads; the three smaller levels ran on Windows. No level was run on both platforms, so platform and mesh effects are not separated. The largest full-order reference residual on the two finer levels was 1.28e-07.
Wall time covers setup, all 13 references and the ECSW evaluation.

| maxh [m] | Wall time | Peak process RSS [GiB] |
| ---: | ---: | ---: |
| 0.007 | 51:22.23 | 12.38 |
| 0.006 | 1:17:04 | 18.90 |

## Cubit tetrahedral meshes

Cubit meshed the same fused, single-material ESRF iron STEP geometry at two
sizes with geometry-based sizing disabled. The in-memory converter produced
linear tetrahedra, and the saved VOL files both passed the mesh quality check.
Each level uses its own POD basis from five snapshots and the linear direction.
The F and R variants use ten training drives and three holdouts. The full-order
Newton tolerance was 1e-7, with a 1e-6 residual guard.

The 11,090-element Netgen run is the same-platform comparison; it and both Cubit runs used Linux. The mesher,
element shapes and basis differ. Each row uses the set with the lowest NNLS
residual. Error triples give the worst total-field, reaction-field and
magnetization-energy errors over converged holdouts.

| Mesh | Elements | HDiv DOFs | Rank | Training | Samples / row bound | Share | Extra vs ROM [%] | Error vs FOM [%] | Unsampled vs FOM [%] | Converged | Min tangent | Stop reason |
| --- | ---: | ---: | ---: | --- | ---: | ---: | --- | --- | --- | ---: | ---: | --- |
| Netgen 0.007 m | 11,090 | 76,119 | 4 | F | 35/40 | 87.5% | 0.135 / 0.146 / 0.413 | 1.76 / 1.9 / 8.42 | 1.62 / 1.76 / 8.1 | 3/3 | 1.0281 | no positive correlation |
| Netgen 0.007 m | 11,090 | 76,119 | 5 | F | 44/50 | 88.0% | 0.211 / 0.228 / 0.529 | 1.84 / 1.99 / 8.6 | 1.62 / 1.76 / 8.14 | 3/3 | 1.0257 | no positive correlation |
| Netgen 0.007 m | 11,090 | 76,119 | 4 | R | 37/40 | 92.5% | 0.0548 / 0.0593 / 0.328 | 1.57 / 1.7 / 7.85 | 1.62 / 1.76 / 8.1 | 3/3 | 1.0118 | no positive correlation |
| Netgen 0.007 m | 11,090 | 76,119 | 5 | R | 48/50 | 96.0% | 0.092 / 0.0995 / 0.229 | 1.72 / 1.86 / 8.01 | 1.62 / 1.76 / 8.14 | 3/3 | 1.0099 | no positive correlation |
| Cubit coarse | 1,924 | 13,488 | 4 | F | 39/40 | 97.5% | 0.356 / 0.385 / 1.78 | 1.46 / 1.58 / 8.97 | 1.1 / 1.19 / 7.43 | 3/3 | 1.0242 | no positive correlation |
| Cubit coarse | 1,924 | 13,488 | 5 | F | 43/50 | 86.0% | 0.455 / 0.493 / 1.1 | 1.51 / 1.64 / 8.21 | 1.05 / 1.14 / 7.32 | 3/3 | 1.0274 | no positive correlation |
| Cubit coarse | 1,924 | 13,488 | 4 | R | 34/40 | 85.0% | 0.15 / 0.163 / 0.187 | 0.949 / 1.15 / 7.33 | 1.1 / 1.19 / 7.43 | 3/3 | 1.0161 | no positive correlation |
| Cubit coarse | 1,924 | 13,488 | 5 | R | 44/50 | 88.0% | 0.133 / 0.144 / 0.295 | 0.92 / 1.14 / 7.49 | 1.05 / 1.14 / 7.32 | 3/3 | 1.0205 | no positive correlation |
| Cubit fine | 10,844 | 70,800 | 4 | F | 36/40 | 90.0% | 0.625 / 0.677 / 2.02 | 2.01 / 2.18 / 9.21 | 1.38 / 1.5 / 7.47 | 3/3 | 1.0228 | no positive correlation |
| Cubit fine | 10,844 | 70,800 | 5 | F | 47/50 | 94.0% | 0.473 / 0.511 / 1.17 | 1.86 / 2.01 / 8.42 | 1.38 / 1.49 / 7.41 | 3/3 | 1.0123 | no positive correlation |
| Cubit fine | 10,844 | 70,800 | 4 | R | 35/40 | 87.5% | 0.174 / 0.188 / 0.402 | 1.2 / 1.31 / 7.28 | 1.38 / 1.5 / 7.47 | 3/3 | 1.0282 | no positive correlation |
| Cubit fine | 10,844 | 70,800 | 5 | R | 47/50 | 94.0% | 0.13 / 0.14 / 0.251 | 1.25 / 1.35 / 7.3 | 1.38 / 1.49 / 7.41 | 3/3 | 1.0185 | no positive correlation |

Wall time covers setup, all 13 references and the ECSW evaluation.

| Mesh | Cubit size [m] | Minimum scaled Jacobian | Wall time | Peak process RSS [GiB] | Max reference residual |
| --- | ---: | ---: | ---: | ---: | ---: |
| Netgen 0.007 m | | | 51:22 | 12.38 | 1.21e-07 |
| Cubit coarse | 0.016250375 | 0.16391 | 5:03 | 1.82 | 9.87e-08 |
| Cubit fine | 0.0090271188 | 0.17015 | 40:44 | 13.41 | 1.23e-07 |

The Cubit sets used 85%–97.5% of their training-row bounds over a 5.64×
increase in element count. The sampled fraction fell from 1.77%–2.29% on the
coarse level to 0.323%–0.433% on the fine level. All 180 sampled holdout
solves across the two sweeps converged, and all 26 full-order references
passed the residual guard. Neither mesh met the joint unsampled rank
threshold.

R added less magnetization-energy error than F at both ranks on both Cubit meshes at the lowest NNLS residual, by 0.81 to 1.62 percentage points. Within these sweeps R was also lower than F at every comparable count of 17 or more elements. On the fine Cubit mesh, R added 0.402% and 0.251% at ranks 4 and 5, compared with 0.328% and 0.229% on the same-platform Netgen mesh. Fine Cubit F added 2.02% and 1.17% versus 0.413% and 0.529% on Netgen. The F sweeps on the Cubit meshes scatter more than the Netgen sweeps: on the coarse mesh at rank 4, F added 0.735% with 24 elements and 1.785% with 39. Single F values here are therefore uncertain by about one percentage point. Across the record, F added 1.1%–2.02% on the two Cubit meshes and 0.413%–0.819% on the five Netgen levels, while R added 0.187%–0.402% and 0.104%–0.542%. The mesher, element shapes and basis all differ. A follow-up found no mesh-specific cause for the larger F error on the Cubit meshes. In the stored sweeps, F errors of neighbouring sets differ by up to about one percentage point (fine Netgen rank 4: 1.61% at 28 elements and 0.413% at 35; coarse Cubit rank 4: 0.735% at 24 and 1.785% at 39), so the difference between the mesh families at the lowest-residual set is not clearly outside that scatter. R-trained sets stayed between 0.1% and 0.55% on every mesh and are the consistent choice. The near-bound support held in both mesh families.
