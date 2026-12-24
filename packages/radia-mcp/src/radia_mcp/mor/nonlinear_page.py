NONLINEAR_MAGNETOSTATICS_POD = r"""
## Energy-based POD for nonlinear magnetostatics

Use HDiv volume integrals for magnetization with a nonlinear B-H law.
See the HDiv VIM `energy_pod` topic for the solver calls.

### Snapshot choice

ESRF Example 6, Radia 5.4.3 and NGSolve 6.2.2608, used an order-1
tetrahedral discretization with maximum input size 0.02 m, 2,114 elements
and 15,075 DOFs. Drives are multipliers of the nominal coil currents.
The training multipliers were 0.5, 1.414, 4, 11.31 and 32. Each basis
starts with the linear response. Full-state enrichment uses one nonlinear
solution per training drive. Secant enrichment uses six successive
variable-susceptibility increments per drive. All three bases use a
projected nonlinear solve, including the linear direction alone.

Errors below are percentages against full nonlinear solves, at full basis
rank. The two gap-field errors use their own denominators.

| Held-out drive | Basis | Rank | Total field | Reaction field | Magnetization energy norm |
| ---: | --- | ---: | ---: | ---: | ---: |
| 2.378 | Linear direction | 1 | 29.2 | 31.6 | 31.6 |
| 2.378 | Full states | 6 | 0.733 | 0.795 | 7.53 |
| 2.378 | Secant increments | 31 | 0.176 | 0.191 | 2.19 |
| 6.727 | Full states | 6 | 0.285 | 0.339 | 3.93 |
| 6.727 | Secant increments | 31 | 0.279 | 0.332 | 3.45 |
| 19.03 | Linear direction | 1 | 25.3 | 36.7 | 58.6 |
| 19.03 | Full states | 6 | 0.719 | 1.04 | 3.48 |
| 19.03 | Secant increments | 31 | 0.712 | 1.03 | 5.3 |


At drive 19.03 the secant basis improves both gap-field errors relative
to full states, while the full-state basis has lower magnetization error.
Both bases have total-field errors below 1%, while both reaction-field
and magnetization errors exceed 1%. Check all outputs needed by the
application. A geometry with nearly drive-independent field shape
offers little discrimination between snapshot choices. Check extrapolation
separately beyond the training drives.

### Residual certification

Let D be symmetric positive semidefinite, G the positive definite
mass matrix and E = D + nu G with nu > 0. Write the isotropic inverse
material law in the magnetization variable as h(m) = H(s)m/s,
s = |m|, and h(0) = 0. Differentiation gives the tangent
(H(s)/s)(I - ee^T) + H'(s)ee^T, where e = m/s. The transverse
eigenvalue is H(s)/s and the radial eigenvalue is H'(s).
If H(0) = 0 and the slope is at least beta > 0 throughout the
feasible range, integrating the slope gives H(s)/s >= beta.
At zero use the limiting slope where the law is differentiable.
Include all interpolation segments and any extrapolated segment up
to the cap when bounding the slope.

Consequently the tangent is bounded below by D + beta G
in the assembled quadrature model with positive weights. This is
at least alpha E for alpha = min(1, beta/nu). Integrate the
tangent on the feasible segment from the solution u to v.
The constrained minimizer satisfies R(u)^T(v-u) >= 0.
For R(v) = Dv + material(v) - load, this yields
alpha ||v-u||_E^2 <= R(v)^T(v-u).
Dual Cauchy-Schwarz gives ||v-u||_E <= ||R(v)||_(E^-1)/alpha.
Use the unsampled residual. At an active constraint it can be loose.

For an affine tetrahedral field the vertex norms bound the field norm
throughout each element. When a lifted reduced state w exceeds the
vertex cap, contract it uniformly to a feasible v. The bound on w
is ||w-v||_E + ||R(v)||_(E^-1)/alpha by the triangle inequality.
In a separate 1,686-element, 12,093-DOF Example 6 check, all 30
comparisons were covered at ranks 2, 4 and 8 with alpha = 1.
The ratio of estimate to measured error ranged from 1.028 to 85.816.

### Positive element sampling

Energy-conserving sampling and weighting (ECSW; Farhat, Chapman and
Avery, Int. J. Numer. Methods Eng. 102, 1077-1110, 2015,
doi:10.1002/nme.4820) fits projected element contributions with
nonnegative weights. A conic representation
of the fitted training vector exists with support at most the number
of rows, rank times the number of training states. This bound concerns
a sparse representation, since a dense minimizer could also fit.

For the 1,686-element mesh at rank 5 with ten lifted reduced training
states, a 43-element rule (50-row bound) had relative training fit
residual 8.49e-7. On three holdouts the worst extra magnetization energy
error versus unsampled reduction was 0.177%, with a worst error of
7.67% versus full order. The fit and holdout errors measure different
quantities. Sampling keeps the trial space fixed and cannot recover
components lost to truncation.

The NumPy example is in `radia_mcp.mor.nonlinear_magnetostatics`.
"""
