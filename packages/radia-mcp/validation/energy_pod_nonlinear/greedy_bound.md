# Residual bound for HDiv-MMM snapshot selection

Let $D$ be the symmetric positive semidefinite demagnetization form, $G$ the HDiv mass matrix, and ν the initial inverse susceptibility. Use the existing POD metric $E=D+ν G$. For the material energy density $w(|m|)$, the radial and transverse tangent eigenvalues are $H'(|m|)$ and $H(|m|)/|m|$. Both are at least β if the piecewise inverse law has slope at least β and $H(0)=0$. Compute β from the segment endpoints and the interior extrema of the derivative, including any extrapolated part preceding the cap and the linear tail if present. The resulting energy has strong monotonicity constant α = min(1, β/ν) in the POD metric.

For a feasible state $v$, let $R(v)=Dv+f_{mat}(v)-b$. The full constrained minimizer $u$ satisfies ⟨R(u),v-u⟩ ≥ 0. Strong monotonicity therefore gives α‖v-u‖_E² ≤ ⟨R(v),v-u⟩ ≤ ‖R(v)‖_{E^{-1}}‖v-u‖_E. This also applies to an unconstrained stationary solution. At an active cap the raw residual may give a loose estimate.

The public reduced solver uses a smooth continuation of the inverse law. If its lifted state (u_r) exceeds a vertex cap, uniformly contract it to a feasible (v). The bound for the unchanged reduced result is then ‖u_r-v‖_E + ‖R(v)‖_{E^{-1}}/α. For an affine tetrahedral field, checking the four vertices suffices by convexity of the Euclidean norm. Evaluate the full material residual without quadrature subsampling.

For an approximate Riesz solution (z), set (d=R(v)-Ez). Since (E ≽ ν G), an upper estimate of the dual norm is √(zᵀEz) + √(dᵀG⁻¹d/ν). This estimate is conditional on the discrete demagnetization form being positive semidefinite, the mass action and solve representing the same space, and the feasibility and material bounds holding for the assembled model. The numerical check uses floating-point arithmetic and a compressed demagnetization matrix.

In a greedy candidate sweep, the mass norm also gives an inexpensive upper estimate before a Riesz solve. A candidate can be discarded if that estimate, including its feasibility correction, lies below the best established lower estimate of another candidate's Riesz indicator. The lower estimate uses the reverse triangle inequality with the same Riesz defect. The sweep resolves the remaining candidates with full Riesz solves.

At higher ranks a positive element-weighted rule can supply starting coordinates for the reduced Newton solve. The unsampled reduced assembly determines the converged coordinates. The full, unsampled material load then enters the residual estimate.

## Example 6 bound check

The coarse tetrahedral model has 1,686 cells and 12,093 HDiv degrees of freedom. The material calculation gives α = 1. The estimator covered all 30 comparisons with the full nonlinear reference, using ten held-out parameters and three reduced ranks. Each reduced state in this check satisfied the vertex cap directly.

| Rank | Minimum effectivity | Median effectivity | Maximum effectivity |
|---:|---:|---:|---:|
| 2 | 3.071 | 39.423 | 40.938 |
| 4 | 1.028 | 50.539 | 85.816 |
| 8 | 2.663 | 22.135 | 56.606 |

Effectivity is the estimate divided by the measured energy-norm error.
