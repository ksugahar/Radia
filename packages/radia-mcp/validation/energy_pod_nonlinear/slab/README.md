# Energy-based POD for a nonlinear magnetic slab

For a linear magnetic model, stored energy is quadratic and its stiffness
matrix defines an energy inner product. POD in that metric minimizes the
sum of squared projection errors measured by the stiffness. The reduced
model inherits positive storage and dissipation from congruence projection.
The companion [linear Wolfram study](https://github.com/ksugahar/CLN-mcp/blob/82a5b058eda278c1f33c38293940c63f0d415428/research/energy_pod_wls/README.md) also
uses Bayesian acquisition to choose snapshots. Here every metric sees
the same snapshots, which isolates the effect of the inner product.

For a nonlinear material, the magnetic energy is a convex function. Its
Hessian defines a local quadratic metric that changes with the state.
For a perturbation of the field about a reference, half the tangent
quadratic form approximates the energy difference after subtracting the
linear term. A fixed tangent in POD therefore makes a choice about what
errors to weight. This choice is separate from the energy used in the
reduced equations.

## Half-slab and time step

Take dimensionless half-thickness and conductivity equal to one. Use the
vector potential A on [0, 1], with A(0) = 0 by symmetry. Then B = dA/dx,
and A(1) is the flux through the half-slab per unit transverse length.
A prescribed surface field h contributes virtual work h δA(1). This
choice gives the surface flux directly and makes B constant on each P1
element. The study uses 100 uniform elements and the consistent mass M.

The analytic test law is defined here by H(B) = 9B − 8 arctan(B), so
the incremental reluctivity is 1 + 8B²/(1 + B²). It approaches 9 as
|B| grows, while the magnetization term in B = H/9 + (8/9) arctan(B)
approaches a finite limit. Its primitive is
w(B) = 4.5B² − 8B arctan(B) + 4 log(1 + B²), with w(0) = 0.

Let G map the free nodal values a to element gradients and let p select
the surface node. At every backward Euler step, the full solve minimizes

```text
Phi(a) = sum_e dx w((G a)_e) + sigma/(2 dt) (a-a_old)^T M (a-a_old) - h p^T a.
```

The static solve omits the mass term. The reduced solve minimizes the
same functional restricted to a = Vq. Its Hessian is positive definite
because the element curvature is positive and G has trivial kernel with
the fixed center node. Newton uses Armijo backtracking with a roundoff
allowance, stops at a projected residual norm of 1e-9 (1 + |h|), and
fails explicitly at 40 unsuccessful updates or a relative linear
residual exceeding 1e-6.

Write Δa = a − a_old. Convexity bounds the stored-energy change by
the current energy gradient paired with Δa. Testing the reduced
stationarity equation with the reduced increment gives

```text
W(a) − W(a_old) + sigma/dt Δa^T M Δa <= h p^T Δa.
```

This argument requires both states to lie in the same trial space. It
applies to every metric and every rank in this experiment. The nonconvex control replaces the rank-three stored energy with
a concave quadratic and advances six backward Euler steps from zero.
The mass term keeps the step Hessian positive definite for this choice
of curvature.

## Snapshot metrics

Each metric uses the same uncentered snapshots with equal column weights.
Training comprises a static sweep and four sinusoidal transient runs
with amplitudes 0.15, 3, 12 and 27, each starting at zero and sampled
at even steps over two cycles with dt = 1/60. The shared snapshot span
retains singular values above 1e-10 times the largest. POD whitens this
span with a Cholesky factor for each metric, then uses the left singular
vectors of the weighted snapshots. An ordered Euclidean QR supplies
well-scaled Newton coordinates with the same nested trial spaces.

| Metric | What it weights |
| --- | --- |
| Euclidean | Nodal potential |
| K0 | Field gradient with the unsaturated reluctivity |
| Fixed tangent | Field gradient with curvature at step 16 of the amplitude-27 training transient |
| Mean tangent | Field gradient with the sample-average local curvature |
| Conductivity mass | Potential in the norm used for dissipation |
| Shifted | Unsaturated gradient and backward Euler mass term |

The holdout repeats the static sweep at unseen drives and solves two
transients at amplitudes 0.3 and 20. Reported transient errors are relative
discrete relative errors over all steps, with separate odd-step errors at
times omitted from the training snapshots. Cycle loss sums the
backward Euler Joule term over the second cycle. The signed balance residual is the stored-energy change plus Joule loss
minus supplied work. The record retains the largest signed value over each run.

The fixed reference is a transient snapshot near the first positive
crest, where diffusion makes the curvature vary through the slab. In
the static slab, B is spatially constant and every fixed tangent is a
scalar multiple of K0. Multiplying a POD metric by a positive scalar
leaves its trial spaces unchanged.

## Results

The 250 snapshots span 35 numerical directions.
Peak reference |B| was 0.255 at drive amplitude 0.3 and
3.36 at amplitude 20.
Each triple in the table is field, surface flux, and second-cycle loss
relative error. The static column gives the field and flux errors.
The [full record](results.json) covers every rank from 1 through 15.

| Metric | Rank | Static field / flux | Low amplitude | High amplitude |
| --- | ---: | --- | --- | --- |
| euclidean | 3 | 1.56e-03 / 2.63e-06 | 2.69e-02 / 8.64e-04 / 1.01e-04 | 1.80e-02 / 1.11e-03 / 8.04e-04 |
| euclidean | 6 | 2.56e-04 / 7.09e-08 | 6.31e-03 / 2.03e-05 / 3.05e-05 | 6.23e-03 / 2.38e-04 / 1.32e-04 |
| k0 | 3 | 1.29e-03 / 1.80e-06 | 2.22e-02 / 5.79e-04 / 7.31e-05 | 1.77e-02 / 9.62e-04 / 7.11e-04 |
| k0 | 6 | 1.94e-04 / 4.06e-08 | 6.42e-03 / 2.07e-05 / 2.66e-05 | 6.38e-03 / 2.62e-04 / 1.28e-04 |
| fixed_tangent | 3 | 1.29e-03 / 1.80e-06 | 2.22e-02 / 5.78e-04 / 7.32e-05 | 1.77e-02 / 9.61e-04 / 7.11e-04 |
| fixed_tangent | 6 | 1.94e-04 / 4.06e-08 | 6.42e-03 / 2.07e-05 / 2.66e-05 | 6.38e-03 / 2.62e-04 / 1.28e-04 |
| mean_tangent | 3 | 1.29e-03 / 1.79e-06 | 2.20e-02 / 5.68e-04 / 7.45e-05 | 1.77e-02 / 9.58e-04 / 7.06e-04 |
| mean_tangent | 6 | 1.93e-04 / 4.03e-08 | 6.43e-03 / 2.08e-05 / 2.66e-05 | 6.38e-03 / 2.61e-04 / 1.28e-04 |
| conductivity_mass | 3 | 1.58e-03 / 2.71e-06 | 2.72e-02 / 8.81e-04 / 1.05e-04 | 1.80e-02 / 1.12e-03 / 8.08e-04 |
| conductivity_mass | 6 | 2.76e-04 / 8.24e-08 | 6.40e-03 / 2.08e-05 / 3.15e-05 | 6.22e-03 / 2.34e-04 / 1.33e-04 |
| shifted | 3 | 1.34e-03 / 1.93e-06 | 2.36e-02 / 6.70e-04 / 7.25e-05 | 1.77e-02 / 1.00e-03 / 7.45e-04 |
| shifted | 6 | 1.96e-04 / 4.16e-08 | 6.40e-03 / 2.05e-05 / 2.68e-05 | 6.37e-03 / 2.61e-04 / 1.29e-04 |

All reduced solves converged in at most 6 Newton updates.
The smallest reduced Hessian eigenvalue over all monitored iterates was 0.0244.
The largest relative linear residual was 4.92e-15.
The largest signed stepwise balance residual was -9.03e-09.
With all snapshot modes retained, the largest relative state difference
from the common snapshot-span solve was 8.57e-16 in the static
sweep and 4.25e-15 in the transients.
Across the six steps the concave-storage control gave a maximum positive
balance residual of 4.73e+03. The magnitude of this positive residual reflects
the control’s unstable growth, and its sign is the result.

## Interpretation

Each row compares all 15 ranks. A win means strictly smaller error.
The ratio divides the K0 error by the Euclidean error.

| Holdout observable | K0 wins / 15 | K0 / Euclidean error range |
| --- | ---: | ---: |
| Static field | 10 | 0.273–2.27 |
| Static flux | 10 | 0.0743–5.15 |
| Amplitude 0.3 field | 10 | 0.437–1.12 |
| Amplitude 0.3 flux | 11 | 0.116–1.4 |
| Amplitude 0.3 cycle loss | 10 | 0.118–2.44 |
| Amplitude 0.3 odd-step field | 10 | 0.438–1.12 |
| Amplitude 0.3 odd-step flux | 11 | 0.114–1.39 |
| Amplitude 20 field | 9 | 0.88–1.12 |
| Amplitude 20 flux | 9 | 0.658–1.32 |
| Amplitude 20 cycle loss | 11 | 0.345–1.65 |
| Amplitude 20 odd-step field | 10 | 0.787–1.05 |
| Amplitude 20 odd-step flux | 9 | 0.809–1.23 |

The field norm is the K0 norm expressed in field coordinates because
the unsaturated reluctivity is one and the element widths are uniform.
That norm favors the objective targeted by K0 POD. The surface-flux
and cycle-loss errors use scalar outputs independent of the POD metric.

The fixed and mean tangent metrics generally track K0. Across the
observables and ranks above, their error ratios against K0 range from
0.975 to 1.04 and
0.524 to 1.89, respectively.
Using a 0.1% relative difference as a three-digit agreement check,
136 of 180 fixed-tangent errors
and 65 of 180 mean-tangent errors meet that check.
The metrics give broadly similar errors at most ranks, with some
observable-specific differences. K0 is a reasonable state-independent
default for this slab.

At full snapshot rank each basis describes the same trial space and
gives the same minimizers. At reduced rank the metric determines which
directions the basis retains. For an exact backward Euler minimizer
of the restricted convex energy, the discrete balance inequality holds
by construction. Its signed residual checks the numerical solve and
cannot rank the POD metrics.

## Reproduce

From this folder, run Wolfram Language and then compare a six-step
rank-three transient with the independent NumPy/SciPy assembly and solve.

```sh
wolframscript -file study.wls results.json
python -m pytest -q ../../../tests/test_mor_nonlinear_pod_records.py
```
