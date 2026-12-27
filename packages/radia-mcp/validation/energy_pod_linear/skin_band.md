# Choosing snapshots across a thin-skin frequency band

Keeping the zero-frequency Krylov modes preserves their low-frequency
moments. Energy reorthogonalization keeps a well-conditioned basis,
and fixed real Galerkin projection preserves a passive reduced pencil.
Residual-greedy snapshots use that basis without requiring a tuned
nonzero expansion point. Frequency-dependent surface modes extend
the basis into the skin layer, with a different passivity guarantee.

This band test uses the conducting part of the slab and rectangle as
scalar diffusion domains, with unit field on the exposed surfaces.
It has no exterior inductance or series resistance. The slab is symmetric
about its centre. The rectangle receives the same boundary drive
on all four edges. With s = jω the field is 1 − s x, where x solves
(K + sS)x = b with zero trace, and b integrates the test functions.
The admittance is the mean field and its reciprocal is the impedance.
The reference uses tensor-product
quadratic finite elements with grading toward the exposed surfaces.
The fine-mesh change below quantifies spatial discretization.

Frequencies use s = jω and sweep from L/δ = 0.03 to 300, with L the
slab half-thickness or the rectangle's shorter half-side. Each
fixed method uses one full-system solve per basis vector. The
shift sweep includes seven in-band scales and two outside the band.
Its budget applies separately at each shift. The best and worst
rows summarize the whole sweep.
Bulk Krylov vectors seed the greedy basis. Each new sample uses
s = ω on the positive real axis corresponding to the largest
energy-dual residual on the imaginary-axis grid. This keeps the
fixed basis real and uses one solve per snapshot.

A local planar field profile is exp(−(1+j)d/δ), with d the distance
to a face. The solved variable represents the difference from the
unit boundary field, so the snapshot uses one minus the profile.
On the rectangle inverse-distance weights partition the four face
profiles. It uses four face snapshots with no corner correction.
At each frequency the surface snapshots are K-orthogonalized
against the fixed modes before the small Galerkin solve. Fixed
bulk modes remain in the space at every sample. The residual
orthogonality argument retains their leading moments near zero.
The harmonic operator is dissipative at each sample. A
frequency-dependent basis does not itself give a fixed rational
transfer or a passive Cauer realization. A fixed real Galerkin
basis retains a Stieltjes transfer with a realizable ladder,
even when its trial space comes from multiple frequencies. The
fixed greedy spaces preserve the first 2k compliance moments from
their k zero-frequency Krylov vectors. The normalized admittance
multiplies the compliance by s and includes a constant, so it
retains its DC value and the next 2k coefficients.

Rows named CLN are Galerkin projections on orthogonalized Krylov
vectors at the stated expansion point. No ladder network is computed.
The headline uses maximum relative admittance error across the band.
The lowest count is searched over the measured counts through seventeen.
A dash means unavailable or unreached. Shifted CLN is shown at its
best tested shift for the headline. The next table compares the
fixed methods at matched solve budgets two through eight using impedance error.
Errors use the modulus of the complex difference divided by the
reference modulus. All thresholds are relative to the discrete model.

| Case | Method | Min count at 1% | Min count at 0.1% | 2 | 3 | 4 |
|---|---|---:|---:|---:|---:|---:|
| slab | Zero-shift CLN | — | — | 2.76e+03% | 1.45e+03% | 874% |
| slab | Best shifted CLN | — | — | 244% | 184% | 147% |
| slab | Bulk + greedy | 11 | 14 | 328% | 133% | 68.5% |
| slab | Bulk + surface | 2 | 4 | 0.489% | 0.102% | 0.0918% |
| slab | Bulk + surface + greedy | 3 | 3 | — | 0.0938% | 0.0915% |
| rectangle | Zero-shift CLN | — | — | 3.47e+03% | 2.21e+03% | 1.38e+03% |
| rectangle | Best shifted CLN | — | — | 184% | 137% | 109% |
| rectangle | Bulk + greedy | 13 | 16 | 328% | 127% | 82.2% |
| rectangle | Bulk + surface | — | — | — | — | — |
| rectangle | Bulk + surface + greedy | 9 | 17 | — | — | — |

| Case | Solve budget | Zero CLN | Best shifted CLN | Worst shifted CLN | Bulk + greedy |
|---|---:|---:|---:|---:|---:|
| slab | 2 | 97.5% | 71% | 97.5% | 76.6% |
| slab | 3 | 95.4% | 64.9% | 95.4% | 57% |
| slab | 4 | 92.8% | 59.6% | 92.8% | 40.7% |
| slab | 5 | 89.6% | 54.8% | 89.6% | 28.3% |
| slab | 6 | 85.9% | 50.5% | 86.6% | 21.6% |
| slab | 7 | 81.8% | 46.4% | 85.6% | 14.3% |
| slab | 8 | 77.3% | 42.6% | 84.7% | 9.25% |
| rectangle | 2 | 98% | 64.9% | 98% | 76.6% |
| rectangle | 3 | 96.9% | 57.8% | 96.9% | 56% |
| rectangle | 4 | 95.2% | 52.2% | 95.2% | 45.1% |
| rectangle | 5 | 93.8% | 47.4% | 93.8% | 30.3% |
| rectangle | 6 | 92.2% | 43.2% | 92.2% | 25.3% |
| rectangle | 7 | 90.6% | 39.4% | 90.6% | 19.2% |
| rectangle | 8 | 89.1% | 36% | 89.1% | 13.8% |

| Case | Expansion point | Impedance error at 4 solves | At 8 solves |
|---|---:|---:|---:|
| slab | 1.800e-04 | 92.8% | 77.3% |
| slab | 1.800e-03 | 92.8% | 77.3% |
| slab | 3.878e-02 | 92.8% | 77.3% |
| slab | 8.355e-01 | 92.7% | 77.3% |
| slab | 1.800e+01 | 91.6% | 76.3% |
| slab | 3.878e+02 | 76.6% | 57.2% |
| slab | 8.355e+03 | 59.6% | 42.6% |
| slab | 1.800e+05 | 80.7% | 72.9% |
| slab | 1.800e+06 | 89% | 84.7% |
| rectangle | 2.880e-03 | 95.2% | 89.1% |
| rectangle | 2.880e-02 | 95.2% | 89.1% |
| rectangle | 6.205e-01 | 95.2% | 89.1% |
| rectangle | 1.337e+01 | 95.1% | 88.9% |
| rectangle | 2.880e+02 | 93.4% | 85.5% |
| rectangle | 6.205e+03 | 76.5% | 57.3% |
| rectangle | 1.337e+05 | 52.2% | 36% |
| rectangle | 2.880e+06 | 76.3% | 67.1% |
| rectangle | 2.880e+07 | 86.4% | 80.9% |

- Slab fine-mesh admittance changed by up to 0.0212%. The fine reference tail slope was -0.500 in log magnitude versus log frequency. At count 8, zero-shift CLN had 214% tail admittance error and its tail slope was -0.009. Greedy impedance error was 9.25%, below the best shifted result of 42.6%.
- Slab bulk + greedy reached 0.0021% minimum whole-band admittance error at total count 17.
- Slab bulk + surface reached 0.0918% minimum whole-band admittance error at total count 4.
- Slab bulk + surface + greedy reached 0.00633% minimum whole-band admittance error at total count 17.
- Rectangle fine-mesh admittance changed by up to 0.027%. The fine reference tail slope was -0.499 in log magnitude versus log frequency. At count 8, zero-shift CLN had 545% tail admittance error and its tail slope was -0.000. Greedy impedance error was 13.8%, below the best shifted result of 36%.
- Rectangle bulk + greedy reached 0.0407% minimum whole-band admittance error at total count 17.
- Rectangle bulk + surface reached 1.75% minimum whole-band admittance error at total count 7.
- Rectangle bulk + surface + greedy reached 0.0979% minimum whole-band admittance error at total count 17.
- Rectangle corner pointwise field errors reached 44.9% to 44.9% across the surface-only families at the highest frequency. The probes are within two skin depths of one corner.

The JSON includes every tested shift, greedy placement, bulk-subspace
defect and minimum sampled real admittance. The half-power tail
cannot be the large-frequency asymptote of a fixed finite rational
ladder. This is visible here as the tail slope flattens or steepens
as the finite model leaves its fitted frequency range.

References

- A. Kameari et al., Cauer Ladder Network Representation of Eddy-Current Fields for Model Order Reduction Using Finite-Element Method, IEEE Transactions on Magnetics (2018). [Paper](https://doi.org/10.1109/TMAG.2017.2743224)
- S. V. Yuferev and N. Ida, Surface Impedance Boundary Conditions, CRC Press. [Book](https://www.routledge.com/Surface-Impedance-Boundary-Conditions-A-Comprehensive-Approach-1st-Edition/Yuferev-Ida/p/book/9781315219929)
