SATURATING_IRON_POD = r"""
## Energy-based POD for coupled eddy currents in a conductor and a saturating iron part

A copper ring with inner and outer radii of 14 and 16 mm, height 2 mm
and conductivity 5.8 × 10⁷ S/m surrounds an iron cylinder with radius
10 mm and height 10 mm. The iron uses 540 tetrahedra, quadratic geometry
(Curve(2)) and order-1 HDiv magnetization with 3,678 degrees of freedom.
The Fröhlich inverse law is H = M / [χ(1 − |M|/Ms)], with χ = 999
and Ms = 1.7 × 10⁶ A/m.

### Bases and test cases

Current and magnetization use separate bases. The current basis retains
a DC current direction and uses the resistance inner product. The
magnetization basis retains DC states and uses the demagnetizing matrix
plus a secant-weighted mass matrix as its energy metric. The energy-based
SVD combines linear responses at several secant permeabilities, including
near the knee, with nonlinear snapshots. The nonlinear magnetization
snapshots are centered on their respective DC states.

Training transients use biases of 0, 0.6 and 1.2 T at skin ratios a/δ
of 0.5 and 1.5, with a = 1 mm. The 15 test waveforms comprise biases
of 0.3, 0.8, 1.0 and 1.5 T at ratios 0.5, 1 and 1.5, a large swing,
a ramp and a prescribed net current. Full and reduced models use a
static initial state, a backward Euler startup step and then BDF2.

The table gives maximum absolute errors over the 15 cases with eight
current modes, solved with the primal-dual iteration below. Each entry
gives, in percent, the error of time-integrated copper loss, the relative
time L2 error of net ring current and the relative time L2 error of the
full magnetization state in the energy metric. The loss error is the
difference from the full model divided by the full-model loss. Periodic
cases are scored over the final cycle and the ramp over its whole record.

| Magnetization modes | DC states up to 1.2 T, all test cases held out | Includes the shared static start of all three 1.5 T cases, only their oscillation held out |
| ---: | ---: | ---: |
| 16 | 0.803 / 0.428 / 1.49 | 0.450 / 0.249 / 1.29 |
| 32 | 0.576 / 0.305 / 0.73 | 0.221 / 0.129 / 0.73 |
| 48 | 0.354 / 0.189 / 0.50 | 0.120 / 0.071 / 0.52 |

Across the three 1.5 T cases at 48 magnetization modes, the maximum
loss error drops from 0.354% to 0.013% with the shared DC state.

### Solving near saturation

The material energy has a logarithmic barrier at |M| = Ms. On the first
basis, plain Newton with line search stalled at all three sizes when
the field was ramped from zero. Starting from the projected DC state
scaled below Ms, it solved all three 1.5 T cases at 32 modes and failed
at 16 and 48 modes. With the added DC state, the ramp from zero still
stalled at 16 and 32 modes, while the scaled projected start worked
at all three sizes.

The safeguarded iteration based on the primal-dual Newton direction
treats the secant inverse susceptibility s = H/M as an unknown with sχ(1 − |M|/Ms) = 1.
It retains a line search, keeps magnetization strictly below saturation
and checks the original residual with the same scaled tolerance of
10⁻¹⁰. With a separate step fraction for s, a further limit that keeps
0.5% of the distance to Ms and a start from zero, it completed all 90
runs of this reduced model. Plain Newton completed 77 of them from at
least one of its two starts: 36 on the first basis and 41 on the second.
Its 13 failures were not confined to 1.5 T. With 16 modes, the three
1.0 T cases failed on both bases and the large swing on the second. The
77 runs agree in the recorded errors to four decimal places in percent.

In a separate one-step static check from zero at 1.5 T, with at most
150 iterations and without the 0.5% limit, an independent
step fraction for the secant unknown solved 6 of 6 basis configurations.
Plain Newton and the common-fraction iteration each solved 0 of 6.
One possible explanation is that a few points near Ms limit the common
step for all unknowns. Random small problems near saturation did not
show better reliability in general. If plain Newton stalls near Ms, try
the other iteration to check whether a feasible solution exists before
enlarging the basis.

Projection alone can violate the pointwise limit. At 1.5 T, projecting
onto the first 48-mode basis put 331 of 12,960 material points at or above
Ms. Check feasibility before starting Newton and scale a projected state
back into the admissible region if needed.

The synthetic example uses 30 smooth basis coefficients and 1,500
material points. The example does not reproduce the stall; it occurred
in the larger reduced model. The separate fraction takes fewer steps
than plain Newton at four of the five loads in this example.

| Load factor | Plain Newton | Common fraction | Separate fraction |
| ---: | ---: | ---: | ---: |
| 0.1 | 5 | 5 | 5 |
| 0.3 | 6 | 5 | 5 |
| 1 | 7 | 7 | 6 |
| 3 | 8 | 8 | 6 |
| 10 | 11 | 10 | 8 |

### Snapshot arrangement and reference comparison

On the 111-tetrahedron model, with 8 current and 48 magnetization modes,
the worst absolute loss errors are 0.128% for energy SVD and 0.121% for
greedy selection. With 8 current and 16 magnetization modes, they are
0.638% for energy SVD, 0.748% for sequential upward, 0.766% for greedy
and 2.279% for sequential downward. Sequential training takes the DC
states first, then rising (upward) or falling (downward) skin ratio and
bias. All arrangement runs used plain Newton. The downward result covers
12 of 15 cases. Its three 1.5 T cases did not converge with plain
Newton, and the primal-dual method was not tried there.

The 540-tetrahedron full model was compared with an axisymmetric finite
element reference for one waveform, a 0.05 T swing about 1.2 T at
a/δ = 0.5. The full model gives +0.42% integrated loss difference,
0.23% relative time L2 error for ring current and 0.084% for mean axial
magnetization. The other cases on this mesh were scored against the
full model.

### Scope

The results cover one geometry, one single-valued law without hysteresis
and azimuthally uniform ring current. Material evaluation uses all
12,960 points. The resistance, reactance and loss results use the ring
operators at the stated mesh, a 48 × 4 × 4 quadratic hexahedral grid.
These comparisons do not test the quadrature of the curved hexahedral
ring operators. At 2.0 T, outside the test range, convergence was
unreliable: one or two of six configurations met the tolerance depending
on the run, and some stopped just above it. The relative discrete
energy-balance defect was at most 1.3 × 10⁻¹¹ where loss exceeds 10⁻⁸ of
its peak. In the ramp tail, loss falls below 10⁻²⁵ of its peak and the
relative defect is ill-scaled. The measurements support no speed claim.

The NumPy example is in `radia_mcp.mor.saturating_iron`.
"""
