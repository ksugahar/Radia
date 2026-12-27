CONDUCTOR_SURFACE_SNAPSHOTS = r"""
## Energy-based POD with surface-impedance snapshots

Radia does not offer this method. In a conductor volume integral model
with J = curl T and T x n = 0, a coarse volume space can miss the skin
layer. Solve for the surface current K at training frequencies for each
excitation, using Zs = (1+i)/(sigma delta). Extend K inward along each
face with factor (1+i)/delta exp(-(1+i)d/delta), where d is the depth
and delta is fixed at its training value. Use the real and imaginary
parts as real columns. Include volume columns for low frequency and
surface snapshots for high frequency. Retain the DC current during
optional POD in the resistance metric.

Use the same current representation for the inductive source, its test
function and resistance. With a fixed real basis Q, congruence gives
Q^T R Q and Q^T L Q, both constant and symmetric. Resistance is positive
definite for independent columns and inductance is positive semidefinite
when the full magnetic energy is nonnegative. The reduced equations are
a passive R-L model and can also be integrated in time.

### Coaxial filament example

A copper ring has a 2 mm square section, mean radius 15 mm and
conductivity 5.8e7 S/m. The skin-depth ratio a/delta uses the half-side
a = 1 mm. The cosine-spaced cross-section cells cluster near the faces.
The reference solves with one azimuthal current per cell using the same
operators as the projections. Each cell carries total current I, so for
area A its resistance is 2 pi r/(sigma A). The exact DC current density
is proportional to 1/r and the DC resistance is
2 pi/[sigma (2a) log((r+a)/(r-a))].

For loops of radii r and s and axial separation z, the Neumann integral
reduces by azimuthal invariance to
mu r s/2 times the integral of cos(theta)/sqrt((r-s)^2+z^2+
4rs sin^2(theta/2)) over one revolution. With m = 4rs/((r+s)^2+z^2),
the substitution to a half angle gives
mu sqrt(rs/m)[(2-m)K(m)-2E(m)] using complete elliptic integrals
in the parameter convention. Near distinct cells the example averages
this kernel by tensor-product Gauss quadrature on both sections.
For self inductance the local kernel is mu r [log(8r)-2-log(rho)]
at transverse separation rho. For a rectangle of width w and height h
the mean of log(rho) is the integral of log(sqrt(x^2+y^2)) against
the two triangular difference densities (w-|x|)/w^2 and (h-|y|)/h^2.
Integrating on the positive quadrant gives the logarithms and arctangents
in the example's rectangular self term. This local approximation uses
the cell centre radius. Far pairs use the filament centres.

The standalone surface model uses the outer cells. The enriched model
has DC and eight real surface columns from ratios 3 and 5, with a
transport voltage and a spatially uniform axial field as excitations.
The five-mode model keeps DC and uses resistance-weighted POD of
enriched solutions at ratios 0.5, 1, 2, 3.5 and 5. Signed errors (%)
below are relative to the full solution. Loss is for the uniform field.
Current error is the relative resistance-norm error for the uniform
field in the enriched model. Each entry gives the 40 / 56 cells per
side results.

| a/delta | Surface R | Degree-2 volume R | DC + surface R | DC + surface loss | 5-mode R | 5-mode loss | DC + surface current |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.5 | -75.00 / -75.00 | -0.00 / -0.00 | -0.01 / -0.01 | -0.01 / -0.01 | -0.01 / -0.01 | -0.02 / -0.02 | 1.43 / 1.43 |
| 1 | -51.65 / -51.65 | -0.01 / -0.01 | -0.07 / -0.07 | -0.08 / -0.08 | -0.11 / -0.11 | -0.13 / -0.13 | 3.52 / 3.53 |
| 1.5 | -36.03 / -36.03 | +0.00 / +0.00 | -0.17 / -0.17 | -0.16 / -0.16 | -0.23 / -0.24 | -0.19 / -0.19 | 6.13 / 6.14 |
| 2 | -30.02 / -30.03 | -0.02 / -0.02 | -0.11 / -0.11 | -0.13 / -0.13 | -0.02 / -0.01 | -0.06 / -0.05 | 8.04 / 8.06 |
| 3 | -26.52 / -26.50 | -4.37 / -4.40 | +0.18 / +0.18 | +0.08 / +0.07 | +0.39 / +0.39 | +0.16 / +0.16 | 10.26 / 10.28 |
| 4 | -23.53 / -23.50 | -16.15 / -16.21 | +0.27 / +0.27 | +0.23 / +0.23 | +0.30 / +0.29 | +0.35 / +0.35 | 11.49 / 11.52 |
| 5 | -21.49 / -21.46 | -28.67 / -28.72 | +0.36 / +0.36 | +0.37 / +0.37 | +0.96 / +0.96 | +0.98 / +0.98 | 11.89 / 11.93 |
| 10 | -16.61 / -16.54 | -62.05 / -62.07 | +1.78 / +1.77 | +1.66 / +1.64 | -20.54 / -20.58 | -22.07 / -22.12 | 17.18 / 17.34 |

The low-frequency volume approximation and high-frequency enrichment
serve different parts of the range. Loss may agree by cancellation
even when the current distribution differs. The reduced basis is
qualified only over its checked training range. At ratio 10 the five
modes miss resistance by about 21%.

With a second coaxial ring carrying the opposite current, reflection
reduces the transport problem to the self block minus the mutual block.
At ratio 5 the resistance errors (%) were as follows (40 / 56 cells
per side). Train with the conductors and excitations that will occur.

| Axial gap (mm) | Isolated-ring training | Paired-ring training |
| ---: | ---: | ---: |
| 2 | -12.48 / -12.48 | +0.73 / +0.73 |
| 0.5 | -34.05 / -34.05 | +1.34 / +1.34 |

### Separate three-dimensional calculations

In a Cartesian evaluation of the axisymmetric ring with 10 x 10
section cells and 156 sectors, the largest errors through ratio 5
against the axisymmetric finite element reference were 0.98% in R,
0.27% in reactance and 0.74% in loss with one current value per cell
used consistently. A copper sphere gave at most 0.7% loss error through
ratio 5 against the analytic solution, with -0.18% at ratio 5.

For a copper cube in a uniform field, a 2 x 2 x 2 hexahedral H(curl)
volume space with zero tangential T was projected using finite element
integration and compared to the same-mesh finite element reference.
At ratio 5 the signed loss error and relative L2 current error were:

| Order | Volume only | With surface snapshots at 3 and 5 |
| ---: | ---: | ---: |
| 2 | -29.5% (58.8%) | -2.5% (22.5%) |
| 3 | -8.2% (30.2%) | -1.0% (11.6%) |

The order-3 enriched loss error stayed within 0.6% through ratio 4.
The richer volume space helped describe the current across edges.
The simple face-wise extension preserves divergence-free current
only where the current runs along the edges.

A separate integral calculation used 64 hexahedra graded toward the
cube surface. Through ratio 5 the order-2 graded volume space gave
worst loss error 0.67% with 16% current error, while the surface-enriched
calculation on 64 cells gave 1.13% and 11%. The two trial spaces had
58 and 28 unknowns, respectively. The graded volume model
needed four POD modes for 1% current error in one field direction.
Surface enrichment can use fewer unknowns and is optional. These
results give no speed recommendation. These tests did not include coupling to iron. See
`saturating_iron_pod` for coupled eddy currents and saturating iron.

### Bulk Krylov and surface-envelope snapshots over a wide band

This variant solves the linear diffusion problem (K + sM)x = b with a unit
field on the conductor surface. K is the gradient matrix, M the mass matrix
times mu sigma, and the field is 1 - s mu sigma x. The bulk columns B come
from repeated application of K^-1 M to K^-1 b, orthogonalized twice in the K
inner product. They keep the leading moments at zero frequency.
The surface column follows from s itself. For a slab of width L it is
cosh(k(x-L/2))/cosh(kL/2) - 1 with k = sqrt(s mu sigma), and a box uses the
product over its directions. With A = K + sM, replace the surface columns W by
W - B(B^T A B)^-1 B^T A W before the small solve.

Largest admittance error (%) for skin ratios from 0.03 to 300, by number of
columns. Greedy adds real snapshots, each at the frequency of the largest
residual, to a few bulk columns. Its last column gives the number of columns
for an error below 1%.

| Shape | Bulk only, 4 | Bulk + 1 surface | 3 bulk + 1 surface | Greedy, 4 | Greedy, columns for 1% |
| --- | ---: | ---: | ---: | ---: | ---: |
| Cylinder | 781 | 0.060 | 0.003 | 77.0 | 11 |
| Sphere | 705 | 0.137 | 0.011 | 65.4 | 11 |
| Square | 927 | 0.301 | 0.086 | 83.1 | 11 |
| Cube | 909 | 0.531 | 0.139 | 76.0 | 11 |
| L-shape | 1073 | 7.19 | 3.49 | 66.2 | not reached |

- A small admittance error can hide a local field error. On a
  0.8 x 0.5 rectangle, three columns gave 0.86% in admittance and 11.5% in
  the field within two skin depths of a corner. More bulk columns did not
  reduce the corner error.
- The surface column depends on s. This gives a harmonic sweep, not a fixed
  passive model for time integration. A fixed real basis with 12 poles for the
  cube was passive and differed by 10.9% in the sweep. A rational fit with 18
  poles matched the sweep within 0.01% and had an unstable pole.
- For a fixed basis, choose snapshots by the largest residual. On a slab and a
  cylinder with moderate bands, residual greedy reached 1e-6 with 6 and 9
  snapshots. Sampling evenly in log frequency took 9 for the slab and missed
  the target with 10 for the cylinder. Gaussian-process acquisition took 8 or
  9 for the slab and also missed it for the cylinder.

Records, reports and scripts:
https://github.com/ksugahar/Radia/tree/main/packages/radia-mcp/validation/energy_pod_linear

The executable NumPy and SciPy example for the ring is in `radia_mcp.mor.conductor_ring`.
"""
