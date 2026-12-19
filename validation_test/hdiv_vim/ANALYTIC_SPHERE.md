# Analytic sphere reference

For a unit sphere in the uniform applied field $H_0\hat z$, uniform axial
magnetization $M\hat z$ gives the interior field
$H_{\mathrm{in}}=H_0-M/3$. Use $H_0=10^4$ A/m. For the linear law
$M=\chi H_{\mathrm{in}}$ with $\chi=999$, the exact magnetization is
$M=3\chi H_0/(\chi+3)$.

For saturation use $M(H)=(2M_s/\pi)\arctan[\pi\chi_0 H/(2M_s)]$,
with $M_s=30000$ A/m and $\chi_0=999$. The expression is odd and its
initial slope is $\chi_0$. Solve $H+M(H)/3-H_0=0$ on $[0,H_0]$.
The residual is strictly increasing and has opposite signs at the endpoints.
Use dimensionless field $u=H/H_0$ for a scalar tolerance of $10^{-14}$.
Compare bisection with Newton iteration using the analytic derivative.

At exterior position $\mathbf r$, set
$\mathbf m=(4\pi/3)M\hat z$. The exact total flux density is

$$
\mathbf B(\mathbf r)=\mu_0\left[H_0\hat z+
\frac{3\hat{\mathbf r}(\hat{\mathbf r}\cdot\mathbf m)-\mathbf m}
     {4\pi |\mathbf r|^3}\right].
$$

Use the same six points for all meshes, in sphere-radius units:
$(0,0,1.5)$, $(0,0,2)$, $(0,0,3)$, $(1.5,0,0)$, $(0,2,0)$,
and $(1.5,1.5,1.5)$. Compare total exterior B by the maximum pointwise
relative vector error and the ratio of RMS vector error to RMS reference
magnitude. Compare interior magnetization by the volume RMS vector error
divided by $|M|$, integrated over the numerical domain.

## Discretizations

The body-fitted route uses one tetrahedral mesh per maximum element size and
curves that mesh to order 2 after completing its order-1 geometry cases.
Both geometry versions use HDiv orders 1 and 2.

The mapped route uses a core cube of half-width $a=1/2$ and six structured
shell blocks. For a point $x$ in a shell block let $r$ be its signed
face-normal coordinate, taken positive toward the outer face. Put
$q=x/r$ and $t=(r-a)/(1-a)$. The map is
$[a(1-t)+t/\|q\|_2]q$, with the identity map in the core. The adjacent shell
blocks agree on the shared faces, and the dominant coordinate defining $r$
is fixed within each shell block. Flat geometry uses mapped vertices.
Quadratic geometry also maps the Netgen second-order nodes and advertises
order 2 to the production HDiv Piola transformation.

The nonlinear solver receives a sampled table of the analytic law, with
2048 logarithmically spaced positive H samples from 0.01 to $10^7$ A/m,
plus the origin. The scalar oracle uses the continuous expression.

## Recorded study

The body-fitted comparison uses maximum element sizes 0.4, 0.32, and 0.25.
The JSON retains the attempted 0.6 and 0.5 levels and their solver failures.
At the finer levels, the generator's forward-Newton mode recovered the
reported nonlinear cases after the energy-Newton tangent checks failed.
The recorded convergence orders use the three completed refinement levels.

For a new body-fitted run, pass the wheel SHA-256 and its Radia source SHA
to `bench_analytic_sphere.py`, with `--sizes 0.4 0.32 0.25`. Retry failed
nonlinear cases with `--resume --material nonlinear --nonlinear-solver
forward-newton`. The mapped recipe uses `--hex-sizes 1 2 3` and
`--body-reference` pointing to the completed body-fitted JSON. The records
contain both geometry orders and both HDiv orders on each route.
