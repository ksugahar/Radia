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
