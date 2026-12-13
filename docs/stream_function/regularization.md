# Regularisation choices for FE-direct ψ

> Runnable companion: [`regularization.ipynb`](regularization.ipynb) runs every
> regularisation mode live on the same planar problem (the math stays here).

The SF problem `A ψ = B_target` with `M = 25` constraints and
`ndof ≈ 1773` (H¹ order 2) is **massively underdetermined** — there
are infinitely many ψ vectors that hit `B_target` exactly.  Choosing
*which* such ψ to return is the role of the **regularisation**.

Five options shipped, all in
[`demo_planar_uniform_fem_psi_advanced.py`](demo_planar_uniform_fem_psi_advanced.py)
via `--regularize {l2, l2_aca, h1, h1_sigma, inductance_diag, linf}`.

## Quick comparison table (planar uniform Bz benchmark)

| Mode               | Math                                       | RMS      | p2p/mean | Contours | Wall  | Physical meaning                |
|--------------------|--------------------------------------------|----------|----------|----------|-------|---------------------------------|
| `l2`               | `min ‖ψ‖²` s.t. `Aψ=B`                     | 1.78 %   | 7.59 %   | 56       | 0.05s | numpy lstsq, default            |
| `l2_aca`           | same via HACApK ACA+TSVD                   | 1.78 %   | 7.59 %   | 56       | 0.10s | validates ACA+ contract         |
| `h1`               | `min ∫\|∇ψ\|²` s.t. `Aψ=B`                  | 2.09 %   | 6.81 %   | 27       | 1.0s  | min surface current L² norm     |
| `h1_sigma`         | `min ∫(1/σ)\|∇ψ\|²` s.t. `Aψ=B`             | 1.17 %\* | 4.01 %\* | 44       | 1.0s  | true ohmic dissipation          |
| `inductance_diag`  | `min ∑ wᵢ \|∇φᵢ\|²` with `wᵢ ~ size(elᵢ)` | 2.46 %   | 7.75 %   | 27       | 1.0s  | self-inductance proxy           |
| `linf`             | min residual s.t. `\|∇ψ\|_∞ ≤ J_max`        | exp.     | exp.     | depends  | slow  | hot-spot suppression            |

\* For `--sigma-cf "exp(-(x*x + y*y) / 0.02)"` (Gaussian concentration).

## When to pick which

### `l2` / `l2_aca` (default)

When you don't care about smoothness, just want the lowest-norm `ψ`
that hits `B_target`.  `l2_aca` routes through HACApK ACA+TSVD instead
of numpy lstsq — at our M=25 scale this is *slower* (1.12s vs 0.92s)
because ACA+ overhead dominates, but the win is when M >> 25 or each
matrix entry is expensive (= material kernels via Radia HDiv-VIM, where
each entry is a Radia container solve).

### `h1` — minimum surface current density

```python
min ∫_Γ |∇ψ|² dA   s.t.   A ψ = B
```

Since `|K| = |∇ψ|` (with `K = n̂ × ∇ψ`), this minimises
`∫_Γ |K|² dA` — the L² norm of the surface current density.  This
is the **physically motivated default**: minimum surface current
magnitude.

Implementation (closed-form via Lagrangian):

```python
S = H1 stiffness matrix   = ∫ ∇φᵢ · ∇φⱼ dA
ψ = S⁻¹ Aᵀ (A S⁻¹ Aᵀ)⁻¹ B   # smallest H¹ seminorm hitting B exactly
```

The `(A S⁻¹ Aᵀ)` system is `M × M` (small); the heavy lift is
`solve(S, Aᵀ)` which is `ndof × M`.  No α to tune.

### `h1_sigma` — true ohmic dissipation

```python
min ∫_Γ (1/σ(x, y)) |∇ψ|² dA   s.t.   A ψ = B
```

Weights the H¹ seminorm by `1/σ(x, y)`, the local resistivity.  When
`σ` is large somewhere, the optimiser will preferentially place
current there (low dissipation).  When `σ → 0`, current is pushed AWAY
from that region.

Use cases:

  - **Forbidden regions**: `σ(x, y) = 1 / (1 + 100·IfPos(x²+y²-0.04, 1, 0))`
    pushes all current inside the disc of radius 0.2.
  - **Litz wire / mask**: variable resistivity from a 2D conductivity
    map.
  - **Active shielding**: spatially-varying penalty.

The expression is parsed in `eval()` with `IfPos`, `exp`, `sqrt`,
`sin`, `cos`, `log` and the spatial CFs `x`, `y` in scope.

### `inductance_diag` — self-inductance proxy

Diagonal approximation of the **true self-inductance form**

    L = (μ₀ / 4π) ∫∫ ∇ψ(x) · ∇ψ(y) / |x − y| dA(x) dA(y)

by weighting `|∇ψ|²` by a per-element characteristic length
`size(element)` (NGSolve `specialcf.mesh_size`).  Captures the
leading-order self-energy contribution; the full off-diagonal form
needs surface BEM (= ngsolve.bem `MaxwellSL` on a thin 3D shell, TODO).

Use as "physics-flavoured smoothing" rather than a strict inductance
optimum.  Not actually better than `h1` numerically.

**Full inductance implementation path** (open extension): use
the supported `ngsolve.bem` Laplace single-layer formulation on a thin
3D shell embedding the source plane (the former Maxwell potential class
was removed in 2607); assemble and validate the bilinear form
`∫∫ K(x)·K(y)/(4π|x-y|) ds(x) ds(y)`; combine with the constraint
`A ψ = B` in a Lagrangian.  ~1 week.

### `linf` — peak current cap (experimental)

```python
min ‖A ψ − B‖²    s.t.    max_vertex |∇ψ(v)| ≤ J_max
```

Cap the peak surface current density to avoid hot spots.  Solved via
scipy SLSQP with per-vertex quadratic constraints; warm-started from
the `h1` solution.

**EXPERIMENTAL**: SLSQP at ndof = 1773 H¹ order-2 is slow and may not
satisfy the tight cap.  Tune with `--order 1 --maxh 0.05` for smaller
problem.  Practical fix would be IRLS or ADMM (1 day work).

## Combining with Path-A iteration

All regularisation modes compose with `--compensated-iter` from
[`demo_planar_uniform_fem_psi.py`](demo_planar_uniform_fem_psi.py).
Path-A iteration RE-USES the inner solver's cached factorisation:

```bash
python demo_planar_uniform_fem_psi_advanced.py \
    --regularize h1 --order 3 \
    --compensated-iter 100 --compensated-step 0.05
```

Best results combine `h1` regularisation + `order=3` + Path-A.

## High-order ψ sweep

| order p | ndof    | RMS     | p2p/mean | Notes                          |
|---------|---------|---------|----------|--------------------------------|
| 1       | ~500    | 1.02 %  | 3.77 %   | piecewise linear, surprisingly OK |
| 2       | ~1773   | 2.09 %  | 6.81 %   | default                        |
| **3**   | ~3700   | **0.51 %** | **1.83 %** | **sweet spot**             |
| 4       | ~6000   | 2.04 %  | 7.65 %   | regression                     |
| 5       | ~9000   | 2.09 %  | 7.27 %   | plateau                        |

**Non-monotone in p**: the FE smoothness × `nlevels=12` contour
extraction × single-stroke chain interaction has a resolution-matched
sweet spot at p=3 for our default mesh.  This is a benchmark-class
observation, not a generic FE convergence statement.

## Design rule: deformation + near-optimal baseline can backfire

Empirical (planar uniform Bz, same target):

  - order=3 H¹ baseline:                       RMS 0.51 %
  - order=3 H¹ + bump deform (20 trials, 27s): RMS 0.82 %    **(worse!)**
  - order=2 H¹ baseline:                       RMS 2.09 %
  - order=2 H¹ + bump deform (20 trials, 22s): RMS 0.77 %    (better)

When baseline is already sub-0.5 %, the CMA-ES outer loop wastes its
budget searching for a sub-percent improvement and gets stuck.  When
baseline is several percent, deformation helps a lot.

  **RULE**: turn deformation OFF when single-shot accuracy is already
  better than what your CMA-ES budget can credibly improve on.

## Generalized singular modes in the stiffness metric

For `A ≈ C Dᵀ`, compute economy QR factorizations `C = Qc Rc` and
`D = Qd Rd`. Solve `S X = Qd` on the free DOFs and factor the small
Gram matrix `Qdᵀ X = L Lᵀ` by Cholesky. The SVD of `Rc Rdᵀ L`
gives singular values `σ` and vectors `Ub, Vb`. The field modes
`U = Qc Ub` are orthonormal in field space. The physical modes
`V = X L⁻ᵀ Vb` satisfy `Vᵀ S V = I` and `A V = U diag(σ)`.

For the retained modes, the regularized solution is
`ψ = V diag(σ / (σ² + α)) Uᵀ B`. At full retained rank and positive
`α`, it minimizes `||A ψ − B||² + α ψᵀ S ψ` for the approximated
response. For `S = I`, the formula reduces to the standard TSVD with
Tikhonov damping. A stiffness assembled with a constant-potential null
space requires a gauge restriction or a positive mass term before use.

The stiffness factorization and small SVD are reused across targets and
alpha values. See the [API reference](api.md#regularizedtsvdbase-s) for
mode selection and alpha bisection.

### IRLS for L∞ on top of the cache

The bounded-ratio active-set IRLS (`solve_linf_irls` in
[`demo_planar_uniform_fem_psi_advanced.py`](demo_planar_uniform_fem_psi_advanced.py))
replaces the slow scipy SLSQP path:

  - ACA+TSVD of `A` runs ONCE.
  - Each IRLS iter rebuilds `S^(k)` (weighted H¹ stiffness with
    per-vertex penalty depending on the previous iterate's gradient
    distribution) and a fresh `RegularizedTSVD.FromMetric(res,
    S^(k))` cache.  The vertex weights are **bounded-ratio**
    (`weight_ratio_max`, default 20) and **damped** (default 0.5)
    to prevent the classical pure-Lawson IRLS oscillation.
  - An optional final scalar rescale guarantees `max_v |∇ψ| ≤ jmax`
    exactly.

On the planar uniform-Bz benchmark, the H¹ baseline already has
peak/mean gradient `≈ 1.47` (nearly L∞-uniform), so the IRLS gives
only modest (10 – 30 %) peak reduction; the value of the cached form
is more visible on geometries where the H¹ baseline has hot spots
(e.g. surface-deformed coils, asymmetric targets).  The framework
scales without re-factorising `A`.

## Optimising the regularisation SHAPE (fixed surface, ACA+ reused)

The deformation outer loop ([deformation.md](deformation.md)) moves
the *surface* — so `A` changes every Optuna trial and the whole
`RegularizedTSVD` is rebuilt.  The dual move is to keep the surface
fixed and optimise *where the current is allowed to flow* by varying
the conductivity field `σ(x, y)` in the `1/σ`-weighted H¹ seminorm.
Now `A` is **constant**, so the ACA+TSVD base `(U, Σ, V)` is computed
ONCE and reused across every trial — only the generalized-mode decomposition
`S⁻¹V + W = Vᵀ S⁻¹ V` is rebuilt per trial.

[`demo_reg_hyperparam_aca.py`](demo_reg_hyperparam_aca.py)
runs CMA-ES over a Gaussian conductivity feature

    σ(x, y) = 1 + amp · exp(−((x−cx)² + (y−cy)²) / width)

(parameters `amp, cx, cy, width`), with the inner solve
`min ∫(1/σ)|∇ψ|² s.t. A ψ = B` using the cached response.

### Result (planar uniform Bz, 30 trials, 15 s)

| Quantity            | Uniform σ (= plain H¹) | Optimised σ |
|---------------------|------------------------|-------------|
| single-stroke chain RMS | 2.09 %             | **0.73 %**  |
| wire length         | 18.98 m                | 18.91 m     |

The optimiser finds `amp ≈ −0.81` (an ~80 % conductivity DIP at the
centre), which pushes surface current toward the periphery — the
Helmholtz-like distribution that produces a more uniform central
`Bz`.  This drops chain RMS by **2.9×** with NO geometry change, NO
new target, and NO surface manufacturing cost — purely by reshaping
the regularisation penalty.  It is comparable to what the surface
deformation loop achieves (0.77 %), via an orthogonal and physically
cheaper degree of freedom.

### What the cache buys here

```
ACA+TSVD base (U, Sigma, V):   computed ONCE  (~33 ms)
per trial:  build S(sigma)  ->  build generalized modes  ->  solve
            (reuses the ACA+ response)
```

At FE-direct scale (cheap `A(i, j)`) the ~33 ms ACA+ base is small, so
the wall-clock win is modest.  The pattern is what matters: when each
`A(i, j)` is a **material-kernel** evaluation (Radia `rad.Solve()` +
`radia.Field()`, ~100× slower per entry), the ACA+ base dominates and
reusing it across a 30-trial Optuna sweep is the entire performance
argument for reusing the response factors.

## Pushing the (homogeneity, peak-J) Pareto front

The stiffness-metric Tikhonov α-sweep traces the front for a **fixed** design.  Three
**stackable levers** push the whole front toward the origin (lower peak at
the same homogeneity):

| Lever | Mechanism | Effect (planar gradient hot-spot, order-3 ψ) |
|-------|-----------|----------------------------------------------|
| **1. Tikhonov α** | moves ALONG the front (misfit ↔ seminorm) | the front itself (free α-sweep) |
| **2. L∞ seminorm** (IRLS) | redistributes current within a FIXED `A` | **−18 %** peak (median) at matched homogeneity |
| **3. geometry** (former size) | changes `A` itself — more room for the current | **−34 %** exact-homog peak (former 18 → 42 cm) |
| **4. sheet-metal** (板金) deform | FORM the surface `z=f(x,y)` (changes `A`), optimise the shape | **−17 %** exact-homog peak, whole front **−5…−18 %**, at FIXED average standoff |

**Sheet-metal (板金) deformation — honest decomposition.** Forming the
conductor surface lowers the peak two ways, and they must be separated to
make an honest claim:

  - **Standoff** — forming the sheet *closer* to the target (smaller average
    gap).  Large (≈ −53 % here) but achievable by simply repositioning a
    FLAT former, so it is **not** genuine forming.
  - **Bending** — reshaping at **fixed average standoff** (a **zero-mean**
    deformation).  This is the genuine sheet-metal contribution.

[`demo_pareto_deform.py`](demo_pareto_deform.py)
defaults to the zero-mean (pure-bending) constraint and optimises the shape
**per homogeneity level** (CMA-ES over a Gaussian-localised polynomial basis,
warm-started across α, `|z| ≤ 5 cm`).  The genuine bending pushes the WHOLE
front down ~ **−5 to −18 %** (best −17 % near exact homogeneity).  Note the
planar field is distance-dominated, so the pure-bending benefit is bounded
(richer DOF does not break it without raising the `|z|` cap).

**Cylinder — the lever flips.**  On a cylinder the *out-of-surface* (radial)
forming is WEAK (~ −3 %, the optimiser barely uses the `|dr|` budget); the
*in-surface* axial bending is the DOMINANT lever — opposite of the plane.  A
length-preserving axial reparametrisation `Z(z) = z + Σ_k b_k sin(kπ(z+L/2)/L)`
redistributes the loop spacing ALONG the surface at FIXED radius, so it is
**100 % genuine forming with NO standoff component** (no zero-mean trick
needed).  It pushes the whole cylinder Gx-fingerprint front down
~ **−10 to −25 %** (best −25 %), done correctly (local-spacing peak +
spacing-weighted seminorm `S`, monotone reparametrisation).  See
[`demo_pareto_cylinder_deform.py`](demo_pareto_cylinder_deform.py)
(`--target {gx,c2,s2,z2} [--azimuthal]`).

The in-surface lever has TWO directions (axial `Z(z)` and azimuthal
`Φ(φ)`), and **which one matters follows the target's azimuthal order `m`**:

| target | `m` | axial-only | azimuthal benefit (2D vs axial) |
|--------|-----|-----------|----------------------------------|
| `Gx = x` | 1 | −16 % | **+0.0 %** (smooth `cos φ`, no azimuthal hot spot) |
| `Z2 = 2z²−r²` | 0 | −20 % | −1.8 % (axisymmetric → axial dominates) |
| `S2 = xy` | 2 | −11 % | −1.2 % |
| `C2 = x²−y²` (ellipse) | 2 | −5 % | **−5.4 %** (2D ≈ DOUBLES it to ~ −10 %) |

So **axial-only** is the right default for `Gx` / `Z2`; turn on
`--azimuthal` for the high-`m` azimuthal shims (`C2` ellipse / `S2`), where
the azimuthal current has genuine hot spots to redistribute.

The optimal forming direction is geometry-dependent (out-of-surface on the
plane, in-surface on the cylinder; and within the cylinder, axial vs
azimuthal by target symmetry) — the same plane-vs-cylinder reversal seen for
the single-stroke distortion lever in [single_stroke.md](single_stroke.md).

Levers 1–2 reuse one ACA factorisation (the `+ α I` core + the cheap
recompute generalized modes); lever 3 rebuilds `A` + ACA per geometry — the EXPENSIVE
outer loop wrapping the cheap inner front.  This is the natural nesting for
a **multi-objective optimiser**: NSGA-II over (geometry, α) traces the
3-objective (homogeneity, peak, **former size**) surface, autonomously
finding that low peak at a given homogeneity *requires* a larger former
(the geometry-peak coupling).  See
[`demo_pareto_geometry_nsga.py`](demo_pareto_geometry_nsga.py).

On the **cylinder** (Gx fingerprint, the standard MRI/shim geometry) the
geometry lever is the cylinder **length**, and it behaves differently:
instead of monotone diminishing returns it has an **optimum** (≈ 50 cm for a
15 cm-radius former over a ±8 cm DSV, **−37 %** vs a 32 cm cylinder) — once
the length covers the DSV, loops beyond ≈ ±2·DSV barely reach the target so
a longer cylinder stops helping.  The optimal lever direction is
geometry-dependent (cf. the planar vs cylinder sheet-metal-distortion lever
in [single_stroke.md](single_stroke.md)).  See
[`demo_pareto_cylinder.py`](demo_pareto_cylinder.py).

### Cross-reference

  - Theory: [theory.md](theory.md)
  - Single-stroke discretisation: [single_stroke.md](single_stroke.md)
  - Surface deformation: [deformation.md](deformation.md)
  - API: [`radia.stream_function.RegularizedTSVD`](../../src/radia/stream_function.py)
  - Demos: [`demo_regularized_aca.py`](demo_regularized_aca.py)
    (5-mode sweep), [`demo_reg_hyperparam_aca.py`](demo_reg_hyperparam_aca.py)
    (σ-shape optimisation, ACA+ reused),
    [`demo_pareto_tikhonov_aca.py`](demo_pareto_tikhonov_aca.py)
    (**(homogeneity, peak-J) Pareto front** via the stiffness-metric Tikhonov α-sweep —
    the direct application of the `+ α I` core: one ACA factorisation, the
    whole front swept at ≈ 50 µs/point),
    [`demo_pareto_geometry_nsga.py`](demo_pareto_geometry_nsga.py)
    (geometry lever + NSGA-II joint front),
    [`demo_pareto_cylinder.py`](demo_pareto_cylinder.py)
    (cylinder Gx, length lever with an optimum),
    [`demo_pareto_deform.py`](demo_pareto_deform.py)
    (planar sheet-metal / 板金 bending lever, zero-mean genuine-forming
    decomposition),
    [`demo_pareto_cylinder_deform.py`](demo_pareto_cylinder_deform.py)
    (cylinder in-surface axial bending — the dominant cylinder lever, radius
    fixed = 100 % genuine, −10…−25 %)
  - MCP topic: `streamfunction(topic=regularized)`
