"""Preconditioner catalog: classical, AMG, AMS (Hiptmair-Xu)."""

from radia_mcp.matrix_solvers.hddm_knowledge import HDDM, HDDM_POINTER

LOWEST_ORDER_HCURL_ROUTING = """
# Lowest-order H(curl) solver routing

For large real lowest-order curl-curl magnetostatics prefer **beta-zero AMS-PCG**.
Use `radia.p1_linear.SolveP1Linear` for linear total-A with constant scalar
material permeabilities, or `radia.p1_newton.SolveP1Newton` for nonlinear B-H.
These APIs require straight 3D tetrahedra, homogeneous tangential Dirichlet
conditions and a compatible current load; this route does not add Kelvin,
periodic, high-order, complex or A-V support. Call outside `ngsolve.TaskManager`:
the solver owns its assembly/solve regions and builds AMS outside them.

Use CG with AMS for real curl-curl, without a shift, and CG with AMG
for scalar H1. For T–Omega use a block preconditioner with AMS on T and
AMG on Omega. Convergence for that block setup has yet to be verified.
Reserve sparsecholesky for small problems. Complex-symmetric eddy systems
at lowest order use AMS with COCR. Check the true residual and measure setup and solve time.
"""

CATALOG = r"""
# Preconditioner catalog

A preconditioner M approximates A^{-1}.  Solving M^{-1} A x = M^{-1} b
converges in O(√κ(M^{-1} A)) iterations.  Goal: M should be cheap to
apply AND make M^{-1} A well conditioned.

| Family | Examples | Use case | Cost / apply |
|--------|----------|----------|--------------|
| **Diagonal** | Jacobi | Always works, weak | O(N) |
| **Triangular** | SOR / SSOR | Better than Jacobi for spd | O(nnz(A)) |
| **Incomplete factor** | IC, MIC, ILU(0), ILU(k) | Classical default | O(nnz(L)) |
| **Sparse approximate inverse** | SPAI, FSAI, AINV | GPU-friendly | O(nnz(M^{-1})) |
| **Algebraic multigrid** | Ruge-Stuben, Smoothed Aggregation, BoomerAMG | Large elliptic | O(N) |
| **Auxiliary space** | AMS (Hiptmair-Xu), ADS | H(curl), H(div) ★ | O(N) |
| **Domain decomposition** | BDDC, FETI-DP, Schwarz, HDDM (topic `hddm`) | Large or distributed | O(N/p) |
| **Block** | Block-Jacobi, Block-Gauss-Seidel | Saddle-point | O(N) |
"""


CLASSICAL = r"""
# Classical preconditioners — Jacobi / SOR / IC / MIC / ILU

## Jacobi (diagonal)
M = diag(A).  Very cheap (O(N) apply), but only works for
strongly-diagonally-dominant A.  Default fallback when nothing else
applies.

## (S)SOR — Symmetric Successive Over-Relaxation
M_SSOR = (D + ω L) D^{-1} (D + ω L^T)  with ω ∈ (0, 2).
Slightly better than Jacobi for spd; convergent for ω close to optimal.

## Incomplete Cholesky and modified incomplete Cholesky

Meijerink-vanderVorst 1977 — the original IC paper.  Symmetric M-matrices.

For A = L_A D_A L_A^T spd, the IC(0) factorization computes L̃ with the
**sparsity pattern of A** by dropping any fill-in:

```
L̃[i,j] = 0  for (i,j) ∉ pattern(A)
otherwise standard Cholesky
```

Then M = L̃ L̃^T ≈ A.  Apply: forward + back substitute on triangular
L̃ (sparse).

Kershaw 1978 — popularized incomplete-Cholesky CG in plasma physics.

Gustafsson 1978 — Modified IC: subtract row-sum of dropped entries
from diagonal.  Improves condition number of M^{-1} A from O(h^{-2})
to O(h^{-1}) for 2nd-order elliptic problems.

## Shift trick: when IC factorization fails (negative diagonal)

If A is indefinite (or has zero diagonal entries — see Periodic-Omega
in CLAUDE.md), Cholesky breaks down.  Standard fix: factor (A + α·M)
instead, with M = mass and α small.

## ILU(k) — Incomplete LU with level-of-fill

For non-symmetric A.  ILU(0) keeps sparsity of A; ILU(k) allows
fill-in up to level k.  Trade-off: larger k = better preconditioner
but more memory and apply cost.

NGSolve default for non-symmetric problems via:
```python
c = Preconditioner(a, "local")           # block Jacobi
c = Preconditioner(a, "bddc")            # BDDC
```

## Radia solver choices

Use CG with AMG for scalar Poisson and CG with AMS for lowest-order real SPD H(curl).
For 3D anisotropic scalar problems, performance depends on alignment. Consider
AMG with smoothed aggregation.
"""


AMG = r"""
# Algebraic Multigrid (AMG)

Geometric multigrid (GMG) requires a hierarchy of meshes; AMG builds
the hierarchy **from the matrix entries alone** — no geometry needed.
Critical when meshes are unstructured.

## Ruge-Stuben classical AMG (1987)

Reference: Ruge-Stuben, "Algebraic Multigrid", in McCormick (ed)
"Multigrid Methods", SIAM Frontiers vol 3, ch 4, 1987.

Steps:
1. **Coarsen**: partition DOFs into C (coarse) and F (fine) sets via
   strength-of-connection threshold θ (usually 0.25):
   `i strongly connected to j ⇔ |a_ij| ≥ θ · max_k |a_ik|`
2. **Interpolate**: build P (F → C+F) using strong connections.
3. **Coarse operator**: A_c = P^T A P (Galerkin).
4. **Smooth + V-cycle**: pre-smooth (Jacobi/GS), restrict residual,
   solve coarsest exactly, prolong, post-smooth.

Works well for **M-matrices** (Poisson, diffusion).  Struggles with
strong anisotropy and 3D HCurl curl-curl (need AMS instead).

## BoomerAMG (Henson-Yang 2002)

Reference: V. Henson, U. Yang, "BoomerAMG: A parallel algebraic
multigrid solver and preconditioner", Appl. Num. Math. 41(1):155-177,
2002.  DOI: 10.1016/S0168-9274(01)00115-5.

Industrial-strength parallel implementation of Ruge-Stuben (in C with
MPI).  Ships in **HYPRE** (LLNL).  De-facto AMG reference.

Key options:
- `coarsen_type`: 6 (Falgout, default), 8 (PMIS, parallel), 10 (HMIS)
- `interp_type`: 0 (classical), 6 (extended+i, default), 13 (FF1)
- `relax_type`: 6 (hybrid sym-GS, default), 18 (l1-Jacobi, parallel-safe)
- `theta`: 0.25 (strong connection threshold)

## Smoothed Aggregation AMG (Vanek-Mandel-Brezina 1996)

Alternative coarsening: group DOFs into aggregates, smooth tentative
prolongator with one Jacobi step.  Better for elasticity (vector PDEs)
and anisotropic problems.

Available in NGSolve via `Preconditioner(a, "h1amg")` (only for H1
scalar problems).

## AMGPreconditioner ★ (Sugahara lab, src/ext/ams)

Reference implementation: `src/ext/ams/include/ams/preconditioners/compact_amg.hpp`.

Lightweight Ruge-Stuben variant designed for NGSolve TaskManager:
- PMIS coarsening (parallel, deterministic given hash seed)
- Classical interpolation
- l1-Jacobi smoother (fully parallel, no triangular solve)
- V-cycle, ω = 1.0

Performance: no comparison against HYPRE BoomerAMG is stored in the
repository.  An earlier statement here claimed an iteration count and memory
footprint matching HYPRE; it had no evidence file behind it and has been
withdrawn.  Measured AMS iteration counts that use AMGPreconditioner as the subspace
solver are in the ams README Performance table.

## Anisotropy and weak scaling

Pure AMG (Ruge-Stuben) coarsens by strength-of-connection.  In
anisotropic problems (e.g. thin laminates aligned with one axis),
the strong direction is over-coarsened and the weak direction
under-coarsened → poor convergence.

Mitigations:
- Smoothed Aggregation with vector node aggregation.
- Compatible relaxation coarsening.
- Use AMG only on the **scalar subspace** (nodes), AMS for vector.
"""


AMS_HIPTMAIR_XU = r"""
# Auxiliary Space Maxwell Solver (AMS / HX) — Hiptmair-Xu 2007 ★

★ THIS IS THE validation runtime CORE PRECONDITIONER FOR HCurl PROBLEMS.

[LOCAL] 05_AMG_AMS/01_Hiptmair_Xu_2007_Nodal_Auxiliary_Space_Hcurl_Hdiv.pdf

Reference: R. Hiptmair, J. Xu, "Nodal Auxiliary Space Preconditioning
in H(curl) and H(div) Spaces", SIAM J. Numer. Anal. 45(6):2483-2509,
2007.  DOI: 10.1137/060660588.

## The problem AMS solves

The HCurl curl-curl system
```
A x = b   with A = ν · curl_h^T curl_h + α · M_h     (HCurl edge elements)
```
has a **huge** null space:  curl of any H1 scalar gradient is zero.
Classical preconditioners (Jacobi, IC, AMG-on-edges) fail because
they don't know about this kernel.

Hiptmair 1998 (predecessor) — first multigrid for H(curl), but
requires geometric multigrid.

## Hiptmair-Xu 2007 — the auxiliary space trick

The HCurl space has two **auxiliary** scalar subspaces:
1. **Gradient subspace**: G : H1 → HCurl,  G·φ = ∇φ
2. **Nodal coordinate**: Π : (H1)^3 → HCurl, Π·v = Π_h(v)  (nodal interpolation of vector)

Preconditioner application:
```
M_HX^{-1} v = S_h v                                 (fine smoother)
            + G * S_∇^{-1} * G^T v                  (gradient subspace correction)
            + Π * (S_x^{-1}, S_y^{-1}, S_z^{-1}) * Π^T v   (nodal subspace correction)
```

Each S is itself a standard preconditioner (Jacobi, AMG, etc.) on the
**scalar** auxiliary problem.  This means **all the AMG machinery
ported to scalar problems automatically lifts to HCurl** — no
HCurl-specific multigrid needed.

## Why this is so powerful

| Property | Classical IC on HCurl | Hiptmair-Xu AMS |
|----------|----------------------|------------------|
| Handles kernel | ✗ (κ blows up) | ✓ (gradient subspace = kernel) |
| Higher order p | Requires a suitable hierarchy | Requires matching high-order interpolation; no blanket p=10 guarantee |
| Requires geometric MG | n/a | ✗ (uses AMG on scalar) |
| Implementation effort | low | medium (need G, Π matrices) |

## Lab implementation: AMSPreconditioner ★

[CODE] `src/ext/ams/include/ams/preconditioners/compact_ams.hpp`  (HYPRE-free, TaskManager-native)
[CODE] `radia.ams.AMSPreconditioner`

Validated 2026-04 on complex eddy current @ 30 kHz, 155k-1.44M DOFs:

| Parameter | Value | Note |
|-----------|-------|------|
| Cycle type | 1 (01210) | pre-smooth, G-correct, Pi-correct, G-correct, post-smooth |
| Outer solver | COCR (complex) / CG (real) | from radia.ams |
| Fine smoother | l1-Jacobi | TaskManager-parallel |
| Subspace solver | AMGPreconditioner | own AMG, no HYPRE |
| Pi mode | Separate Pix / Piy / Piz | multiplicative |
| AMG theta | 0.25 | strength-of-connection |
| Correction weight | 1.0 | no damping |

Performance: no comparison against HYPRE AMS is stored in the repository.  An
earlier statement here claimed an iteration count matching HYPRE; it had no
evidence file behind it and has been withdrawn.  On the same mesh
(mesh1_3.5T, 197k DOFs) the retained COCR table in the ams README
records 168 iterations, and that table grows from 144 to 499 iterations over
a 9.3-fold DOF increase: iterations grow slowly with refinement; they are not
mesh-independent.

## When to use — MEASURED, and it depends on the ORDER p (2026-09-08)

""" + HDDM_POINTER + r"""
The following measurements were reported on worker-a (idle, 38 cores), on the hiruma complex eddy-current problem
(conductor + core + air, σ=0 in air, 30 kHz, `nograds=True` tets, COCR, 1e-8):

| order | measured method | reported results |
|-------|-----|----------------|
| p=1 with `nograds=True` | **AMS** | 197k dof: AMS 523 MB / 2.9 s setup + 2.0 s solve, versus a direct factorisation 2029 MB / 6.4 s. Reported finite-range memory-fit exponents 0.81 versus 1.72 are not asymptotic complexity claims. |
| **p=2** | **NGSolve `bddc`** | Reported 1.46M dof / 5.5 s / 4.35 GB; compare exact configurations before combining iteration counts from different runs. |
| tested p=2 configuration | `multigrid` vs `bddc` | 865k dof: 205 s versus 7.2 s solve time. This is not a universal exclusion of multigrid. |

These are handoff measurements, not independently certified release evidence.
Before relying on exact timings, retrieve the input, configuration, source/binary
identity and result JSON in `validation_test/`; private agent memory is not a
publicly reproducible artifact.

The coordinate-based recipe below does not supply a matching high-order Π.
Do not apply it unchanged at p≥2. This is a wrapper limitation, not an AMS
algorithm limitation: HYPRE supports high-order Nedelec discretizations when
the caller supplies compatible discrete-gradient and interpolation matrices.
See https://hypre.readthedocs.io/en/latest/solvers-ams.html#high-order-discretizations .

**AMS as the BDDC wirebasket (coarse) solver: measured faster at p=2.**
The tested runs restrict the HCurl wirebasket to lowest-order edges; the
default wirebasket may also contain face dofs. Importing ams registers `coarsetype="radia_ams"` for NGSolve's BDDC;
pass the V-cycle count explicitly (`coarseflags={"cycles": k}`, native default 1).
The IH FEM-SIBC route (`calc_fem_kelvin`) fixes k=3 with the edge-only
wirebasket: at 150 kHz, p=2/3, 164k-1.06M dof, the iterations stop falling at
k=3; on p=3 the time is 0.60-0.77x the k=1 NGSolve-wirebasket setting where
HCurl marked face dofs, 0.97x where it marked none
(`validation_test/induction_heating/results/bddc_ams_coarse_ih_2607.json`).
On the Hiruma 30 kHz problem (p=2, eps*nu mass
1e-6, COCR 1e-8, worker-a, 8 threads, 2026-09-27) wall time against the direct
wirebasket factorization: 680k dof 174 s -> 77 s (11.6 -> 1.3 GB), 865k dof
268 s -> 151 s (15.8 -> 1.6 GB); at 1.46M dof the direct factorization
terminated the process (0xC0000409) and AMS solved it in 193 s / 2.6 GB.
Evidence and the settings that did not help: `validation_test/ams/hiruma/`.
It needs more outer iterations (594 vs 217 at 680k), and the coarse AMS runs
on every outer iteration, not just once, so the gain comes from the removed
factorization and its triangular solves. Use k>=2 cycles (one
cycle did not converge), no surrogate shift beyond the system's own mass, and
return HCurl's badly-shaped-face wirebasket dofs to the interface (AMS only
smooths them). An earlier, unrecorded 2026-09-08 configuration reported
memory -63% / time +58%; its script and inputs were not kept.


No measured BLR/HSS/H-LU result is supplied here. Air with zero
conductivity alone provides no evidence against low-rank compressibility.
Assess compression error, ranks, memory and time for the actual operator.

| Problem | Solver choice |
|---------|----------------|
| Real SPD lowest-order HCurl curl-curl + mass | AMS + CG |
| Complex symmetric, order 0 or order 1 with `nograds=True` | AMS + COCR, HDDM for many flattened elements |
| Complex linear current-driven volume, orders 1–3 with conductor gradients | `radia.hddm` first |
| Higher-order real, surface impedance or limited memory | Validated BDDC `coarsetype="radia_ams"` |
| **p>=4** or compound spaces | Outside these BDDC campaigns. For periodic Kelvin check the application contract |
| Lowest-order HCurl with air region (σ=0) | ✓ + shifted preconditioner (see em_specific) |
| HDiv (flux variable) | Use ADS — same paper, dual construction |
| HCurl helmholtz (high freq) | NOT a lab use case (Laplace kernel only) |

## ⚠ Build it OUTSIDE `with TaskManager():`

In the reported Windows builds, constructing `AMSPreconditioner` /
`ComplexAMSPreconditioner` inside an active TaskManager region killed the process with `0xC0000409`
(`__fastfail`) — **no Python exception, no traceback**.  Verified 2026-09-08 on
the identical matrix: outside = OK, inside = dead; reproduced on two
independently built binaries. The guarded C++ implementation now rejects
construction and both Update overloads with RuntimeError when GetTaskManager()
reports an active context, before hierarchy setup or matrix replacement.
This covers the real/complex factories; applying
an already-built preconditioner inside TaskManager remains supported.
Wrap mesh/space/forms/assembly and the SOLVE, but construct or update AMS outside
the region. The subprocess regression in test_ams.py checks rejection,
continued process operation, unchanged state, and parallel application.
New native builds additionally create bounded internal TaskManager regions for
Galerkin products and AMG hierarchy construction, while keeping coarse direct
factorization outside those regions. The caller must STILL construct/Update
outside TaskManager. Auxiliary spaces are visited sequentially, not in an outer
four-way job. On real AMS, `setup_workers` counts workers actually observed in
strength-row construction (0 when no coarsening occurs); it does not certify
parallel execution of every setup phase. Check deployed binary support before
using this diagnostic; a configured thread count alone is not execution proof.
Older installed binaries can still crash: verify the deployed build before
relying on the guard. Never probe an unknown binary inside a live MCP or MATLAB
process; use the subprocess regression.

## Code recipe

The real signature takes the discrete gradient and the vertex COORDINATES —
it does not take the FESpace.  It also needs a REAL surrogate matrix even for
a complex system.  Verified against the shipped binary 2026-09-08.

```python
from ngsolve import HCurl, BilinearForm, LinearForm, GridFunction, TaskManager, curl, dx, CF
from radia.ams import ComplexAMSPreconditioner, COCRSolver

# Caller supplies mesh, nu, eps, omega and sigma; labels are "cond" and "dirichlet".
# Lowest order with one DOF per edge.
kw = dict(order=1, nograds=True, dirichlet="dirichlet")

with TaskManager():
    fes = HCurl(mesh, complex=True, **kw)          # the complex system
    u, v = fes.TnT()
    a = BilinearForm(fes)
    a += nu*curl(u)*curl(v)*dx + 1j*omega*sigma*u*v*dx("cond")
    f = LinearForm(fes); f += nu*CF((0, 0, 1))*v*dx("cond")
    a.Assemble(); f.Assemble()

    fes_r = HCurl(mesh, complex=False, **kw)       # REAL surrogate for the AMS
    ur, vr = fes_r.TnT()
    ar = BilinearForm(fes_r)
    ar += nu*curl(ur)*curl(vr)*dx + eps*nu*ur*vr*dx
    ar += abs(omega)*sigma*ur*vr*dx("cond")        # |omega|, not 1j*omega
    ar.Assemble()
    G, _ = fes_r.CreateGradient()
    pts = mesh.ngmesh.Points()
    cx, cy, cz = ([pts[i + 1][k] for i in range(mesh.nv)] for k in range(3))

# BUILD OUTSIDE TaskManager -- guarded builds raise RuntimeError inside it
prec = ComplexAMSPreconditioner(
    a_real_mat=ar.mat, grad_mat=G, freedofs=fes_r.FreeDofs(),
    coord_x=cx, coord_y=cy, coord_z=cz,
    ndof_complex=fes.ndof, cycle_type=1, print_level=0)

with TaskManager():
    gfu = GridFunction(fes)
    inv = COCRSolver(a.mat, prec, freedofs=fes.FreeDofs(), tol=1e-8, maxiter=2000)
    gfu.vec.data = inv * f.vec
```

For the REAL system use `AMSPreconditioner(a.mat, G, freedofs=...,
coord_x=..., coord_y=..., coord_z=...)` and NGSolve's `CGSolver`.

See `radia_ngsolve` MCP tool `ams('ams')` and
`ams('example_complex_ams')` for full recipes.
"""


SHIFTED_PRECONDITIONER = r"""
# Shifted Preconditioner for HCurl with air+conductor regions

CLAUDE.md POLICY (`Shifted Preconditioner for Air+Conductor Problems`):
For HCurl eddy current with air regions (σ=0), use **Shifted
Preconditioner** instead of system regularization.  Add ε·mass to the
PRECONDITIONER only, not the system matrix.

## The problem

In the system
```
A = ν · curl_h^T curl_h + jω·σ_h M_h
```
with σ = 0 in air, the mass term M_air = 0.  The system has a huge
curl-free null space on the air region (admissible gradient fields, subject to
boundary and interface constraints, not arbitrary solenoidal fields). AMSPreconditioner still
needs the nodal subspace correction to be NON-SINGULAR.

## Fix: shift the preconditioner ONLY

Use the full AMSPreconditioner code recipe above: assemble the complex physical
system without eps and a separate REAL surrogate with eps mass and
abs(omega)*sigma. Supply a_real_mat, grad_mat, freedofs, vertex coordinates
and ndof_complex to ComplexAMSPreconditioner, outside TaskManager.
The factory does not accept a FESpace in place of the discrete gradient.

Validate convergence against the original unshifted system. A comparison of
abs(x^H A x) alone is not a magnetic-energy or pure-gauge certificate, especially
when A includes a complex conducting term and differs between variants.
Compare curl(A), conductor losses and true residuals using a COMMON unshifted
operator. An unshifted singular system still needs null-space compatibility;
do not claim its ordinary condition number becomes finite when eps is removed.

## Common mistake

Adding ε·M to **both** the system AND the preconditioner is the WRONG
fix. It perturbs the physical operator; it is not generally just gauge fixing.
Keep the shift in the PRECONDITIONER only, and measure physical differences
before claiming they are negligible for a particular mesh and parameter set.
"""


CATALOG += "\n" + HDDM_POINTER + "\n"
SHIFTED_PRECONDITIONER += "\n" + HDDM_POINTER + "\n"
AMS_HIPTMAIR_XU += LOWEST_ORDER_HCURL_ROUTING


def get_preconditioners_knowledge(topic: str = "catalog") -> str:
    """Dispatch preconditioner topics.

    Topics:
        catalog        - Preconditioner family overview (DEFAULT)
        classical      - Jacobi/SOR/IC/MIC/ILU (Meijerink-vdVorst 1977 family)
        amg            - Algebraic multigrid (Ruge-Stuben, BoomerAMG, AMGPreconditioner)
        ams_hiptmair_xu - ★ AMS (Hiptmair-Xu 2007) — lab AMSPreconditioner
        shifted        - Shifted preconditioner for air+conductor HCurl
        hddm           - radia.hddm for large complex eddy-current systems
        all            - Everything
    """
    topic = topic.lower().strip()
    if topic in ("catalog", "overview", "family"):
        return CATALOG
    if topic in ("classical", "ic", "ilu"):
        return CLASSICAL
    if topic in ("amg", "boomeramg", "ruge_stuben", "compact_amg"):
        return AMG
    if topic in ("ams", "ams_hiptmair_xu", "hiptmair_xu", "compact_ams", "hx"):
        return AMS_HIPTMAIR_XU
    if topic in ("shifted", "shifted_prec", "air_conductor"):
        return SHIFTED_PRECONDITIONER
    if topic in ("hddm", "domain_decomposition"):
        return HDDM
    if topic == "all":
        return "\n\n".join([CATALOG, CLASSICAL, AMG, AMS_HIPTMAIR_XU,
                            SHIFTED_PRECONDITIONER, HDDM])
    return (f"Unknown topic '{topic}'. Available: catalog, classical, amg, "
            "ams_hiptmair_xu, shifted, hddm, all.")
