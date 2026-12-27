"""Radia AMS knowledge and executable examples."""

from radia_mcp.matrix_solvers.direct_solvers_knowledge import SOLVER_CAPACITY
from radia_mcp.matrix_solvers.hddm_knowledge import HDDM_POINTER

OVERVIEW = r"""# AMS (radia.ams)

The Radia wheel bundles AMS and AMG preconditioners and iterative solvers.

The native CPU implementation lives in `src/ext/ams`.

- Real H(curl) curl-curl uses CG with `AMSPreconditioner`. Use beta-zero
  AMS for compatible pure curl-curl loads, without a shift.
- Scalar H1 uses CG with `AMGPreconditioner`.
- For coupled T–Omega, use a block preconditioner with AMS on T and AMG
  on Omega. Convergence for this coupled route has yet to be verified.
- Reserve `sparsecholesky` for small systems with a suitable matrix.
- Use COCR for complex-symmetric systems and GMRES for nonsymmetric systems.

Migration: use `radia.ams` and the `ams` tool for existing SparseSolv workflows.

## Architecture

- **Header-only C++17 core**: `src/ext/ams/include/ams/` (no separate .cpp compilation)
- **Built into Radia wheel**: Build.ps1 emits `src/radia/ams.pyd`
- **NGSolve integration**: Links against NGSolve's `SparseMatrix`, `BaseVector`,
  `BitArray`, `BilinearForm`, `FESpace` for seamless interop
- **Parallel backend**: Compile-time dispatch to NGSolve TaskManager, OpenMP, or serial

## Solver Methods

| Method    | Description                                      | Best For                        |
|-----------|--------------------------------------------------|---------------------------------|
| CG        | Conjugate Gradient (no preconditioning)          | Well-conditioned SPD systems    |
| COCR      | Conjugate Orth. Conjugate Residual (C++ native)  | **Complex-symmetric (A^T=A)**   |
| GMRES     | GMRES(40) with MGS orthogonalization             | Non-symmetric systems           |

## Preconditioners

| Preconditioner    | Description                                                       |
|-------------------|-------------------------------------------------------------------|
| **AMSPreconditioner**   | Auxiliary-space Maxwell Solver for HCurl (header-only, no HYPRE)  |
| **AMGPreconditioner**   | Algebraic multigrid (PMIS + classical interp + l1-Jacobi)        |

## Key Features

- **Add-on to NGSolve**: Independent module, no NGSolve source modification needed
- Complex-valued system support (auto-dispatch real/complex)
- Conjugate inner product switch for Hermitian vs complex-symmetric systems
- Best-iterate tracking (returns best solution even if not fully converged)
- Divergence/stagnation detection with early termination
- FreeDofs (Dirichlet boundary condition) support
- **AMSPreconditioner** for HCurl: header-only, TaskManager-native, no HYPRE dependency
- **AMGPreconditioner** for H1 subspace problems (PMIS coarsening + classical interpolation)
- Fused SpMV+dot and AXPY+norm kernels: 5 kernels/CG-iteration (was 9 naive)
"""

API = r"""
# Python API Reference

## Import

```python
# ams is bundled with Radia (source: src/ext/ams/)
from radia.ams import (
    AMSSolver,      # All-in-one solver factory
    AMSSolverResult,      # Result container

    # Compact AMS/AMG (HCurl/H1, header-only, no HYPRE)
    AMSPreconditioner,            # Real AMS for HCurl
    ComplexAMSPreconditioner,     # Complex Re/Im TaskManager parallel
    AMGPreconditioner,            # H1 AMG (PMIS + classical interp)

    COCRSolver,            # COCR for complex-symmetric (C++ native)
    GMRESSolver,           # GMRES(40) for non-symmetric systems
)
```

Note: `import radia` (which transitively imports ngsolve and registers the
DLL search paths) is required before any `import radia.ams`.
The radia package's __init__.py handles ngcore.dll / mkl_rt.dll discovery
on Windows; calling `import radia.ams` without going
through `import radia` first will fail with "DLL load failed".

## AMSSolver

Factory function that auto-detects real/complex from mat.IsComplex().

### Constructor

```python
solver = AMSSolver(
    mat,                          # NGSolve SparseMatrix (required)
    method="CG",                  # Required: "CG" or "COCR"
    freedofs=None,                # BitArray for Dirichlet BCs (optional)
    tol=1e-8,                     # stop when ||r||/||b|| < tol (recursive residual)
    maxiter=0,                    # iteration limit; 0 means 2*n
    save_best_result=True,        # return the best iterate (initial guess included)
    save_residual_history=False,  # record [initial, iteration 1, ...]
    printrates=False,             # Print convergence info
    conjugate=False,              # Hermitian CG products (COCR rejects True)
    diagonal_scaling=True,        # solve (S A S) y = S b, x = S y, S = diag(1/sqrt|a_ii|)
    divergence_check=True,        # stagnation stop
    divergence_threshold=10.0,    # a residual below best*threshold resets the counter
    divergence_count=10,          # stop when the counter exceeds this value
)
```

Stopping criterion vs true residual: the solve stops on the *recursive*
relative residual of the system it iterates on, which with
`diagonal_scaling=True` is the scaled system S A S.  `result.final_residual`
is that value for the returned iterate; `result.true_residual` is
`||b - A x|| / ||b||` recomputed on the original free-DOF system and can
differ from it.  Check `true_residual` when a downstream gate is defined on
the original equations.  Non-convergence is reported in `result.converged`,
not raised; invalid options, non-finite input and solver breakdown raise.  An
exactly zero right-hand side returns x = 0, and an initial guess that already
meets `tol` returns without iterating.

### Properties (read/write)

| Property              | Type  | Default  | Description                              |
|-----------------------|-------|----------|------------------------------------------|
| method                | str   | required | Solver method                            |
| tol                   | float | 1e-8     | Recursive relative residual target       |
| maxiter               | int   | 0        | Iteration limit (0 = 2*n)                |
| save_best_result      | bool  | True     | Return best iterate (x0 included)        |
| save_residual_history | bool  | False    | Record residual history                  |
| diagonal_scaling      | bool  | True     | Solve the scaled system S A S            |
| divergence_check      | bool  | True     | Stagnation stop                          |
| divergence_threshold  | float | 10.0     | Counter reset below best*threshold       |
| conjugate             | bool  | False    | Hermitian products (CG)             |
| divergence_count      | int   | 10       | Stop when the counter exceeds it         |
| printrates            | bool  | False    | Print convergence info                   |

### Methods

```python
# Solve with initial guess
result = solver.Solve(f.vec, gfu.vec)

# Operator interface (zero initial guess)
gfu.vec.data = solver * f.vec
```

### Usage

```python
# Operator interface (zero initial guess)
gfu.vec.data = solver * f.vec

# Solve with initial guess
result = solver.Solve(f.vec, gfu.vec)

# Check result
result = solver.last_result  # AMSSolverResult
print(result.converged, result.iterations, result.final_residual)
```

## AMSSolverResult

```python
result.converged          # bool
result.iterations         # int
result.final_residual     # float
result.true_residual      # float, original free-DOF system
result.residual_history   # list[float] (if save_residual_history=True)
```

Auto-dispatch returns an `AMSSolverD` or `AMSSolverC`.

Use the preconditioner factories with NGSolve CG or `COCRSolver`.
`HasAMS()` reports AMS availability. Construct and update standalone AMS
outside TaskManager. Use `AMSCoarseStats()` and `AMSCoarseOperators()` for
BDDC coarse diagnostics. Pass an explicit inverse to `ClosedCoilCurrentPhi`.
"""

BEST_PRACTICES = r"""# Best practices
## Preconditioner Selection Guide

| Problem type | Method |
|---|---|
| Real lowest-order H(curl) curl-curl | CG with AMSPreconditioner, without a shift |
| Scalar H1 | CG with AMGPreconditioner |
| Coupled T–Omega | Block AMS on T and AMG on Omega. Convergence has yet to be verified. |
| Small systems with a suitable matrix | sparsecholesky |
| Complex symmetric, order 0 or order 1 with `nograds=True` | COCR with ComplexAMSPreconditioner, HDDM for many flattened elements |
| Linear complex symmetric volume, prescribed current, conductor gradients at orders 1–3 | `radia.hddm` first (experimental, Radia 6.0.0+) |
| Higher-order real, nonlinear, periodic Kelvin or surface terms | BDDC+AMS where validated |
| Hermitian positive definite | CG with conjugate=True |

## Complex-Valued Problems: conjugate Setting

This is the most common source of confusion:

- **Complex-symmetric** (A^T = A): `conjugate=False` (default)
  - Examples: eddy current with `1j * sigma * u * v * dx`
  - Inner product: a^T * b (unconjugated)

- **Hermitian positive definite** (A^H = A): `method="CG"` with `conjugate=True`
  - Examples: real-coefficient problem assembled in complex FE space
  - Inner product: a^H * b (conjugated)
  - Positive definiteness remains a caller requirement; encountered
    non-positive curvature raises. COCR rejects `conjugate=True`.
    Default `conjugate=False` keeps the complex-symmetric contract.

Using the wrong setting causes divergence or extremely slow convergence
(e.g., 5000 iterations instead of 58).

## Curl-Curl (HCurl) Problems

1. **Choose the gradient treatment for the formulation.** Use `nograds=True` when appropriate: Fewer DOFs, better conditioned
2. **Source construction matters**: `int_coil J.v dx` (domain integral) may not
   be discretely div-free, preventing convergence on the compatible subspace
3. **Safe source approaches**:
   - curl-based: `int T.curl(v) dx`
   - Helmholtz correction: Remove gradient component via Laplacian solve
   - HDiv projection: Mixed FEM to enforce div=0
4. **Eddy current**: The `sigma * u * v * dx` term naturally regularizes

## BDDC With an AMS Coarse Solver (HCurl, p >= 2)

""" + HDDM_POINTER + r"""

BDDC with its default direct wirebasket inverse is limited by memory: with
sparse Cholesky as the coarse solver, one measured p=2 run with 2.61M DOFs
peaked at 14.6 GB, so finer meshes are not expected to fit. Replace the
coarse inverse by Compact AMS on the lowest-order edge block.

In Radia, pass `solver='bddc_ams'` to `VectorPotentialSolver.SolveLinear`,
`SolveNonlinearNewton`, `SolveNonlinear` or `SolveHysteresis`. It keeps an
edge-only wirebasket, runs three AMS coarse cycles, checks one
preconditioner application, and works on plain and periodic HCurl spaces
(p=2 periodic Kelvin Newton converged in 3 steps). `solver='bddc'` keeps the
sparse Cholesky coarse solver. Both raise when the true relative residual
exceeds 1e-6.

The same recipe written directly in NGSolve, for a plain `HCurl` space:

```python
import numpy as np
import radia.ams  # registers coarsetype "radia_ams"
from ngsolve import COUPLING_TYPE, InnerProduct, Preconditioner

fes = HCurl(mesh, order=2, nograds=True, dirichlet=...)
# Keep only lowest-order edge DOFs in the wirebasket: higher-order DOFs
# flagged WIREBASKET (faces of badly shaped elements) are only smoothed by
# AMS and raised COCR iterations by up to 4x.
lowest = {fes.GetDofNrs(e)[0] for e in mesh.edges}
for dof in range(fes.ndof):
    if dof not in lowest and fes.CouplingType(dof) == COUPLING_TYPE.WIREBASKET_DOF:
        fes.SetCouplingType(dof, COUPLING_TYPE.INTERFACE_DOF)

a = BilinearForm(fes, symmetric=True)
a += nu * curl(u) * curl(v) * dx
pre = Preconditioner(a, "bddc", coarsetype="radia_ams",
                     coarseflags={"cycles": 3})
a.Assemble()

# Apply the preconditioner once before the Krylov solve.
r = a.mat.CreateColVector(); r.SetRandom()
z = r.CreateVector(); z.data = pre.mat * r
assert np.all(np.isfinite(z.FV().NumPy())) and InnerProduct(r, z) > 0
```

- Change coupling types before creating the preconditioner. In a periodic
  space, `GetDofNrs` returns the representative DOF of an identified edge;
  Radia's helper also raises on spaces whose edge numbering it cannot
  identify, so prefer `solver='bddc_ams'` over a hand-written loop.
- `symmetric=True` is required: BDDC and the AMS surrogate assume a symmetric
  form. Use CG for real systems and COCR for complex-symmetric ones.
- The positivity check applies to real systems. For complex systems check
  finiteness only.
- The coarse AMS is built inside `Assemble`, which may run in TaskManager
  (inside and outside gave the same field on plain and periodic p=2 HCurl).
  The standalone `AMSPreconditioner` is different: it refuses setup
  inside TaskManager.
- `radia.ams.AMSCoarseStats()` reports the last coarse build
  (edges, extra wirebasket DOFs, setup and apply times).
- The IH FEM-SIBC panel (`calc_fem_kelvin`) still refuses AMS and `bddc_ams`
  on periodic Kelvin and selects sparse Cholesky there.

## Solver Selection for Non-Symmetric Systems

| Solver   | Krylov workspace (not total memory) | Best For                          |
|----------|-------------|-----------------------------------|
| COCR     | 5 vectors   | Complex-symmetric (A^T = A)       |
| GMRES(40)| 40+ vectors | Non-symmetric, robust convergence |

For measured capacity guidance, use the memory topic."""

AMS = r"""
# Compact AMS Preconditioner (HCurl Eddy Current)

## Overview

Compact AMS (Auxiliary-space Maxwell Solver) is a **header-only, HYPRE-free**
preconditioner for HCurl curl-curl + mass systems. Based on Hiptmair-Xu (2007)
auxiliary space method, using AMGPreconditioner as subspace solver and l1-Jacobi
as fine smoother. Fully TaskManager-native, no external library dependencies.

**When to use**: lowest-order HCurl (order 1 with `nograds=True`)
- Real magnetostatics: AMSPreconditioner + CG
- Complex eddy current: ComplexAMSPreconditioner + COCR

""" + HDDM_POINTER + r"""

## Theory: Hiptmair-Xu Auxiliary Space

HCurl space has Helmholtz decomposition: u = grad(phi) + z
(phi in H1, z in curl-free complement)

Compact AMS exploits this with two auxiliary spaces:
1. **G correction** (gradient): Discrete gradient G maps H1 -> HCurl.
   Scalar AMGPreconditioner solves the kernel component.
2. **Pi correction** (Nedelec interpolation): Pi_d = diag(coord_d) * G (d = x, y, z).
   Vector AMGPreconditioner solves each component.
3. **Fine smoother**: l1-Jacobi (fully parallel, symmetric).

Combined as multiplicative V-cycle:
cycle_type=1 (default): smooth -> G correction -> Pi correction -> G correction -> smooth

## Why COCR (not GMRES)

Compact AMS uses **l1-Jacobi** (symmetric smoother), making the preconditioner
**symmetric**. This enables **COCR** (short recurrence, 5 vectors) instead of
GMRES (m vectors). Result: 3.5x faster than GMRES.

| Solver | Preconditioner symmetry | Memory    | Iterations (197K DOFs) |
|--------|------------------------|-----------|-----------------------|
| COCR   | Symmetric (l1-Jacobi)  | 5 vectors | 168                   |
| GMRES  | Any                    | m vectors | 384                   |

## Complex Re/Im Splitting

For complex system (K + jw*sigma*M) * x = b:
1. Build real SPD auxiliary matrix: A_real = K + |omega*sigma|*M (CRITICAL SCALING!)
2. ComplexAMSPreconditioner creates two independent AMS instances
3. Apply: y_re = AMS(x_re), y_im = AMS(x_im) in TaskManager parallel

The `a_real` matrix must be real SPD, built in a **real** HCurl space
(same mesh, order, nograds, Dirichlet BC, but complex=False).

### CRITICAL: Real Auxiliary Matrix Scaling

**The #1 cause of AMS+COCR "not converging" is wrong scaling of a_real.**

```python
# WRONG: mass=1.0 (always diverges on real problems!)
a_real += curl(u)*curl(v)*dx + 1.0 * u*v*dx     # -> 500 iters, no convergence

# CORRECT: mass=|omega*sigma| (matches complex system scale)
a_real += curl(u)*curl(v)*dx + abs(omega*sigma) * u*v*dx  # -> 14 iters, 7.5e-10 error
```

The real auxiliary matrix MUST match the spectral structure of the complex system.
For eddy current `K + jw*sigma*M`, the correct real auxiliary is:
- `A_real = K + |omega*sigma|*M` (captures same scale)
- Optionally add `+ eps*M` (eps ~ 1e-6) for IC regularization

**Verified** (uniform sigma, 2,839 DOFs, 30 kHz, sigma=1e6):
- Wrong scaling (mass=1.0): 500 iterations, COCR does not converge
- Correct scaling (mass=|omega*sigma|): **13 iterations**, relative error 2.15e-10

**Verified** (large problem, 44,056 DOFs, |omega*sigma|=1.88e11, NGSolve 6.2.2603+):
- Wrong scaling (mass=1.0): ~500 iterations, no convergence
- Correct scaling (mass=|omega*sigma|=1.88e11): **14 iterations**, relative error 7.5e-10 vs direct solver

The test confirmed that mesh-size and omega*sigma scale do NOT affect iteration count
when `a_real` is scaled correctly — only 1–2 extra iterations across a 15x DOF increase.

### Why a_real is needed

AMS auxiliary space corrections (G, Pi) operate on real arithmetic.
Complex system matrix A = K + jw*sigma*M cannot be used directly.
Real auxiliary matrix `A_real = K + |omega*sigma|*M` captures
the same spectral structure without imaginary part.

### Conductor-in-Air Problems: Shifted Preconditioner (Recommended)

When sigma is only in a subregion (conductor in air), the curl-curl system
is singular in the air region (no mass term). Two approaches:

#### Approach 1: Shifted Preconditioner (RECOMMENDED - no physics distortion)

Add eps*mass to the **preconditioner only**, not the system matrix.
The Krylov solver sees the original (singular) system.
The preconditioner sees a shifted (non-singular) system.
Solution is exact (no regularization error).

```python
mu0 = 4e-7 * 3.14159265
nu = 1.0 / mu0
eps_shift = 1e-6 * nu   # shift for preconditioner only

# Original system (NO regularization)
a = BilinearForm(fes)
a += nu * curl(u) * curl(v) * dx
a += 1j * omega * sigma_cf * u * v * dx("cond")

# Shifted system (for preconditioner ONLY)
a_shifted = BilinearForm(fes)
a_shifted += nu * curl(u) * curl(v) * dx
a_shifted += 1j * omega * sigma_cf * u * v * dx("cond")
a_shifted += eps_shift * u * v * dx            # shift in ALL domains

# Register preconditioner on shifted system, solve original
c = Preconditioner(a_shifted, "bddc")
a_shifted.Assemble()
a.Assemble()

inv = CGSolver(a.mat, c.mat, ...)  # original A, shifted preconditioner
```

**Verified results** (conducting sphere in air, f=1kHz, BDDC):

| Method | eps | iter | ||B||^2 | Physics error |
|--------|-----|------|---------|--------------|
| Shifted precond only | 1e-4 | 34 | 8.168674e-04 | **zero** |
| Shifted precond only | 1e-6 | 34 | 8.168674e-04 | **zero** |
| Shifted precond only | 1e-8 | 34 | 8.168674e-04 | **zero** |
| Regularized (system) | 1e-6 | 33 | 8.168674e-04 | small |
| No shift             | -    | 2000 | nan | diverges |

Key: eps value does NOT affect the solution (only preconditioner quality).

#### Approach 2: System Regularization (legacy, introduces error)

Add eps*mass to the system matrix itself. Simpler but distorts physics.

```python
eps_reg = 0.05 * nu   # minimum for COCR convergence
a += eps_reg * u * v * dx   # regularization (all domains) - distorts solution
```

| eps/nu | COCR iters | B field error |
|--------|-----------|--------------|
| 0 (none) | 78 (breakdown) | - |
| **0.05** | **117** | **0.25%** |
| 1.00 | 121 | 4.7% |

- Uniform sigma (all conducting): No regularization needed (COCR: 13 iters)

### AMGPreconditioner: pybind11 Registration (Fixed in v3.1.1)

**Symptom**: `NGException: Mult or MultAdd must be implemented for BaseMatrix!`
when using `AMGPreconditioner` as a preconditioner in NGSolve's `CGSolver`.

**Root cause**: `AMGPreconditioner` C++ class was not registered as a pybind11 type.
When the factory function returned `shared_ptr<BaseMatrix>`, pybind11 could not
find the runtime type and wrapped it as the base `BaseMatrix` (NGSolve's BaseMatrix) Python
type. Python-level virtual dispatch then called `BaseMatrix::Mult` (which throws)
instead of `AMGPreconditioner::Mult`.

**Fix (v3.1.1)**: Register `AMGPreconditioner` as `AMGPreconditionerImpl` pybind11
class, and change factory return type to `shared_ptr<AMGPreconditioner>`. This pattern
(register the derived class + return derived shared_ptr) is required for any
C++ class that overrides virtual methods and is used as a Python preconditioner.

**Lesson**: All ams preconditioner/solver C++ classes that override
`BaseMatrix::Mult` must be registered in the Python bindings (nanobind). Compare: `AMSPreconditioner` was
registered as `AMSPreconditionerImpl` and worked; `AMGPreconditioner` was not
registered and failed silently until used in `CGSolver`.

### NGSolve built-in HCurlAMG: Known Crash

NGSolve 6.2.2603+'s built-in `HCurlAMG` preconditioner crashes with
access violation (-1073741819). This is an NGSolve bug, NOT a ams issue.
Use `AMSPreconditioner` from ams as a working replacement.

### COCRSolver API

```python
# Pass freedofs whenever the space has constrained DOFs.
solver = COCRSolver(a.mat, pre, freedofs=fes.FreeDofs(), maxiter=500, tol=1e-8)
gfu.vec.data = solver * f.vec
print(f"Iterations: {solver.iterations}")  # Direct attribute, not .last_result
```

From Radia 5.8.0 the solver raises when it does not reach `tol` within `maxiter`
or when the recurrence breaks down. Before that it returned the unconverged
vector without an error, and a right-hand side with small values could stop
early (relative residual 6e-4 for a requested 1e-9 in one eddy-current case).
Without `freedofs` the residual on constrained rows cannot fall, so the solve
raises. `tol` is relative; ask for a value the preconditioner can reach.

## Historical iron-core eddy-current benchmark

The first iteration column was measured with the removed incomplete-Cholesky CG solver. The second column records the original AMS and COCR measurements.

Iron-core eddy current (mu_r=1000, sigma=1e6, 30 kHz):

| DOFs | Historical incomplete-Cholesky CG iterations | AMS + COCR iterations | Reported AMS comparison |
|---:|---:|---:|---|
| 2,728 | 97 | 46 | 1.5x fewer (as reported) |
| 6,382 | 147 | 52 | 2.8x fewer |
| 19,357 | 234 | 52 | 4.5x fewer, 2.6x faster |
| 197K | 17,178 | 168 | 100x fewer |

## Solver Comparison

| Property         | AMS + COCR    | BDDC (NGSolve)  |
|-----------------|---------------------|-----------------|
| Target          | Lowest-order HCurl (order 1 with `nograds=True`) | Any (real only) |
| Complex support | **Yes**             | No              |
| Iteration scaling | **h-independent**   | h-independent   |
| External deps   | **None (header-only)** | NGSolve      |
| Krylov solver   | CG / **COCR**       | CG              |
| Memory          | Medium (AMG levels) | Medium-Large    |
| Setup cost      | Medium (AMG setup)  | High            |
| High-order (p>1)| **p=1 only**        | Yes             |


## Python API

```python
import radia.ams as ssn

# Real Compact AMS (for real SPD HCurl magnetostatics)
pre_real = ssn.AMSPreconditioner(
    mat=a.mat,                     # SparseMatrix<double>
    grad_mat=G_mat,                # Discrete gradient (fes.CreateGradient())
    freedofs=fes.FreeDofs(),       # Dirichlet mask
    coord_x=cx, coord_y=cy, coord_z=cz,  # Vertex coordinates
    cycle_type=1,                  # 1 = default multiplicative cycle
    print_level=0)

# Complex Compact AMS (TaskManager Re/Im parallel)
pre_complex = ssn.ComplexAMSPreconditioner(
    a_real_mat=a_real.mat,         # Real SPD auxiliary matrix (NOT complex!)
    grad_mat=G_mat,                # From fes_real.CreateGradient()
    freedofs=fes_real.FreeDofs(),  # Real space FreeDofs
    coord_x=cx, coord_y=cy, coord_z=cz,
    ndof_complex=0,                # 0 = auto-derive from a_real_mat
    cycle_type=1,
    print_level=0)

# COCR solver (complex-symmetric, short recurrence)
solver = ssn.COCRSolver(a.mat, pre_complex, maxiter=500, tol=1e-8,
                        freedofs=fes.FreeDofs())
gfu = GridFunction(fes)
with TaskManager():
    gfu.vec.data = solver * f.vec

# H1 Compact AMG (for Poisson, heat conduction)
pre_h1 = ssn.AMGPreconditioner(
    mat=a_h1.mat,
    freedofs=fes_h1.FreeDofs(),
    theta=0.25,                    # Strong connection threshold
    print_level=0)

# Newton iteration Update() (preserves geometric info, fast rebuild)
a_real.Assemble()  # Matrix values changed
pre_complex.Update(a_real.mat)  # Rebuild with new matrix
```

## COCR Solver (Complex-Symmetric)

For complex-symmetric systems (A^T = A) with symmetric preconditioner,
COCR (Sogabe-Zhang 2007) is optimal: short recurrence, minimizes ||A*r||.

```python
# Standalone COCR
solver = ssn.COCRSolver(a.mat, pre, freedofs=fes.FreeDofs(), maxiter=500, tol=1e-8)
gfu.vec.data = solver * f.vec

# Via AMSSolver dispatch
solver = ssn.AMSSolver(a.mat, method="COCR",
    freedofs=fes.FreeDofs(), tol=1e-10, maxiter=1000)
```

Note: COCR uses unconjugated inner product (x^T y, not x^H y).
For Hermitian positive-definite systems, use CG with conjugate=True.

## Flat and Anisotropic Meshes: Line Smoothing

Thin layers, laminations, airgaps and skin-depth layers give flat elements on
which point smoothing stalls. `AMSPreconditioner` and
`ComplexAMSPreconditioner` offer CPU line smoothing on the finest
coarsened nodal blocks:

- `auto_line_smoothing=False` by default. Turn it on only for flat meshes. It
  requires `beta_zero` and excludes `mixed_precision` and `reuse_hierarchy`.
- `pmis_rank`: optional H1-node ranks from
  `radia.ngsolve_sparse.StableParallelModifiedIndependentSetRank(coordinates, fine_axis=...)`, so that
  coarsening does not depend on thread or input order.
- `line_max_length` (16..1024, default 256) and `line_min_length`
  (4..line_max_length, default 16) are diagnostic caps on merged lines.
  `line_rank_ties` is a diagnostic tie rule. These three need
  `auto_line_smoothing=True`.
- Report the iteration count with and without line smoothing on the same mesh
  before you claim a gain.

## Measuring AMS Performance

- Keep AMS setup and the outer Krylov loop in C++ under the caller's
  `TaskManager()`. A single-threaded SciPy `gmres`/`splu` wrapper hides the
  thread scaling you are trying to measure.
- In Newton loops on a backend and configuration that support it, keep the
  hierarchy and call `Update(new_mat)` with the new tangent values (see above)
  instead of building a new preconditioner. Line smoothing excludes
  `reuse_hierarchy`, so with `auto_line_smoothing=True` build a new preconditioner
  at each step.
- GPU runs select the backend explicitly (`Backend="gpu"`), record it and fail
  loudly. There is no implicit CPU fallback.

## Limitations

1. This coordinate recipe needs one DOF per edge (order 1 with nograds=True).
2. **nograds=True required**: Gradient DOFs are handled by AMS G correction.
3. **TaskManager() required**: Must run inside `with TaskManager():` block.

"""

BUILD = r"""
# Installation

## PyPI (Recommended)

```bash
pip install radia    # Includes ams; installs the NGSolve version it was built against
```

Verify:

```bash
python -c "from radia.ams import AMSSolver, AMSPreconditioner; print('OK')"
```

## Building from source (development only)

ams lives in-tree under `src/ext/ams/`.  Build it as part of
the Radia C++ core:

```powershell
# from the Radia repo root
pwsh -ExecutionPolicy Bypass -File Build.ps1
```

The top-level CMake target is `ams`, built from `src/ext/ams/ngsolve/python_module.cpp`. Import the packaged module with `import radia.ams`.
"""

KNOWN_ISSUES = r"""
# Known Issues


## All-boundary-vertex BDDC + AMS meshes (2026-10-23)

On a mesh whose vertices are all on the boundary, BDDC + AMS at p >= 2
can return NaN even when setup succeeds. This is an observed failure mode,
not a proof that every such mesh fails or that an interior vertex guarantees
success. A geometric pre-rejection guard was tried and rejected: topology
alone must not replace numerical qualification or silently change the route.
Record the exact mesh, spaces, polynomial order, boundary constraints,
preconditioner composition and native/runtime identity. Check finiteness of
preconditioner applications, solution and original-system true residual;
stop on nonfinite values. Keep gradient-exactness checks runnable without
the optional AMS solve backend. Do not lower p, switch solvers, or accept NaN
as a successful optional skip.

## Sparse class discovery across compiler builds (2026-10-23)

NGSolve's generated real-double sparse class names differ across compiler
builds. Do not select a name by OS, guessed suffix or a chain of aliases.
Use radia.ngsolve_sparse.RealSparseMatrixType(symmetric=...) which
assembles a small real-double matrix, checks its dtype and COO-construction
capability, and returns its actual class. Unresolved capability raises;
this does not authorize a different solver or storage route.

## AMSPreconditioner + COCR segfaults at first matvec (2026-05-08)

**Symptom**: `gfu.vec.data = cocr * rhs_vec` (or any first apply of a
ComplexAMSPreconditioner-backed COCRSolver) crashes the Python
process with `Segmentation fault` (Linux) or access violation (Windows).
The preconditioner SETUP completes cleanly (logs `AMSPreconditioner setup
complete: ...s total`); the crash happens when COCR invokes the
preconditioner's apply() during its first iteration.

**Diagnostic test**: run `validation_test/ams/hiruma/bench_compact_ams.py`
directly without any pipeline (`python bench_compact_ams.py > log.txt
2>&1; echo $?`).  If this canonical bench reproduces the segfault, the
issue is NOT in your wiring -- it's in the deployed ams
binary.

**WARNING about pipeline masking**: DO NOT debug AMS segfaults via
`python ... | tee log | tail -N` -- the trailing `tail` returns its own
exit code (0) and HIDES the SIGSEGV (139) from Python.  Always run with
direct stdout redirection (`> log.txt 2>&1`) and check `$?` afterwards.

**Historical root cause hypothesis (2026-05-08)**: ABI / version mismatch between
`ams.pyd` and the running NGSolve.  Verified on validation runtime:
- `ams.pyd` last modified 2026-03-15
- `ngsolve` binaries last modified 2026-04-10 (later)

When NGSolve's BaseVector / SparseMatrix layout changes between minor
releases, a stale ams compiled against the older NGSolve
header set will pass type checks at construction (the .pyd's
binding checks the Python type, not the C++ memory layout) but
crashes at apply time when it walks the C++ vtable layouts.

**Workarounds**:
1. **Rebuild ams** against the current NGSolve.  This is
   the canonical fix.  Build the Radia wheel against the matched NGSolve runtime.
2. **Use the direct solver** (`--solver sparsecholesky`) in the
   FEM-Kelvin panel.  Its BDDC route (`bddc_ams`) uses the ams AMS
   coarse solver and needs the same module.

**Verification after rebuild**: re-run `bench_compact_ams.py` -- it
should print `Iters: NN  Solve: NNs ... Residual: 1e-NN  Memory: NN MB`
to completion.  If it still segfaults, the issue is deeper than ABI
mismatch and needs source-level debugging in
`src/ext/ams/include/ams/preconditioners/compact_ams.hpp`.

**Affected callers** in Radia repository:
- `src/radia/panels/calc_fem_kelvin.py::SolveFiniteElement` -- `solver=ams`
  branch (re-wired 2026-05-08 for PEEC source path).  Falls through to
  the same crash; not a calc_fem_kelvin bug.
- `src/radia/panels/calc_fem_coilmesh.py` -- declares `solver=ams` but
  errors out at runtime; not affected by this issue (different branch).
- `validation_test/ams/hiruma/bench_compact_ams.py` --
  reference reproducer.

**Engineering documentation**: `docs/solver_benchmarks/README.md`



Construct or update standalone AMS outside TaskManager. Use the Radia wheel with its matched NGSolve dependency."""

EXAMPLE_POISSON = r"""```python
# 2D Poisson with AMG-preconditioned CG
from ngsolve import *
from netgen.geom2d import unit_square
from radia.ams import AMGPreconditioner

mesh = Mesh(unit_square.GenerateMesh(maxh=0.1))
fes = H1(mesh, order=2, dirichlet="bottom|right|top|left")
u, v = fes.TnT()

a = BilinearForm(fes)
a += grad(u) * grad(v) * dx
a.Assemble()

f = LinearForm(fes)
f += 2 * pi * pi * sin(pi * x) * sin(pi * y) * v * dx
f.Assemble()

pre = AMGPreconditioner(a.mat, freedofs=fes.FreeDofs())
solver = CGSolver(a.mat, pre, tol=1e-10, maxiter=2000)
gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec
```"""

EXAMPLE_CURLCURL = r"""```python
# 3D Curl-Curl (Electromagnetic) with beta-zero AMS-PCG
from ngsolve import *
from netgen.occ import Box, Pnt, OCCGeometry
from radia.ams import AMSPreconditioner, LowestOrderGradient

box = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
for face in box.faces:
    face.name = "outer"
mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=0.4))

fes = HCurl(mesh, order=1, dirichlet="outer", nograds=True)
u, v = fes.TnT()

a = BilinearForm(fes)
a += curl(u) * curl(v) * dx
a.Assemble()

f = LinearForm(fes)
f += CF((0, 0, 1)) * curl(v) * dx
f.Assemble()

G = LowestOrderGradient(fes)
coords = [vertex.point for vertex in mesh.vertices]
X, Y, Z = map(list, zip(*coords))
pre = AMSPreconditioner(a.mat, G, freedofs=fes.FreeDofs(),
                        coord_x=X, coord_y=Y, coord_z=Z, beta_zero=True)
solver = CGSolver(a.mat, pre, tol=1e-8, maxiter=2000)
gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec
```"""

EXAMPLE_EDDY = r"""```python
# Complex Eddy Current Problem
from ngsolve import *
from netgen.occ import Box, Pnt, OCCGeometry
from radia.ams import AMSSolver

box = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
for face in box.faces:
    face.name = "outer"
mesh = Mesh(OCCGeometry(box).GenerateMesh(maxh=0.3))

# Complex-valued HCurl space for eddy currents
fes = HCurl(mesh, order=1, complex=True, dirichlet="outer", nograds=True)
u, v = fes.TnT()

# Complex-symmetric: curl-curl + j*omega*sigma*mass
a = BilinearForm(fes)
a += InnerProduct(curl(u), curl(v)) * dx
a += 1j * InnerProduct(u, v) * dx
a.Assemble()

f = LinearForm(fes)
f += InnerProduct(CF((1, 0, 0)), v) * dx
f.Assemble()

# Factory auto-dispatches to complex solver
solver = AMSSolver(a.mat, method="COCR",
                           freedofs=fes.FreeDofs(),
                           tol=1e-8, maxiter=5000,
                           save_best_result=True)

gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec

result = solver.last_result
print(f"Converged: {result.converged}, Iterations: {result.iterations}")
```"""

EXAMPLE_COMPLEX_AMS = r"""```python
# Compact AMS + COCR for Complex Eddy Current
# ComplexAMSPreconditioner + COCRSolver (TaskManager parallel Re/Im)
#
# Two cases:
#   Case A: Uniform sigma (all conducting) -> no regularization needed
#   Case B: Conductor-in-air -> mass regularization required for COCR
from ngsolve import *
from radia.ams import ComplexAMSPreconditioner, COCRSolver
import math

# --- Case B: Conductor-in-Air (common real-world setup) ---
from netgen.occ import Box, Pnt, Glue
conductor = Box(Pnt(0.3, 0.3, 0.3), Pnt(0.7, 0.7, 0.7))
conductor.faces.name = "inner"
air = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
air.faces.name = "outer"
shape = Glue([air - conductor, conductor])
from netgen.occ import OCCGeometry
mesh = Mesh(OCCGeometry(shape).GenerateMesh(maxh=0.15))

freq = 30e3
omega = 2 * math.pi * freq
sigma_val = 1e6
mu0 = 4e-7 * math.pi
nu = 1.0 / mu0
sigma_cf = mesh.MaterialCF({"inner": sigma_val}, default=0)

# Mass regularization: required for conductor-in-air (COCR breakdown without it)
# eps = 0.05*nu: B field error ~0.25%, COCR converges in ~117 iterations
# eps = 0: COCR breaks down at ~78 iterations (null space in air region)
eps_reg = 0.05 * nu

# Complex HCurl space
fes = HCurl(mesh, order=1, nograds=True, dirichlet="outer", complex=True)
u, v = fes.TnT()
a = BilinearForm(fes)
a += nu * curl(u) * curl(v) * dx
a += 1j * omega * sigma_cf * u * v * dx
a += eps_reg * u * v * dx                    # regularization (all domains)
a.Assemble()

f_vec = LinearForm(fes)
f_vec += CF((0, 0, 1)) * v * dx
f_vec.Assemble()

# --- Real auxiliary matrix for Compact AMS ---
# CRITICAL: mass coefficient must be |omega*sigma| to match complex system scale!
# Using mass=1.0 will cause COCR to diverge (500+ iterations, no convergence).
fes_real = HCurl(mesh, order=1, nograds=True, dirichlet="outer", complex=False)
u_r, v_r = fes_real.TnT()
a_real = BilinearForm(fes_real)
a_real += nu * curl(u_r) * curl(v_r) * dx
a_real += (abs(omega * sigma_val) + eps_reg) * u_r * v_r * dx
a_real.Assemble()

# --- Discrete gradient + vertex coordinates ---
G_mat, h1_fes = fes_real.CreateGradient()
cx = [mesh[v].point[0] for v in mesh.vertices]
cy = [mesh[v].point[1] for v in mesh.vertices]
cz = [mesh[v].point[2] for v in mesh.vertices]

# --- ComplexAMSPreconditioner ---
pre = ComplexAMSPreconditioner(
    a_real.mat, G_mat, freedofs=fes_real.FreeDofs(),
    coord_x=cx, coord_y=cy, coord_z=cz,
    ndof_complex=fes.ndof)

# --- Solve with COCR (Compact AMS is symmetric -> COCR optimal) ---
solver = COCRSolver(a.mat, pre, maxiter=500, tol=1e-8,
                        freedofs=fes.FreeDofs())
gfu = GridFunction(fes)
with TaskManager():
    gfu.vec.data = solver * f_vec.vec

print(f"COCR converged in {solver.iterations} iterations")
# 164 iterations with Radia 5.8.0. tol=1e-10 is not reached within 500: it raises.
# For uniform sigma (Case A): ~13 iterations, no regularization needed
```"""

EXAMPLE_DIVERGENCE = r"""```python
# Divergence Detection and Early Termination
from ngsolve import *
from radia.ams import AMSSolver

mesh = Mesh(unit_square.GenerateMesh(maxh=0.1))
fes = H1(mesh, order=2, dirichlet="bottom|right|top|left")
u, v = fes.TnT()

a = BilinearForm(fes)
a += grad(u) * grad(v) * dx
a.Assemble()

f = LinearForm(fes)
f += 1 * v * dx
f.Assemble()

solver = AMSSolver(a.mat, method="CG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-12, maxiter=5000)
solver.divergence_check = True
solver.divergence_threshold = 10.0   # residual > best * 10 = stagnation
solver.divergence_count = 20         # stop after 20 bad iterations

gfu = GridFunction(fes)
result = solver.Solve(f.vec, gfu.vec)
print(f"Converged: {result.converged}")
print(f"Iterations: {result.iterations} (max: 5000)")
print(f"Final residual: {result.final_residual:.2e}")
```"""

ADDITIONAL_EXAMPLES = r"""## Hermitian Positive-Definite System

```python
# Real-coefficient problem in complex FE space => Hermitian (A^H = A)
fes = H1(mesh, order=2, complex=True, dirichlet="bottom|right|top|left")
u, v = fes.TnT()

a = BilinearForm(fes)
a += grad(u) * grad(v) * dx + u * v * dx  # real coefficients => Hermitian
a.Assemble()

# Hermitian positive definite: conjugated products a^H * b.
# Structure is checked; the caller must ensure positive definiteness.
solver = AMSSolver(a.mat, method="CG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-10, conjugate=True)
gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec
```


## Residual History Recording

```python
solver = AMSSolver(a.mat, method="CG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-10, maxiter=2000,
                           save_residual_history=True)
result = solver.Solve(f.vec, gfu.vec)
print(f"History: {len(result.residual_history)} entries")
# Plot: plt.semilogy(result.residual_history)
```

"""

EXAMPLES = "\n\n".join([
    EXAMPLE_POISSON, EXAMPLE_CURLCURL, EXAMPLE_EDDY,
    EXAMPLE_COMPLEX_AMS, EXAMPLE_DIVERGENCE, ADDITIONAL_EXAMPLES,
])

TOPICS = {
    "overview": OVERVIEW,
    "api": API,
    "best_practices": BEST_PRACTICES,
    "ams": AMS,
    "build": BUILD,
    "known_issues": KNOWN_ISSUES,
    "example_poisson": EXAMPLE_POISSON,
    "example_curlcurl": EXAMPLE_CURLCURL,
    "example_eddy": EXAMPLE_EDDY,
    "example_complex_ams": EXAMPLE_COMPLEX_AMS,
    "example_divergence": EXAMPLE_DIVERGENCE,
    "examples": EXAMPLES,
    "memory": SOLVER_CAPACITY,
    "capacity": SOLVER_CAPACITY,
    "diagnostics": SOLVER_CAPACITY,
    "bddc": SOLVER_CAPACITY,
}


def get_full_documentation() -> str:
    return "\n\n".join([
        OVERVIEW, API, BEST_PRACTICES, AMS, EXAMPLES, BUILD, KNOWN_ISSUES,
        SOLVER_CAPACITY,
    ])


def get_ams_documentation(topic: str = "all") -> str:
    """Return Radia AMS guidance for the selected topic."""
    topic = topic.strip().lower()
    if topic == "all":
        return get_full_documentation()
    if topic == "overview":
        return OVERVIEW + "\n\n" + SOLVER_CAPACITY
    if topic in TOPICS:
        return TOPICS[topic]
    return f"Unknown topic: {topic!r}. Available: {', '.join(TOPICS)}"
