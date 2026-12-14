"""
sparsesolv (Compact AMS / COCR) knowledge base for MCP server.

Source:     src/ext/sparsesolv/ (in-tree, monorepo integrated 2026-05-08)
License:    MPL 2.0
Based on:   JP-MARs/SparseSolv

Distribution: bundled inside the radia wheel as `radia.sparsesolv_ngsolve`.
              Build.ps1 produces `src/radia/sparsesolv_ngsolve.pyd` via
              `add_ngsolve_python_module(sparsesolv_ngsolve ...)` in the
              top-level CMakeLists.txt.  The legacy standalone PyPI
              package `ngsolve-sparsesolv` was retired in the same
              cleanup; do NOT pip install it.

Import: from radia.sparsesolv_ngsolve import CompactAMSPreconditioner, COCRSolver, ...
Install: pip install radia
Requires: the NGSolve version pinned by the installed radia package

History note: an earlier draft of this knowledge module (and CLAUDE.md)
documented the symbols as living in `ngsolve.la`.  That integration
was aspirational and never landed; symbols stay in
`radia.sparsesolv_ngsolve`.  `from ngsolve.la import CompactAMSPreconditioner`
will fail at import time on every machine.
"""

from radia_mcp.matrix_solvers.direct_solvers_knowledge import SOLVER_CAPACITY

SPARSESOLV_OVERVIEW = """
# sparsesolv (radia.sparsesolv_ngsolve)

## What It Is

Bundled inside the radia wheel as `radia.sparsesolv_ngsolve`,
providing iterative solvers and preconditioners.  Install: `pip install radia`

```python
from radia.sparsesolv_ngsolve import CompactAMSPreconditioner, COCRSolver
# or:
from radia.sparsesolv_ngsolve import (
    SparseSolvSolver, ICPreconditioner, SGSPreconditioner,
    CompactAMSPreconditioner, ComplexCompactAMSPreconditioner,
    CompactAMGPreconditioner, COCRSolver, GMRESSolver,
)
```

**Key capabilities:**

| Capability           | Description                                       |
|----------------------|---------------------------------------------------|
| IC preconditioner    | IC with auto-shift, diagonal scaling              |
| SGS preconditioner   | Standalone SGS and SGS-MRTR                       |
| Compact AMS          | HCurl auxiliary-space Maxwell (header-only, no HYPRE) |
| Compact AMG          | Algebraic multigrid (PMIS + classical interp)     |
| COCR solver          | Complex-symmetric short recurrence (3.5x vs GMRES)|
| ABMC ordering        | Parallel triangular solve with level scheduling   |
| Divergence detection | Stagnation-based early termination                |

Source: src/ext/sparsesolv/ (in the Radia monorepo)
Based on: JP-MARs/SparseSolv (https://github.com/JP-MARs/SparseSolv)

## Architecture

- **Header-only C++17 core**: `src/ext/sparsesolv/include/sparsesolv/` (no separate .cpp compilation)
- **Built into Radia wheel**: Build.ps1 emits `src/radia/sparsesolv_ngsolve.pyd`
- **NGSolve integration**: Links against NGSolve's `SparseMatrix`, `BaseVector`,
  `BitArray`, `BilinearForm`, `FESpace` for seamless interop
- **Parallel backend**: Compile-time dispatch to NGSolve TaskManager, OpenMP, or serial

## Solver Methods

| Method    | Description                                      | Best For                        |
|-----------|--------------------------------------------------|---------------------------------|
| ICCG      | CG + Incomplete Cholesky preconditioning         | SPD and semi-definite systems   |
| SGSMRTR   | Min. Residual Truncated + Symmetric Gauss-Seidel | When IC factorization fails     |
| CG        | Conjugate Gradient (no preconditioning)          | Well-conditioned SPD systems    |
| COCR      | Conjugate Orth. Conjugate Residual (C++ native)  | **Complex-symmetric (A^T=A)**   |
| GMRES     | GMRES(40) with MGS orthogonalization             | Non-symmetric systems           |

## Preconditioners

| Preconditioner    | Description                                                       |
|-------------------|-------------------------------------------------------------------|
| IC                | Incomplete Cholesky with auto-shift for semi-definite systems     |
| SGS               | Symmetric Gauss-Seidel, factorization-free                        |
| **Compact AMS**   | Auxiliary-space Maxwell Solver for HCurl (header-only, no HYPRE)  |
| **Compact AMG**   | Algebraic multigrid (PMIS + classical interp + l1-Jacobi)        |

## Key Features

- **Add-on to NGSolve**: Independent module, no NGSolve source modification needed
- Auto-shift IC decomposition for semi-definite matrices (curl-curl problems)
- Complex-valued system support (auto-dispatch real/complex)
- Conjugate inner product switch for Hermitian vs complex-symmetric systems
- Best-iterate tracking (returns best solution even if not fully converged)
- Divergence/stagnation detection with early termination
- FreeDofs (Dirichlet boundary condition) support
- Parallel triangular solves via level scheduling or ABMC ordering
- ABMC (Algebraic Block Multi-Color) ordering for enhanced parallel triangular solves
- RCM (Reverse Cuthill-McKee) bandwidth reduction preprocessing for ABMC
- **Compact AMS** for HCurl: header-only, TaskManager-native, no HYPRE dependency
- **Compact AMG** for H1 subspace problems (PMIS coarsening + classical interpolation)
- **COCR** solver: 3.5x faster than GMRES for complex-symmetric eddy current
- Newton-optimized IC setup: skip reordering when sparsity pattern unchanged
- Fused SpMV+dot and AXPY+norm kernels: 5 kernels/CG-iteration (was 9 naive)
"""

SPARSESOLV_API = """
# Python API Reference

## Import

```python
# sparsesolv is bundled with Radia (source: src/ext/sparsesolv/)
from radia.sparsesolv_ngsolve import (
    SparseSolvSolver,      # All-in-one solver factory
    ICPreconditioner,      # IC preconditioner for use with NGSolve CGSolver
    SGSPreconditioner,     # SGS preconditioner for use with NGSolve CGSolver
    SparseSolvResult,      # Result container

    # Compact AMS/AMG (HCurl/H1, header-only, no HYPRE)
    CompactAMSPreconditioner,            # Real AMS for HCurl
    ComplexCompactAMSPreconditioner,     # Complex Re/Im TaskManager parallel
    CompactAMGPreconditioner,            # H1 AMG (PMIS + classical interp)

    COCRSolver,            # COCR for complex-symmetric (C++ native)
    GMRESSolver,           # GMRES(40) for non-symmetric systems
)
```

Note: `import radia` (which transitively imports ngsolve and registers the
DLL search paths) is required before any `import radia.sparsesolv_ngsolve`.
The radia package's __init__.py handles ngcore.dll / mkl_rt.dll discovery
on Windows; calling `import radia.sparsesolv_ngsolve` without going
through `import radia` first will fail with "DLL load failed".

## SparseSolvSolver

Factory function that auto-detects real/complex from mat.IsComplex().

### Constructor

```python
solver = SparseSolvSolver(
    mat,                          # NGSolve SparseMatrix (required)
    method="ICCG",                # "ICCG", "CG" or "COCR" (others raise ValueError)
    freedofs=None,                # BitArray for Dirichlet BCs (optional)
    tol=1e-8,                     # stop when ||r||/||b|| < tol (recursive residual)
    maxiter=0,                    # iteration limit; 0 means 2*n
    shift=1.0,                    # IC shift alpha >= 1; start value of the auto search
    save_best_result=True,        # return the best iterate (initial guess included)
    save_residual_history=False,  # record [initial, iteration 1, ...]
    printrates=False,             # Print convergence info
    conjugate=False,              # Hermitian CG/ICCG products (COCR rejects True)
    use_abmc=False,               # Enable ABMC ordering for parallel triangular solves
    abmc_block_size=4,            # Rows per block in ABMC aggregation
    abmc_num_colors=4,            # Target number of colors for ABMC coloring
    abmc_use_rcm=False,           # RCM bandwidth reduction before ABMC
    auto_shift=True,              # shift += 0.01 while a pivot Re(d) < 1e-6|a_ii| (limit 5)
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
not raised; invalid options, non-finite input and IC breakdown raise.  An
exactly zero right-hand side returns x = 0, and an initial guess that already
meets `tol` returns without iterating.

### Properties (read/write)

| Property              | Type  | Default  | Description                              |
|-----------------------|-------|----------|------------------------------------------|
| method                | str   | "ICCG"   | Solver method                            |
| tol                   | float | 1e-8     | Recursive relative residual target       |
| maxiter               | int   | 0        | Iteration limit (0 = 2*n)                |
| shift                 | float | 1.0      | IC shift (>= 1), auto-search start       |
| save_best_result      | bool  | True     | Return best iterate (x0 included)        |
| save_residual_history | bool  | False    | Record residual history                  |
| auto_shift            | bool  | True     | +0.01 steps up to shift 5, then error    |
| diagonal_scaling      | bool  | True     | Solve the scaled system S A S            |
| divergence_check      | bool  | True     | Stagnation stop                          |
| divergence_threshold  | float | 10.0     | Counter reset below best*threshold       |
| conjugate             | bool  | False    | Hermitian products (CG/ICCG)             |
| divergence_count      | int   | 10       | Stop when the counter exceeds it         |
| printrates            | bool  | False    | Print convergence info                   |
| use_abmc              | bool  | False    | ABMC ordering for parallel tri. solves   |
| abmc_block_size       | int   | 4        | Rows per block in ABMC aggregation       |
| abmc_num_colors       | int   | 4        | Target colors for ABMC graph coloring    |
| abmc_use_rcm          | bool  | False    | RCM bandwidth reduction before ABMC      |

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
result = solver.last_result  # SparseSolvResult
print(result.converged, result.iterations, result.final_residual)
```

## ICPreconditioner

```python
pre = ICPreconditioner(mat, freedofs=None, shift=1.05)
pre.Update()  # Must call to compute factorization

# Use with NGSolve CGSolver
from ngsolve.krylovspace import CGSolver
inv = CGSolver(a.mat, pre, tol=1e-10, maxiter=2000)
gfu.vec.data = inv * f.vec
```

## SGSPreconditioner

```python
pre = SGSPreconditioner(mat, freedofs=None)
pre.Update()  # Must call to set up preconditioner

# Use with NGSolve CGSolver
inv = CGSolver(a.mat, pre, tol=1e-10)
gfu.vec.data = inv * f.vec
```

## SparseSolvResult

```python
result.converged          # bool
result.iterations         # int
result.final_residual     # float
result.residual_history   # list[float] (if save_residual_history=True)
```
"""

SPARSESOLV_EXAMPLES = """
# Usage Examples

## 1. Basic Poisson Problem with ICCG

```python
from ngsolve import *
from radia.sparsesolv_ngsolve import SparseSolvSolver

mesh = Mesh(unit_square.GenerateMesh(maxh=0.1))
fes = H1(mesh, order=2, dirichlet="bottom|right|top|left")
u, v = fes.TnT()

a = BilinearForm(fes)
a += grad(u) * grad(v) * dx
a.Assemble()

f = LinearForm(fes)
f += 2 * pi * pi * sin(pi * x) * sin(pi * y) * v * dx
f.Assemble()

solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-10, maxiter=2000)

gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec
print(f"ICCG: {solver.last_result.iterations} iterations")
```

## 2. Auto-Shift for Curl-Curl (Electromagnetic) Problems

```python
from netgen.occ import Box, Pnt

box = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
for face in box.faces:
    face.name = "outer"
mesh = box.GenerateMesh(maxh=0.4)

fes = HCurl(mesh, order=1, dirichlet="outer", nograds=True)
u, v = fes.TnT()

a = BilinearForm(fes)
a += curl(u) * curl(v) * dx
a.Assemble()

f = LinearForm(fes)
f += CF((0, 0, 1)) * v * dx
f.Assemble()

solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-8, maxiter=2000, shift=1.0)
solver.auto_shift = True         # Critical for semi-definite curl-curl
solver.diagonal_scaling = True

gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec
assert solver.last_result.converged
```

## 3. Complex Eddy Current Problem (Complex-Symmetric)

```python
fes = HCurl(mesh, order=1, complex=True, dirichlet="outer", nograds=True)
u, v = fes.TnT()

a = BilinearForm(fes)
a += InnerProduct(curl(u), curl(v)) * dx
a += 1j * InnerProduct(u, v) * dx    # complex-symmetric (A^T = A)
a.Assemble()

f = LinearForm(fes)
f += InnerProduct(CF((1, 0, 0)), v) * dx
f.Assemble()

# Complex-symmetric: conjugate=False (default)
solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-8, maxiter=5000,
                           save_best_result=True)
gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec
```

## 3b. Hermitian Positive-Definite System (ICCG with conjugate=True)

```python
# Real-coefficient problem in complex FE space => Hermitian (A^H = A)
fes = H1(mesh, order=2, complex=True, dirichlet="bottom|right|top|left")
u, v = fes.TnT()

a = BilinearForm(fes)
a += grad(u) * grad(v) * dx + u * v * dx  # real coefficients => Hermitian
a.Assemble()

# Hermitian positive definite: adjoint IC and conjugated products a^H * b.
# Structure is checked; the caller must ensure positive definiteness.
solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-10, conjugate=True)
gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec
```

## 4. Divergence Detection

```python
solver = SparseSolvSolver(a.mat, method="CG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-12, maxiter=5000)
solver.divergence_check = True
solver.divergence_threshold = 10.0
solver.divergence_count = 20

result = solver.Solve(f.vec, gfu.vec)
# Early termination if stagnating
```

## 5. IC Preconditioner with NGSolve CGSolver

```python
from ngsolve.krylovspace import CGSolver
from radia.sparsesolv_ngsolve import ICPreconditioner

pre = ICPreconditioner(a.mat, freedofs=fes.FreeDofs(), shift=1.05)
pre.Update()
inv = CGSolver(a.mat, pre, printrates=True, tol=1e-10, maxiter=2000)
gfu.vec.data = inv * f.vec
```

## 6. Residual History Recording

```python
solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-10, maxiter=2000,
                           save_residual_history=True)
result = solver.Solve(f.vec, gfu.vec)
print(f"History: {len(result.residual_history)} entries")
# Plot: plt.semilogy(result.residual_history)
```

## 7. ABMC Ordering for Parallel Triangular Solves

```python
# Enable ABMC ordering in IC preconditioner
# Beneficial for problems with >25,000 DOFs and multi-threaded execution
solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-10, maxiter=2000,
                           use_abmc=True,
                           abmc_block_size=4,
                           abmc_num_colors=4)

# Also works with auto-shift and diagonal scaling
solver.auto_shift = True
solver.diagonal_scaling = True

gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec
```

"""

SPARSESOLV_ABMC = """
# ABMC Ordering: Parallel Triangular Solve Optimization

## Overview

ABMC (Algebraic Block Multi-Color) ordering enables parallel forward/backward
substitution in IC and SGS preconditioners. Without ABMC, triangular solves
are inherently sequential -- the main bottleneck for multi-threaded IC/SGS.

Algorithm (Iwashita, Nakashima, Takahashi, IPDPS 2012):
1. **BFS Aggregation**: Groups nearby rows into blocks of ~block_size rows
2. **Graph Coloring**: Colors the block adjacency graph so blocks of the same
   color have no data dependencies
3. **Parallel Execution**: Colors processed sequentially, blocks within each
   color processed in parallel

## When to Use ABMC

| DOFs     | Threads | ABMC Benefit    |
|----------|---------|-----------------|
| <10,000  | Any     | No benefit      |
| 10K-25K  | 4-8     | Marginal        |
| >25,000  | 4+      | 1.2-1.8x per iteration (see whole-solve note) |
| >100,000 | 8+      | Significant     |

**Crossover point**: ~25,000 DOFs with 8 threads. Below this, the overhead of
reordering exceeds the parallelism benefit.

## Performance Benchmarks (8 threads)

| Problem                      | DOFs    | Without ABMC | With ABMC | Speedup |
|------------------------------|---------|--------------|-----------|---------|
| Poisson (unit cube, H1 p=2) | 186,219 | 111 ms/iter  | 87 ms     | 1.28x   |
| Toroidal coil (HCurl p=1)   | 148,439 | 145 ms/iter  | 81 ms     | 1.80x   |

The toroidal coil shows higher speedup because HCurl mesh topology creates
longer dependency chains that benefit more from multi-color parallelism.

These are **per-iteration** figures. Judge ABMC on whole-solve time: the
colouring weakens IC(0), so the iteration count rises.

## Whole-solve measurement and solver choice (2026-10-08)

Lowest-order Nedelec total-A magnetostatics, ungauged, iron mu_r 1000, meshed
coil, Cubit tetrahedral meshes of 1.2e5 to 2.1e6 elements (1.4e5 to 2.4e6
DOFs), ICCG tol 1e-8, one host, median of 3:

- Natural-order IC triangular solves are serial: 1 -> 8 threads gives only
  1.2-1.5x per iteration (SpMV and vector updates scale; substitution does not).
- ABMC (default block/colour settings) cuts per-iteration time by 22-24 % at
  8 threads but raises iterations by 20-34 %. Whole-solve change on the same
  binary: -10 % (1.4e5 DOFs), -3 %, -0.6 %, +4.8 % (2.4e6 DOFs). ABMC therefore
  stays opt-in (`use_abmc=False` default); an automatic thread-based default
  was evaluated and rejected.
- A symmetric half-storage SpMV (gather, coloured scatter and blocked
  variants) gave no gain over full CSR on these meshes; full CSR is kept.
- For large lowest-order curl-curl systems prefer **beta-zero AMS-PCG**:
  `radia.p1_linear.SolveP1Linear` (linear) or `radia.p1_newton.SolveP1Newton`
  (nonlinear B-H). On the 2.4e6-DOF case AMS setup + PCG took about 7.8 s at
  8 threads versus 29 s for natural ICCG. Keep ICCG for small systems, complex
  ICCG cases and as an independent cross-check.

## Configuration Parameters

| Parameter            | Default | Description                                  |
|----------------------|---------|----------------------------------------------|
| use_abmc             | False   | Enable ABMC ordering                         |
| abmc_block_size      | 4       | Rows per block (2-16 typical)                |
| abmc_num_colors      | 4       | Target colors (actual may be higher)         |
| abmc_use_rcm         | False   | RCM bandwidth reduction before ABMC          |

## RCM Preprocessing

RCM (Reverse Cuthill-McKee) bandwidth reduction is available via `abmc_use_rcm=True`.
It reorders the matrix to reduce bandwidth before ABMC coloring, improving cache
locality for both SpMV and triangular solves.

## Known Limitations

- `abmc_num_colors` is a lower bound; the actual number of colors depends on
  the graph structure and may be higher for complex meshes
- `abmc_reorder_spmv=False` (default) is usually faster because FEM mesh
  ordering has better cache locality for SpMV than ABMC ordering

## Implementation Details

The ABMC pipeline in the IC preconditioner:
1. **Setup phase** (once): Build ABMCSchedule, reorder L factor, pre-allocate work vectors
2. **Apply phase** (each iteration): Permute input -> parallel triangular solve -> unpermute output

Parallel execution uses a **persistent parallel region** with SpinBarrier
synchronization (one `parallel_for(nthreads, ...)` call with barriers between
color levels), avoiding per-level thread dispatch overhead.

Fused-dot optimization: The preconditioner apply can fuse dot(r, z) computation
into the backward substitution phase, eliminating one kernel launch per CG iteration
(5 -> 4 kernels/iteration).
"""

SPARSESOLV_BEST_PRACTICES = """
# Best Practices and Recommendations

## Preconditioner Selection Guide

| Problem Type                    | Recommended                    | Why                              |
|---------------------------------|--------------------------------|----------------------------------|
| H1 Poisson/Elasticity (small)  | IC (shift=1.05)                | Fast, reliable                   |
| H1 Poisson/Elasticity (large)  | Compact AMG                    | Header-only AMG, no HYPRE needed |
| HCurl curl-curl (semi-definite)| IC + auto_shift | Requires compatible load and validated nullspace treatment |
| HCurl magnetostatics (real)    | **Compact AMS + CG**           | Mesh-independent iterations      |
| HCurl eddy current (complex symmetric) | **Compact AMS + COCR** | Validated application setup only |
| Hermitian positive definite | ICCG, conjugate=True | Explicit selection; not complex-symmetric eddy current |
| Large parallel (H1)            | ABMC + IC                      | Parallel triangular solve        |
| Compatible SGSMRTR application | SGS-MRTR (explicit selection) | No automatic fallback after IC failure |

## Complex-Valued Problems: conjugate Setting

This is the most common source of confusion:

- **Complex-symmetric** (A^T = A): `conjugate=False` (default)
  - Examples: eddy current with `1j * sigma * u * v * dx`
  - Inner product: a^T * b (unconjugated)

- **Hermitian positive definite** (A^H = A): `method="ICCG"` or `"CG"` with `conjugate=True`
  - Examples: real-coefficient problem assembled in complex FE space
  - Inner product: a^H * b (conjugated)
  - ICCG checks Hermitian structure and uses an adjoint IC factor.
    Positive definiteness remains a caller requirement; encountered
    non-positive curvature raises. COCR rejects `conjugate=True`.
    Default `conjugate=False` keeps the complex-symmetric contract.

Using the wrong setting causes divergence or extremely slow convergence
(e.g., 5000 iterations instead of 58).

## Curl-Curl (HCurl) Problems

1. **Always use `nograds=True`**: Fewer DOFs, better conditioned
2. **Source construction matters**: `int_coil J.v dx` (domain integral) may not
   be discretely div-free, causing IC convergence failure
3. **Safe source approaches**:
   - curl-based: `int T.curl(v) dx`
   - Helmholtz correction: Remove gradient component via Laplacian solve
   - HDiv projection: Mixed FEM to enforce div=0
4. **Eddy current**: The `sigma * u * v * dx` term naturally regularizes

## BDDC With an AMS Coarse Solver (HCurl, p >= 2)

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
import radia.sparsesolv_ngsolve  # registers coarsetype "sparsesolv_ams"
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
pre = Preconditioner(a, "bddc", coarsetype="sparsesolv_ams",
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
  The standalone `CompactAMSPreconditioner` is different: it refuses setup
  inside TaskManager.
- `radia.sparsesolv_ngsolve.AMSCoarseStats()` reports the last coarse build
  (edges, extra wirebasket DOFs, setup and apply times).
- The IH FEM-SIBC panel (`calc_fem_kelvin`) still refuses AMS and `bddc_ams`
  on periodic Kelvin and selects sparse Cholesky there.

## Shift Parameter for IC

- Solver defaults: `shift=1.0`, `auto_shift=True`, `diagonal_scaling=True`
- The shift multiplies a_ii only on rows with Re(a_ii) > 0 and must be >= 1
- Auto shift restarts the factorization with shift + 0.01 while a pivot has
  Re(d) < 1e-6 |a_ii| and shift < 5; a pivot still below it at the limit, or
  a zero/non-finite pivot, raises.  `result.actual_shift` reports the shift used
- `auto_shift=False` keeps the given shift (negative pivots are accepted)
- Higher shift = more stable but slower convergence
- The standalone `ICPreconditioner` uses its fixed shift (default 1.05,
  must be >= 1) without the automatic search

## ABMC Ordering

- Only enable for >25K DOFs with multi-threaded execution
- Default `abmc_block_size=4, abmc_num_colors=4` works well for most cases
- Consider `abmc_use_rcm=True` for bandwidth reduction

## Solver Selection for Non-Symmetric Systems

| Solver   | Krylov workspace (not total memory) | Best For                          |
|----------|-------------|-----------------------------------|
| COCR     | 5 vectors   | Complex-symmetric (A^T = A)       |
| GMRES(40)| 40+ vectors | Non-symmetric, robust convergence |
"""

SPARSESOLV_BUILD = """
# Installation

## PyPI (Recommended)

```bash
pip install radia    # Includes sparsesolv; installs the NGSolve version it was built against
```

Verify:

```bash
python -c "from radia.sparsesolv_ngsolve import SparseSolvSolver, CompactAMSPreconditioner; print('OK')"
```

## Building from source (development only)

sparsesolv lives in-tree under `src/ext/sparsesolv/`.  Build it as part of
the Radia C++ core:

```powershell
# from the Radia repo root
pwsh -ExecutionPolicy Bypass -File Build.ps1
```

Build.ps1 invokes `cmake --build build-msvc --target sparsesolv_ngsolve`,
which is a top-level CMake target that uses
`add_ngsolve_python_module(sparsesolv_ngsolve src/ext/sparsesolv/ngsolve/python_module.cpp)`.
The .pyd is copied to `src/radia/sparsesolv_ngsolve.pyd` and ships in the
radia wheel.  Do NOT run `pip install src/ext/sparsesolv` — the standalone
`pyproject.toml` was deleted in the 2026-05-08 cleanup.

Source: src/ext/sparsesolv/ in the Radia monorepo (ksugahar/Radia).
"""


SPARSESOLV_EXAMPLE_POISSON = '''# 2D Poisson Problem with ICCG
from ngsolve import *
from radia.sparsesolv_ngsolve import SparseSolvSolver

mesh = Mesh(unit_square.GenerateMesh(maxh=0.1))
fes = H1(mesh, order=2, dirichlet="bottom|right|top|left")
u, v = fes.TnT()

a = BilinearForm(fes)
a += grad(u) * grad(v) * dx
a.Assemble()

f = LinearForm(fes)
f += 2 * pi * pi * sin(pi * x) * sin(pi * y) * v * dx
f.Assemble()

# Solve with ICCG
solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-10, maxiter=2000)

gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec

result = solver.last_result
print(f"Converged: {result.converged}, Iterations: {result.iterations}")
print(f"Final residual: {result.final_residual:.2e}")
'''

SPARSESOLV_EXAMPLE_CURLCURL = '''# 3D Curl-Curl (Electromagnetic) with Auto-Shift ICCG
from ngsolve import *
from netgen.occ import Box, Pnt
from radia.sparsesolv_ngsolve import SparseSolvSolver

box = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
for face in box.faces:
    face.name = "outer"
mesh = Mesh(box.GenerateMesh(maxh=0.4))

fes = HCurl(mesh, order=1, dirichlet="outer", nograds=True)
u, v = fes.TnT()

a = BilinearForm(fes)
a += curl(u) * curl(v) * dx
a.Assemble()

f = LinearForm(fes)
f += CF((0, 0, 1)) * v * dx
f.Assemble()

# ICCG with auto-shift for semi-definite curl-curl system
solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-8, maxiter=2000, shift=1.0)
solver.auto_shift = True         # Critical for semi-definite systems
solver.diagonal_scaling = True   # Improve conditioning

gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec

result = solver.last_result
print(f"Converged: {result.converged}, Iterations: {result.iterations}")
'''

SPARSESOLV_EXAMPLE_EDDY = '''# Complex Eddy Current Problem
from ngsolve import *
from netgen.occ import Box, Pnt, OCCGeometry
from radia.sparsesolv_ngsolve import SparseSolvSolver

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
solver = SparseSolvSolver(a.mat, method="ICCG",
                           freedofs=fes.FreeDofs(),
                           tol=1e-8, maxiter=5000,
                           save_best_result=True)

gfu = GridFunction(fes)
gfu.vec.data = solver * f.vec

result = solver.last_result
print(f"Converged: {result.converged}, Iterations: {result.iterations}")
'''

SPARSESOLV_EXAMPLE_PRECOND = '''# Using IC/SGS Preconditioners with NGSolve CGSolver
from ngsolve import *
from ngsolve.krylovspace import CGSolver
from radia.sparsesolv_ngsolve import ICPreconditioner, SGSPreconditioner

mesh = Mesh(unit_square.GenerateMesh(maxh=0.05))
fes = H1(mesh, order=2, dirichlet="bottom|right|top|left")
u, v = fes.TnT()

a = BilinearForm(fes)
a += grad(u) * grad(v) * dx
a.Assemble()

f = LinearForm(fes)
f += 1 * v * dx
f.Assemble()

gfu = GridFunction(fes)

# Option 1: IC preconditioner
pre_ic = ICPreconditioner(a.mat, freedofs=fes.FreeDofs(), shift=1.05)
pre_ic.Update()
inv = CGSolver(a.mat, pre_ic, printrates=True, tol=1e-10, maxiter=2000)
gfu.vec.data = inv * f.vec
print(f"IC+CG done")

# Option 2: SGS preconditioner
pre_sgs = SGSPreconditioner(a.mat, freedofs=fes.FreeDofs())
pre_sgs.Update()
inv = CGSolver(a.mat, pre_sgs, printrates=False, tol=1e-10)
gfu.vec.data = inv * f.vec
print(f"SGS+CG done")
'''

SPARSESOLV_EXAMPLE_DIVERGENCE = '''# Divergence Detection and Early Termination
from ngsolve import *
from radia.sparsesolv_ngsolve import SparseSolvSolver

mesh = Mesh(unit_square.GenerateMesh(maxh=0.1))
fes = H1(mesh, order=2, dirichlet="bottom|right|top|left")
u, v = fes.TnT()

a = BilinearForm(fes)
a += grad(u) * grad(v) * dx
a.Assemble()

f = LinearForm(fes)
f += 1 * v * dx
f.Assemble()

solver = SparseSolvSolver(a.mat, method="CG",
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
'''


SPARSESOLV_COMPACT_AMS = """
# Compact AMS Preconditioner (HCurl Eddy Current)

## Overview

Compact AMS (Auxiliary-space Maxwell Solver) is a **header-only, HYPRE-free**
preconditioner for HCurl curl-curl + mass systems. Based on Hiptmair-Xu (2007)
auxiliary space method, using CompactAMG as subspace solver and l1-Jacobi
as fine smoother. Fully TaskManager-native, no external library dependencies.

**When to use**: HCurl order=1 problems (any scale)
- Real magnetostatics: CompactAMSPreconditioner + CG
- Complex eddy current: ComplexCompactAMSPreconditioner + COCR

**Advantage over ICCG**: Mesh-size independent iteration count.
ICCG grows as O(h^-1), Compact AMS stays constant (~52 iters).

## Theory: Hiptmair-Xu Auxiliary Space

HCurl space has Helmholtz decomposition: u = grad(phi) + z
(phi in H1, z in curl-free complement)

Compact AMS exploits this with two auxiliary spaces:
1. **G correction** (gradient): Discrete gradient G maps H1 -> HCurl.
   Scalar CompactAMG solves the kernel component.
2. **Pi correction** (Nedelec interpolation): Pi_d = diag(coord_d) * G (d = x, y, z).
   Vector CompactAMG solves each component.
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
2. ComplexCompactAMS creates two independent AMS instances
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

### CompactAMGPreconditioner: pybind11 Registration (Fixed in v3.1.1)

**Symptom**: `NGException: Mult or MultAdd must be implemented for BaseMatrix!`
when using `CompactAMGPreconditioner` as a preconditioner in NGSolve's `CGSolver`.

**Root cause**: `CompactAMG` C++ class was not registered as a pybind11 type.
When the factory function returned `shared_ptr<BaseMatrix>`, pybind11 could not
find the runtime type and wrapped it as the base `BaseMatrix` (NGSolve's BaseMatrix) Python
type. Python-level virtual dispatch then called `BaseMatrix::Mult` (which throws)
instead of `CompactAMG::Mult`.

**Fix (v3.1.1)**: Register `CompactAMG` as `CompactAMGPreconditionerImpl` pybind11
class, and change factory return type to `shared_ptr<CompactAMG>`. This pattern
(register the derived class + return derived shared_ptr) is required for any
C++ class that overrides virtual methods and is used as a Python preconditioner.

**Lesson**: All sparsesolv preconditioner/solver C++ classes that override
`BaseMatrix::Mult` must be registered with pybind11. Compare: `CompactAMS` was
registered as `CompactAMSPreconditionerImpl` and worked; `CompactAMG` was not
registered and failed silently until used in `CGSolver`.

### NGSolve built-in HCurlAMG: Known Crash

NGSolve 6.2.2603+'s built-in `HCurlAMG` preconditioner crashes with
access violation (-1073741819). This is an NGSolve bug, NOT a sparsesolv issue.
Use `CompactAMSPreconditioner` from sparsesolv as a working replacement.

### COCRSolver API

```python
# COCRSolver returns iterations via .iterations attribute (not .last_result)
solver = COCRSolver(a.mat, pre, maxiter=500, tol=1e-10)
gfu.vec.data = solver * f.vec
print(f"Iterations: {solver.iterations}")  # Direct attribute, not .last_result
```

## Benchmark: AMS vs ICCG Scaling

Iron-core eddy current (mu_r=1000, sigma=1e6, 30 kHz):

| DOFs   | ICCG iters | AMS+COCR iters | AMS speedup         |
|-------:|---------:|--------------:|---------------------|
| 2,728  | 97        | 46            | 1.5x fewer          |
| 6,382  | 147       | 52            | 2.8x fewer          |
| 19,357 | 234       | 52            | **4.5x fewer, 2.6x faster** |
| 197K   | 17,178    | 168           | **100x fewer**      |

AMS iteration count stays **constant** (46-52) under mesh refinement.
ICCG iteration count **grows** as O(h^-1).

## Solver Comparison

| Property         | ICCG           | Compact AMS+COCR    | BDDC (NGSolve)  |
|-----------------|----------------|---------------------|-----------------|
| Target          | General SPD    | HCurl (order=1)     | Any (real only) |
| Complex support | Yes            | **Yes**             | No              |
| Iteration scaling | h-dependent  | **h-independent**   | h-independent   |
| External deps   | None           | **None (header-only)** | NGSolve      |
| Krylov solver   | CG / COCR      | CG / **COCR**       | CG              |
| Memory          | Minimal (5 vec)| Medium (AMG levels) | Medium-Large    |
| Setup cost      | Low            | Medium (AMG setup)  | High            |
| High-order (p>1)| Yes            | **p=1 only**        | Yes             |

## Python API

```python
from radia.sparsesolv_ngsolve import CompactAMSPreconditioner, COCRSolver

# Real Compact AMS (for real SPD HCurl magnetostatics)
pre_real = ssn.CompactAMSPreconditioner(
    mat=a.mat,                     # SparseMatrix<double>
    grad_mat=G_mat,                # Discrete gradient (fes.CreateGradient())
    freedofs=fes.FreeDofs(),       # Dirichlet mask
    coord_x=cx, coord_y=cy, coord_z=cz,  # Vertex coordinates
    cycle_type=1,                  # 1 = default multiplicative cycle
    print_level=0)

# Complex Compact AMS (TaskManager Re/Im parallel)
pre_complex = ssn.ComplexCompactAMSPreconditioner(
    a_real_mat=a_real.mat,         # Real SPD auxiliary matrix (NOT complex!)
    grad_mat=G_mat,                # From fes_real.CreateGradient()
    freedofs=fes_real.FreeDofs(),  # Real space FreeDofs
    coord_x=cx, coord_y=cy, coord_z=cz,
    ndof_complex=0,                # 0 = auto-derive from a_real_mat
    cycle_type=1,
    print_level=0)

# COCR solver (complex-symmetric, short recurrence)
solver = ssn.COCRSolver(a.mat, pre_complex, maxiter=500, tol=1e-10,
                        freedofs=fes.FreeDofs())
gfu = GridFunction(fes)
with TaskManager():
    gfu.vec.data = solver * f.vec

# H1 Compact AMG (for Poisson, heat conduction)
pre_h1 = ssn.CompactAMGPreconditioner(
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
solver = ssn.COCRSolver(a.mat, pre, maxiter=500, tol=1e-10)
gfu.vec.data = solver * f.vec

# Via SparseSolvSolver dispatch
solver = ssn.SparseSolvSolver(a.mat, method="COCR",
    freedofs=fes.FreeDofs(), tol=1e-10, maxiter=1000)
```

Note: COCR uses unconjugated inner product (x^T y, not x^H y).
For Hermitian positive-definite systems, use CG or ICCG with conjugate=True.

## Flat and Anisotropic Meshes: Line Smoothing

Thin layers, laminations, airgaps and skin-depth layers give flat elements on
which point smoothing stalls. `HypreBasedAMSPreconditioner` and
`ComplexHypreBasedAMSPreconditioner` offer CPU line smoothing on the finest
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

1. **order=1 only**: First-order Nedelec elements required. For high-order, use
   NGSolve BDDC (real) or direct solver.
2. **nograds=True required**: Gradient DOFs are handled by AMS G correction.
3. **TaskManager() required**: Must run inside `with TaskManager():` block.
"""

SPARSESOLV_EXAMPLE_COMPACT_AMS = '''# Compact AMS + COCR for Complex Eddy Current
# ComplexCompactAMSPreconditioner + COCRSolver (TaskManager parallel Re/Im)
#
# Two cases:
#   Case A: Uniform sigma (all conducting) -> no regularization needed
#   Case B: Conductor-in-air -> mass regularization required for COCR
from ngsolve import *
from radia.sparsesolv_ngsolve import CompactAMSPreconditioner, COCRSolver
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

# --- ComplexCompactAMSPreconditioner ---
pre = ssn.ComplexCompactAMSPreconditioner(
    a_real.mat, G_mat, freedofs=fes_real.FreeDofs(),
    coord_x=cx, coord_y=cy, coord_z=cz,
    ndof_complex=fes.ndof)

# --- Solve with COCR (Compact AMS is symmetric -> COCR optimal) ---
solver = ssn.COCRSolver(a.mat, pre, maxiter=500, tol=1e-10,
                        freedofs=fes.FreeDofs())
gfu = GridFunction(fes)
with TaskManager():
    gfu.vec.data = solver * f_vec.vec

print(f"COCR converged in {solver.iterations} iterations")
# Expected: ~117 iterations for conductor-in-air with eps=0.05*nu
# For uniform sigma (Case A): ~13 iterations, no regularization needed
'''


SPARSESOLV_KNOWN_ISSUES = """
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

## CompactAMS + COCR segfaults at first matvec (2026-05-08)

**Symptom**: `gfu.vec.data = cocr * rhs_vec` (or any first apply of a
ComplexCompactAMSPreconditioner-backed COCRSolver) crashes the Python
process with `Segmentation fault` (Linux) or access violation (Windows).
The preconditioner SETUP completes cleanly (logs `CompactAMS setup
complete: ...s total`); the crash happens when COCR invokes the
preconditioner's apply() during its first iteration.

**Diagnostic test**: run `validation_test/sparsesolv/hiruma/bench_compact_ams.py`
directly without any pipeline (`python bench_compact_ams.py > log.txt
2>&1; echo $?`).  If this canonical bench reproduces the segfault, the
issue is NOT in your wiring -- it's in the deployed sparsesolv_ngsolve
binary.

**WARNING about pipeline masking**: DO NOT debug AMS segfaults via
`python ... | tee log | tail -N` -- the trailing `tail` returns its own
exit code (0) and HIDES the SIGSEGV (139) from Python.  Always run with
direct stdout redirection (`> log.txt 2>&1`) and check `$?` afterwards.

**Root cause (hypothesis, 2026-05-08)**: ABI / version mismatch between
`sparsesolv_ngsolve.pyd` and the running NGSolve.  Verified on validation runtime:
- `sparsesolv_ngsolve.pyd` last modified 2026-03-15
- `ngsolve` binaries last modified 2026-04-10 (later)

When NGSolve's BaseVector / SparseMatrix layout changes between minor
releases, a stale sparsesolv_ngsolve compiled against the older NGSolve
header set will pass type checks at construction (the .pyd's pybind11
binding accepts whatever pybind11 thinks is a valid argument) but
crashes at apply time when it walks the C++ vtable layouts.

**Workarounds**:
1. **Rebuild sparsesolv_ngsolve** against the current NGSolve.  This is
   the canonical fix.  Build via `python -m pip install -e
   repo:/src/ext/sparsesolv` or follow `src/ext/sparsesolv/
   docs/development.md`.
2. **Use the direct solver** (`--solver sparsecholesky`) in the
   FEM-Kelvin panel.  Its BDDC route (`bddc_ams`) uses the sparsesolv AMS
   coarse solver and needs the same module.

**Verification after rebuild**: re-run `bench_compact_ams.py` -- it
should print `Iters: NN  Solve: NNs ... Residual: 1e-NN  Memory: NN MB`
to completion.  If it still segfaults, the issue is deeper than ABI
mismatch and needs source-level debugging in
`src/ext/sparsesolv/include/sparsesolv/compact_ams.hpp`.

**Affected callers** in Radia repository:
- `src/radia/panels/calc_fem_kelvin.py::SolveFiniteElement` -- `solver=ams`
  branch (re-wired 2026-05-08 for PEEC source path).  Falls through to
  the same crash; not a calc_fem_kelvin bug.
- `src/radia/panels/calc_fem_coilmesh.py` -- declares `solver=ams` but
  errors out at runtime; not affected by this issue (different branch).
- `validation_test/sparsesolv/hiruma/bench_compact_ams.py` --
  reference reproducer.

**Engineering documentation**: `docs/solver_benchmarks/README.md`
"""


SPARSESOLV_OVERVIEW += SOLVER_CAPACITY
SPARSESOLV_BEST_PRACTICES += "\n\nFor measured capacity guidance, use the memory topic."

def get_full_documentation() -> str:
    """Return complete sparsesolv (radia.sparsesolv_ngsolve) documentation."""
    return "\n\n".join([
        SPARSESOLV_OVERVIEW,
        SPARSESOLV_API,
        SPARSESOLV_EXAMPLES,
        SPARSESOLV_ABMC,
        SPARSESOLV_COMPACT_AMS,
        SPARSESOLV_BEST_PRACTICES,
        SPARSESOLV_BUILD,
        SPARSESOLV_KNOWN_ISSUES,
    ])


def get_sparsesolv_documentation(topic: str = "all") -> str:
    """Return sparsesolv documentation by topic, including code examples."""
    topics = {
        "capacity": SOLVER_CAPACITY,
        "memory": SOLVER_CAPACITY,
        "diagnostics": SOLVER_CAPACITY,
        "bddc": SOLVER_CAPACITY,
        "overview": SPARSESOLV_OVERVIEW,
        "api": SPARSESOLV_API,
        "examples": SPARSESOLV_EXAMPLES,
        "abmc": SPARSESOLV_ABMC,
        "best_practices": SPARSESOLV_BEST_PRACTICES,
        "build": SPARSESOLV_BUILD,
        "example_poisson": SPARSESOLV_EXAMPLE_POISSON,
        "example_curlcurl": SPARSESOLV_EXAMPLE_CURLCURL,
        "example_eddy": SPARSESOLV_EXAMPLE_EDDY,
        "example_precond": SPARSESOLV_EXAMPLE_PRECOND,
        "example_divergence": SPARSESOLV_EXAMPLE_DIVERGENCE,
        "compact_ams": SPARSESOLV_COMPACT_AMS,
        "example_compact_ams": SPARSESOLV_EXAMPLE_COMPACT_AMS,
        "known_issues": SPARSESOLV_KNOWN_ISSUES,
        # Legacy aliases
        "hypre_ams": SPARSESOLV_COMPACT_AMS,
        "example_hypre_ams": SPARSESOLV_EXAMPLE_COMPACT_AMS,
    }
    topic = topic.lower().strip()
    if topic in ("best-practices", "bestpractices", "tips"):
        topic = "best_practices"
    if topic in ("ams", "cocr"):
        topic = "compact_ams"
    if topic == "all":
        return get_full_documentation()
    elif topic in topics:
        return topics[topic]
    else:
        return (
            f"Unknown topic: '{topic}'. "
            f"Available: {', '.join(k for k in topics.keys() if not k.startswith('hypre'))}"
        )
