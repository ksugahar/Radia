# ams — AMS / COCR for NGSolve

[![License: MPL 2.0](https://img.shields.io/badge/License-MPL_2.0-brightgreen.svg)](https://opensource.org/licenses/MPL-2.0)

In-tree C++17 library that adds AMS (auxiliary-space Maxwell) and
COCR (Conjugate Orthogonal Conjugate Residual) on top of official
[NGSolve](https://ngsolve.org/), shipped as part of the Radia wheel.

- **AMS** — auxiliary-space preconditioning for lowest-order HCurl
  (Hiptmair–Xu 2007).  This is HYPRE's AMS algorithm (Kolev–Vassilevski
  2009) reimplemented without HYPRE source or dependency, header-only C++.
  The class is `AMSPreconditioner`; `AMSPreconditioner`
  remains as a back-compatible alias.
- **COCR** — short-recurrence Krylov solver for complex-symmetric
  systems (A^T = A) (Sogabe–Zhang 2007).

Forked from [JP-MARs/sparseSolv](https://github.com/JP-MARs/sparseSolv).
Header-only C++17, supports both `double` and `std::complex<double>`.

## Distribution

This library is **not** distributed as a standalone PyPI package
(the legacy `ngsolve-ams` PyPI release was retired
2026-05-08).  It is built into the radia wheel and exposed as the
Python submodule `radia.ams`.

```bash
pip install radia
```

```python
import radia.ams as ams
from radia.ams import (
    AMSSolver,
    AMSPreconditioner,
    ComplexAMSPreconditioner,
    AMGPreconditioner,
    COCRSolver,
    GMRESSolver,
)
```

`import radia` (which transitively imports `ngsolve` and registers
DLL search paths on Windows) must run before the first
`import radia.ams`; calling the submodule import on
its own without going through `import radia` will fail with
"DLL load failed".

## Build (from the Radia repo root)

```powershell
pwsh -ExecutionPolicy Bypass -File Build.ps1
```

This drives a top-level CMake target, defined in `CMakeLists.txt` of
the Radia repository:

```cmake
add_ngsolve_python_module(ams
    src/ext/ams/ngsolve/python_module.cpp)
```

The output `ams.pyd` is copied to `src/radia/` and
ships with the radia wheel.  Do **not** run `pip install
src/ext/ams` — there is no standalone `pyproject.toml`
anymore.

## Solver-selection guidance

### Registration and complex HCurl

`import radia` registers `Preconditioner(a, "radia_amg")` in each fresh
NGSolve process. Use it with a real H1 operator and ordinary sparse storage
(`BilinearForm(fes)`). It is the in-tree AMGPreconditioner implementation, distinct
from NGSolve's `h1amg` and external HYPRE's `hypre`. Testing whether `hypre`
is registered does not test whether Radia's AMGPreconditioner or AMS is available.
The native matrix factory `AMGPreconditioner` remains available too.

For HCurl, use `AMSPreconditioner` (real) or
`ComplexAMSPreconditioner` (complex). These require `order=1, nograds=True`, the discrete gradient
from the matching real space, vertex coordinates, and the free-DOF mask.
Complex AMS takes a **real auxiliary matrix**, for example `K + abs(omega)*M`,
while COCR/GMRES solves the original complex system. It does not replace
that system by its real part. Construct/update AMS outside `TaskManager`;
applying the constructed preconditioner may run inside it.

Use the explicit factories to pass geometry and the real auxiliary operator.
The focused Radia AMS CI lane checks fresh-process H1 registration and the
complex HCurl solution against its true residual and a direct solve.

| Problem | FE space | Recommended solver | Reason |
|---|---|---|---|
| Magnetostatic, large | HCurl real p=1 | AMS + CG | handles the curl-curl kernel; slow iteration growth (see Performance) |
| Magnetostatic, nonlinear | HCurl real p=1 | AMS + CG | `Update()` between Newton solves |
| Eddy current, complex, large | HCurl complex p=1 | AMS + COCR | handles the curl-curl kernel; slow iteration growth (see Performance) |

AMS accepts only a lowest-order HCurl space (`order=1, nograds=True`); any
other space raises `RuntimeError`.  For `order >= 2` use NGSolve's `bddc`
preconditioner.  Its wirebasket (coarse) problem is the lowest-order edge
block, and importing this module registers AMS for it:

```python
import radia.ams as ams
pre = Preconditioner(a, "bddc", coarsetype="radia_ams", coarseflags={"cycles": 4})
with TaskManager():
    a.Assemble()          # the wirebasket AMS is built here
    inv = ams.COCRSolver(a.mat, pre, freedofs=fes.FreeDofs(), tol=1e-8)
```

HCurl also puts the face dofs of badly shaped faces into the wirebasket;
AMS then only smooths them.  Returning them to `COUPLING_TYPE.INTERFACE_DOF`
before building BDDC is faster (`validation_test/ams/hiruma/`).

## Performance

Hiruma 30 kHz Cu coil + Fe core (`mu_r=1000`), tol = 1e-10.
Intel Xeon 8-core, MSVC 2022, MKL 2024.2.

The table is retained historical evidence from 2026-05-08 and used an
`eps*M` shift in both the physical system and AMS surrogate.  The current
benchmark follows the physical formulation: the system is unshifted and the
shift appears only in the real AMS surrogate.  Re-run before comparing current
timings or condition estimates with this table.

| Mesh | HCurl DOFs | Iters | Time | ms/iter | Memory |
|---|---:|---:|---:|---:|---:|
| mesh1_2.5T  |   155,527 | 144 |   4.5 s |   25.8 |   368 MB |
| mesh1_3.5T  |   197,395 | 168 |   7.3 s |   37.7 |   460 MB |
| mesh1_5.5T  |   331,595 | 249 |  16.2 s |   57.3 |   725 MB |
| mesh1_20.5T | 1,441,102 | 499 | 222.6 s |  396.2 | 2,933 MB |

The iteration count is not mesh-independent: it grows from 144 to 499 over a
9.3-fold increase in DOFs, roughly as N^0.56.  AMS keeps that growth slow
because it handles the curl-curl kernel via discrete-gradient and Nedelec interpolation correction.

Reproduce the tracked validation case with
`python validation_test/ams/hiruma/bench_compact_ams.py
--verify-baseline` from the repository root.  The 2.5T `.vol` fixture is
distributed with the repository; place the optional larger `mesh1_*.vol`
files in that validation directory's `meshes/` folder before using `--all`.

## Quick start

### AMS + COCR on a complex eddy-current problem

```python
import radia
import radia.ams as ams
from ngsolve import *

# Complex system A = K + jw*sigma*M assembled as a (omitted).
# Real SPD auxiliary matrix on the same FES topology:
fes_real = HCurl(mesh, order=1, nograds=True,
                 dirichlet="dirichlet", complex=False)
u_r, v_r = fes_real.TnT()
a_real = BilinearForm(fes_real)
a_real += nu_cf * curl(u_r) * curl(v_r) * dx
a_real += 1e-6 * nu_cf * u_r * v_r * dx
a_real += abs(omega) * sigma_cf * u_r * v_r * dx("cond")
a_real.Assemble()

G_mat, h1_fes = fes_real.CreateGradient()
coord_x = [mesh.ngmesh.Points()[i+1][0] for i in range(mesh.nv)]
coord_y = [mesh.ngmesh.Points()[i+1][1] for i in range(mesh.nv)]
coord_z = [mesh.ngmesh.Points()[i+1][2] for i in range(mesh.nv)]

# Hierarchy construction and Update() must run outside TaskManager.
pre = ams.ComplexAMSPreconditioner(
    a_real_mat=a_real.mat, grad_mat=G_mat,
    freedofs=fes_real.FreeDofs(),
    coord_x=coord_x, coord_y=coord_y, coord_z=coord_z,
    ndof_complex=fes.ndof, cycle_type=1, print_level=0)

with TaskManager():
    inv = ams.COCRSolver(a.mat, pre, freedofs=fes.FreeDofs(),
                         maxiter=500, tol=1e-10)
    gfu.vec.data = inv * f.vec

print(f"Converged in {inv.iterations} iterations")
```

See [docs/compact_ams_cocr.md](docs/compact_ams_cocr.md) for the
formulation, configuration parameters and convergence theory.

### Stand-alone C++ (header-only)

```cpp
#include <ams/ams.hpp>

ams::SparseMatrixView<double> A(rows, cols, row_ptr, col_idx, values);
ams::SolverConfig config;
config.tolerance      = 1e-10;
config.max_iterations = 1000;
auto result = ams::solve_cg(A, b, x, size, config);
```

## Directory layout

```
src/ext/ams/
├── include/ams/         # header-only library
│   ├── ams.hpp          # main header
│   ├── core/                   # types, config, matrix views
│   ├── preconditioners/        # IC, AMG, AMS
│   ├── solvers/                # CG, COCR
│   └── ngsolve/                # NGSolve BaseMatrix wrappers + pybind11 bindings
├── tests/                      # solver / preconditioner pytest suite
├── docs/                       # algorithm + API + tutorial markdown
└── LICENSE
```

The 30 kHz complex eddy-current benchmark is maintained under
`validation_test/ams/hiruma/`, outside this library source tree.

`CMakeLists.txt` and `pyproject.toml` were removed in the 2026-05-08
in-tree merge: this directory is no longer a buildable target on its
own.  Use the top-level Radia `Build.ps1` / `CMakeLists.txt`.

## License

MPL 2.0.  See [LICENSE](LICENSE).  Forked from
[JP-MARs/sparseSolv](https://github.com/JP-MARs/sparseSolv) (also MPL 2.0).

## High-order AMS

`radia.ams.HighOrderAMS` solves complex symmetric HCurl eddy-current volume
forms of orders 1 through 3 on tetrahedral and prismatic meshes, including
mixed meshes. Use a plain complex HCurl space. The real curl and mass terms
and the imaginary conductive mass term must define a sectorial system. All
imaginary material terms must have one sign throughout the form, including
when several terms share an integrator. Unsupported forms can fail during setup. The sign check is not
complete: a successful setup does not confirm the material signs. Use fixed coefficients, homogeneous constraints and an
undeformed mesh. The solver checks curved geometry and rejects stale geometry.
`Iterations`, `TrueResidual` and the solve time describe the last solve attempt,
including failed attempts. The residual is NaN until measured.
The space may omit higher-order gradients, retain them in selected domains,
or retain them everywhere. For eddy currents at order 2 or 3, keep them in the
conductors and omit them elsewhere by default:

```python
keep = [int(material in conducting) for material in mesh.GetMaterials()]
fes = HCurl(mesh, order=2, complex=True, dirichlet="outer",
            gradientdomains=keep)
```

In nonconducting regions the omitted gradients only change the gauge. In
conductors they carry part of the electric field when the vector potential is
the only unknown. Thin boundary layers under wide elements can raise the
iteration count. Try experimental `radia.hddm` there.

`nograds=True` omits the higher-order gradients everywhere. For a
vector-potential-only eddy current solve, keep these gradients in conductors
when current density or total heat matters. On stretched tetrahedra, refining
through the skin depth alone can leave a large error in both quantities.
Validate a reduced space against one with conductor gradients on the same
mesh. At order 2 or 3, nonzero tangential boundary values can also make
gradient removal spoil the magnetic field.

**Warning:** the solver cannot detect this loss of accuracy. With
`nograds=True` in a conductor and the vector potential as the only unknown,
the iteration converges, the true residual is small and no exception is raised.
Check the current on the same mesh with the conductor gradients kept.

At order 1, `nograds=True` selects the ordinary lowest-order edge element and
remains the default. The same current and heat limitations apply when it is
the only field space in a conductor: change the element size along the surface
as well as through the skin depth and compare the heat. When accuracy matters,
use order 2 or higher with the conductor gradients kept.

Assemble the form with full matrix storage (`symmetric=False`) and without
static condensation. Pass a finite scalar complex right-hand side on the
same space. The solver projects out constrained entries and checks the true
relative residual on the free unknowns of the original system. An
inconsistent source or a solve that misses the tolerance raises an exception.
Reassemble and construct a fresh solver after changing material coefficients,
the mesh, or constraints.

```python
from ngsolve import TaskManager
from radia.ams import HighOrderAMS

with TaskManager():
    form.Assemble()
    solver = HighOrderAMS(form, Tolerance=1e-8, MaxIterations=1000)
    solution.vec.data = solver.Solve(source.vec)
```

Reuse the solver for additional right-hand sides on the same assembled form.
`Iterations`, `TrueResidual`, and `Report` expose the latest solve statistics.
Surface and skeleton integrals, wrapped spaces, and other element types are
unsupported.
