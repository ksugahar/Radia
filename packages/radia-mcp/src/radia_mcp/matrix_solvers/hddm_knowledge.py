"""Domain decomposition solver for complex eddy-current systems (radia.hddm)."""

HDDM_POINTER = (
    "Large complex eddy-current model (sparsecholesky slow or out of memory, "
    "3-D induction heating with thin skin layers): "
    "see matrix_solvers_preconditioners('hddm') for radia.hddm and when to prefer ComplexAMSPreconditioner."
)

HDDM = r"""
# HDDM: large 3-D eddy-current problems (Radia 6.0.0 or newer, experimental)

Symptoms that lead here: a large eddy-current solve is slow, `sparsecholesky`
runs out of memory, 3-D induction heating with thin skin layers takes too long.

`radia.hddm` is a hierarchical domain decomposition solver. It divides the mesh
into subdomains and solves the interface system iteratively, in one process with
threads. There is no MPI and no GPU route.

## Which solver

| Problem | First choice |
|---|---|
| Small, or a coarse reference | `sparsecholesky` |
| `order=0`, mesh of good quality | `radia.ams.ComplexAMSPreconditioner` with `COCRSolver` |
| `order=2` or `3`, or many flattened elements | HDDM |
| Surface integrals (impedance or Robin boundary), nonlinear material, voltage drive | not HDDM |

HDDM accepts complex symmetric HCurl volume forms (A formulation) of orders 0 to
3 with linear materials and a prescribed current, without static condensation.
Compare one coarser case with `sparsecholesky` before trusting a new kind of
model. Before Radia 6.0.0 `import radia.hddm` fails: use `sparsecholesky`, or
the AMS route for order 0.

## Use

```python
import math
import ngsolve as ng
from radia.hddm import HDDM

def solve_eddy_current(mesh, sigma, reluctivity, current, frequency, size, order=0):
    # sigma, reluctivity: dict material name -> SI value; current: CoefficientFunction in A/m^2
    # size: size of the model in metres
    mu0 = 4e-7 * math.pi
    omega = 2 * math.pi * frequency
    conducting = [int(sigma[m] > 0) for m in mesh.GetMaterials()]
    fes = ng.HCurl(mesh, order=order, complex=True, dirichlet="outer",
                   gradientdomains=conducting)
    u, v = fes.TnT()
    air_term = {m: 0 if sigma[m] > 0 else 1e-6 / (mu0 * size**2) for m in sigma}
    form = ng.BilinearForm(fes)
    form += (mesh.MaterialCF(reluctivity) * ng.curl(u) * ng.curl(v)
             + (1j * omega * mesh.MaterialCF(sigma) + mesh.MaterialCF(air_term)) * u * v) * ng.dx
    source = ng.LinearForm(current * v * ng.dx)
    gfu = ng.GridFunction(fes)
    with ng.TaskManager():
        form.Assemble()
        source.Assemble()
        solver = HDDM(form)  # Tolerance=1e-8, EdgesPerSubdomain=1000
        gfu.vec.data = solver.Solve(source.vec)
    return gfu, solver
```

**Leave `EdgesPerSubdomain` at its default and judge by setup + solve time, not
by the iteration count.** The same mesh (87,336 prisms, 161,145 unknowns, 4
threads, one run each) gave the same heat with

| EdgesPerSubdomain | subdomains | iterations | setup s | solve s |
|---|---|---|---|---|
| about 10,000 | 16 | 21 | 56.9 | 2.3 |
| 1000 (default) | 161 | 49 | 1.9 | 2.1 |

Very large subdomains can also stop with "relaxed gauge face is materially
indefinite": go back to the default.

- Same matrix and a new current: call `Solve` again, the setup is reused.
- New frequency or material: assemble and construct `HDDM` again.
- `Tolerance` is the relative true residual norm(f - K x) / norm(f) on the free
  unknowns. `Solve` raises an exception when it is missed. Read
  `solver.TrueResidual` or `solver.Report`.

## Mistakes to avoid

1. **Give `gradientdomains` as one 0/1 number per material**, in the order of
   `mesh.GetMaterials()`, as above. For order 1 and above HDDM refuses a space
   that keeps higher-order gradients in nonconducting regions. A
   `mesh.Materials(...)` region is silently ignored by `HCurl` in NGSolve
   6.2.2608, so HDDM still refuses.
2. **Add the small mass term in nonconducting regions only.** The value above,
   1e-6/(mu0 L^2), was tested with L = 0.01 m only. For a much larger model
   compare 1e-6 with 1e-7 once.
3. **Call it inside `ng.TaskManager()`**; without it HDDM uses one thread.
   `ComplexAMSPreconditioner` is the opposite: construct it outside.
4. **The coil current must be divergence free and must not leave the coil.** Cut
   a square coil on the diagonal of each corner, or model round corners. HDDM
   refuses a source divergence ratio above 1e-3.
5. **Resolve the skin depth on every conducting surface the field reaches**,
   sides as well as flat faces: at least three layers in the first skin depth,
   then coarser ones to about 3 skin depths (for example 0.32, 0.32, 0.32, 0.5,
   0.8, 1.2 skin depths). In a steel cylinder at 150 kHz, layers in the first
   depth only gave about 20 % too little heat although the solver converged and
   agreed with the direct solver. Always compare two meshes.
6. **A stop is a finding.** Keep `solver.Report` and the exception text. Do not
   change the mesh only until it passes. Go to `sparsecholesky` on a coarser
   mesh, then to the AMS route for order 0.

## Measured times (one run each)

Copper ring at 283 kHz, order 0, tetrahedra with prism skin layers, 4 threads,
Windows workstation, same heat to nine digits. HDDM time is matrix, setup and
solve.

| unknowns | sparsecholesky s | HDDM s | sparsecholesky GB | HDDM GB |
|---|---|---|---|---|
| 31,562 | 4.8 | 1.4 | 0.57 | 0.31 |
| 94,863 | 34.2 | 3.1 | 2.11 | 0.78 |

HDDM and AMS on the same matrices, order 0, thin layers, true residual 1e-8,
setup + solve, Linux:

| unknowns | threads | AMS (5.8.0) | AMS (6.0.0) | HDDM |
|---|---|---|---|---|
| 139,124 | 4 | 1.69 s | 1.08 s | 2.39 s |
| 665,156 | 8 | 7.65 s | 4.15 s | 7.24 s |

These are single measurements on particular meshes, not general limits. Around
30,000 unknowns it is worth trying AMS (order 0) or HDDM instead of the direct
solver.

## Example

`docs/ih_ring.py` in the Radia repository solves a steel cylinder in a square
coil at 7 or 150 kHz in a few seconds; `--compare` checks it against
`sparsecholesky`.
"""
