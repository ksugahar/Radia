"""Domain decomposition solver for complex eddy-current systems (radia.hddm)."""

HDDM_POINTER = (
    "For complex symmetric HCurl volume forms with linear material, prescribed current and "
    "conductor gradients (orders 1–3), try `radia.hddm` first (experimental, Radia 6.0.0+). "
    "At the lowest order (one DOF per edge) start with AMS+COCR. "
    "Use BDDC+AMS where validated if memory is tight or HDDM is unsuitable. "
    "See matrix_solvers_preconditioners('hddm')."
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
| Lowest order (order 0 or order 1 with `nograds=True`, one DOF per edge) | `radia.ams.ComplexAMSPreconditioner` with `COCRSolver`, or HDDM for many flattened elements |
| Orders 1–3 with higher-order gradients kept in the conductor, linear complex symmetric eddy-current volume form with prescribed current | `radia.hddm` |
| Higher order with real systems, nonlinear material, surface impedance or Robin terms, periodic or Kelvin spaces, limited memory or older Radia | BDDC+AMS where validated for that formulation |

HDDM accepts complex symmetric HCurl volume forms (A formulation) of orders 0 to
3 with linear materials and a prescribed current, without static condensation.
Compare one coarser case with `sparsecholesky` before trusting a new kind of
model. Before Radia 6.0.0 use AMS at lowest order and validated BDDC+AMS at higher order.

With thin layers resolving the skin depth, HDDM can need far fewer iterations
than BDDC+AMS at higher order (table under "Measured times"). The gain is
smaller without such layers. HDDM needs more memory. Evaluation on real shapes
remains open.

The binding rejects surface or skeleton integrals, static condensation,
nonregular element DOFs and nonsymmetric element matrices. Voltage drive,
compound spaces and nonlinear solves are outside this recipe. Check each
application separately. `VectorPotentialSolver` offers `bddc_ams` for periodic
Kelvin, while `calc_fem_kelvin` uses sparsecholesky there. Its nonperiodic
surface-impedance `auto` route uses BDDC+AMS at p=2/3.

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

Very large subdomains make setup slow (minutes instead of seconds). If setup
stops with "relaxed gauge face is materially indefinite", check the air mass
first (item 2 below), then go back to the default size.

- Same matrix and a new current: call `Solve` again, the setup is reused.
- Rebuild after frequency, material or constraint changes. `Solve` refuses
  changed unknowns or `FreeDofs` and detects reassembly of an assembled form.
- `Tolerance` is the relative true residual norm(f - K x) / norm(f) on the free
  unknowns. `Solve` raises an exception when it is missed. Read
  `solver.TrueResidual` or `solver.Report`.

## Mistakes to avoid

1. **Give `gradientdomains` as one 0/1 number per material**, in the order of
   `mesh.GetMaterials()`, as above. For order 1 and above HDDM refuses a space
   that keeps higher-order gradients in nonconducting regions. A
   `mesh.Materials(...)` region is silently ignored by `HCurl` in NGSolve
   6.2.2608, so HDDM still refuses.
2. **Use 1e-6/(mu0 L^2) in air**, with L the body size in metres. A much
   smaller mass can stop setup with "pivot lost in dense LDL transpose
   factorization": raise it to this value.
3. **Call it inside `ng.TaskManager()`**; without it HDDM uses one thread.
   `ComplexAMSPreconditioner` is the opposite: construct it outside.
4. **The coil current must be divergence free and must not leave the coil.** Cut
   a square coil on the diagonal of each corner, or model round corners. HDDM
   refuses a source divergence ratio above 0.001 at eligible nonconducting vertices.
   Correct the coil current with `result = radia.meshed_current.CorrectCoilCurrent(fes, J, materials="coil")`.
   Pass `result["rhs"].vec` to `Solve` and verify the ampere turns of `result["current"]`.
5. **Resolve the skin depth on every conducting surface the field reaches**,
   sides as well as flat faces: at least three layers in the first skin depth,
   then coarser ones to about 3 skin depths (for example 0.32, 0.32, 0.32, 0.5,
   0.8, 1.2 skin depths). In a steel cylinder at 150 kHz, layers in the first
   depth only gave about 20 % too little heat although the solver converged and
   agreed with the direct solver. Always compare two meshes.
6. **Write the eddy-current term with a positive imaginary part**,
   `1j*omega*sigma`, as above. Setup can stop for the opposite time convention.
7. **A stop is a finding.** Keep `solver.Report` and the exception text. Do not
   change the mesh only until it passes. Go to `sparsecholesky` on a coarser
   mesh, then to the AMS route for order 0.

## Measured times

Copper ring and AMS comparison: one run each. HDDM and BDDC+AMS: two runs each.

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

HDDM and BDDC+AMS at higher order, `docs/ih_ring.py` geometry (synthetic steel
cylinder in a square coil, linear relative permeability 100, 5e6 S/m, six prism
layers at the steel surface), higher-order gradients in the steel only, true
residual 1e-8, 8 threads, a development version of Radia 6.0.0 on Windows,
before its last accuracy fix for small air masses.
Setup + solve of the two runs; the workstation was busy, so the times are rough.

| order | frequency | unknowns | iterations HDDM / BDDC+AMS | HDDM s | BDDC+AMS s | peak GB HDDM / BDDC+AMS |
|---|---|---|---|---|---|---|
| 1 | 150 kHz | 49,859 | 26 / 245 | 2.6-2.9 | 11-21 | 0.9 / 0.5 |
| 2 | 150 kHz | 205,622 | 38 / 581 | 16-28 | 46-183 | 2.7 / 1.5 |
| 2 | 150 kHz | 443,456 | 50 / 302 | 36-39 | 57-58 | 6.0 / 3.5 |
| 3 | 150 kHz | 545,288 | 61 / 744 | 32-33 | 285-368 | 7.2 / 6.3 |
| 2 | 7 kHz | 198,050 | 30 / 94 | 12-14 | 19-20 | 2.5 / 1.5 |

The heat of both methods agreed within 3e-9. `sparsecholesky` took 324 s and
11.3 GB for the 205,622 unknowns (one run). This is one shape: at 7 kHz and on
the finer order-2 mesh the time differs by less than a factor of two.

These are measurements on particular meshes, not general limits. Around
30,000 unknowns it is worth trying AMS (order 0) or HDDM instead of the direct
solver.

## Example

`docs/ih_ring.py` in the Radia repository solves a steel cylinder in a square
coil at 7 or 150 kHz in a few seconds; `--compare` checks it against
`sparsecholesky`.
"""
