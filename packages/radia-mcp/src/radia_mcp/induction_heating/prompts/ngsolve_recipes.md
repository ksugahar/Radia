# NGSolve Implementation Recipes for IH SIBC

Production-grade NGSolve code patterns extracted from the lab's
`calc_inductance.py`, `calc_fem_kelvin.py`, `bem_sibc_solver.py`,
and the supporting `radia.ams` (Compact AMS / COCR).

Use these as starting points when extending the IH pipeline. All
code follows the lab's policies:
- Verify-First Policy (FES check before physics solve)
- Compact HX preconditioner (HYPRE-free, TaskManager-native)
- Shifted preconditioner for air + conductor problems
- No fallback chains (fail-fast)

## Recipe 1: Uniform scalar BIE + SIBC

Production reference: `radia.bem_sibc_solver.ScalarBIESIBCSolver`.
The implemented surface equation is
`(0.5 M - DL + gamma SL M^-1 K) phi = rhs`, with a mean-potential
Lagrange multiplier and uniform `gamma = Z_s / (1j omega mu0)`.
Use the assembled solver's `solve(phi_inc, Z_s, omega)` for dense solving,
`SolveHACApK(...)` for its assembled HACApK operator, or
`SolveIterative(...)` for its matrix-free operator. Iterative paths use GMRES,
not HCurl AMS or COCR. Caller owns NGSolve TaskManager where required.

All three paths recompute the augmented true residual against the fixed load
norm and require the shared `RELATIVE_LIMIT = 1e-6`; GMRES nonconvergence raises.
Returned `linear_residual_rel` and `linear_residual_limit` expose this check.

## Recipe 2: Variable impedance is not implemented in scalar BEM

A scalar or constant nodal array is accepted. A nonuniform `Z_s` array raises
`NotImplementedError`. Multiplying output rows by impedance is not equivalent
to source-side weighted surface stiffness `K_gamma` followed by `SL M^-1`.
Correct variable-coefficient assembly and local loss integration still need
implementation and independent validation. Curvature or ESIM cell values must
not be fed into the removed output-row scaling route.

## Recipe 3: Use the supported FEM-SIBC entry point

Run `python -m radia.panels.calc_fem_kelvin --help` for the actual model and
source arguments. The implementation owns the geometry, Kelvin mapping,
source integration and residual checks; do not reconstruct them from the
removed schematic snippet with undefined `nu_kelvin_cf`/`A`/`prec` objects.

Surface impedance excludes HDDM. See matrix_solvers_preconditioners('hddm').
For supported nonperiodic HCurl spaces, `--solver auto` uses AMS at p=1 (`nograds=True`) and
BDDC+AMS (`bddc_ams`) at p=2/3. The latter explicitly selects an edge-only wirebasket and
three AMS coarse cycles. Periodic Kelvin and compound-space restrictions
remain distinct; inspect the current dispatch errors rather than assume a
preconditioner applies to every space. `sparsecholesky` is the direct option.
Periodic Kelvin `auto` selects SparseCholesky; explicit `ams`/`bddc_ams` requests fail.
Compound A-V and scalar thermal H1 do not inherit HCurl AMS support.

Before scaling, retrieve `induction_heating("memory")` or
`matrix_solvers_direct("capacity")` for the diagnostic report checklist.
Direct can be fast when the factor fits; factor fill-in and Windows commit
headroom govern capacity, not element count alone. Record outer solver,
preconditioner and coarse solver: generic BDDC can retain direct factorization.
This IH BDDC route explicitly configures AMS coarse cycles. Aggregate t_solve_s
is not isolated factor time; absent memory/factor telemetry stays unavailable.
No universal speed claim or new validation result follows from this recipe.

### Gauge fixing for a port-driven A–V coil with a SIBC workpiece

Use the reviewed tree gauge below for the installed Radia solver
`radia.panels.calc_fem_coilmesh`. Check which gauge the installed version uses.
With scaled potential `phi` and `s = 1j * omega`, the coil electric field is
`E = -s * (A + grad(phi))`. A unit `phi` lift corresponds to voltage magnitude
`abs(s)` with this port convention.

<!-- IH_COIL_AV_TREE -->

Keep mesh, excitation and complex `Z_s` fixed when comparing formulations.
Then check against an independent reference with compatible ports and return path.

<!-- IH_EDDY_CURRENT -->

<!-- IH_SIBC_ROBIN -->

An air-coil inductance comparison checks the port convention in that
setup. Coil losses still require mesh refinement against the copper
skin depth. When a surface-current reference reports external
inductance, account for the conductor's internal contribution before
comparing it with total volume-FEM inductance.

## Recipe 4: Verify-First Policy on a typical IH FES setup

**MANDATORY** before any 5-minute physics solve. Each check is <1 s.

```python
from ngsolve import (BND, HCurl, Mesh, Periodic, GridFunction, Integrate,
                     InnerProduct, CoefficientFunction as CF)

mesh = Mesh("model.vol")

# Check 1: materials and boundaries spelled as expected
print("Materials:", mesh.GetMaterials())   # expect: air, kelvin (NOT wp!)
print("Boundaries:", mesh.GetBoundaries())  # expect: sibc, gnd, kelvin_int, kelvin_ext
```

<!-- IH_KELVIN_VERIFY_FIRST -->

```python
# Check 2: the intended Kelvin periodic identification removes free slave DOFs
fes_base = HCurl(mesh, order=1, dirichlet="gnd", complex=True)
fes = Periodic(fes_base)
assert fes_base.FreeDofs().NumSet() > fes.FreeDofs().NumSet()

# Check 3: the matching unit-phase traces have the same squared norm
gfu = GridFunction(fes)
gfu.vec[:] = 0
gfu.Set(CF((1.0, 0, 0)), definedon=mesh.Boundaries("kelvin_int"))
g = gfu.Trace()
norm_int = Integrate(InnerProduct(g, g), mesh, BND,
                     definedon=mesh.Boundaries("kelvin_int")).real
norm_ext = Integrate(InnerProduct(g, g), mesh, BND,
                     definedon=mesh.Boundaries("kelvin_ext")).real
assert norm_int > 0
assert abs(norm_ext / norm_int - 1.0) < 1e-3

# Check 4: SIBC boundary has nonzero area
A_sibc = Integrate(CF(1), mesh, BND,
                   definedon=mesh.Boundaries("sibc"))
print(f"SIBC area: {A_sibc:.6e} m^2 (should match coil-facing wp surf)")
assert A_sibc > 1e-9

# Check 5: GND is constrained in the base space
gnd_dofs = [i for i in range(fes_base.ndof) if not fes_base.FreeDofs()[i]]
print(f"GND-constrained DOFs: {len(gnd_dofs)} (should be > 0)")
assert len(gnd_dofs) > 0
```

If any check fails, FIX THE GEOMETRY/LABELS first. Do NOT iterate
solver runs to discover an FES-level bug.

Real-world cost saving (lab 2026-04-25):
- Wrong-debug path: 10 minutes physics solve x N iterations
- Right path: 5 FES checks at <1 s each + 1 physics solve

## Cross-MCP recipe references

- `radia_mcp.matrix_solvers` -- Krylov solver selection (COCR vs BiCGStab)
- `radia_mcp.bem` -- ngsolve.bem operator catalog (LaplaceDL/SL etc.)
- `radia_mcp.fem` -- FEM formulation theory (A-Omega, T-Omega, gauging)
- `radia_mcp.radia_ngsolve.analytical_formulas('validation_use_cases')`
  -- closed-form reference for each FEM/BEM analysis
