# C-type formulation validation

This comparison lane is three-way: all three engines are mandatory to claim
that this lane passed. It is not an unconditional HDiv-MMM release prerequisite;
see [production acceptance](../../docs/hdiv_vim/PRODUCTION_ACCEPTANCE.md) for
scope-specific acceptance when a comparator is unvalidated or resource-limited.
Such runs retain their failed or incomplete comparison status.

The physical C-type model
is evaluated by HDiv-MMM, HCurl reduced-A, and the NGSolve H1 mixed
total/reduced Omega route:

1. HDiv-MMM (BDM1 or BDM2), with the Coulomb charge Gram as the exact open
   boundary operator;
2. HCurl reduced-A;
3. H1 mixed total/reduced Omega.

## Canonical geometry route

`cad/c_type_iron.jou` is the C-yoke CAD authority. It creates the ruled pole
chamfer in Cubit/ACIS and preserves the analytic Example-5 iron volume. The
validation must not reconstruct the pole with `netgen.occ`.

`build_cubit_meshes.py` writes two checked Netgen `.vol` artifacts:

- `iron.vol`: exact iron only, for HDiv-MMM. Adding finite air would replace
  the method's Coulomb open boundary with an unrelated truncation.
- `kelvin_domain.vol`: the same exact iron, a locally refined physical-air
  sphere, and a translated Kelvin sphere. Reduced-A and
  mixed total/reduced Omega share its one-to-one periodic identification. A finite
  outer air box is forbidden.

The engines share the same solid `CoilBuilder`, B-H table, and physical
observation points. The acceptance quantity is B, not a gauge-dependent
potential. Fixed-mesh machine equality is not claimed across different FE
spaces and different open-boundary treatments; mesh and outer-domain
convergence must tighten the pairwise B discrepancy.

For nonlinear comparisons, HDiv-MMM and mixed total/reduced Omega use the same
monotone PCHIP B(H) interpolation and continue beyond the table with vacuum
slope. Sharing only the table samples is not considered a shared material law.

The acceptance gate uses the median-plane-projected B field in the useful gap
core (`|x| <= 10 mm` by default). The artifact also stores the raw full-tube
comparison, projected full-fringe comparison, and each engine's symmetry
defect. A passing core result therefore cannot hide an unconverged fringe or
an asymmetric mesh; those remain explicit convergence diagnostics.

## Run

Build meshes on a Cubit 2025.12 host:

```powershell
python validation_test/c_type_three_engine/build_cubit_meshes.py `
  --output-dir private-runtime-path
```

Run a fast linear preflight, then the nonlinear production comparison:

```powershell
python validation_test/c_type_three_engine/run_three_engine.py `
  --mesh-dir private-runtime-path `
  --mode linear `
  --output private-runtime-path

python validation_test/c_type_three_engine/run_three_engine.py `
  --mesh-dir private-runtime-path `
  --mode nonlinear `
  --reduced-a-solver direct `
  --output private-runtime-path
```

Every run executes all three formulations. It is accepted only if every
gap-core `B` pair passes the requested tolerance and, for nonlinear runs,
every engine converges. The default `--source-trace-tolerance 0.05` is a separate
gate for both the physical iron/air and physical-air/Kelvin source-potential
traces. A failed trace projection requires an explicit cut/cohomology
representation rather than a relaxed numerical tolerance.

Add `--resume` for remote production runs. The runner writes a hash-checked
checkpoint after each of the HDiv, reduced-A, and Omega engines and emits one
JSON progress event at each engine boundary. A checkpoint with different
mesh, material, order, mode, ChargeGram tolerance, or observation points is
rejected rather than silently reused. The comparison defaults to
`--hdiv-gram-eps 1e-14`; this keeps H-matrix truncation below the symmetry and
cross-formulation accuracy being measured.

Nonlinear runs also record convergence, iteration count, final relative
change, tolerance, and iteration limit for every engine. Pairwise agreement is
not a pass when any engine is unconverged. Use `--nonlinear-verbose` for remote
progress logs.

Heavy nonlinear runs belong on the development/build host in an isolated job. The mesh build remains a
foreground Cubit job, and the solver run remains a foreground Python job so a
result cannot be mistaken for a completed validation while a detached process
is still running.

For an accuracy certificate, build the default four-level geometric family and
run the convergence driver. The levels use scales `1.25, 1.0, 0.8, 0.64`; the
last three define the observed order and Richardson estimate. The fourth level
is intentional: one unusually small increment between two independent
unstructured Cubit meshes must not be mistaken for asymptotic convergence.

```powershell
python validation_test/c_type_three_engine/build_mesh_family.py `
  --output-dir private-runtime-path

python validation_test/c_type_three_engine/run_mesh_convergence.py `
  --mesh-family private-runtime-path `
  --output private-runtime-path `
  --replicate-final-result private-runtime-path `
  --resume
```

The independent-host result is mandatory. Its mesh, software version,
implementation hashes, comparison contract, and observation points must match
the historical_cpu_worker finest result. The certificate bounds discretization and
cross-formulation spread; it does not rename their agreement as an unavailable
analytic solution.

## Tracked evidence

`results/validation_20260829_mesh.json` records the passing Cubit/Kelvin topology
contract. The `20260829` and `20260830` field artifacts remain tracked as
historical evidence for the former global reduced-Omega route only. They do
not certify the current mixed total/reduced-Omega formulation, because they omit its required
physical-air/Kelvin source-potential jump.

The current pre-release evidence is explicit about native binary provenance:
the current Python mixed-formulation source was overlaid on the installed
`radia 4.95.77` wheel on compute host; no `.pyd` was copied. The native HDiv kernel,
CoilBuilder, Radia source evaluation, and NGSolve assembly were therefore the
installed wheel's components.

- `results/compute_20260903_linear_order3_mixed_omega_v4.json` is the linear
  order-3 full three-engine run. At a 1% all-pair gate its HDiv/mixed,
  HDiv/reduced-A, and mixed/reduced-A gap-core RMS differences are 0.41955%,
  0.38661%, and 0.45977%. The physical source-trace residuals are 1.26933%
  on iron/air and 1.75381% on `kelvin_int`, both below the 5% cut gate.
- `results/compute_20260903_nonlinear_order2_mixed_omega_v4.json` is the
  nonlinear full three-engine run with the shared monotone PCHIP B(H) table.
  All engines converge; the three respective gap-core RMS differences are
  0.12324%, 0.10674%, and 0.16023%. Its trace residuals are 2.98511% and
  4.53077%, both below the same 5% gate. The HDiv, reduced-A, and H1
  mixed total/reduced Omega
  runtimes are 11.27 s, 216.93 s, and 134.71 s.

These two artifacts complete the fixed-mesh three-formulation acceptance for
the current total/reduced split. The released-binary four-level campaign is recorded
in `results/c_type_20260903_nonlinear_bdm2_mesh_convergence_certificate.json`
with its portable level artifacts:

- finest all-pair gap-core RMS: `0.27714%`;
- maximum discretisation uncertainty: `0.17601%`;
- conservative combined numerical envelope: `0.35399%`;
- historical_cpu_worker/compute host independent-host replay: `5.25e-14` relative RMS.

All certificate checks pass for `radia 4.95.77`, including nonlinear
convergence, mesh contraction, cross-formulation agreement, and independent
host reproducibility. It certifies numerical agreement, not analytic absolute
truth. A later implementation hash must rerun the campaign; the historical
global-Omega certificate must not be relabelled as this result.

## Kelvin exterior of the mixed total/reduced Omega engine (2026-09-08)

Until `ad5d9d553` the mixed total/reduced Omega engine's Kelvin ball carried no
unknown at all: its total-potential space was restricted to the total
materials, but the material touching the identified physical sphere is the
reduced source enclosure, so that space owned no degree of freedom there and
the periodic identification paired nothing. The recorded open boundary was in
fact a Dirichlet truncation at the sphere. The four `results/
c_type_20260908_linear_kelvin_*_worker-a.json` artifacts are the same linear
order-2 run before and after the fix on the same two meshes, measured against
HDiv-MMM whose open boundary is exact.

| gap-core relative RMS | coarse before | coarse after | medium before | medium after |
|---|---|---|---|---|
| HDiv-MMM vs mixed Omega | 0.53990% | 0.15236% | 0.45521% | 0.11700% |
| HDiv-MMM vs reduced-A | 0.09819% | 0.09819% | 0.10879% | 0.10879% |
| reduced-A vs mixed Omega | 0.57760% | 0.16134% | 0.50904% | 0.11569% |

The HDiv/reduced-A pair is the control and is bit-identical across the pair,
as it must be. Before the fix the Omega error barely moved under refinement,
which is the signature of a truncation floor; after it converges like the other
two and reaches the reduced-A level. The `after` artifacts carry a different
`radia.kelvin_solver` implementation hash, which is how they are told apart.

## Gap-thickness mesh family (2026-09-11)

`--gap-size` is a pole-face SURFACE size: it refines the gap air in plane
while a tetrahedron stays free to span the whole half-gap in z.  On the scale
family above, lines through the gap crossed 6 to 18 elements but the longest
stay inside one element was 2.7 to 2.9 mm of the 10 mm gap at every level, so
the family did not control the field's resolution through the gap thickness.

`build_cubit_meshes.py` now measures what a line meets on its way across the
gap (`gap_inventory.line_profile`): the exact straight-tetrahedron clipping
on five representative lines, the same measurement on the curved cells by
bisection, two sampled counts, and coverage.  The acceptance requires a
minimum crossing count `--gap-elements-across N` on both geometries and a
longest stay of at most `--gap-segment-factor` x gap_height/N.  Three probe
traps are handled rather than trusted: NGSolve's point locator accepts a point
up to about 1e-4 reference barycentric OUTSIDE the returned element (a
tolerance-band answer is never read as a membership); pieces shorter than
1 nm are grazing contacts, not crossings; and both the curved walk and the
sampled counts are seeded with the straight-segment midpoints so thin elements
are not stepped over.  `results/validation_20260911_gap_probe_locator_regression.json`
records the probe on the four scale-family meshes: all twenty lines agree
between the four counts and the coverage deviation is zero.

`--gap-layers N` (even) cuts the positive-z gap air under a 60 x 50 mm column
into N/2 parallel slabs, meshes them at gap_height/N, and reflects the meshed
slabs with the rest of the half.  Two Cubit facts shape the construction:
the default merge tolerance is 5e-4 MODEL units (0.5 mm in this metre model),
and the imprint has an absolute tolerance of about the same size that no
setting changes, so slabs thinner than 0.5 mm are collapsed.  A slabbed half is
therefore built, imprinted, merged, meshed and reflected in a working frame
scaled by 1000 and scaled back to metres; the unlayered path keeps the
historical commands and rebuilds byte-identical.  Every slab face except the
symmetry plane must be merged, and every volume meshed, before export.
`add_kelvin_cubit` (`radia_mcp.cubit.kelvin`) was made to select only faces on the
air sphere: it used to take the largest face of every air volume, which with
slabs put interior faces into `kelvin_int`.

`build_mesh_family.py --gap-layers 6 12 24` writes the separately named
manifest `gap_family.json` (schema `c-type-cubit-gap-family.v1`): the gap is
refined alone, the iron, air and Kelvin sizes are held at the medium base
level, and the manifest must not be read by `run_mesh_convergence.py`.
`analyze_gap_family.py` reads one three-engine result per level, requires
HDiv-MMM (iron mesh only) to be identical across levels, and reports the two
FEM routes' gap-core increments, observed order in N and Richardson estimate,
which estimate gap-refinement sensitivity under an asymptotic-convergence
assumption, not a rigorous error bound for the gap or whole model.

`results/validation_20260912_gap_family.json` and the three
`lab_20260912_gap_family_n{06,12,24}_mesh.json` contracts (validation host, curve order
2, Cubit 2025.12):

| N | elements | gap elements | minimum crossings | longest stay / limit |
|---|---|---|---|---|
| 6 | 104,794 | 11,874 | 16 | 1.427 / 2.000 mm |
| 12 | 528,094 | 96,842 | 34 | 0.633 / 1.000 mm |
| 24 | 3,501,632 | 801,988 | 72 | 0.211 / 0.500 mm |

All three pass the exact reflection, periodic Kelvin (462 pairs, trace ratio
1 to 1e-15) and on-sphere `kelvin_int` gates.

### The direct reduced-A solve, and why N=24 first failed

The first attempts at the family stopped in PARDISO: N=6 order 3 and N=12
order 2 exhausted the 57 GB of historical_cpu_worker at about 1.5 M HCurl unknowns, and N=24
order 1 (4.1 M) exhausted the 220 GB of compute-host.  The iterative routes do not
apply (AMS is refused on periodic Kelvin HCurl; BDDC at order 1 keeps every
edge in the coarse space).  The cause was the pip NGSolve PARDISO wrapper:
it hard-codes the minimum-degree ordering and ignores the ordering it is
handed, and that ordering fills far more than METIS on three-dimensional
HCurl systems.  Peak process memory of the order-1 reduced-A solve, same
field to 1e-11 (`probe_n24_direct.py`, a research probe kept in `C:/temp`):

| unknowns | shipped default | METIS (+SPD) | sparsecholesky | UMFPACK (historical measurement) |
|---|---|---|---|---|
| 124 k (N=6) | 1.40 GB | 0.81 (0.88) GB | 1.56 GB | 6.7 GB, 47 s |
| 618 k (N=12) | 12.7 GB, 62 s | 5.0 (5.1) GB, 20 s | 16.5 GB, 79 s | fails at 29 GB |
| 4.09 M (N=24) | out of memory, 220 GB | 54 GB, 200 s | MemoryError | -- |

`radia.vector_potential_solver` now registers its own SPD PARDISO with
METIS ordering (`DIRECT_INVERSE_TYPE`) through NGSolve's own hooks and uses
it on its direct paths; the solutions equal the shipped wrapper's to 2e-14
on every level below.  N=24 at order 2 (about 21 M unknowns) is still out
of reach, so the order-2 family stops at N=12.

### Three-engine results on the gap family

compute-host, one contract per family: the branch's Python source over the
installed `radia 4.95.90` binaries (`results/compute-host_20260912_gap_family_
native_overlay_manifest.json` records their hashes; the driver's
`radia_version` field is the installed distribution's `4.95.90` while the
source is `4.95.91`), linear, HDiv BDM2, direct reduced-A with METIS,
72 threads.  Gap-core relative RMS of the median-plane-projected B:

| level | FEM order | HDiv vs reduced-A | HDiv vs mixed Omega | reduced-A vs mixed | reduced-A unknowns |
|---|---|---|---|---|---|
| N=6 | 1 | 0.200% | 0.192% | 0.226% | 123,777 |
| N=12 | 1 | 0.101% | 0.155% | 0.189% | 617,859 |
| N=24 | 1 | 0.091% | 0.163% | 0.189% | 4,087,820 |
| N=6 | 2 | 0.092% | 0.117% | 0.051% | 544,793 |
| N=12 | 2 | 0.088% | 0.107% | 0.035% | 2,732,075 |

(`results/compute-host_20260912_gap_family_*_metis.json`; the `historical_cpu_worker*_20260911_*`
and `compute-host_20260912_*_order{1,2}.json` files without `_metis` are the
same levels on the shipped solver, identical fields to 4e-14.)

`results/compute_20260912_gap_family_report_linear_order1.json` is the
`analyze_gap_family.py` report on the order-1 family.  It passes: HDiv-MMM
is identical across the three levels (it never sees the gap air), and both
FEM routes' gap-core increments contract in N -- reduced-A with ratio 0.31
(observed order 1.7, Richardson estimate 1.9e-4), mixed Omega with ratio
0.47 (order 1.1, Richardson 2.9e-4).  What the two routes converge to
differs.  Reduced-A approaches HDiv-MMM at every level (0.200, 0.101,
0.091%); the mixed Omega route does not (0.192, 0.155, 0.163%) and stays
0.189% from reduced-A at N=12 and N=24.  Its Kelvin source-trace tangential
residual is 4.53% at every level (gate 5%), also unchanged by the gap.
Gap resolution is therefore not what limits the mixed Omega route on this
base mesh; that is consistent with the source-load quadrature localised on
ESRF #6, and is not a proof of it.  At order 2 both routes sit within
0.12% of HDiv-MMM on two levels; three levels are not available.

The report bounds the gap-resolution error of this base mesh only.  It says
nothing about the iron, outer-air or Kelvin discretisation, and nothing
about a family built with other base sizes.

## Source-load quadrature and response order (2026-09-27)

`source_load_quadrature_20260927/` tests the source-load quadrature
hypothesis above on the linear coarse mesh and does not support it.
Load-only changes (air volume or face-flux load, iron Hodge projection,
whole mixed-solver bonus, exact Kelvin exterior source) move gap-core B by
less than 1e-6.  Raising the response order does move it: on Radia 5.0.1
reduced-A vs mixed Omega goes from 0.162% at p = 2 to 0.052% at p = 3, while
HDiv BDM2 (the highest order `radia.Solve` accepts) stays about 0.1% from
both.  The ~0.15% mixed Omega discrepancy on this mesh is response
discretization.  One mesh only; details and element-wise error maps are in
that folder.


### Load selection and historical records

The high-level mixed-Omega API and this validation driver's `source_load`
default to `auto` for newly executed calls. The ESRF coil-yoke wrapper also
defaults `--mixed-source-load` to `auto`. Since the
release after 5.7.0 the setting selects the air load only: the iron always uses
total Omega. The result records the requested and
selected load in `source_trace.load_selection`; the checkpoint contract
records the requested setting. Stored
results preserve their original load, wheel/source identity and convergence
gates; they are not relabelled as results of the new API default.

### Archived refinement investigation (2026-09-24)

`results/historical_refinement_20260924.json` consolidates the former
diagnostic branch. It is **Radia 5.0.0 / NGSolve 6.2.2606 evidence**, not
acceptance of current source, current load selection, or a release artifact.
The complete inputs and experimental drivers remain in Git history at
`75e49aa58b43558c7a4cd3f48b6f24d6ca169d96`; duplicated drivers and operational
logs are not installed as current validation entry points.

Recompute the metrics in a full-history checkout (standard-library Python;
no solver or archived Python code is executed):

```powershell
python validation_test/c_type_three_engine/audit_20260924_refinement.py --output private-runtime-path
```

The audit recomputes parity projection and all three pairwise core norms
from stored field vectors, checks common geometry/observations and the
same-order FEM implementation contracts, and compares refinement metrics
with the original records. It also recomputes the HDiv backend/quadrature
sensitivities and the separate vacuum field error. Input JSON hashes are
recorded in the consolidated result.

The last BDM2 mesh increment contracts from 0.2422% to 0.00429%; the FEM
increments contract too. This is numerical sensitivity, not a continuum
error bound. The coarse p3 three-engine maximum core difference is 0.1216%.
Neither result establishes an energy/coenergy ordering or matched-error
speed advantage. These historical volume-load calculations do not replace
the current-default nonlinear and release validation.

### Historical negative result: BDM1 refinement

The archived three-level BDM1 increments did **not** contract: normalized
core increments were 0.0001627804 and 0.0100149322 (ratio 61.5242).
The cause remains unresolved. This is not evidence of BDM1 mesh convergence
or an accuracy certificate. The offline audit now recomputes and retains
this result alongside the BDM2 results, from the same immutable 2606 records.

## Coenergy bracket of reduced A and mixed Omega with Kelvin (2026-12-24)

`run_energy_bracket.py` solves one mesh with both engines, each with the Kelvin open boundary, and records a lower and an
upper bound of the coenergy. `analyze_energy_bracket.py` judges the meshes. The approved criterion is: lower <= upper on
every mesh, the width shrinks under refinement, and it is at most 0.1 % on the finest mesh.

With b = curl A_r the reaction field of reduced A, B_A = B_s + b, w the stored energy density, w* its conjugate and
U = int mu0 H_s^2 / 2 the energy of the coil alone:

- lower = U - int_{air, exterior} b^2 / (2 mu0) + int_iron (H_s . B_A - w(B_A) - mu0 H_s^2 / 2)
- width = int_iron (w(B_A) + w*(H_Omega) - B_A . H_Omega) + int_{air, exterior} (b - mu0 h)^2 / (2 mu0), never negative
- upper = lower + width

H_Omega is equilibrated first, because the upper value is a bound only if H_Omega - H_s is one global gradient. The solved
-grad phi_t meets the coil field at the iron faces only up to the projection of the source potential. The iron potential
becomes phi_t - Phi_p, with Phi_p the coil field potential projected in the iron at order `--source-order` (default 3), and a
harmonic lift carries the remaining jump into the air. The solved fields and the lower bound do not change.

Until 2026-12-26 the goldens used the solved -grad phi_t for the upper value, which is not a strict bound. The records were
evaluated again from the stored fields of the same solves: lower bounds and fields are unchanged, and the finest widths moved
from 0.0615 % to 0.0616 % (nonlinear) and stayed at 0.0577 % (linear). On the 1 mm mesh the quadrature orders 6 and 8 agree within 1e-7 J, the seam of the Kelvin sphere contributes about
1e-7 J, and U agrees within 1e-7 J with int r . (J x B_s) over the winding (virial theorem).

The width needs no reference solution. As a check, every mesh also integrates w*(H_Omega) directly; it differs from
the upper bound by at most 0.6 % of the width, and by less than 0.1 % of it on the 1 mm mesh. The bounds hold up to quadrature, the geometry of the mesh and the solver
tolerance. U moves both bounds together and does not enter the width in joules. Its value, 0.118630 J, comes from the
372,614-tetrahedra mesh at quadrature order 10; other meshes and orders of 10 and above agree within 0.00005 J.

| Mesh (tetrahedra) | Nonlinear, lower / upper (J) | Width | Bz(0) A / Omega (mT) | Linear mu_r = 1000, lower / upper (J) | Width |
|---|---|---|---|---|---|
| coarse (23 284) | 1.793606 / 1.842701 | 2.664 % | 249.436 / 249.344 | 1.685652 / 1.723088 | 2.173 % |
| medium (35 102) | 1.796021 / 1.834199 | 2.081 % | 249.429 / 249.432 | 1.687910 / 1.719256 | 1.823 % |
| fine (52 170) | 1.798110 / 1.828416 | 1.658 % | 249.414 / 249.432 | 1.689943 / 1.715701 | 1.501 % |
| finer (91 794) | 1.800879 / 1.821155 | 1.113 % | 249.414 / 249.420 | 1.692551 / 1.710812 | 1.067 % |
| edge 2 mm (372 614) | 1.807332 / 1.809792 | 0.136 % | 249.411 / 249.394 | 1.698749 / 1.700929 | 0.128 % |
| edge 1 mm (828 074) | 1.807855 / 1.808969 | **0.0616 %** | 249.419 / 249.397 | 1.699220 / 1.700201 | **0.0577 %** |

All fields are order 2. The last two meshes add `--edge-size` to `build_cubit_meshes.py`, which refines along the sharp
iron edges. Uniform refinement alone is slow because the error sits at those edges. The bounds cover the coenergy only,
not Bz(0).

The goldens are `results/energy_bracket_golden.json` (nonlinear) and `results/energy_bracket_linear_golden.json`;
`test_energy_bracket.py` re-derives their summaries from their own records. They need the seam orientation fix of the AMS
coarse solver (after 5.7.0): without it reduced A does not reach its residual limit on the 1 mm mesh. On
Windows with 8 threads the 1 mm nonlinear mesh takes about 45 minutes for A and 40 minutes for Omega.
The fast surrogate of the bracket is `tests/test_c_type_coenergy_bracket.py`.

## Coenergy golden at ten currents

`results/coenergy_golden_currents.json` holds the coenergy of a C-type magnet
at 2000 to 20000 ampere-turns on four meshes per current. Reduced A gives the
lower bound and mixed total/reduced Omega the upper bound; both use order 2 and
the Kelvin exterior. The B-H curve is `em_sample_bh.txt`, taken as piecewise
linear. On the finest mesh (1,277,011 tetrahedra):

| Ampere-turns | Lower bound (J) | Upper bound (J) | Width |
|---:|---:|---:|---:|
| 2000 | 1.809231 | 1.810411 | 0.065 % |
| 4000 | 7.232872 | 7.237003 | 0.057 % |
| 6000 | 16.138853 | 16.145806 | 0.043 % |
| 8000 | 27.372350 | 27.381568 | 0.034 % |
| 10000 | 39.720149 | 39.730803 | 0.027 % |
| 12000 | 52.741509 | 52.753117 | 0.022 % |
| 14000 | 66.269666 | 66.282007 | 0.019 % |
| 16000 | 80.223160 | 80.236154 | 0.016 % |
| 18000 | 94.555421 | 94.569019 | 0.014 % |
| 20000 | 109.237088 | 109.251255 | 0.013 % |

At every current the lower bound rises, the upper bound falls and the width
shrinks from mesh to mesh; the acceptance limit is 0.1 % on the finest mesh.
The interval bounds the coenergy only. The gap-centre field is a comparison
value, and the width does not cover the B-H curve or the geometry.

The projected source potential leaves a small tangential defect, so
`H = -grad(phi_total)` alone is not an admissible trial field in the iron. The
upper bound uses `H + H_s + grad(Phi_s)` there. This widens the interval from
0.046 % to 0.065 % at 2000 ampere-turns and changes little above 10000.
