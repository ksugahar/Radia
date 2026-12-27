"""

SHOWCASE NOTEBOOK: docs/induction_heating/induction_heating_demo_showcase.ipynb -- Bessel cross-check (live) + embedded digest/envelope/per-DOF/Karl figures. Checked numerical JSON remains under validation_test/ih_esim_benchmark/.
ESIM (Effective Surface Impedance Method) practical usage knowledge.

This module covers HOW TO USE ESIM in production -- CLI flags,
BH-curve file format, scalar-vs-per-element decision, Karl
iteration tuning, troubleshooting.  It is NOT paper material.

Source: docs/esim/USAGE.md (canonical) + relevant CLI / src code.
Authoring guide: every example in this module must be a copy-pastable
working command line; every flag listed must exist in the
src/radia/panels/calc_inductance.py argparse.
"""


ESIM_USAGE_OVERVIEW = """
# ESIM — when to use it

For a rotating workpiece of revolution, run
`python -m radia.panels.calc_ih case.json`. The regular workflow averages
the coil excitation and iterates meridian ESIM and heat. Use the explicit
`--route 3d` for a non-axisymmetric workpiece. The 3D panel assembly
options below describe that explicit route and its validation cases.

## Retained spatial example and interpretation

`docs/esim_spatial/esim_spatial_demo.ipynb` retains the 2026-09-15
weak-coupled 100 A coil/workpiece calculation at 10, 50 and 100 kHz.
Saved scenes distinguish tangential field, Re(Z_s), the local diagnostic
0.5*Re(Z_s)*|H_t|^2, and the power-normalized `qsurf_sol` transfer artifact.
Integral conservation does not independently validate the spatial loss pattern.
This notebook does not certify thermal or volume-FEM accuracy, and recovery
of its saved outputs is not a new calculation or rendered visual acceptance.
Its boundary-only mesh check uses 10% for unused air/coil regions, while
workpiece volume and SIBC area each satisfy 1%; this is not a relaxed FEM
acceptance gate. Numerical inputs and evidence live in
`validation_test/esim_spatial/`.

The 1-D nonlinear cell-problem solver returns Z_s(|H_t|) for a
ferromagnetic conductor with a BH curve.  ESIM **only** beats linear
SIBC in one regime: a ferromagnetic workpiece (typically steel /
electrical steel) driven hard enough that the surface H_t traverses
the BH knee.

## Current command-line support boundary

The genus-0 weak-coupling path supports --esim-per-panel on surface P1,
with intree-dense or HACApK. PanelSurfaceImpedance identifies one Zs per BND
triangle: source-side weighted stiffness K_gamma, local heat and complete
reaction use the same local coefficient. Weak genus-1 and both strong coil routes
support per-panel ESIM on flat undeformed P1 dense genus-0/1 bodies, using the
full loop/coupled surface field at the actual current. These extensions use
damped Picard (--esim-anderson-m 0). Inner coupling tolerance <= esim_tol/10;
a final EM re-solve and direct ALL-panel cells certify one state with the body,
coil, loop and reaction/heat gates. Separate outer/inner histories and cell-call
counts are reported. Port R/L are secant quantities at the accepted current:
re-solve the material when current changes. P2 BEM, panel HACA strong bodies and
multiple handles remain unsupported; no fallback is selected.
The heat handoff is a positive conservative lumped P1 projection. The saved Ht
is sqrt(lumped mean |Ht|^2), not an exact panel field. Untagged nodal impedance
arrays remain rejected. Outer and cell convergence are required. The existing
linear acceptance does not certify nonlinear B-H accuracy, hysteresis or harmonics.
Historical per-DOF discussions below do not define the current panel ordering.
Per-panel ESIM defaults to `--esim-panel-evaluator table` for weak genus-0/1
and strong BEM/PEEC. The adaptive log-H table reduces outer cell evaluations;
all-panel direct final certification is unchanged. Select
`--esim-panel-evaluator direct` for the reference evaluator. Budget, refinement
or field-range table failures raise with this guidance; no silent fallback.
The selected mode is recorded in `esim_panel_evaluation.mode`.


## Decision table

| Workpiece                                      | Drive level         | Use |
|------------------------------------------------|---------------------|-----|
| Cu / Al / brass (mu_r ~ 1)                     | any                 | --impedance-model sibc (linear Dowell) |
| Steel, |H_t| stays well below knee (~ 100 A/m) | low                 | --impedance-model sibc --mu-r 100 (constant mu_r) |
| Steel, |H_t| straddles knee (~ 1 kA/m)         | mid                 | **--impedance-model esim --bh-file <bh.txt>** |
| Steel, deep saturation                         | high                | not supported by the production BEM CLI; requires a validated local coupling |
| Lossy ferrite (Mn-Zn, Ni-Zn)                   | any                 | currently Python-API only (complex_mu kwarg); CLI does not yet expose |

## Cost vs benefit

| Path        | Linear SIBC | ESIM scalar | ESIM per-element |
|-------------|-------------|-------------|------------------|
| Outer solve | once        | 5-15 iter   | 5-60 iter (Karl) |
| Cost factor | 1           | 5-15x       | 5-60x + N_DOF cell calls |
| Accuracy    | depends on mu_r choice | good if |H_t| range narrow | needed if |H_t| varies > 3x across surface |

Rule of thumb: P_wp can change by up to 50 % moving from scalar to
per-element when surface H_t spans the BH knee.

## Primary reference (method origin)

ESIM is from K. Hollaus, V. Hanser, and M. Schoebinger, "A Nonlinear
Effective Surface Impedance in a Magnetic Scalar Potential Formulation,"
IEEE Trans. Magn., 62(7), 2026, doi:10.1109/TMAG.2025.3613932 (bib key Hollaus2025;
official bibtex author field: "Hollaus, Karl and Hanser, Valentin and
Sch\\"{o}binger, Markus").  The Sugahara-lab IGTE 2026 paper re-casts this
method into a scalar BIE-SIBC; Karl Hollaus (TU Wien) is a co-author.
"""


ESIM_USAGE_BH_FILE = """
# BH-curve file format

A BH curve is REQUIRED for --impedance-model esim.  Two-column
whitespace-separated text, ascending in H, including the origin:

  # comment lines start with #
  0.0        0.0
  10.0       0.00126
  50.0       0.00628
  100.0      0.0125
  500.0      0.061
  1000.0     0.12
  5000.0     0.55
  10000.0    1.20
  50000.0    1.85
  100000.0   1.95

Column 1: H [A/m]
Column 2: B [T]

Extra columns are ignored.

Sample BH curves ship under src/radia/panels/samples/, e.g.
  em_sample_bh.txt  (typical structural steel)

The cell solver interpolates with cubic spline (>= 4 points) or
linear (< 4 points); see esim_cell_problem.py::BHCurveInterpolator.
Out-of-range H is extrapolated.

For best results, include data points at H = 0, near the knee
(typical 500-2000 A/m for steel), and well past the knee
(>= 50000 A/m).
"""


ESIM_USAGE_INDUCTANCE_CLI = """
# calc_inductance.py with ESIM (BEM-SIBC weak coupling)

The PEEC-coil + BEM-workpiece path.  Workpiece BIE solved on a scalar
potential; SIBC enters as a complex Robin coefficient.

## Minimum invocation

  python src/radia/panels/calc_inductance.py \\
      --coil-solver peec --coil-step coil.step \\
      --vol workpiece.vol --wp-label sibc \\
      --sigma 2e6 --mu-r 100 --half-thickness 0.005 \\
      --frequency 100e3 --current 1.0 \\
      --impedance-model esim --bh-file em_sample_bh.txt

## ESIM-specific flags

| Flag                | Default | Meaning |
|---------------------|---------|---------|
| --impedance-model esim | sibc | Switch from linear Dowell to ESIM cell-problem |
| --bh-file <path>    | (none)  | Required when --impedance-model esim |
| --esim-max-iter     | 15      | Outer Karl iteration cap |
| --esim-tol          | 1e-3    | Convergence on max\\|dZ_s\\|/\\|Z_s\\| |
| --esim-relax        | 0.5     | Karl damping (under-relaxation); lower if oscillation |
| --esim-per-panel    | False   | P1 element Z_s (weak genus-0: dense/HACApK; weak handle/strong: dense) |

## Workpiece flags

| Flag             | Required? | Meaning |
|------------------|-----------|---------|
| --vol            | yes       | Workpiece .vol from Cubit (`cubit_export_vol`) |
| --wp-label sibc  | yes       | Workpiece boundary label (sideset) |
| --sigma          | yes       | Workpiece conductivity [S/m] |
| --mu-r           | yes       | Workpiece relative permeability (linear regime value) |
| --half-thickness | yes       | Cylinder radius for the 1-D cell problem [m] |

## PEEC coil flags

| Flag           | Default | Meaning |
|----------------|---------|---------|
| --coil-step    | (none)  | Coil STEP file (CAD) |
| --coil-solver peec | -- | Use PEEC perimeter filaments |
| --coil-sigma   | 5.8e7   | Coil conductivity [S/m] (Cu) |
| --peec-n-peri  | 16      | Perimeter filament count per cross-section |

## BEM workpiece backend

| Flag                | Default | Meaning |
|---------------------|---------|---------|
| --wp-bem-backend intree-dense | hacapk | Dense LU (required for --esim-per-panel) |
| --wp-bem-backend hacapk       | -- | ACA + GMRES (large meshes; scalar Z_s only) |
| --h1-order 1 or 2   | 1       | Basis order (P2 = curved Tri6 if .vol has curve_order 2) |
"""


ESIM_USAGE_FEM_KELVIN_CLI = """
# calc_fem_kelvin.py with ESIM (HCurl FEM workpiece + Kelvin)

Coil as PEEC filament line-integral RHS; workpiece as volumetric
HCurl A with Robin SIBC + Kelvin transformation for open boundary.

## Minimum invocation

  python src/radia/panels/calc_fem_kelvin.py \\
      --vol workpiece.vol --fes-order 1 \\
      --material custom --sigma 2e6 --mu-r 100 \\
      --half-thickness 0.005 \\
      --frequency 100e3 --current 1.0 \\
      --formulation total \\
      --impedance esim --bh-file em_sample_bh.txt \\
      --max-iter 15 \\
      --solver sparsecholesky \\
      --peec-step coil.step --peec-sigma 5.8e7 \\
      --peec-n-peri 16 --peec-nwinc 3 --peec-nhinc 3 \\
      --require-kelvin

## ESIM-specific flags (note inconsistent names vs calc_inductance.py)

| Flag (calc_fem_kelvin.py)    | calc_inductance.py equivalent | Default |
|------------------------------|-------------------------------|---------|
| --impedance esim             | --impedance-model esim        | sibc    |
| --bh-file                    | (same)                        | none    |
| --max-iter                   | --esim-max-iter               | 15      |
| (no --esim-tol equivalent)   | --esim-tol                    | hard-coded 1e-3 |
| (no per-DOF equivalent)      | --esim-per-panel              | off     |
| (no Anderson equivalent)     | --esim-anderson-m <depth>     | 0 (off) |

The flag-name inconsistency is a known wart -- both CLIs accept
their respective spellings unchanged.  `--esim-per-panel` and
`--esim-anderson-m` are calc_inductance.py-only because they were
added during the BEM+SIBC convergence work (v4.66.0+) and have no
calc_fem_kelvin.py analogue.

## Solver choice

Surface impedance rules out HDDM. For nonperiodic HCurl, use BDDC+AMS at p=2/3 and AMS at p=1 (`nograds=True`). See matrix_solvers_preconditioners('hddm').

| --solver       | When |
|----------------|------|
| auto           | Nonperiodic HCurl as above, sparsecholesky for periodic Kelvin |
| sparsecholesky | Explicit direct FE reference; no fallback |
| ams            | Nonperiodic HCurl p=1 with `nograds=True`, validate complex true residual |
| bddc_ams       | Nonperiodic HCurl p=2/3 with AMS coarse solve and COCR |
"""


ESIM_USAGE_FEM_COILMESH_CLI = """
# calc_fem_coilmesh.py with ESIM (full FEM A-V volumetric coil)

The highest-fidelity path: coil as volumetric mesh with H1 source
potential and HCurl A; workpiece SIBC as Robin BC.

## Minimum invocation

  python src/radia/panels/calc_fem_coilmesh.py \\
      --vol workpiece.vol \\
      --frequency 100e3 --current 1.0 \\
      --coil-sigma 5.8e7 --sigma 2e6 --mu-r 100 \\
      --half-thickness 0.005 \\
      --fes-order 1 \\
      --solver sparsecholesky \\
      --sibc-bnd sibc --source-bnd source --sink-bnd sink \\
      --coil-mat coil \\
      --impedance-model esim --bh-file em_sample_bh.txt \\
      --esim-max-iter 15 --esim-tol 1e-3 \\
      --require-kelvin

## ESIM-specific flags

Same as calc_inductance.py (`--impedance-model esim`,
`--esim-max-iter`, `--esim-tol`, `--esim-relax`).  Per-element is
supported (--esim-per-panel) and operates on per-BND-DOF Z_s.

## Required workpiece + coil labels in the .vol

| Boundary  | Purpose |
|-----------|---------|
| sibc      | Workpiece surface (Robin BC) |
| source    | Coil source-cap face (Dirichlet phi=1) |
| sink      | Coil sink-cap face (Dirichlet phi=0) |
| kelvin_*  | Kelvin transformation pair (auto-detected) |

| Material  | Purpose |
|-----------|---------|
| coil      | Coil volume (sigma_coil applied here) |
| kelvin    | Kelvin sphere interior |
| air       | Air outside Kelvin |
"""


ESIM_USAGE_PER_ELEMENT = """
# Per-triangle Z_s vs scalar Z_s

## What's the difference

| Aspect              | Scalar Karl (default) | Per-element Karl (--esim-per-panel) |
|---------------------|-----------------------|--------------------------------------|
| Z_s representation  | single complex value  | ndarray[n_BND_triangles] complex |
| H_t source          | mesh-RMS of |H_t|     | per-triangle RMS |grad_S(phi)| |
| Cell solver calls per iter | 1               | N_BND_triangles |
| Captures saturation pattern? | NO          | YES |
| Convergence at default --esim-relax 0.5 | reliable | may fail in deep saturation |

## Historical legacy-vertex examples

The following numerical examples refer to historical unmarked vertex-layout
artifacts, not the current weighted triangle implementation. They do not certify
current panel Zs or magnetic-material accuracy.

## When per-element matters

Per-element pays off when |H_t| varies significantly across the
workpiece surface (typical IH: edge of workpiece sees 5-10x stronger
H_t than the far face).  Order-of-magnitude estimate:

- |H_t|_max / |H_t|_min < 2: scalar is fine; per-element is overkill
- 2 <= ratio < 5: per-element improves P_wp by 5-20 %
- ratio >= 5 AND ratio spans BH knee: scalar can mis-estimate P_wp by 30-50 %

Headline benchmark (steel cylinder, 50 kHz, I = 100 A; dense 108-case
sweep with triangle-P1-gradient extractor + Anderson m=5):
- |H_t| range: ~250 - ~2900 A/m (10x+ ratio, straddles BH knee at ~1 kA/m)
- Scalar P_wp     = 30.51 W (converged in 6 iter)
- Per-element P_wp = 18.75 W (converged in 7 iter)
- per/scalar = 0.615 ==> per-element predicts 38.5 % LESS than scalar
- Equivalently: scalar OVER-estimates by a factor 1.63

The source of truth is the dense 108-case sweep artifacts in
validation_test/ih_esim_benchmark/sweep_data_dense/.

## When per-element doesn't converge

Per-element Karl with default --esim-relax 0.5 can fail to converge
to dZ < 1e-3 in 15 iter when surface DOFs straddle the BH knee.
Workarounds (in order of escalating cost):

1. Lower --esim-relax (try 0.3 or 0.2) + raise --esim-max-iter (30-60)
2. Even at lower relax, may oscillate around 0.07-0.2 dZ_max.  An apparently stable P_wp does not establish fixed-point convergence;
   current solvers reject a nonconverged result.
3. **Anderson-type-II acceleration (v4.66.0+)**: enable with
   ``--esim-anderson-m <depth>`` where depth is the history length
   (typical 3-5).  Safeguarded against step-clip violations via
   ``esim_anderson.py::AndersonAccelerator`` (records ``n_clips``
   and ``n_restarts`` to the JSON output).  Hits dZ < 1e-3 on
   problems that Picard couldn't close even at relax=0.2.

### Current element |H_t| extraction

`PanelTangentialFieldRootMeanSquare` integrates |grad_S(phi)|² on each BND triangle.
`esim_impedance_layout="BND-element-order"` identifies the current arrays;
never map these arrays onto vertices. Historical unmarked files are legacy
vertex data. Use current solver qsurf/Ht SOL artifacts for nodal visualization.
History uses H_t_per_panel_mean / H_t_per_panel_max.

Both dense and HACApK support weighted P1 weak genus-0 panel impedance.
`--panel-zs-file` supplies fixed mesh-bound element impedances without a Karl
iteration, including one supported flux-linked handle on the flat P1 dense
loop-work route. Nonlinear per-panel ESIM uses its separate simultaneous
material/EM certification contract. The student Geometry Update mask accepts `panel_zs_file`; changing
its content requires assembly again. `independent_fem_validation.status` is
`not-performed` until a separate compatible reference has actually been run.

"""


ESIM_USAGE_CONVERGENCE = """
# Karl iteration convergence tuning

The outer Karl loop iterates on Z_s (scalar or per-DOF vector):

  Z_s^(k+1) = alpha * E(H_t(Z_s^(k))) + (1 - alpha) * Z_s^(k)

where alpha = --esim-relax and E is the cell-solver.  Picard
fixed-point with damping; converges when alpha * L < 1 where L is
the local Lipschitz of (E . H_t).

## Default

alpha = 0.5, max_iter = 15, tol = 1e-3.  Works for most engineering
IH cases.

## Symptom-driven tuning

| Symptom                                | Action |
|----------------------------------------|--------|
| dZ decreases monotonically in 5-8 iter | leave default |
| dZ oscillates after iter 1-2           | --esim-relax 0.3 |
| dZ slowly decreasing, > 15 iter needed | --esim-max-iter 30 |
| Deep saturation, dZ stalls > 0.1       | --esim-relax 0.2 + --esim-max-iter 60 |
| Even at low relax, oscillates          | --esim-anderson-m 3-5 (safeguarded Anderson-II, v4.66.0+) |

## Reading the esim_history in JSON output

  "esim_history": [
    {"iteration": 0, "Z_s_abs": 0.0358, "H_t_rms": 247.3, "dZ": 1.0},
    {"iteration": 1, "Z_s_abs": 0.0352, "H_t_rms": 261.0, "dZ": 0.017},
    {"iteration": 2, "Z_s_abs": 0.0349, "H_t_rms": 268.4, "dZ": 0.008},
    ...
  ]

- dZ ratio between successive iter = empirical contraction factor;
  ~0.4 at alpha=0.5 (close to 0.5 = alpha) means L ~ 0.8 (good).
- If dZ stops decreasing or oscillates, L > 1/alpha (need lower alpha).

For per-element, the history has dZ_max instead of dZ:

  "esim_history": [
    {"iteration": 0, "Z_s_abs_mean": 0.027, "Z_s_abs_max": 0.031,
     "H_t_per_dof_mean": 514, "H_t_per_dof_max": 875, "dZ_max": 0.11},
    ...
  ]

dZ_max is max_i |Z_s_new[i] - Z_s_old[i]| / |Z_s_old[i]|.  If
dZ_max stops decreasing while Z_s_abs_mean stabilises, the global
average is converging but individual hotspot DOFs still oscillate.
For P_wp purposes this is usually OK (P_wp tracks the mean), but
local saturation pattern is unreliable.

## Operating-regime convergence note (dense (I, f) sweep, IGTE 2026 ESIM digest)

Empirical convergence behaviour on the IGTE workpiece (Ø50 mm x
H25 mm steel, BH src/radia/panels/samples/em_sample_bh.txt) with
default Karl settings (--esim-max-iter 30 --esim-relax 0.5
--esim-anderson-m 5), 108-case sweep (9 I_port x 6 f, scalar +
per-element each):

For paper/digest prose, do NOT list the per-case iteration counts.
State the convergence compactly: most per-element nonlinear solves
converge within roughly 20 iterations; the highest-current,
high-frequency corner may hit the iteration cap and should not be used
for quantitative claims.

  Region                              | Behaviour
  ------------------------------------|----------------------------
  Most converged operating points      | roughly 20 iterations or less
  I = 500 A, f = 10 kHz                | converged max-gap case
  I = 500 A, higher-frequency band     | may hit the iteration cap

Interpretation: the I = 500 A high-frequency band is the operating
region where per-element Karl + Anderson-II is most likely to hit the
iteration cap.  Raising --esim-max-iter beyond 30 did not help in this
band in the dense sweep (the per-DOF Z_s oscillates around a
non-fixed-point limit cycle, not slowly drifting).  The underlying
cause is suspected to be the locally non-Lipschitz piecewise BH at deep
saturation crossings; needs further study.

For converged cases the per-element vs scalar gap reaches:
  - max -49.8 % at (500 A, 10 kHz)    (converged, this is the
                                       digest panel-(b) case)
  - max -47.4 % at (200 A, 100 kHz)   (converged, second-worst)
  - max +28   % at (1 A, 500 kHz)     (sign flips below BH knee)

Reproducing the full sweep: validation_test/ih_esim_benchmark/sweep_f_I.py
(restart-safe after 1795e078 -- transient NAS-import flickers
auto-recover; see induction_heating_esim "troubleshooting" topic).

Source-of-truth data: validation_test/ih_esim_benchmark/sweep_data_dense/*.json
(108 per-case JSONs + sweep_results.json, committed `847259d2`).
"""


ESIM_USAGE_JSON_OUTPUT = """
# ESIM output JSON schema

calc_inductance.py / calc_fem_kelvin.py / calc_fem_coilmesh.py all
emit JSON to stdout.  ESIM-specific fields:

## Common fields

  "impedance_model": "esim",
  "esim_iterations": int,        # iter count to convergence (or max_iter)
  "esim_converged": bool,        # True iff dZ < tol reached
  "esim_history": [...],         # per-iter snapshots (see below)
  "Z_s_wp_real": float,          # final Re(Z_s), scalar or mean (per-element)
  "Z_s_wp_imag": float,          # final Im(Z_s)

## Scalar Karl history entry

  {
    "iteration": 0,
    "Z_s_abs": float,            # |Z_s| at this iter
    "H_t_rms": float,            # mesh-RMS H_t [A/m]
    "dZ": float,                 # relative change vs prev iter
    "t_solve": float             # wall time for the inner BIE/FEM solve [s]
  }

## Per-element Karl history entry (--esim-per-panel)

  {
    "iteration": 0,
    "Z_s_abs_mean": float,       # mean |Z_s[i]| across all DOFs
    "Z_s_abs_max": float,        # max
    "Z_s_abs_min": float,        # min
    "H_t_per_panel_mean": float, # mean triangle RMS |H_t|
    "H_t_per_panel_max": float,  # max triangle RMS |H_t|
    "dZ_max": float,             # max relative change across DOFs
    "t_solve": float
  }

## Per-element ndarray output

When --esim-per-panel is used, the final Z_s array is exposed:

  "esim_per_panel": true,
  "esim_impedance_layout": "BND-element-order",
  "esim_per_panel_centroids": [[x, y, z], ...],
  "esim_per_panel_Z_s_real": [float, ...],  # length = number of BND triangles
  "esim_per_panel_Z_s_imag": [float, ...],

Use this for spatial-pattern visualisation (e.g. plot Z_s magnitude
on the workpiece surface to see the saturation map).
"""


ESIM_USAGE_TROUBLESHOOTING = """
# Common ESIM errors and fixes

| Error                                              | Cause                         | Fix |
|----------------------------------------------------|-------------------------------|-----|
| `--impedance-model esim requires --bh-file`        | ESIM requested without BH     | Pass --bh-file <path> |
| `BH curve empty / not monotone in H`               | Malformed BH file             | Verify two-column ASCII, ascending H, includes (0, 0) |
| `ESIM:NOT-CONVERGED after N iter`                  | Karl hit max_iter             | Raise --esim-max-iter; lower --esim-relax |
| Unsupported element ESIM topology/order | Supported flat P1 body required | Use a supported case |
| `cell solver SCIPY_AVAILABLE False`                | scipy missing                 | pip install scipy |
| Karl converges but P_wp wildly off ref             | wrong --half-thickness        | Use min(R_wp, H_wp/2) for solid bulk |
| `BIE iv overflow` / NaN seed                       | very high xi (R/delta > 100)  | Cell solver uses thin-skin fallback automatically (v4.46.1+); upgrade radia |
| Per-element runs but stagnates around dZ_max=0.3   | BH-knee-straddling DOFs       | Try --esim-relax 0.2; if still stuck, P_wp is usually stable to ~1% anyway |
| Per-element stalls at iter=30 in I=500 A f>=20 kHz band | high-current high-freq limit cycle | See `convergence` topic, "Operating-regime stall map" -- not fixable by raising max_iter |
| `{"error": "No module named 'radia.<X>'"}` in JSON, returncode 0 | transient NAS-share import flicker under heavy validation host OCR load | radia >= 4.92.0: ComputeMain now exits non-zero on any error (commit `5b88b67f`).  Sweep wrappers see returncode != 0 and can retry.  validation_test/ih_esim_benchmark/sweep_f_I.py has auto-recover for cached error JSONs (commit `1795e078`). |

## Sanity checks

Before suspecting ESIM:
1. Run with `--impedance-model sibc` (linear) first.  Same workflow,
   no BH file.  If linear works and ESIM doesn't, the BH file or
   --half-thickness is wrong.
2. Check the linear SIBC run's `skin_depth_wp_mm` (from --mu-r; ESIM
   results omit it).  Should be << workpiece thickness for SIBC to apply.
3. Check `H_t_rms_A_per_m`.  If much smaller than the BH knee
   (e.g. 100 A/m for steel), linear SIBC is enough -- ESIM is
   over-engineered.
4. Inspect `esim_history` dZ trajectory.  Monotone decrease = good.
   Oscillation = lower --esim-relax.
"""


ESIM_USAGE_SCALAR_VS_VECTOR_BEM = """
# Why scalar BIE-SIBC + ESIM is the right combination

Production guidance: for an MQS induction-heating workpiece with
Leontovich surface impedance, the minimal *and* most accurate
variational triple is

  scalar magnetic potential phi  (1 DOF / surface node)
+ Lagrange P2 basis on Tri6      (O(h^3) approximation)
+ isoparametric curved Tri6      (O(h^3) geometric error)

and the three orders match.  This is what `calc_inductance.py
--wp-bem-backend intree-dense --h1-order 2` configures by default
when the .vol has curve_order >= 2.

## Decision: which workpiece formulation?

| Path | When to use | When NOT to use |
|------|-------------|-----------------|
| scalar BIE (path A) | **closed workpiece + closed air** + MQS + SIBC valid | open strips, transformer windings (Omega_air not simply connected) |
| vector BEM-A (path B) | when coil topology requires n_peri-free Biot-Savart | NEVER for the workpiece itself if scalar BIE applies |
| FEM HCurl + Kelvin (path C) | magnetic core or thin gap inside air (BEM cannot resolve) | pure IH (coil + workpiece + vacuum) -- wasteful 100x DOF |
| FEM A-V coilmesh (path D) | when P_coil needs to be resolved volumetrically | publication headline -- use as cross-check only |

## Why scalar BIE is uniquely well-matched to Tri6 P2

The 6 Tri6 nodes carry **geometry AND basis** with the same Lagrange-P2
shape functions:

- isoparametric mapping x(u,v) = sum phi_i^P2 * x_i
- scalar field            phi(u,v) = sum phi_i^P2 * phi_i

No Piola transformation needed (unlike RWG / RT_0 in vector BEM-A,
where contravariant Piola couples det J non-trivially to the
basis).  No `n × A` evaluation needed (unlike HCurl FEM Robin BC).

End-to-end error rate `||phi - phi_h||_2 + ||x - x_h||_inf = O(h^3)`
on smooth Gamma + smooth Z_s.  The rates **match**, so refining h
gives full O(h^3) gain.  Other discretisations:

| Choice | basis-order | geom-order | match? |
|--------|-------------|------------|--------|
| scalar BIE Tri6 P2     | O(h^3) | O(h^3) | YES |
| scalar BIE Tri3 P1     | O(h^2) | O(h^2) | yes (lower) |
| scalar BIE Tri6 P1     | O(h^2) | O(h^3) | mismatch -- wasted curving |
| vector BEM-A RT_0 Tri6 | O(h)   | O(h^3) | mismatch -- DOF count grows but order stuck at 1 |
| FEM HCurl, Curve(2)    | O(h^3) | O(h^3) | yes but **100x more DOFs** + Kelvin truncation |

## Per-element Z_s is natural under scalar BIE

The BIE system matrix is `0.5 M - DL + gamma * SL * M^{-1} * K`
where `gamma = j*omega/Z_s`.  Switching from scalar to per-DOF Z_s
amounts to **row-scaling**: `A[i,:] = 0.5 M[i,:] - DL[i,:] +
gamma[i] * (SL M^{-1} K)[i,:]`.  3-line code change in the
assembler, diagonal-only re-application per Karl iteration.

In contrast, in FEM HCurl + Robin (path C) the Robin coefficient
`gamma * u.Trace() * v.Trace()` lives on a 2-D BND surface FES and
must be re-assembled as a full bilinear-form term per Karl
iteration -- 100x more expensive at the same accuracy.

## Historical per-iteration Karl cost comparison

Historical gapped-torus + steel-cylinder benchmark (50 kHz, 1 A).
The timings below are historical and are not measurements of the current
SparseCholesky/AMS backends:

| Path | Outer DOFs | Per-iter cost | Karl scaling |
|------|-----------|---------------|--------------|
| A (scalar BIE, dense LU)     | 166-580      | 0.2 s | diagonal re-scaling only |
| A (scalar BIE, HACApK)       | 5000+        | 3-5 s | diagonal re-scaling only (scalar only -- HACApK per-DOF roadmap) |
| C (FEM-Kelvin, historical)   | 76000        | 12 s  | full re-assembly of Robin term |
| D (FEM-coilmesh, historical) | 87500        | 25 s  | full re-assembly of Robin + coil-sigma term |

The scalar BIE path is the recommended PUBLICATION path; FEM paths
serve as cross-checks ([three-path consistency at <2 %](repo:/docs/esim/CROSS_VALIDATION.md)).

## Reviewer-question pre-cooked answers

Q: "Why not vector EFIE/MFIE for completeness?"
A: MQS air is curl-free; vector BEM solves 6x the DOFs of the
   underlying scalar physics.  Used only as coil-source variant
   when topology demands.

Q: "Why scalar BIE in 2026 -- isn't this classical?"
A: The contribution is not the BIE.  It is the demonstration that
   scalar BIE + curved Tri6 + per-element ESIM is the **uniquely
   well-matched** discretisation for nonlinear SIBC IH, with
   measurable downstream cost (50-100x cheaper per Karl iter than
   FEM paths at the same convergence).

Q: "Does this generalize beyond IH?"
A: To any MQS thin-skin eddy-current problem on closed
   workpieces -- transformer cores in 3D, electric-motor rotors,
   magnetic shielding.  The scalar BIE applies whenever
   Omega_air is simply connected.

## Full discussion

See [`docs/esim/SCALAR_BIE_VS_VECTOR_BEM.md`](repo:/docs/esim/SCALAR_BIE_VS_VECTOR_BEM.md)
for the full path-A vs path-B/C/D analysis, error-rate proofs, and
the historical Sauter-Schwab / Calderon-calculus reference list.
"""


ESIM_USAGE_HEADLINE_NUMBERS = """
# Headline numerical results -- for paper-style citation

The IGTE 2026 paper's primary numerical claim (dense 108-case sweep,
2026-05-30 validation runtime benchmark):

## Per-element vs scalar Z_s (steel cylinder, BH knee)

Inputs:
  - Workpiece: cylindrical steel, diameter = 50 mm, height = 25 mm,
                sigma = 2e6 S/m,
                mu_r(linear) = 100, BH curve
                validation_test/esim_spatial/inputs/em_sample_bh.txt (CEFC 2020),
                ESIM cell half_thickness = 5 mm
  - Coil: PEEC filament (16 perimeter), validation_test/esim_spatial/
          inputs/ih_fem_kelvin_demo_coil.step
  - Frequency: 50 kHz
  - I_port: 100 A (chosen to push surface H_t past the BH knee)
  - Mesh: validation_test/esim_spatial/inputs/ih_bem_sample_p1.vol
          (2150 BND tris, 1077 vertices)
  - Karl: --esim-max-iter 30 --esim-anderson-m 5 --esim-relax 0.5

Results (dense sweep; IGTE Fig. 1 source data):
  Quantity                  | Scalar Karl     | Per-element Karl       | Delta
  --------------------------|-----------------|------------------------|----------------
  Convergence (Anderson m=5)| yes @ iter 6    | yes @ iter 7           | both OK
  P_wp [W]                  | 30.51           | 18.75                  | per/scalar=0.615
                            |                 |                        | (= -38.5 %)
  L_total [nH]              | 90.70           | 92.88                  | +2.4 %
  delta_L [nH]              | -9.97           | -7.79                  | -22 % (less neg.)
  H_t_rms [A/m]             | 680 (scalar)    | 518 mean (per-DOF int) | --
  mean|Z_s|                 | 2.25e-2         | 2.97e-2                | per-elem > scalar

Engineering interpretation: at this drive level, hot-spot DOFs sit
past the BH knee, where the curve gives LOWER local Z_s (mu_r drops
sharply on the falling side).  Per-element resolves this; scalar
averages it away and over-estimates dissipation.  The current source of
truth is the dense sweep with the triangle-wise P1 gradient extractor.

Reproduction (from any machine with radia >= 4.67.0 installed):

  python src/radia/panels/calc_inductance.py \\
    --coil-step validation_test/esim_spatial/inputs/ih_fem_kelvin_demo_coil.step \\
    --coil-solver peec \\
    --vol validation_test/esim_spatial/inputs/ih_bem_sample_p1.vol --wp-label sibc \\
    --sigma 2e6 --mu-r 100 --half-thickness 0.005 \\
    --frequency 50000 --current 100.0 --coil-sigma 5.8e7 \\
    --impedance-model esim --bh-file validation_test/esim_spatial/inputs/em_sample_bh.txt \\
    --esim-max-iter 30 --esim-tol 1e-3 --esim-relax 0.5 --esim-anderson-m 5 \\
    [--esim-per-panel] \\
    --h1-order 1 --wp-bem-backend intree-dense \\
    --output {scalar,per_panel}.json

For the full 108-case (I, f) sweep map (Fig. 1a of the IGTE 2026
digest) use validation_test/ih_esim_benchmark/sweep_f_I.py.  Grid:
I_port in {1, 2, 5, 10, 20, 50, 100, 200, 500} A x
f in {10, 20, 50, 100, 200, 500} kHz x {scalar, per_panel}
= 9 x 6 x 2 = 108 cases.

Frozen artifacts: validation_test/ih_esim_benchmark/sweep_data_dense/*.json
(108 per-case JSONs + sweep_results.json + side-wall |Z_s| at the
max-gap I=500 A / f=10 kHz case, committed `847259d2` on 2026-05-30).

## Dense-sweep max-gap point (IGTE 2026 digest panel (b))

Maximum per-element-vs-uniform P_wp gap over the dense grid:

  Case            Scalar P_wp    Per-element P_wp   Gap       Notes
  --------------  -------------  -----------------  --------  -----------------
  500 A, 10 kHz   162.85 W       81.83 W            -49.75 %  converged
                                                              (per-DOF; digest panel (b))
  200 A, 100 kHz  310.48 W       163.36 W           -47.39 %  converged

The 500 A / 10 kHz case has both the maximum P_wp gap AND the
maximum |Z_s| spatial spread (4.5--16.5 mOhm = 4.36x ratio) among
all CONVERGED cases.  Non-converged 500 A high-freq cases formally
show larger spreads (up to 9.3x at 500 A / 200 kHz) but the per-
element Karl limit cycle makes those Z_s values unreliable.

Source: validation_test/ih_esim_benchmark/sweep_data_dense/
        I500_f10k_per_panel.json (per-DOF Z_s) +
        validation_test/ih_esim_benchmark/sweep_data_dense/
        I500_f10k_Zs_side_field.json (side-wall (theta, z, |Z_s|, R)).

## Three-path consistency (linear-mu screening)

Same geometry but I_port = 1 A (linear-mu regime):

  f [kHz]  PEEC-BEM  FEM-Kelvin  FEM-coilmesh  |Z_s| agreement
  ----     --------  ----------  ------------  ---------------
  10       1.103e-2  1.101e-2    1.097e-2      < 1 %
  50       2.572e-2  2.543e-2    2.321e-2      < 2 % (paths AB), -10 % (D)
  100      3.770e-2  3.722e-2    3.200e-2      < 2 % (paths AB), -18 % (D)
  500      1.314e-1  1.293e-1    8.55e-2       < 2 % (paths AB), -53 % (D)

FEM-coilmesh degradation is coil-mesh under-resolution
(delta_coil / h_coil), not a Karl-loop bug.  PEEC-BEM <-> FEM-Kelvin
remains <2 % across the full 10-500 kHz sweep.

## Bessel reference (cell-problem validation, linear-mu)

  xi = R/delta   Frequency   Re(Z_s)_anal   Re(Z_s)_num   rel.err
  4              1 kHz       7.50e-3        7.50e-3       < 1e-5
  14             10 kHz      2.49e-2        2.49e-2       < 1e-4
  45             100 kHz     7.95e-2        7.95e-2       4e-4
  140            1 MHz       2.50e-1        2.50e-1       1.3e-3

Solver: ESIMFiniteSlabSolver(geometry='cylinder', mu_r=100, n_nodes=2000).
Bessel reference: scipy.special.iv (modified Bessel I_0, I_1).
Reproducer: validation_test/ih_esim_benchmark/analytical_bessel_baseline.py.

Cite these tables verbatim in any paper / talk; dense-sweep headline
values are locked-in for radia >= 4.67.0.
"""


ESIM_USAGE_EM_TABLE_COUPLING = """
sigma(T) / mu(T) thermal-EM coupling via a precomputed Z_s(|H_t|, T)
table -- the engineering alternative to per-timestep Karl-FEM when the
EM problem is quasi-static on the heat timescale (EM 1/omega ~ 100 us
at 10 kHz vs heat tau ~ s -> ratio ~1e4). Two headless CLI scripts build and
consume the table as an explicit initialization artifact. It is not a hidden
global variable or a per-step Simulink input.

## Step 1: build the table -- calc_em_table.py

Solves the 1-D ESIM cell problem at each node of a log-spaced |H_t|
grid x T grid, writes a .npz:

    python calc_em_table.py \\
        --material steel --frequency 50e3 \\
        --H-grid-min 1e2 --H-grid-max 1e5 --n-H 20 \\
        --T-grid-min 20  --T-grid-max 800 --n-T 20 \\
        --sigma-T-curve sigma_T_steel.csv \\
        --curie-temp 770 --curie-exp 0.5 \\
        --em-table-output em_table_steel_50kHz.npz

T-dependence flags (both OPT-IN; honest-uncertainty stance):
  --sigma-T-curve CSV   2-col (T_celsius, sigma_S_per_m).  Clamped
                        outside its T range (NO extrapolation).  Omit
                        -> material preset constant sigma at all T.
  --curie-temp Tc       Curie mu(T) collapse: scales the BH curve's
                        MAGNETIC part by f(T) = (1 - T/Tc)^beta,
                        clamped [0,1], so mu_r -> 1 at/above Tc.
                        Default 0 = BH T-invariant.
  --curie-exp beta      collapse exponent (default 0.5).
  --f-T-curve FILE      tabulated [T_celsius, f] pairs (headerless CSV or
                        JSON) scaling the MAGNETIC part of B-H; linear
                        interpolation, grid outside its range is an
                        error.  Exclusive with --curie-temp.  f = 1 must
                        sit at the B-H measurement temperature.
  --T-grid T1 T2 ... /  explicit, strictly increasing T grid (>= 2 nodes)
  --T-grid-file FILE    replacing --T-grid-min/max/--n-T; put material
                        curve breakpoints on it.
  --cell-radius-m R     solid cylinder in an axial field (linear: Bessel;
                        nonlinear: radial B-H cell).  Default is planar.

Every cell solve must converge; a nonconverged cell raises.

These are USER-CHOSEN functional forms (CSV curve, (Tc, beta)) --
T-dependent data is inherently uncertain, so it is supplied + clamped +
recorded in the table meta, never hardcoded false certainty (CLAUDE.md
"T-dependence: functionalize ...").  T-dependent BH SHAPE beyond the
Curie mu-collapse (or the --f-T-curve factor) is a known gap.

.npz schema: H_grid, T_grid, Zs_re, Zs_im, q_surf (= 0.5 Re(Z_s) |H_t|^2),
meta (material, frequency, sigma_T_curve, curie_temp, curie_exp, ...).

## Step 2: runtime heat solve -- calc_heat_with_em_table.py

Backward-Euler heat; per timestep scales |H_t_ref(r)| by I(t)/I_ref
and bilinearly interpolates q_surf from the table at every surface DOF.
Dominant simplification: the SPATIAL shape of |H_t(r)| is frozen at the
reference solve; only the amplitude follows I(t).

The runtime loads `--wp-vol` without calling `mesh.Curve()`.  Its H1
`--fes-order` changes the temperature approximation only; it must never be used
to re-curve an imported `.vol`.  Curved geometry must be baked into the `.vol`
by the originating mesher and is then preserved exactly.

Reference field --ht-source:
  kelvin (recommended)  --ht-sol <stem>_Jsurf.sol + --em-vol
                        <stem>_fem.vol from a calc_fem_kelvin run.
                        |J_s| = |H_t| on the SIBC face -- captures
                        workpiece backreaction.  One upstream FEM solve.
  biot                  --coil-step <coil.step>.  Walks the coil
                        centerline (same extractor as PEEC), evaluates
                        the incident Biot-Savart field at each surface
                        DOF, projects onto the local tangent plane.  NO
                        backreaction -> ~2x low for a good flat
                        conductor (the eddy-current image that doubles
                        H_t is absent).  --biot-image-factor 2.0 opts
                        into that doubling EXPLICITLY (never silent;
                        No-Fallbacks).  Needs no EM solve.

    python calc_heat_with_em_table.py \\
        --wp-vol workpiece.vol --em-table em_table_steel_50kHz.npz \\
        --ht-source kelvin --ht-sol run_Jsurf.sol --em-vol run_fem.vol \\
        --I-ref 1000 --coil-current 1200 --dt 0.5 --t-end 60 --allow-frozen-ht

--coil-current-csv <t_s,I_A> gives a time-varying current (clamped).

## Tests
  validation_test/panels/test_em_table_curie.py       Curie mu(T) helpers
  validation_test/panels/test_heat_em_table_biot.py   biot |H_t| tangential
                                            projection + image-factor
                                            vs analytical circular loop

## Frozen-field limitation

`--allow-frozen-ht` explicitly acknowledges that this table does not re-solve
EM backreaction as temperature changes. Do not recommend it for a Curie-band
crossing or strong field redistribution. Re-solving the coupled EM problem is
required to establish accuracy there.

## Restricted use of a frozen field
  - You need the WHOLE heat-up transient (many timesteps), not one EM
    operating point.
  - sigma(T) / mu(T) move enough during heating that a single Z_s is
    wrong, but re-solving the EM per step is too expensive.
  - The |H_t| spatial shape is roughly current-independent (true in the
    weak-redistribution regime only; this assumption is not established by
    one reference solve when a Curie band sweeps across the part).
"""


TOPICS = {
    "all":                  None,
    "overview":             ESIM_USAGE_OVERVIEW,
    "em_table_coupling":    ESIM_USAGE_EM_TABLE_COUPLING,
    "bh_file":              ESIM_USAGE_BH_FILE,
    "inductance_cli":       ESIM_USAGE_INDUCTANCE_CLI,
    "fem_kelvin_cli":       ESIM_USAGE_FEM_KELVIN_CLI,
    "fem_coilmesh_cli":     ESIM_USAGE_FEM_COILMESH_CLI,
    "per_element":          ESIM_USAGE_PER_ELEMENT,
    "convergence":          ESIM_USAGE_CONVERGENCE,
    "json_output":          ESIM_USAGE_JSON_OUTPUT,
    "troubleshooting":      ESIM_USAGE_TROUBLESHOOTING,
    "scalar_vs_vector_bem": ESIM_USAGE_SCALAR_VS_VECTOR_BEM,
    "headline_numbers":     ESIM_USAGE_HEADLINE_NUMBERS,
}


def get_ih_esim_documentation(topic: str = "all") -> str:
    """Return ESIM usage knowledge for the requested topic."""
    topic = (topic or "all").strip().lower()
    if topic == "all":
        return "\n\n".join(
            f"## {key}\n{value}" if value else ""
            for key, value in TOPICS.items() if key != "all"
        )
    if topic in TOPICS:
        return TOPICS[topic]
    return (
        f"Unknown topic: {topic!r}.\n\n"
        f"Available topics: {', '.join(k for k in TOPICS if k != 'all')}.\n"
        f"Pass topic='all' for the full ESIM usage guide."
    )
