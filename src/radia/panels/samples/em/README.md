# EM sample corpus (accelerator magnet, C-type yoke)

## Coil input policy (2026-04-25, user-set)

Analytical coils and PEEC coils use DIFFERENT file formats by
design. The EM application (`calc_accel_magnet` / `calc_accel_hdiv`)
accepts **only** a Python module. The PEEC headless path (
`calc_inductance.py --coil-solver peec` for inductance-only and
weak-coupled workpiece modes) accepts **only** STEP.

| Application / calc | Coil input | Loader |
|--------------|-----------|--------|
| EM (`calc_accel_magnet` / `calc_accel_hdiv`) | `.py` module exposing `build_coil() -> CoilBuilder` | `_load_coil_script` (literal import) |
| PEEC (`calc_inductance.py --coil-solver peec`) | `.step` swept-solid coil | `coil_from_cad.FilamentsFromStandardForTheExchangeOfProductModelData` (walker + nwinc x nhinc cross-section subdivision) |

Why the split:

- CoilBuilder (analytical Biot-Savart) needs exact straight + arc
  segments.  A Python `build_coil()` literal is the highest-
  fidelity source.  STEP's walker-based decomposition is
  approximate (often collapses a racetrack to a single arc).
- PEEC needs the conductor's **cross-section** (to subdivide into
  nwinc x nhinc filaments for skin / proximity effects).  The
  swept-solid STEP carries that cross-section implicitly; a
  centerline `.py` does not.

CoilBuilder -> STEP (swept solid, for PEEC):

```python
# CoilBuilder is the single source of truth for coil geometry.
# For PEEC workflows that require a STEP swept solid, export via:
coil.write_step("coil.step")   # PEEC pipeline consumes this
```

The reverse path (STEP -> CoilBuilder) is intentionally not
supported: STEP's walker-based centerline decomposition is
approximate (often collapses racetracks to a single arc), so
CoilBuilder must remain the authoritative `.py` definition.

---



Known-good (and known-missing) variants of the C-type dipole EM
sample for `calc_accel_magnet.py`, derived from the canonical
CEFC 2020 C-type geometry.  The old examples staging copy was pruned;
rescued STEP fixtures now live under
`src/radia/panels/samples/em/c_type_dipole/`.

Each variant is a different symmetry reduction of the same physical
dipole.  The `.jou` defines the yoke geometry + air sphere; the
launcher's Auto-Kelvin checkbox (or `auto_add_kelvin_from_current_model`)
adds the Kelvin exterior sphere and the GND nodeset.

| Variant | Status | Validation JSON | Notes |
|---------|--------|--------|-------|
| `em_1-1_full.jou` | **WORKING** (2026-04-25) | [em_full_mu1000.json](../../../../../validation_test/panels/golden/em_full_mu1000.json) | True 1/1 FULL geometry: yoke at full extent in x, y, z; air sphere with z=0 mesh seam (geometry full, seam for Kelvin copy-mesh anchor only).  Auto-Kelvin auto-detects `symmetry=['z']` from the air's volume centroids straddling z=0 (centroid-based heuristic, fixes a vertex-range-based bug that spuriously detected 'x' too).  Largest of the 4 variants in DOFs (~8x the 1/8 model). |
| `em_1-2_half_z.jou` | **WORKING** | [em_sample_mu1000.json](../../../../../validation_test/panels/golden/em_sample_mu1000.json) | Z-plane webcut on air sphere (mesh seam for Kelvin copy-mesh).  Yoke has full x, full z; only coil + coil-mirror about z gives the physical field.  Verified end-to-end at NI=1 and NI=2000, mu_r=1000, PARDISO. |
| `em_1-4_quarter_xz.jou` | **WORKING** (2026-04-25) | [em_quarter_xz_mu1000.json](../../../../../validation_test/panels/golden/em_quarter_xz_mu1000.json) | True 1/4 reduction (x>=0 AND z>=0) via `add_kelvin_cubit(reduction={x: bn=0, z: ht=0})`.  Air quarter-sphere via `intersect` with an octant brick (cleaner than webcut+delete).  `sym_bn=0_x` and `sym_ht=0_z` sidesets propagated to Netgen bcnames; FEM Omega picks Dirichlet on z=0 automatically.  The coil lacks XZ symmetry. This case guards the reduction pipeline. |
| `em_1-8_eighth.jou` | **WORKING** (2026-04-25) | [em_eighth_mu1000.json](../../../../../validation_test/panels/golden/em_eighth_mu1000.json) | True 1/8 reduction (x>=0, y>=0, z>=0) via single-axis Kelvin offset (default along the first reduction axis = x).  The Kelvin sphere's three webcut planes through its centre coincide with the AIR's two non-offset sym planes (sym_<bc>_y and sym_<bc>_z combined with air); the third (perpendicular to offset_dir) becomes a new "kelvin_far" sideset that calc_accel_magnet treats as always-Dirichlet (an "infinity plane" extension of the GND vertex).  Physically-impossible all-bn=0 (B=0) is rejected with a clear ValueError.  The exporter writes no Kelvin identifications; `add_periodic_kelvin` adds them at solve time. |

## Workflow for each variant

1. Author / copy the `.jou` with the right bricks + air-sphere webcut
   pattern for the symmetry reduction.
2. In the Cubit launcher dialog, check "Add Kelvin open boundary
   (auto)" and select the matching symmetry ("Full", "Half (Z)",
   "Quarter (X,Z)", "Eighth").
3. Export via `export vol ... order 2 overwrite`.  The
   `.vol` will have `cd3names` (GND) and `pointelements` entries
   from the nodeset propagation added 2026-04-24 (commit 07b15414).
4. Run `calc_accel_magnet.py --coil-script em_sample_coil.{step|py}
   --vol <generated>.vol --formulation omega --material linear
   --mu-r 1000 --solver sparsecholesky`.
5. Compare against the committed JSON under
   `validation_test/panels/golden/`. The owning validation test checks the
   quantities and tolerances; ordinary unit tests do not regenerate evidence.

## BH curve (nonlinear material)

For nonlinear-iron analyses (`--material steel`), the application can either
use the built-in `STEEL_BH` curve in
`src/radia/em_material.py` (default) OR a user-supplied 2-column
text file with `H[A/m]<TAB>B[T]` rows.  The bundled sample
`em_sample_bh.txt` (100 points, 0..318 kA/m / 0..2.61 T, CEFC 2020
soft-magnetic-steel reference) demonstrates the format.  It is
the full-precision source from which the rounded built-in
`STEEL_BH` table was extracted, so the two are functionally
equivalent (max relative diff 2e-5).

  - Pass via CLI: `--material steel --bh-file path/to/em_sample_bh.txt`
  - Pass via the Simulink mask: select the BH material mode and the
    `em_sample_bh.txt` file (or any equivalent 2-column file)
  - File format (whitespace-separated, `numpy.loadtxt`-compatible,
    `#` lines stripped):

        # H[A/m]    B[T]
        0.0        0.0
        13.898     0.22296
        ...

The full canonical EM application trio (all shipped in this directory
or its parent `panels/samples/`):

| Artifact | File | Role |
|---|---|---|
| Coil | `em_sample_coil.py` (`build_coil() -> CoilBuilder`) | Analytical Biot-Savart source (`--coil-script`) |
| Mesh | `em_sample.jou` -> `em_sample.vol` (yoke + air + Kelvin) | FEM domain (`--vol`) |
| Material | `em_sample_bh.txt` (or built-in `STEEL_BH`) | Nonlinear iron BH curve (`--bh-file`) |

## Geometry of the symmetry samples

The four shipped geometries exercise the symmetry reductions and Auto-Kelvin
setup. Their brick yoke and racetrack coil are simplified. The coil lacks
the full model's XZ symmetry, so different symmetry boundary conditions
produce different fields.
