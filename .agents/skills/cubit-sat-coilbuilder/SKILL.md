---
name: cubit-sat-coilbuilder
description: "Audit ACIS SAT electromagnet CAD in Coreform Cubit and construct a verified CoilBuilder source from explicitly declared coil centerlines, turns, and currents. Use for SAT-to-CoilBuilder migrations; do not use it to infer windings blindly from solid bodies."
---

# Cubit SAT to CoilBuilder

## Purpose

Use this skill to migrate an electromagnet CAD assembly delivered as ACIS SAT
into a reproducible Radia `CoilBuilder` and `CoilBuilderHDivSource` model.
It turns the CAD into an auditable source definition without silently changing
the physical winding contract.

SAT represents solids.  It does **not** uniquely specify a conductor
centerline, number of turns, series connection, current direction, or intended
symmetry.  Treat a SAT coil body as evidence for geometry and a candidate for a
source region, never as sufficient information to generate a current path.

## Required Inputs

Before creating a source, collect and check all of the following:

- the original `.SAT` file, retained read-only;
- the CAD length unit and the conversion to metres;
- the Cubit version and imported model artifact;
- a mapping from CAD/Cubit coil volumes to named physical windings;
- an explicit, closed centerline for every electrical circuit;
- turns, signed current, conductor cross-section, and intended series/parallel
  connection; and
- independent acceptance probes: private reference solver reference values where available, plus
  the physical locations and components to compare.

Use [references/designspec.md](references/designspec.md) as the source-model
contract.  A missing item is a blocking error, not a reason to guess.

## Workflow

### 1. Audit the SAT before import

Run the static audit without editing the CAD:

```powershell
python .agents/skills/cubit-sat-coilbuilder/scripts/audit_sat.py `
  "private-runtime-path" `
  --output "private-runtime-path"
```

The report records the SHA-256, ACIS header, declared and parsed body counts,
and any SAT name attributes.  Its output is inventory evidence only; it is not
a material or winding classification.

For the legacy FFAG source, audit the chosen revision explicitly.  The current
latest FFAG SAT revision reports 18 SAT bodies.  This is an import starting
point, not proof that all 18 are physical iron or coils.

The FFAG geometry is published as a Cubit journal, not as SAT:
`validation_test/esrf_radia_examples_cubit/cad/ffag_mrng_dfd_poles_coils.jou`
rebuilds the MRNG DFD cell (18 named volumes: F/D poles, F/D coils, main
yokes and shunts) with blocks and groups.  The legacy SAT stays private.  Its
coil bodies are still geometry evidence only; declare the winding contract in
the DesignSpec as for any SAT import.

Then import it in a dedicated no-graphics Cubit child process and save the
volume inventory separately from the original CAD:

```powershell
python .agents/skills/cubit-sat-coilbuilder/scripts/cubit_import_inventory.py `
  "private-runtime-path" `
  --output "private-runtime-path"
```

The inventory captures Cubit version, volume ids, persisted names when Cubit
keeps them, native bounding-box arrays, centres, and surface counts.  When
Cubit loses SAT names it also records an explicitly unverified SAT import-order
candidate, plus every owning surface id and centre.  Confirm the candidate and
the two rotation-related sector-cut surfaces by Cubit geometry inspection
before using them as material, coil, or periodic-boundary mappings.  The
process neither saves nor modifies the SAT.

### 2. Import and map in Cubit

Import the SAT into the supported Cubit release.  Save the import journal and
export a `cubit_volume_inventory.json` containing, for every volume, the Cubit
volume id, SAT/CAD name, bounding box, and assigned role (`iron`, `coil`,
`void`, or `discard`).  Inspect all coil candidates visually.

Do not promote legacy private reference solver external-air volumes to an HDiv FEM air domain.
For open-region HDiv calculations, retain the iron and current geometry and use
the Kelvin exterior treatment.  Keep an air gap only where it is a physical
local gap needing mesh resolution.

### 2a. Certify the rotational contract before meshing

The legacy FFAG reports define 12 main bending magnets, hence a 30-degree
rotational cell.  The imported 2016 SAT is one complete magnet cell; its iron
bodies do not cross the two notional +/-15-degree cuts.  For that geometry,
do not add artificial Cubit periodic faces: use a full-ring coil source and
`image_cyclic=12` for the repeated solved iron response.

Only a redesigned continuous yoke that actually crosses the sector cuts uses
the NGSolve periodic-trace route.  Create two exact rotationally matched Cubit
surfaces, name them `periodic_min` and `periodic_max`, export curved-Q2
geometry, and call `identify_ffag_cyclic_sector_vertices` before `radia.Solve`.
The Q2-node rotation residual must be at most `1.0e-9` relative.  A close-looking
legacy CAD face is not a periodic face.

### 3. Declare, then construct, the coil source

Create an explicit `radia.sat-coilbuilder-design/v1` DesignSpec.  Build each
path in metres with `CoilBuilder`, and build the common source with
`CoilBuilderHDivSource.from_coilbuilders(...)`.

```python
from radia.accelerator_magnet_topopt import CoilBuilderHDivSource
from radia.coil_builder import CoilBuilder

coil = (
    CoilBuilder(current=design_current_a)
    .set_start(start_m, orientation=orientation)
    .set_cross_section(width_m, height_m)
    # Add only DesignSpec-declared straight and arc pieces here.
)
source = CoilBuilderHDivSource.from_coilbuilders(
    [coil], n_arc=200, closure_tolerance=1.0e-9
)
```

Use this `source` for the HDiv incident-field/RHS route.  Use
`source.to_radia_object()` only after its closure check passes when native
Radia tracking needs the equivalent finite-filament object.  Do not separately
discretize a solid-current coil for one path and a filament coil for the other.
For a periodic FFAG cell, use
`build_ffag_cyclic_hdiv_excitation(source, validate_ffag_cyclic_sector_contract(12))`
to bind the full-ring RHS source, cyclic iron images, and the native tracking
source into one fail-loud contract.

### 4. Validate in increasing order of cost

1. Verify every path is continuous and closed at the declared tolerance.
2. Check the direct analytic source field at the DesignSpec probes.
3. Check the HDiv RHS / reconstructed field against the same direct source.
4. Compare `source.to_radia_object()` fields and native tracking with the same
   finite-segment source at the probes.
5. Compare the accepted full HDiv model with private reference solver at declared probe locations
   and report components, norms, mesh order, and current convention.
6. For FFAG work, certify the periodic sector pairing and then compare the
   closed orbit by independent native tracking and direct-field tracking.

Store numerical results as validation JSON and publish the final, executed
result-bearing notebook.  A visual CAD overlay, an imported SAT, or a matching
coil bounding box is never a field-accuracy acceptance result.

## Prohibitions

- Do not infer turns, polarity, connectivity, or centerlines from a solid body.
- Do not overwrite the supplied SAT or hide its unit conversion.
- Do not use a legacy air box merely because it exists in a private reference solver assembly.
- Do not accept a field comparison that silently falls back to another source
  model.
- Do not claim private reference solver agreement until the probe locations, component convention,
  and both current conventions are recorded.
