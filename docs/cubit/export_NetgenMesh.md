# export_NetgenMesh — Cubit to Netgen .vol Export

Convert a meshed Cubit model to a Netgen mesh with high-order curved elements (order 1-5) through `radia.cubit_to_netgen`, and save it as `.vol`.

## Headless Radia workflow

Pass a meshed Cubit journal to `cubit_export_vol(journal_path, out_path, order=3)`.
The isolated worker uses the native `radia.cubit_to_netgen` extension in the Radia
wheel and its matched Netgen/NGSolve dependencies. The worker writes the mesh
with `Mesh.Save` and a companion JSON record with CAD reference values.
Check the output against the label contract before initializing a solver.

## Python reference

In an external CPython that imported the matched `ngsolve` before
`import cubit; cubit.init([...])`:

```python
from radia import cubit_to_netgen
mesh = cubit_to_netgen.build(order=2)   # netgen.meshing.Mesh, labels kept
mesh.Save("filename.vol")
```

No block assignment required — all meshed elements are converted automatically.
Sidesets become boundary labels. Block names become material labels.

> **NOTE**: The converter is not a Cubit command and writes no file itself.
> The caller saves the mesh; `cubit_export_vol` also writes the companion JSON.
> See [Function_Reference.md](Function_Reference.md) for all arguments.

### Options

| `order` | Default | Description |
|---------|---------|-------------|
| `1` | | Linear elements |
| `2` | yes | Quadratic — edge mid-nodes via NetgenCurver + ACIS projection |
| `3` | | Cubic — edge + face interior nodes |
| `4` | | Quartic |
| `5` | | Quintic |

### Output Files

| File | Written by | Description |
|------|------------|-------------|
| `file.vol` | `mesh.Save` | Netgen mesh with `curvedelements` section (text format) |
| `file.vol.json` | `cubit_export_vol` worker | Companion JSON with CAD reference values for consistency checks |

The `cubit_export_vol` worker never overwrites an existing `.vol` or `.vol.json`.

## How It Works

The native extension (`radia.cubit_to_netgen`) performs the conversion in the calling Python process:

1. **Extract** — `MeshData::extract(order)` reads linear mesh from Cubit's `MeshExportInterface`
2. **Curve** — `NetgenCurver` builds a `netgen.meshing.Mesh` and calls `BuildCurvedElements(order)` using an ACIS `CallbackGeometry` that projects nodes onto the exact CAD surfaces
3. **Label** — Block names → material labels, sideset names → boundary labels
4. **Return** — the in-memory mesh keeps the live Cubit geometry; `mesh.Save(filename)` writes `.vol` text format (including `curvedelements` section)
5. **JSON** — `build_with_metadata` returns CAD reference volumes, areas, and edge lengths from the Cubit geometry kernel; the worker writes them as `.vol.json`

No STEP export and no intermediate files.

## Basic Workflow

```python
from ngsolve import Mesh   # matched NGSolve first
import cubit

cubit.init(['cubit', '-nojournal', '-batch'])
cubit.cmd("create cylinder height 2 radius 0.5")
cubit.cmd("volume all scheme tetmesh")
cubit.cmd("volume all size 0.1")
cubit.cmd("mesh volume all")

# Convert with order 3 curving and save
from radia import cubit_to_netgen
cubit_to_netgen.build(order=3, refit=True).Save("mesh.vol")

# Load in NGSolve — no STEP file needed
mesh = Mesh("mesh.vol")
print(mesh.GetMaterials())   # Material labels from block names
print(mesh.GetBoundaries())  # Boundary labels from sideset names
```

## Volume Accuracy by Curve Order

Measured on a sphere mesh (tet) with the retired `export vol` plugin:

| Order | Volume Error |
|-------|-------------|
| 1     | ~1.4%       |
| 2     | ~0.001%     |
| 3     | ~1e-5%      |
| 5     | ~1e-8%      |

## Geometry Caveats for High Accuracy

### Avoid `unite volume all` on coil-like swept assemblies

For geometries built from many swept/lofted segments that share wire-shaped
cross-sections (e.g. multi-turn coils, helical bundles), **do not run
`unite volume all` before export**. The unite step merges end-cap disks at
shared terminals and introduces a polar-NURBS face whose parameter center
is singular (all UVs at one radial coordinate map to a single 3D point).
This degenerate parameterization causes the projection callback to produce
large displacement spikes (~wire diameter) that pollute neighboring
curved-tet mid-edge nodes.

Observed on a 3-turn coil (382 loft segments, wire ø6.3 mm, mesh size 6; measured with the retired `export vol` plugin):

| Workflow | p=2 volume error | Projection rejects | max node disp |
|---|---|---|---|
| `unite volume all` before export | −0.67% | 10,115 | 61.4 mm (disk) |
| No `unite`, 382 independent volumes | **−0.31%** | 751 | 3.64 mm |

**Recommended**: mesh each lofted body independently and let the `.vol`
export preserve multi-volume topology. Downstream solvers (NGSolve, Kelvin)
handle multi-domain meshes natively; there is no accuracy penalty from
keeping volumes split, and the curving quality is nearly 2× better.

### Keep mesh size smaller than local feature size

For a wire-like cross-section with diameter `d`, pick tet size `≲ d / 2`
so that mesh triangles do not straddle the full cross-section. When
`mesh_size ≈ d` (e.g. `size 6` on ø6.3 mm wire), interior tet midpoints
land inside the volume and the surface projection becomes ill-conditioned.

## Supported Elements

### Volume Elements

| Cubit Element | Netgen | Order 2 | Order 3 | Order 5 |
|---------------|--------|---------|---------|---------|
| TET4          | TET    | TET10   | TET20   | TET56   |
| HEX8          | HEX    | HEX20   | HEX64   | —       |
| WEDGE6        | PRISM  | PRISM15 | —       | —       |
| PYRAMID5      | PYRAMID| PYR13   | —       | —       |

### Surface Elements

| Cubit Element | Netgen |
|---------------|--------|
| TRI3          | TRIG   |
| QUAD4         | QUAD   |

### Edge Elements

| Cubit Element | Netgen  |
|---------------|---------|
| EDGE2         | SEGMENT |

## Block and Sideset Mapping

### Block Names → Materials

```python
cubit.cmd("block 1 add tet all in volume 1")
cubit.cmd('block 1 name "iron"')
cubit.cmd("block 2 add tet all in volume 2")
cubit.cmd('block 2 name "air"')

cubit_to_netgen.build(order=3, refit=True).Save("mesh.vol")
# mesh.GetMaterials() -> ('iron', 'air')
```

### Sideset Names → Boundaries

```python
cubit.cmd("sideset 1 add surface 1 2 3")
cubit.cmd('sideset 1 name "dirichlet"')
cubit.cmd("sideset 2 add surface 4 5")
cubit.cmd('sideset 2 name "neumann"')

# mesh.GetBoundaries() -> ('dirichlet', 'surface_6', 'neumann', ...)
```

Surfaces without an explicit sideset get auto-generated names (`surface_N`).
These fallback names are useful diagnostics only. Production meshes must name
solver-facing sidesets explicitly; `check-vol --strict-labels` rejects
`surface_N` / `Surface_N` and similar generated material names.

### Kelvin

`radia_mcp.cubit.kelvin.add_kelvin_cubit` (or `cubit_export_vol(...,
add_kelvin=True)`) adds the Kelvin sphere, the `kelvin` block and its sidesets
before conversion. Pass its result to the converter:

```python
from radia_mcp.cubit import vol_mesh
mesh = vol_mesh.mesh_from_cubit(order, kelvin=info)   # info from add_kelvin_cubit
```

The converter then:
- Labels the shared air|kelvin interface as `kelvin_int`
- Labels the outer kelvin boundary as `kelvin_ext`
- Creates the `kelvin` periodic identification between inner and outer vertices

Without the Kelvin translation and matching distance no Kelvin pairs are
written, and `build_with_metadata` refuses a mesh that has `kelvin_int` /
`kelvin_ext` boundaries.

## Companion JSON

The `.vol.json` file contains CAD reference values for mesh quality validation:

```json
{
  "export_passed": true,
  "materials": {"iron": 5.236e-04, "air": 1.047e-03},
  "boundaries": {"dirichlet": 3.142e-02, "neumann": 6.283e-03},
  "edges": {"curve_1": 3.142e-01},
  "n_elements": 10359,
  "n_points": 2071,
  "order": 3,
  "export_time_s": 1.234
}
```

Run `check-vol` after export and before handing the mesh to a solver or
Simulink block. The sibling sidecar is auto-discovered:

```bash
check-vol model.vol --strict-labels --report-json run/vol_check.json
```

Use a versioned `radia.vol-label-contract.v1` file with `--contract` for an
application/mode's required and allowed materials, boundaries, BBND labels,
and BBBND labels. `--json model.vol.json` is available when the exact sidecar
must be mandatory rather than auto-discovered.

## DomainIn/DomainOut

The converter resolves `FaceDescriptor.DomainIn`/`DomainOut` from Cubit's surface-volume topology. This is required for:
- Multi-material problems (correct material assignment on shared faces)
- Periodic identification
- Kelvin boundary conditions

## In-Memory Curving

`build` handles curving and labels in one call; `cubit_export_vol` adds the
Kelvin options and the companion JSON.  The extension curves in-process from
the extracted mesh arrays and Cubit geometry callbacks.  While the Cubit model
is unchanged, `cubit_to_netgen.curve(mesh, order)` curves the same mesh again
at another order (1-5) and `cubit_to_netgen.is_live(mesh)` reports whether it
still carries the live geometry.  A saved `.vol` keeps the order it was saved at.

## Troubleshooting

### "NetgenCurver not available"

NetgenCurver is part of the `radia.cubit_to_netgen` extension. Ensure the extension was built against the same Python and Netgen SDK used at runtime (see `src/cubit_to_netgen/README.md`).

### "Interrupt Detected" on AddPoint

Netgen mismatch between the extension and the loaded runtime. Import the matched `ngsolve` before `import cubit`, and use the Netgen/NGSolve pair the wheel was built against.

### Incorrect Boundary Labels

Check that sidesets are defined before conversion. Surfaces not in any sideset get auto-generated names (`surface_N`).

## See Also

- [Function_Reference.md](Function_Reference.md) — Converter and checker reference
