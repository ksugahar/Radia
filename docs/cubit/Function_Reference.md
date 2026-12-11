# Function Reference

Reference documentation for the `radia.cubit_to_netgen` Cubit-to-Netgen converter and the `check-vol` checker.

## Python Extension (Recommended)

`radia.cubit_to_netgen` is a native extension staged in the Radia wheel
(source `src/cubit_to_netgen`). It converts the current, meshed Cubit model
into an in-memory `netgen.meshing.Mesh` and keeps the Cubit block, sideset
and nodeset labels. It runs in an external CPython that imported the matched
`ngsolve` before `import cubit; cubit.init([...])`. It is not a Cubit command:
there is no APREPRO keyword, menu or toolbar entry, and it writes no file
itself.

### Mesh Conversion Functions

| Function | Returns | Orders | HO Method | Doc |
|----------|---------|--------|-----------|-----|
| `build(order=2, ...)` | `netgen.meshing.Mesh` | 1-5 | NetgenCurver + ACIS | [export_NetgenMesh](export_NetgenMesh.md) |
| `build_with_metadata(order, ...)` | `(Mesh, dict)` | 1-5 | NetgenCurver + ACIS | [export_NetgenMesh](export_NetgenMesh.md) |
| `curve(mesh, order)` | None (curves `mesh` in place) | 1-5 | NetgenCurver + ACIS | below |
| `is_live(mesh)` | `bool` | - | - | below |

### Build & Installation

For a Radia wheel build, set `RADIA_CUBIT_SDK_DIR` to the directory
containing `CubitConfig.cmake` before running `Build.ps1`; the build stages
the converter as `radia.cubit_to_netgen`. The selected Netgen SDK must
provide the fork's mutable curved coefficient views. A standalone build
uses CMake against the same Python and Netgen SDK used at runtime:

```bash
cmake -S src/cubit_to_netgen -B build-cubit \
  -DCUBIT_TO_NETGEN=ON -DCubit_DIR=/path/to/cubit/cmake \
  -DNetgen_DIR=/path/to/netgen/cmake
cmake --build build-cubit --config Release
```

Nothing is installed into Cubit. MCP agents call
`cubit_export_vol(journal_path, "mesh.vol", order=N, add_kelvin=...)`, which
plays the journal in an isolated worker, converts with this extension, and
writes the `.vol` and its `.vol.json` companion.

---

## Function Details

### build

```python
from radia import cubit_to_netgen
mesh = cubit_to_netgen.build(order=2, periodic=None,
                             kelvin_translation=None, kelvin_match=None)
```

Converts the current Cubit model to an in-memory Netgen mesh with high-order
curving (CallbackGeometry + ACIS projection). Raises `RuntimeError` when the
conversion fails.

| Parameter | Default | Description |
|-----------|---------|-------------|
| order | 2 | Curve order (1=linear, 2-5=high-order via NetgenCurver) |
| periodic | None | A `PeriodicIdentification` for one named translated periodic seam |
| kelvin_translation | None | Kelvin offset (3 floats) from each `kelvin_int` point to its `kelvin_ext` copy |
| kelvin_match | None | Kelvin pairing distance; required together with `kelvin_translation` |

`kelvin_translation` and `kelvin_match` must be given together. A mesh
carries one periodic group, so `periodic` and the Kelvin pair cannot be
combined. `radia_mcp.cubit.vol_mesh.mesh_from_cubit(order, kelvin=info)`
fills the Kelvin pair from the dict `add_kelvin_cubit` returned.

### build_with_metadata

```python
mesh, info = cubit_to_netgen.build_with_metadata(3, refit=True)
```

Same arguments as `build`, but `order` has no default. Returns the mesh and a
dict with `export_passed`, `n_elements`, `n_points`, `order`, `materials`,
`boundaries`, `mesh_only_materials`, `edges` and `curving`, plus
`periodic_identification` when a periodic or Kelvin group was written. It raises when the model has `kelvin_int` /
`kelvin_ext` boundaries but no Kelvin pair was given.

### Save

```python
receipt = cubit_to_netgen.Save("model.cub5", "model.vol", order=2)
```

Open the saved Cubit model in the initialized headless session and convert
it to a fresh VOL and `model.vol.json` companion. Save the source with
Cubit's `save as "model.cub5" journal` while recording to keep the authoring
commands with the geometry and mesh. The companion records the source
and VOL hashes, a hash of the UTF-8 journal commands joined by LF when
present, software versions, platform, and conversion options alongside
the counts and CAD measures. Run `check-vol` with the model's label
contract before using the VOL.

The export worker uses this operation for saved models. When a journal
authors the model during export, the worker retains the generated Cubit
source beside the other outputs as `model.vol.cub5`.

### curve

```python
cubit_to_netgen.curve(mesh, 4, refit=True)
```

Curves a mesh from `build` again at another order (1-5) while the Cubit
model is unchanged. It refuses a mesh without live Cubit geometry, a mesh
whose Cubit model changed since it was built, and a mesh whose earlier
curving failed; a failed curving leaves the mesh unusable, so build it
again. Periodic curvature is copied again after each curving.

### is_live

```python
cubit_to_netgen.is_live(mesh)   # True while the mesh carries the live Cubit geometry
```

### PeriodicIdentification

```python
p = cubit_to_netgen.PeriodicIdentification()
p.name = "kt"
p.master_label, p.slave_label = "master", "slave"
p.translation = (0.0, 0.0, 0.1)
p.matching_distance = 1e-9
p.boundary_pairs = [(1, 2)]
mesh = cubit_to_netgen.build(order=2, periodic=p)
```

| Field | Description |
|-------|-------------|
| name | Name of the periodic group |
| master_label, slave_label | Boundary labels of the two sides (must differ) |
| translation | Translation from master to slave (3 floats) |
| matching_distance | Point matching distance in the model's units (> 0) |
| boundary_pairs | One-based boundary patch pairs (non-empty) |

All fields are required. Curved periodic seams require triangular boundary
elements and support curving orders 1 through 5.

## Python API

### In-Memory Curving

Curved meshes come from the converter:

```python
mesh = cubit_to_netgen.build(order=3, refit=True)
```

The extension curves the mesh in-process after Cubit has supplied linear
mesh arrays and geometry callbacks. Use `curve` to change the order in
memory; NGSolve's `mesh.Curve(p)` skips the model check and the periodic
coefficient copy.

### LoadCheckedMesh (radia.vol_check)

```bash
check-vol model.vol                         # Full .vol gate; sidecar optional
check-vol model.vol --strict-labels         # Enforce canonical label names
check-vol model.vol --contract labels.json  # Application/mode label contract
check-vol model.vol --report-json run/vol_check.json
```

```python
from radia.vol_check import LoadCheckedMesh, check_label_contract

mesh, report = LoadCheckedMesh("model.vol")
if not report["passed"]:
    raise ValueError(report["warnings"])
```

The checker runs after export and before solver/Simulink initialization. It
always validates mesh loading, label relations, and the curved NGSolve mapping.
When `model.vol.json` exists it is auto-discovered for CAD volume/area/length
and mesh metadata comparison; `--json` makes an explicit sidecar mandatory.
Material constants remain part of the application DesignSpec/configuration and
are not inferred from `.vol` label strings.

---

## Entry Points

- There is no Cubit menu, toolbar or command for the export.
- Solver orchestration is intentionally outside Cubit. Downstream
  applications consume the exported mesh through their own process boundary.
- **Mesh p-convergence demo**: a saved notebook under `docs/`; it is not an engineering design panel or Cubit menu action.

---

## Troubleshooting

| Problem | Cause | Fix |
|---------|-------|-----|
| `curve` refuses the mesh | Cubit model changed since `build`, or an earlier curving failed | Build the mesh again |
| "Kelvin needs both kelvin_translation and kelvin_match" | Only one Kelvin argument given | Pass both, or use `mesh_from_cubit(kelvin=...)` |
| cp932 UnicodeDecodeError | Non-ASCII in .py | Use ASCII only + encoding='utf-8' |
