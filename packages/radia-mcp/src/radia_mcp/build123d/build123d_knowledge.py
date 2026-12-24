"""
Knowledge base for build123d MCP server.

Focused on CAE (Computer-Aided Engineering) workflows:
geometry creation for FEM/BEM meshing, not 3D printing.
"""

# ============================================================
# Overview
# ============================================================

OVERVIEW = """\
# build123d for CAE — Overview

Use upstream build123d-mcp to model and validate geometry. Use this
guide to prepare the geometry for meshing and solver handoff.

## CAE Pipeline

```
build123d (geometry) -> .step/.brep -> Netgen/Cubit -> checked .vol -> NGSolve/Radia
                                                               -> MSH 4.2 post output -> Gmsh
```

## CAE-Safe Subset (IMPORTANT)

For CAE meshing, prefer **primitives + boolean** operations:
- Box, Cylinder, Cone, Sphere, Torus, Wedge + operator `-`, `+`, `&`
- extrude, revolve, sweep, loft from clean sketches

**Avoid** unless necessary:
- fillet/chamfer with very small radii (creates micro-edges)
- Complex Sketch constraints (over-constraint -> topology instability)
- Mixing boolean operations across different CAD kernels (ACIS vs OCCT)

The guiding principle: **Cubit-like simplicity in build123d syntax**.
Keep geometry clean and meshable.
"""

# ============================================================
# Export / Import
# ============================================================

EXPORT_IMPORT = """\
# Export / Import

## STEP (primary CAE interchange format)
```python
from build123d import Unit, export_step, import_step

# Export
export_step(my_part, "model.step")
export_step(my_part, "model.step", unit=Unit.MM)

# Import
compound = import_step("external_model.step")
```

## BREP (OCCT native, lossless for Netgen)
```python
from build123d import export_brep, import_brep

export_brep(my_part, "model.brep")
shape = import_brep("model.brep")
```
BREP is preferred when staying within the OCCT ecosystem
(build123d -> Netgen/NGSolve) because no STEP translation
tolerance issues arise.

## CAE Pipeline Examples

### build123d -> Netgen (OSS, direct BREP)
```python
import netgen.occ as occ

export_brep(my_part, "model.brep")
geo = occ.OCCGeometry("model.brep")
mesh = geo.GenerateMesh(maxh=0.01)
```

### build123d -> Cubit (hex mesh via STEP)
```python
export_step(my_part, "model.step")
# Pass the STEP to cubit_mesh_auto(step_path="model.step").
```
"""

# ============================================================
# CAE Guidelines
# ============================================================

CAE_GUIDELINES = """\
# CAE-Specific Guidelines for build123d

## 1. Prefer Primitives + Boolean

For CAE meshing (FEM/BEM), geometry must be **clean and meshable**.
The safest approach mirrors what Cubit users do naturally:

```python
# GOOD: primitives + boolean (clean topology)
workpiece = Cylinder(radius=25, height=50)
coil = Pos(0, 0, 30) * Cylinder(radius=30, height=10) - \\
       Pos(0, 0, 30) * Cylinder(radius=20, height=10)
model = workpiece + coil

# RISKY: complex sketch with constraints
# (may produce micro-edges or degenerate faces)
```

## 2. Minimum Edge Length Rule

Before exporting for meshing, check:
```python
min_edge = min(e.length for e in part.edges())
char_length = max(part.bounding_box().size)
ratio = min_edge / char_length

if ratio < 0.001:
    print(f"WARNING: micro-edge detected ({min_edge:.6f})")
    print("This may cause mesh quality issues")
```

Target: min_edge / characteristic_length > 0.01

## 3. BREP vs STEP for Netgen Pipeline

- **BREP** (export_brep): lossless within OCCT ecosystem.
  Use when meshing with Netgen directly.
- **STEP**: universal interchange. Use when meshing with Cubit.
  May introduce tolerance differences at import.

```python
# For Netgen: prefer BREP
export_brep(part, "model.brep")

# For Cubit: must use STEP
export_step(part, "model.step")
```

## 4. Label Convention for CAE Regions

Use labels to define material regions and boundary conditions:
```python
# Material regions (-> NGSolve/Cubit blocks)
iron.label = "iron"
air.label = "air"
coil.label = "coil"

# Boundary faces (-> NGSolve/Cubit sidesets)
# Access specific faces and label them
top = part.faces().sort_by(Axis.Z)[-1]
top.label = "symmetry_plane"
```

## 5. Axisymmetric 2D Models

For 2D axisymmetric problems, create the cross-section as a Sketch:
```python
# Cross-section in XZ plane (r-z plane)
with BuildSketch(Plane.XZ) as sk:
    with BuildLine():
        Polyline((10, 0), (25, 0), (25, 50), (10, 50), close=True)
    make_face()
cross_section = sk.sketch

# Export as BREP for 2D meshing
export_brep(cross_section, "cross_section.brep")
```

## 6. Assembly Structure for Multi-Region Models

```python
# Create individual bodies
coil = Cylinder(30, 10) - Cylinder(20, 10)
coil.label = "coil"
coil.color = Color("orange")

workpiece = Cylinder(25, 50)
workpiece.label = "workpiece"
workpiece.color = Color("gray")

air = Cylinder(100, 100) - coil - workpiece
air.label = "air"

# Combine as assembly
model = Compound(children=[coil, workpiece, air])
export_step(model, "ih_model.step")
```

## 7. Avoiding Dirty Geometry

Common pitfalls that create unmeshable geometry:
- **fillet(radius < 0.1 * min_dimension)**: creates micro-faces
- **boolean with tangent surfaces**: OCCT may succeed but produce
  degenerate edges at tangent contact
- **non-manifold results**: boolean of coincident faces
- **import from other kernels**: STEP from ACIS (Cubit) may have
  slightly different trimming curves

Mitigation:
```python
# After boolean operations, validate
result = box - cylinder
assert result.is_valid, "Boolean produced invalid geometry"
min_e = min(e.length for e in result.edges())
assert min_e > 1e-6, f"Micro-edge: {min_e}"
```

## Footgun: `is_valid` is an attribute, not a method

In build123d 0.10+, `Shape.is_valid` is a **bool attribute**, not a
method. Older training-data patterns that call `part.is_valid()` will
raise `TypeError: 'bool' object is not callable`. Always write:
```python
assert part.is_valid           # correct
# NOT: assert part.is_valid()  # wrong in 0.10+
```
"""

# ============================================================
# Topic lookup
# ============================================================

COIL_MODELING = """
# Coil Modeling for PEEC Filament Extraction

## Variable Cross-Section Coils (Tapered, Shaped)

Use `loft()` between rectangular cross-sections placed along a helix
path. Each section can have different (w, h), creating a smooth taper.

```python
from build123d import *
import math

R, pitch, n_turns = 50, 10, 5   # mm
w_bot, h_bot = 4, 4              # bottom cross-section
w_top, h_top = 2, 2              # top cross-section
n_sec = n_turns * 12 + 1         # 12 sections per turn

sections = []
for i in range(n_sec):
    t = i / (n_sec - 1)
    angle = 2 * math.pi * n_turns * t
    z = pitch * n_turns * t
    cx, cy = R * math.cos(angle), R * math.sin(angle)
    w = w_bot + (w_top - w_bot) * t
    h = h_bot + (h_top - h_bot) * t
    # tangent direction
    dx = -R * math.sin(angle) * 2 * math.pi * n_turns
    dy = R * math.cos(angle) * 2 * math.pi * n_turns
    dz = pitch * n_turns
    norm = math.sqrt(dx**2 + dy**2 + dz**2)
    tangent = (dx/norm, dy/norm, dz/norm)
    plane = Plane(origin=(cx, cy, z),
                  x_dir=(tangent[1], -tangent[0], 0),
                  z_dir=tangent)
    with BuildSketch(plane) as sk:
        Rectangle(w, h)
    sections.append(sk.sketch)

coil = loft(sections)
```

## PEEC Filament Extraction Pipeline

1. **Generate solid**: run the coil script with upstream build123d-mcp
2. **Export STEP**: save the coil solid and keep its centerline points
3. **Section along path**: `section_along_path(step_file, path_json)` returns
   per-segment (area, w_est, h_est) in CAD units
4. **Build filaments**: feed (w, h) into `PEECBuilder.add_connected_segment()`
   with per-segment local dimensions (convert CAD units to meters)
5. **Solve**: `PEECCircuitSolver(topo, use_hacapk=True, outer_method="saddle")`

Python-side helper: `from radia.coil_from_cad import FilamentsFromSTEP`
wraps steps 3-5 in one call.

## Best Practices

- **sections_per_turn >= 8** for smooth loft (12 recommended)
- **Label the solid** (`coil.label = "coil"`) for STEP export filename
- **Square cross-section**: w_est = h_est = sqrt(area)
- **Rectangular**: pass aspect_ratio to section_along_path (TODO)
- **Multi-turn proximity**: section_along_path uses centroid-proximity
  filtering so one cut plane hitting multiple turns picks the right face
- **nwinc/nhinc >= 3** for skin/proximity at f > 10 kHz in PEEC
- **Units**: build123d works in mm, PEEC in meters. scale = 1000.
"""

COIL_FROM_POLYLINE = """
# Coil Construction from a Centerline Polyline (build123d loft)

## When to Use

The centerline is given as **discrete 3D points** `r[0..N-1]` (measured
wire path, optimization output, FEA tool export, scan data) — NOT an
analytical helix and NOT extracted from existing CAD.

Counterparts:
- `coil_modeling` (this file) — analytical helix with `loft()` over
  parametric sections.
- `radia_mcp.cubit` `coil_from_polyline` topic — same algorithm, Cubit
  flavour (creates one body per station, lofts pairwise).
- `radia.coil_from_cad` — centerline EXTRACTION from existing STEP CAD.

This topic is the **forward** problem: discrete points → solid CAD.

## Algorithm (frame at each station + global loft)

```
Input:  r[0], r[1], ..., r[N-1]   (ordered 3D centerline points, mm)
        R                         (cross-section radius / dims)

For each interior point n = 1 .. N-2:
    # 1. Tangent at r[n] via centered finite difference
    w = (r[n+1] - r[n-1]) / |r[n+1] - r[n-1]|

    # 2. "Up" vector — smallest-component trick to avoid up // w
    k  = argmin |w[i]|     (the tangent's smallest absolute component)
    up = e_k

    # 3. Orthonormal frame at r[n]
    u = normalize(w x up)        # in-plane x-axis
    v = w x u                    # in-plane y-axis (= z_dir x x_dir)

    # 4. build123d Plane: x_dir=u, z_dir=w => y_dir is auto = w x u = v
    plane = Plane(origin=r[n], x_dir=u, z_dir=w)
    section_n = Circle(R)  applied on plane     # or Rectangle, etc.

# 5. Single global loft over all sections in order
coil = loft(sections)                           # build123d Solid
```

`Plane(origin, x_dir, z_dir)` automatically derives the in-plane y-axis
as `z_dir x x_dir`. With our conventions this gives **exactly** the
columns of `M = [u | v | w]` from the Cubit flavour — so the two
flavours produce geometrically identical cross-section placements.

## Why the Smallest-Component Up Vector

`up = e_k` with `k = argmin|w_i|` GUARANTEES `up` is not parallel to
`w`, so `w x up` is well-conditioned. A naive `up = (0, 0, 1)` fails
when the centerline is vertical.

It is **NOT** a parallel-transport / rotation-minimizing frame (RMF):

| Frame                   | Twist between stations | Cost                |
|-------------------------|------------------------|---------------------|
| Smallest-component up   | uncontrolled (random)  | O(1) per station    |
| Parallel transport      | minimal (Bishop / RMF) | O(N) sequential     |
| Frenet (binormal)       | ill-defined at straights | requires curvature |

For **circular** cross-section the twist is invisible (rotational
symmetry), so this cheap frame is fine. For **rectangle / racetrack /
ellipse**, the twist between adjacent stations may produce a visibly
twisted lofted solid — switch to RMF (double-reflection / Bishop).

## Reference Implementation (algebra API, recommended)

```python
import numpy as np
from build123d import Plane, Circle, loft, export_step

# r is a list of np.array([x, y, z]) centerline points (mm), length N
R_cross = 1.0   # cross-section radius (mm)

sections = []
for n in range(1, len(r) - 1):
    # 1. tangent
    w = r[n + 1] - r[n - 1]
    w = w / np.linalg.norm(w)

    # 2. smallest-component up
    up = np.zeros(3)
    up[int(np.argmin(np.abs(w)))] = 1.0

    # 3. orthonormal frame
    u = np.cross(w, up); u /= np.linalg.norm(u)
    # v = np.cross(w, u)  # implied by Plane (z_dir x x_dir)

    # 4. build123d plane and section
    plane = Plane(origin=tuple(r[n]), x_dir=tuple(u), z_dir=tuple(w))
    sections.append(plane * Circle(R_cross))   # algebra: place sketch on plane

# 5. global loft
coil = loft(sections)
coil.label = "coil"
export_step(coil, "coil_from_polyline.step")
```

`plane * Circle(R)` is the algebra-API idiom: the `Plane.__mul__`
operator places the sketch on that plane (equivalent to
`Plane.from_local_coords(sketch)`).

## Builder API Variant

```python
from build123d import BuildPart, BuildSketch, Plane, Circle, loft

with BuildPart() as part:
    sections = []
    for n in range(1, len(r) - 1):
        w  = r[n + 1] - r[n - 1]; w  /= np.linalg.norm(w)
        up = np.zeros(3); up[int(np.argmin(np.abs(w)))] = 1.0
        u  = np.cross(w, up); u  /= np.linalg.norm(u)
        plane = Plane(origin=tuple(r[n]), x_dir=tuple(u), z_dir=tuple(w))
        with BuildSketch(plane) as sk:
            Circle(R_cross)
        sections.append(sk.sketch)
    loft(sections)         # appended to BuildPart context

coil = part.part
```

## Pairwise (Chain) Loft Variant — for Wiggly Polylines

`loft([s_0, s_1, ..., s_{N-2}])` is a SINGLE OCC global loft. For
densely sampled, wiggly polylines this can fail with self-intersection
or surface tolerance errors. The Cubit flavour avoids this by lofting
**pairwise** (one volume per adjacent pair, then `imprint+merge+unite`).
The build123d analog is:

```python
from build123d import Compound

pieces = []
for n in range(len(sections) - 1):
    pieces.append(loft([sections[n], sections[n + 1]]))
coil = Compound(children=pieces)
# Optional fuse: from build123d import Part; coil = Part() + pieces
```

`Compound` keeps each segment as a separate solid (good if you want
to tag per-segment labels for PEEC). `Part() + pieces` fuses them into
one body with shared internal faces removed (analogous to Cubit's
`unite volume all` after `imprint+merge+compress`).

## Caveats and Failure Modes

1. **Endpoints are dropped.** The centered finite difference needs
   both neighbours, so the first and last input points are NOT used as
   stations — the resulting solid is shorter than the input polyline.
   To preserve length, prepend / append ghost points or use one-sided
   differences at the ends.

2. **Closed loops require a wrap-around section.** For a closed coil
   `r[N-1] approx r[0]`, append `sections[0]` to the end of the list
   before the final `loft(...)` so the global loft wraps around — and
   compute the centered tangent at the seam with periodic neighbours.

3. **Twist visible for non-circular cross-section.** The
   smallest-component frame can flip discretely when the dominant
   tangent component changes between adjacent stations (e.g. tangent
   rotates from +x-dominant to +y-dominant, k jumps from 1 to 2).
   Adjacent sections then differ by a 90 deg roll → loft self-intersects
   or twists. Fix: parallel-transport (Bishop / double-reflection) frame.

4. **Polyline density matters.** Too sparse → faceted polygonal solid;
   too dense → many input sections (slow loft, may fail OCC tolerance).
   For wire paths from physical measurement, smooth and resample to a
   uniform arc-length spacing before invoking this algorithm.

5. **Units.** build123d default unit is mm. Make sure `r` is in mm
   (or scale before/after). For PEEC the downstream pipeline scales
   by 1/1000 to meters when calling `PEECBuilder.add_connected_segment`.

6. **Global vs pairwise loft choice.** Default to `loft(sections)`
   (smoother solid, single body); fall back to pairwise + Compound if
   OCC raises self-intersection or surface tolerance errors on a
   wiggly polyline.

## Comparison to Existing Coil Topics in This Knowledge Base

| Method                    | Input                  | Best For                        |
|---------------------------|------------------------|----------------------------------|
| `coil_modeling`           | analytical helix       | Regular cylindrical solenoid     |
| `coil_from_polyline` (this) | discrete 3D points    | Measured / optimized free-form  |
| `radia.coil_from_cad`     | existing STEP CAD      | Reverse-engineering filament from CAD |
| `radia.coil_builder`      | analytical primitives  | Beam-optics design (straight + arc) |

Pipeline downstream is identical: STEP export →
`coil_from_cad.ExtractCenterlineFromSTEP` → filaments →
`PEECBuilder` → `PEECCircuitSolver`.

## Cubit Flavour — Same Algorithm, Different Engine

Identical math; different engine. See the `coil_from_polyline` topic
in `radia_mcp.cubit` for the Cubit version. Key engine differences:

| Aspect              | build123d                    | Cubit                       |
|---------------------|------------------------------|-----------------------------|
| Frame placement     | `Plane(origin, x_dir, z_dir)` | `rotate Surface ... about origin` then `move` |
| Loft strategy       | `loft([s0..sM])` (global)     | `create volume loft surface n n+1` (pairwise) |
| Cleanup             | `Part() + pieces` to fuse     | `imprint all; merge all; compress; unite volume all` |
| Section primitive   | `Circle(R)`, `Rectangle(w,h)` | `create surface circle ... zplane` |
| STEP export         | `export_step(coil, ...)`      | `export step "..." overwrite` |
| Use it when ...     | Scripted, no Cubit license needed | Already in a Cubit meshing pipeline |

## Downstream Consumers (after STEP export)

Once the lofted coil is exported to STEP, it feeds two production
paths in this codebase. The path FROM the build123d solid is identical
to the Cubit case — engine choice does not affect downstream usage.

### A. Radia PEEC (filament-based circuit extraction)

```python
from build123d import export_step
export_step(coil, "coil.step")

from radia.coil_from_cad import ExtractCenterlineFromSTEP
from radia.peec_matrices import PEECBuilder
from radia.peec_topology import PEECCircuitSolver

path_m, w_m, h_m = ExtractCenterlineFromSTEP("coil.step")  # mm -> m
b = PEECBuilder()
first = prev = b.add_node_at(*path_m[0])
for p, w, h in zip(path_m[1:], w_m[1:], h_m[1:]):
    nxt = b.add_node_at(*p)
    b.add_connected_segment(prev, nxt, w, h, sigma=5.8e7,
                            nwinc=3, nhinc=3)
    prev = nxt
b.add_port(first, prev)
solver = PEECCircuitSolver(b.build_topology())
Z = solver.ComputePortImpedance(freq=1e6)
```

`ExtractCenterlineFromSTEP` 5-Path dispatch handles the topology
produced by this algorithm (single lofted tube, possibly closed).

### B. BEM-A (port-driven self-inductance via ngsolve.bem)

BEM-A consumes a **meshed** coil with `source` / `sink` BND labels on
the two terminal faces. build123d alone cannot mesh — pipe the STEP
through Cubit (preferred for hex) or Netgen (tet):

```python
# Option 1: Cubit hex mesh
#   import "coil.step"; mesh volume all
#   sideset 1 add surface <source_id>; sideset 1 name "source"
#   sideset 2 add surface <sink_id>;   sideset 2 name "sink"
#   then cubit_export_vol(journal, "coil.vol", order=N)  (radia.cubit_to_netgen)

# Option 2: Netgen tet mesh from build123d directly
from build123d import export_step
from ngsolve import Mesh
from netgen.occ import OCCGeometry
# Tag the two end faces in build123d BEFORE export:
coil.faces().sort_by(Axis.Z)[0].label = "source"   # bottom cap
coil.faces().sort_by(Axis.Z)[-1].label = "sink"    # top cap
export_step(coil, "coil.step")
geo = OCCGeometry("coil.step")
# CRITICAL: generate a SURFACE-ONLY mesh (volume tets make the BEM-A
# saddle LU singular):
from netgen.meshing import MeshingParameters, MeshingStep
mesh = Mesh(geo.GenerateMesh(MeshingParameters(
    maxh=2.0, perfstepsend=MeshingStep.MESHSURFACE)))

from radia.bem.coil_inductance_ngsolve import ComputeInductanceSourceSink
# Impedance-EFIE (the sole formulation since 2026-07-02): complex
# Leontovich Zs inside the saddle -> J is the finite-impedance current
# (the old PEC post-hoc R over-estimated ~3x on tightly-wound coils;
# removed).  Pass omega=0 for a DC vacuum-L-only solve (R = 0).
import math
sigma, freq = 5.8e7, 50e3
omega = 2 * math.pi * freq
delta = math.sqrt(2.0 / (omega * 4e-7 * math.pi * sigma))
res = ComputeInductanceSourceSink(
    mesh, source_label="source", sink_label="sink",
    omega=omega, Z_s_complex=(1.0 + 1.0j) / (sigma * delta),
)
print("L =", res["L"], "H,  R =", res["R"], "Ω")
```

**Critical: BEM-A requires terminal faces.**
- *Open-ended path* (`r[0] != r[N-1]`): the two end-cap faces of the
  lofted solid are natural source/sink. Tag them before export.
- *Closed loop* (`r[N-1] ≈ r[0]`): the solid has no end faces. Either
  (a) leave a small gap in the polyline (skip the wrap station) so two
  caps appear, or (b) cut a thin slice perpendicular to the path
  post-loft and tag the two new faces. PEEC has no equivalent
  constraint — it can drive a closed loop via a port between any two
  interior nodes.

| Pipeline | Input from STEP                   | Output                | Use when                   |
|----------|-----------------------------------|-----------------------|----------------------------|
| PEEC     | centerline + (w, h)               | R + jωL, SPICE / Z(f) | DC-1 MHz, multi-port, MOR  |
| BEM-A    | surface mesh + source/sink labels | L (+ optional AC R)   | high-fidelity self-L on free-form paths |
"""
LAB_POLICY = """\
# Sugahara Lab (菅原研) CAD / meshing stance (updated 2026-12-06)

**Official lab position: three tools, each with one job.**

| Tool | Role in the lab |
|---|---|
| **Onshape** | 人が画面で設計し、関節 (mates) で部品の動きを確かめる。Onshape MCP は外部のものを使う |
| **build123d** | Python で形を作る。モデリングは本家 pzfreo/build123d-mcp、研究室の radia-mcp は CAE 側（defeature/heal、print check、`build123d_build_plan` による CADレベルの最適化、`build123d_render_png`） |
| **Cubit** | メッシュ（hex と hex 主体の混合メッシュ）。STEP は `cubit_mesh_auto(step_path=...)` で受ける |

FreeCAD と OpenSCAD は研究室では使わない（2026-12-06 決定）。それらで作った形も
STEP にすれば上の流れにそのまま乗る。

## Lab iteration pattern (build123d)

build123d は stateless（実行のたびに新しい Python プロセス）なので、
Cubit 流の checkpoint → batch dry-run → commit は不要。代わりに lab は:

- **`build123d_build_plan(plan, values)`** — 同じ JSON 計画を寸法だけ変えて
  作り直し、体積・外形を予定値と照合する。設計変数は CAD の寸法に置き、
  メッシュは毎回 CAD から切り直す（メッシュ側に設計変数を持たない）
- **`build123d_to_cubit_hex(script)`** — script を STEP → Cubit hex まで一発で

source は git で管理 → revert は `git restore`、安全網は VCS 任せ。

Use this topic when deciding which tool to use or when translating
between them.

## Role split

| Tool | Role | When to use |
|---|---|---|
| **build123d** (Python / OCCT) + **Netgen/OCC** | **tet-only path, Python-driven** | Default CAD and tet-only meshing. VSCode-native authoring. build123d → Netgen (tet) → checked `.vol` → Radia; derived MSH 4.2 goes to Gmsh for post-processing. AI-writable. |
| **Cubit** (`.jou`, `cubit.cmd(...)`) | **hex path + mixed-mesh CAD fallback** | (1) Radia hex workflows require hex — **only Cubit can supply**. (2) Hex-led meshes with tet regions and pyramid transition elements. (3) Shared-topology CAD cleanup via imprint/merge. (4) Shapes build123d cannot express cleanly. (5) Legacy `.jou` assets. |
| (not used) | | FreeCAD, raw OCCT Python (verbose) |

**This is a complementary split, not an either/or.** Both tools live in
the lab toolchain permanently. Cubit is **not** being deprecated.

## When you are asked to "translate a .jou to build123d"

- **tet-only geometry** (boolean primitives, sweep, revolve, fillet):
  translate directly — see `cubit_rosetta` topic for the mapping table.
  Mesh it with Netgen/OCC unless Cubit-specific labels, cleanup, or legacy
  reproducibility is the actual reason for using Cubit.
- **Cubit-only primitives** (`imprint all`, `merge all`, hex-sweep
  schemes, `block`, `sideset`, `nodeset`): do **not** invent build123d
  equivalents — these concepts don't exist here. Flag them and keep
  the `.jou` for the hex path instead.
- **hex + tet transition meshes**: keep the `.jou` in Cubit and expect
  pyramid transition elements. Use the Cubit MCP `cubit_vol_inventory`
  preflight before choosing a downstream parser.
- **Mesh directives** (`mesh volume N`, `scheme tetmesh`, size
  settings): in the build123d pipeline, meshing is **Netgen's job**.
  Drop these commands; pass `maxh` to `OCCGeometry.GenerateMesh()`.
- **Block/sideset labels**: in the build123d pipeline, use
  `part.label = "name"` + `Compound(children=[...])` + the
  `radia_mcp.build123d.pipeline.run_pipeline_multi` API
  which maps canonical region labels to Netgen `.vol` materials and the
  versioned label contract. Boundary labels must be declared and checked
  separately; a CAD part name does not infer a physical boundary condition.

## Pipeline units and runtime dependencies

`run_pipeline` and `run_pipeline_multi` require an explicit `units="m"` or
`units="mm"` keyword. CAD dimensions and `maxh` use that same input unit;
for example, an existing millimeter model uses
`run_pipeline_multi(regions, out_dir="results", label="device", maxh=5.0, units="mm")`.
There is no unit inference or default. Geometry and `maxh` are converted to SI
before Netgen meshing; solver `.vol` and derived MSH 4.2 coordinates are meters.
CAD statistics retain their declared input unit so analytic CAD checks compare
like quantities.

The `build123d` extra declares the CAD, Netgen/NGSolve, canonical `check-vol`
and current Radia post-exporter dependencies. This requires the standalone
`radia.vol_check` API, not a licensed Cubit process. Radia must provide
`PayloadV42`; the published 5.3.3 exporter does not. The extra's updated Radia
requirement needs a post-capable release before public installation can resolve.
A missing capability stops the pipeline explicitly; there is no older-format
writer fallback.

## Build123d slot gate: analytic mass properties first

Before exporting a shape to Netgen or Cubit, compare build123d/OCCT mass
properties with a closed form whenever possible.  For a centered box with a
through cylindrical hole, use
`box_through_cylinder_reference_row(x, y, z, radius, axis="z")`, then compare
it with `shape_measurement_row(part)` via `shape_measurement_health_summary`.
This catches boolean direction mistakes, unit mistakes, and accidental
off-center holes before meshing.

## Build123d CAD crosscheck: volume as the common currency

After the analytic gate, export STEP and ask Cubit or another CAD kernel for
the same body volumes.  The common exchange row is intentionally tiny:
`{"name": "body_label", "volume": value}`.  Feed build123d rows and one or
more external CAD row sets to `shape_volume_crosscheck_summary(...)` or the
MCP tool `build123d_volume_crosscheck(...)`.  This is the right first gate
for Cubit/CAD round trips because volume catches unit-scale mistakes, missing
booleans, and dropped bodies without requiring identical face topology.

When the validation claim specifically says "checked against Cubit and external CAD",
wrap the volume summary with `shape_volume_crosscheck_source_coverage_gate(...)`
and require sources such as `("cubit", "external_cad")`.  This keeps a
single-source Cubit replay or build123d-only self-check from being mistaken for
a two-kernel CAD crosscheck.

Slot331 extends the volume crosscheck with source-identity metadata.  When an
external CAD row set is created by Cubit or another importer, pass it as
`{"source": "cubit", "rows": [...], "measurement_method": "...",
"body_identity_key": "name", "source_artifact_id": "..."}`.  The summary keeps
those fields, and `shape_volume_crosscheck_source_identity_gate(...)` can then
require the expected measurement method, body identity key, and source artifact
id before the volume rows are reused.  MCP callers can use
`build123d_volume_crosscheck_source_identity_gate(...)` on the JSON returned by
`build123d_volume_crosscheck(...)`.  This prevents a correct numeric volume from
hiding a stale volume table, a mesh-volume-after-import method, or a row set
keyed by an unstable body index instead of the build123d body name.

Slot339 bundles coverage, source identity, and route contract into
`shape_external_cad_volume_evidence_package_gate(...)` and the MCP tool
`build123d_external_cad_volume_evidence_package(...)`.  Use it after
`build123d_volume_crosscheck(...)` when the claim is "this build123d STEP is
checked by Cubit and external CAD rows": the package requires both sources,
per-source `measurement_method`, `body_identity_key`, and
`source_artifact_id`, plus the build123d row's `geometry_id`, units, metadata,
and `mesh_route="cubit_hex_or_mixed_path"`.  This keeps a numerically correct
but stale external CAD table, a Cubit-only replay, or a tet-route CAD row from being
promoted as Cubit/external-CAD hex-mixed evidence.

Slot391 extends the same volume crosscheck for parametric CAD and optimization
replay.  When the CAD row set belongs to a parameter sweep, sizing study, or
objective-driven design loop, pass per-source `parameter_set_artifact_id`,
`parameter_set_digest`, `parameter_set_path`, `objective_observable_id`, and
`objective_observable_family` through the measured-set metadata.  Then call
`shape_volume_crosscheck_source_identity_gate(...)` or
`shape_external_cad_volume_evidence_package_gate(...)` with the expected
parameter/objective maps before solver-ready promotion.  This prevents a
correct volume match from hiding stale sizing parameters, missing parameter-set
paths, or an objective family that changed from CAD volume to mesh quality,
thermal mass, or another downstream metric.

Slot398 extends the downstream mesh-environment handoff.  A build123d CAD row
with valid volume, area, bbox, source identity, parameter set, and objective
identity is still not proof that the downstream hex/mixed mesher was live.  Bind
it to `shape_mesh_environment_handoff_gate(...)` with a verified
`cubit_headless_installation_route_gate(...)` payload.  When a version probe was
used, pass only a sanitized `version_probe_summary`; raw license diagnostics
belong in private operational logs, not in result-bearing CAD notebooks.  A
stale summary version line must fail before a CAD row is promoted to Cubit
mesh-ready evidence.

Slot441 keeps Cubit headless teardown warnings separate from build123d CAD
mass-property evidence.  If `cubit-smoke-test` exports a valid `.vol` and then
reports a Cubit exit code 2 during teardown, do not treat the exit code alone as
a build123d volume mismatch.  First check that the `.vol` parses and that the
expected labels such as `source`, `sink`, `sibc`, `coil`, `workpiece`, and
`air` survived.  Only then can the build123d CAD row proceed to the Cubit route
handoff gates; if the file or labels are missing, the Cubit route is not
solver-ready even when the original build123d volume row is correct.

Slot449 adds the one-loop learning closure rule for build123d.  A build123d
slot starts from build123d source CAD, not from a downstream mesh dump.  The CAD
row should carry `result_artifact_id`, `result_output_schema_id`,
`timing_breakdown_s`, and `learning_lanes.source_tool=verified` before a
volume/area crosscheck is fed back into radia-mcp knowledge.  Cubit and other CAD kernels are
cross-kernel volume witnesses; they do not replace the build123d source script
or the analytic mass-property gate.

When the external CAD kernel also reports surface area or bounding boxes, use
the stronger `shape_mass_property_crosscheck_summary(...)` or MCP tool
`build123d_mass_property_crosscheck(...)`.  Keep `shape_volume_crosscheck_summary`
as the fallback for minimal imports, but prefer the mass-property gate for
solver-ready CAD because area errors can reveal lost faces or topology drift
even when volume happens to match.

The build123d measurement row is also compatible with the Cubit mass-property
sidecar contract: `shape_measurement_row(part)` already contains `name`,
`volume`, `area`, and `bounding_box.size`, so it can be replayed by
`cubit_mass_property_sidecar_gate` before Cubit owns the hex-led route.  Use
this bridge when build123d creates the CAD intent but Cubit provides the
hex/mixed mesh; volume should remain the common currency, while surface area
and bbox dimensions catch scale or face-selection mistakes before `.vol`
inventory.

Slot211 tightens that bridge: build123d CAD rows that are compared against
Cubit or other CAD kernels should carry `length_unit`, `area_unit`, and
`volume_unit` (or a `units` mapping).  Pass the expected units to
`shape_cad_route_source_contract_gate` / `build123d_cad_route_source_contract`;
a row with matching numeric volume but `mm^3` instead of `m^3` is not
solver-ready evidence.

When Cubit has exported the mesh package, connect the build123d CAD row to the
`.vol` package with `shape_cubit_export_package_handoff_gate`.  The build123d
row should carry an explicit `geometry_id`; the Cubit package gate should carry
the same `geometry_id`, a stable `export_id`, order, `.vol`/`.vol.json` pair,
raw result, and routing hint.  This catches stale sidecars and wrong-geometry
mesh packages before notebooks or solver-ready runs consume the files.

Slot405 extends that CAD-to-Cubit handoff with `.vol.json` count identity.
When the Cubit package gate has parsed sidecar metadata, call
`shape_cubit_export_package_handoff_gate(..., require_sidecar_inventory_counts=True)`.
The build123d CAD volume can match the Cubit material-volume sidecar while the
mesh sidecar still has stale `n_elements`, `n_points`, or `order`.  Require the
package checks `vol_sidecar_element_count_matches_inventory`,
`vol_sidecar_point_count_matches_inventory`, and
`vol_sidecar_order_matches_expected` before promoting the build123d row to a
notebook, panel, optimizer, or mixed-mesh solver-ready route.

Slot412 extends the same handoff with `.vol.json` schema identity.  A build123d
CAD row can match the Cubit material-volume sidecar and the mesh sidecar can
still report plausible counts/order while the sidecar layout is a legacy
material-volume table rather than the Netgen `.vol` inventory schema.  Require
`vol_sidecar_schema_id` in the Cubit package gate, then call
`shape_cubit_export_package_handoff_gate(..., require_sidecar_schema=True)` so a
stale or missing sidecar schema fails before the CAD row becomes a notebook,
panel, optimizer, or solver-route input.

When Cubit has not yet produced a `.vol` package but has produced a
headless mesh-quality package, use `shape_cubit_quality_package_handoff_gate`.  The
build123d row still carries the explicit `geometry_id`, while the Cubit quality
package carries the same `geometry_id`, a stable `export_id`, a headless
command proof, and a positive quality-element count.  This catches GUI/leaked
session evidence, zero-count quality rows, and stale mesh-quality packages
before they are reused as CAD validation evidence.

Once the `.vol` export is part of the handoff, call
`shape_cubit_quality_package_handoff_gate(..., require_export_inventory=True)`.
That asks the Cubit package gate for parsed `export_inventory` evidence:
positive volume elements, a route such as `cubit_hex_or_mixed_path`, and an
inventory element count that agrees with the quality row.  This is the build123d
side of the slot194 Coreform lesson: CAD mass properties, mesh quality, and
`.vol` topology inventory are three different evidence rows and should only be
promoted when their `geometry_id`/`export_id` package agrees.

Slot235 extends this handoff with the slot234 Coreform route lesson: if Cubit
is the owner of a hex-led or mixed route, the parsed export inventory must
contain the same quality element family and must not be a tri/tet-only
inventory.  In other words, build123d may author the CAD intent, but it should
not consume a Cubit hex quality row through the Netgen/MATLAB tri/tet-only
education path.  Keep the CAD row, quality row, route hint, element-kind
counts, and inventory sidecar as separately checked evidence before promotion.

Slot370 adds the stricter Cubit quality-ledger handoff.  After Cubit produces
`cubit_mesh_quality_ledger_identity_gate`, call
`shape_cubit_quality_ledger_handoff_gate` from the build123d side and bind
`quality_artifact_id`, `quality_digest`, `metric_set_id`, `mesh_artifact_id`,
`mesh_digest`, `geometry_id`, and `routing_hint` before solver-ready reuse.
This turns the quality JSON into evidence tied to the exported mesh artifact,
not just a plausible minimum scaled-Jacobian number.  Pass the result into
`shape_cad_handoff_manifest_gate` as `cubit_quality_ledger_handoff` and include
`cubit_quality_ledger_json` in the file manifest when the ledger exists.

Slot377 extends this handoff to execution metadata.  If the Cubit quality
ledger was promoted with `created_at_utc`, version, elapsed time, and timing
breakdown checks, call `shape_cubit_quality_ledger_handoff_gate` with
`require_quality_execution_metadata=True`.  This prevents a fresh build123d CAD
row from reusing a stale or context-free Cubit quality ledger whose geometry
and digests happen to look valid.

Slot384 carries the Coreform mixed-route reader contract back into the
build123d CAD handoff.  When a build123d row requests
`mesh_route="cubit_hex_or_mixed_path"`, call
`shape_cubit_solver_route_handoff_gate` with
`require_solver_contract_artifact=True` and pass the expected
`solver_contract_artifact_id`, `solver_contract_digest`, and
`solver_contract_path` from the Cubit route manifest.  A fresh STEP/measurement
row and an otherwise healthy Cubit route should still fail if the downstream
NGSolve/radia-ngsolve mixed-element reader contract digest is stale or missing.

Slot419 extends the same mixed-route handoff with route-convention schema
identity.  The downstream reader contract says which solver can consume the
mesh, but `solver_route_convention_schema_id` says what the route roles mean:
hex primary volume cells, pyramid transition bridge cells, tet compatibility
or subregion cells, surface trace families, and no implicit tetization.  Pass
`expected_solver_route_convention_schema_id` and
`require_solver_route_convention_schema=True` to
`shape_cubit_solver_route_handoff_gate`; a value-only or missing route
convention should fail even when CAD volume, Cubit route policy, and reader
contract identity look plausible.

Before handing the CAD package to Cubit, another CAD kernel, or a solver notebook, collect the
shape rows, file list, external CAD volume summary, and optional Cubit package
handoff gates with `shape_cad_handoff_manifest_gate`.  Required file kinds
should usually include a STEP file, a build123d measurement JSON, and the
external volume summary JSON; add Cubit quality or export package JSON when
those exist, and add Cubit quality-ledger JSON when a quality ledger is part of
the handoff.  This is the final build123d-side preflight: volume remains the
common currency, but area, bbox, file identity, and downstream package gates
must travel together so a stale STEP or stale quality JSON cannot masquerade as
a valid CAD handoff.

Slot299 extends this handoff with CAD output artifact identity.  When a STEP,
measurement JSON, or package manifest is consumed downstream, add
`cad_output_artifact_id`, `cad_output_digest`, and `cad_output_path` to the file
manifest and require them with `shape_cad_handoff_manifest_gate`.  This keeps
the build123d-authored output artifact separate from the Cubit command trace
and from the later Cubit `.vol` export artifact.

Slot307 extends this handoff with CAD observable identity.  Add
`cad_observable_id` and `cad_observable_family` to the same file manifest when
the package is being used as a volume/area/bbox handoff, external CAD volume
crosscheck, mesh-intent row, or solver-ready CAD contract.  The output artifact
identity says which STEP/JSON file was emitted; the observable identity says
what engineering evidence that file is meant to provide.  Do not let a fresh
STEP digest silently reuse an old mass-property or mesh-intent interpretation.

Slot315 extends the same CAD handoff with unit and measurement-convention
identity.  Put `length_unit`, `area_unit`, `volume_unit`, and
`cad_measurement_convention` on the build123d row or file manifest, and pass
the expected values to `shape_cad_handoff_manifest_gate`.  For closed OCCT
solids, use a convention such as `occt_closed_solid_mass_properties`; a stale
`m^3` row, missing `mm^3` volume unit, or `mesh_volume_after_import`
convention should fail before Cubit/external-CAD/build123d volume cross-check evidence
is reused.

Slot426 extends the same CAD handoff with measurement postprocess-row
convention identity.  `cad_measurement_convention` says which mass-property
measurement method was used, but `cad_measurement_postprocess_row_convention_schema_id`
says how volume, area, bbox, compound selection, and objective rows were
selected and reduced.  For the ordinary build123d/OCCT mass-property ledger,
use `build123d_occt_mass_property_row_convention_v1` and call
`shape_cad_handoff_manifest_gate(..., require_measurement_postprocess_row_convention_schema=True)`.
A stale scalar-volume row convention should fail even when
`occt_closed_solid_mass_properties` still matches.

Slot433 extends the same CAD handoff with measurement component-basis schema
identity.  The measurement convention names the OCCT mass-property method and
the row-convention schema names the row reduction, but neither says whether the
row represents volume, area, bbox size, bbox center, a selected compound, or a
derived objective component.  Put
`cad_measurement_component_basis_schema_id` on the build123d row or file
manifest and call
`shape_cad_handoff_manifest_gate(..., require_measurement_component_basis_schema=True)`.
For ordinary build123d/OCCT mass-property rows, use
`build123d_occt_volume_area_bbox_component_basis_v1`.  A stale scalar-volume
component basis should fail even when the measurement convention and
postprocess-row convention are still correct.

Slot347 adds the Cubit solver-route handoff.  When build123d CAD rows request
`mesh_route="cubit_hex_or_mixed_path"`, bind the downstream
`cubit_mixed_solver_route_manifest_gate` with
`shape_cubit_solver_route_handoff_gate(...)` and pass it into
`shape_cad_handoff_manifest_gate(...)` as `cubit_solver_route_handoff`.  This
keeps hex primary volume FEM, pyramid transition bridge, tet compatibility
subregion, `tet_only_owner=netgen_tri_tet_path`, and
`no_implicit_tetization=true` with the CAD package.  A stale route that silently
tetizes pyramids fails before Cubit/NGSolve consumes the STEP or `.vol`.

Slot251 adds the local submodel CAD preflight:
`shape_submodel_cad_handoff_gate` binds a build123d local crop to its
`recipe_id`, `parent_model_id`, `submodel_region_id`, `crop_box`, `export_id`,
unit, STEP/measurement files, and the downstream boundary-handoff gate.  Use it
before a local crop is meshed or exported: the local CAD bbox must sit inside
the crop box, and the boundary handoff must point at the same submodel region.
This is the build123d-side form of the zooming lesson: a good local volume is
not enough when the parent model or inherited boundary contract is missing.
Slot259 extends this handoff for Cubit mixed meshes: if the downstream boundary
handoff reports `volume_kind_counts` containing a `pyramid`, pass the
`shape_transition_role_metadata_gate` result as `transition_handoff`.  The CAD
side must then prove that the transition row has `transition_kind="pyramid"`
and connects `hex_region` to `tet_region`.  build123d still does not create the
actual pyramid elements; it records the intent so Cubit can create and verify
the mesh transition later.

Slot267 extends the same bridge with surface-family intent.  If the downstream
Cubit `.vol` gate reports `surface_kind_counts` such as `quad` and `triangle`,
the build123d transition handoff may also carry
`required_surface_kinds=("quad", "triangle")` or a transition-row
`expected_surface_kinds` list.  This is still only CAD-side intent: build123d
does not prove the mesh has quad/triangle faces.  Cubit/Coreform verifies the
actual `.vol` surface families, while build123d keeps that expectation tied to
the CAD crop, transition envelope, and STEP export.

Slot275 extends the same bridge with material/block label intent.  If the
downstream Cubit sidecar or boundary handoff reports material labels such as
`hex_core`, `pyramid_transition`, and `tet_region`, the build123d transition
rows should carry explicit `downstream_material_name` values and
`shape_transition_role_metadata_gate` should be called with
`expected_downstream_material_names=(...)`.  If a transition sidecar row is
allowed to report zero volume, carry that exact label with
`allowed_zero_downstream_material_names=(...)`.  This is the CAD-side version
of the homogenization lesson: CAD body names, solver materials, and Cubit block
labels can differ, so the mapping must be explicit before the submodel handoff
accepts the package.

Slot291 extends the bridge with Cubit meshing-scheme intent.  If the downstream
Coreform/Cubit package will verify a scheme trace with
`cubit_meshing_scheme_trace_gate`, the build123d CAD rows should first record
their intended role-to-scheme mapping with
`shape_cubit_meshing_scheme_intent_gate`: for example
`hex_region -> map`, `mesh_transition -> tetmesh`, and
`tet_region -> tetmesh`.  Also carry the downstream meshing trace id, required
command fragments such as `imprint all` and `merge all`, and the expected
export order (the `.vol` comes from `cubit_export_vol`, not a Cubit command).  This is still CAD-side intent only: Cubit owns
volume ids, command digest, and actual `.vol` inventory, while build123d keeps
the intended scheme contract tied to the STEP and measurement rows.

Slot363 carries the Slot362 export-artifact rule into build123d.  When the
downstream Cubit scheme trace already names an exported `.vol`, call
`shape_cubit_meshing_scheme_intent_gate(...,
require_downstream_export_output_artifact=True)` and pass the expected
`export_output_artifact_id`, `export_output_digest`, and `export_output_path`.
Then pass that result into the final `shape_cad_handoff_manifest_gate(...)` as
`cubit_meshing_scheme_handoff`.  This rejects a fresh build123d STEP package
that accidentally reuses an old Cubit `.vol` digest, even when the role-to-
scheme mapping and command fragments still look correct.

For high-order curvilinear hex or mixed-mesh work, run
`shape_curvilinear_mesh_intent_gate(...)` before handing the CAD rows to the
Cubit curvilinear mesh manifest (`cubit_curvilinear_handoff`).  build123d owns
the CAD intent, `geometry_id`, role labels, and mass properties; Cubit owns
order, curving, CAD projection error, Jacobian/quality evidence, and `.vol`
export.  The row should say `role="hex_region"` and
`mesh_route="cubit_hex_or_mixed_path"`.  If the Cubit curvilinear manifest is
already available, the build123d gate also requires
`projection_error_within_tolerance` and `negative_jacobian_count_zero` to be
true.  Slot323 also lets this gate consume
`cubit_mixed_order_series_inventory_gate`: when a Cubit order-series gate is
attached, it must be `ok`, keep volume/surface topology invariant, keep
`cubit_hex_or_mixed_path`, and include a non-curved first-order inventory even
if later orders add `curvedelements`.  Do not let the tet-only Netgen education
path enter this handoff by accident.

Before treating a build123d CAD package as ready for Cubit/Coreform headless
meshing, bind the CAD rows to the installed mesh-environment replay gate with
`shape_mesh_environment_handoff_gate(...)`.  This is the build123d-side bridge
to `cubit_headless_installation_route_gate`: build123d records volume, area,
bbox, `geometry_id`, and `mesh_route`, while the Cubit gate records installed
version, binary discovery, `-nographics -batch`, no-GUI-daemon policy, and
whether a newer release note is only a watchlist.  Never claim a live mesh
feature from a release-note version that is not installed and replayed.
Slot227 extends this bridge with Cubit version-probe provenance: when the
downstream environment gate records `license_status="ValidStudent"` and a
synchronous `coreform_cubit.com -version` command, build123d should carry those
fields through as downstream environment evidence.  They are not CAD evidence
and should not be mixed into the volume/area/bbox pass condition.

Slot355 carries the Slot354 console-binary rule into build123d handoff: the
downstream environment gate must report `binary_path_is_console_com=True` and
`version_probe_uses_recorded_binary=True` before a CAD package is treated as
ready for Coreform meshing.  Reject `coreform_cubit.exe` GUI-launcher evidence,
or a `.com -version` probe that was run against a different path, even when the
build123d volume, area, and bbox rows are already clean.

After the volume or mass-property crosscheck passes, run
`shape_cad_route_source_contract_gate(...)` before promoting the package to the
Cubit/Coreform hex or mixed-mesh lane.  The row should say that it was authored
by build123d/OCCT (`authoring_source` or `source_kind`), carry a stable
`geometry_id`, include volume/area/bbox, and route to
`mesh_route="cubit_hex_or_mixed_path"`.  The external crosscheck summary should
show both a Cubit/Coreform-style source and another external CAD source group.
This gate is intentionally stricter than a pure volume check: a tet-only Netgen
route can be valid for education, but it should not be silently reused as the
Cubit hex/mixed solver-ready path.

For multi-body STEP round trips, run `shape_name_identity_gate(...)` before
trusting volume/area/bbox rows.  It compares the named-shape multiset and
rejects missing, extra, duplicate, or unnamed imported solids.  This catches a
common assembly failure mode: a source can contain every reference row within
volume tolerance while also carrying an extra body that would silently enter a
mesh or solver.

After the name identity gate, run `shape_role_metadata_gate(...)` on a small
row contract such as
`{"name": "core", "role": "magnetic_core", "material": "electrical_steel"}`.
Volume equality proves the body survived; role/material metadata proves the
body is still solver-ready.  This is intentionally independent from STEP
entity naming because Cubit, other CAD kernels, Netgen, and downstream scripts may expose
labels differently.  Keep the source-of-truth metadata row next to the
build123d assembly and require the expected names, roles, and materials before
meshing.

For CAD that will enter the Cubit mixed hex+pyramid+tet lane, also run
`shape_transition_role_metadata_gate(...)`.  The build123d side keeps the
solver handoff intent: one row with role `hex_region`, one with role
`mesh_transition`, and one with role `tet_region`; the transition row must have
`transition_kind` set to `"pyramid"` and `connects_roles` containing
`["hex_region", "tet_region"]`.  This is a CAD-side contract only: Cubit later
creates the actual pyramid transition elements and the `.vol` inventory gate
checks that they survived export.  When a downstream mixed `.vol` contract
also requires quad and triangle surface families, pass
`required_surface_kinds=("quad", "triangle")` and record
`expected_surface_kinds=["quad", "triangle"]` on the transition row so the CAD
package and mesh package share the same surface-family intent.

Continuous-loop slot107 (2026-06-29): a build123d coaxial annular sleeve was
checked across analytic/build123d, build123d STEP reimport, and headless Cubit
STEP import with `shape_mass_property_crosscheck_summary(..., rtol=1e-4)`.
The Cubit volume rel error was `3.693299710979559e-5`, while surface area and
bbox matched within the gate.  Use this pattern when a later external CAD or Cubit import
can provide area/bbox rows; append that source as `{"external_cad": rows}` or
`{"cubit": rows}` instead of inventing a separate one-off checker.

Continuous-loop gate (2026-06-29): a centered
`Box(4, 3, 2) - Cylinder(r=0.4)` body passed the analytic mass-property gate,
STEP export, and headless Coreform Cubit 2025.12 import with the same
`{"name": "box_hole", "volume": 22.994690350851265}` row.  The external CAD
volume crosscheck reported `max_volume_rel_error = 0.0`.  On Windows, prefer
`coreform_cubit.com -nographics -batch script.py` for captured headless checks;
`coreform_cubit.exe` can behave like a launcher and return before a batch script
has actually executed.

Heavier continuous-loop gate (2026-06-29): an L bracket formed by fusing two
boxes, subtracting their overlap once, then cutting two through holes passed the
same STEP -> Cubit volume check with
`{"name": "l_bracket_two_holes", "volume": 2.8982123980236905}` and
`max_volume_rel_error = 1.5322866265870984e-16`.  This is a better regression
than a single box-hole body because it catches boolean union/overlap accounting
and multiple-hole subtraction before the geometry enters the mesh pipeline.

Boss-and-hole continuous-loop gate (2026-06-29): a mounting plate with a raised
cylindrical boss, one central through-hole, and four corner through-holes passed
the same analytic -> build123d -> Cubit STEP import volume contract via
`mounting_plate_boss_reference_row(...)`.  The reference row was
`{"name": "mounting_plate_boss_five_holes", "volume": 12.786811880091562}`;
build123d measured `12.78681188009156`, Cubit measured
`12.786811880091562`, `max_volume_rel_error = 1.3892101143412853e-16`,
surface-area rel error `0.0`, and bbox size abs error `0.0`.  Record
`min_edge_over_characteristic` along with volume; a CAD body can be valid but
still mesh-hostile if tiny features slip below the meshability threshold.

Curved STEP round-trip gate (2026-06-29): a stepped cylindrical spacer with a
central bore and four bolt holes matched the analytic and build123d/OCCT volume
exactly (`4.8536349860900865`), while headless Cubit STEP import measured
`4.853663401216389` (`rel_error = 5.854366888206992e-6`).  This is acceptable
for an external CAD-kernel round trip, but it would fail an over-strict
`1e-6` gate.  Use a two-level policy: analytic/build123d checks can stay near
`1e-12`, but curved boolean STEP handoff to another CAD kernel should use
`shape_volume_crosscheck_summary(..., rtol=1e-5)` and also record surface area,
bbox, and `min_edge_over_characteristic`.

Fixture/terminal-plate continuous-loop gate (2026-06-29): a keyed terminal plate
with two raised bosses, a rectangular window, an edge key slot, two boss holes,
and two mirrored mounting holes passed the same analytic -> build123d -> external
CAD volume contract via `keyed_terminal_plate_reference_row(...)`.
The reference row was
`{"name": "keyed_terminal_plate_two_bosses", "volume": 9.364087557965556}`;
build123d and the external CAD import both measured `9.364087557965554`, with
`max_volume_rel_error = 1.8969887118250976e-16`, surface-area rel error
`3.4826588433543787e-16`, bbox size abs error `0.0`, and
`min_edge_over_characteristic = 0.05`.  This is the recommended pattern for
motor terminal boards, fixture plates, and sensor brackets: decompose each
boolean feature into a visible volume term before trusting the downstream mesh
or solver path.

Flanged sleeve continuous-loop gate (2026-06-29): a coaxial flanged sleeve with
a central bore, raised hub, and four flange bolt holes extends the same pattern
to bearing seats, motor fixtures, and shaft-interface hardware.  Use
`flanged_sleeve_reference_row(...)` to expose flange-annulus, hub-annulus, and
bolt-hole terms before STEP handoff.  The reference row was
`{"name": "flanged_sleeve_four_bolt_holes", "volume": 5.085955762823052}`;
build123d/OCCT measured `5.085955762823052`, while the external CAD import
measured `5.085958320184421` (`max_volume_rel_error =
5.028278267134254e-7`).  This is below a `1e-6` round-trip gate but above an
over-strict `1e-7` gate, so keep analytic/build123d checks tight and external
curved STEP volume checks at a tolerance that reflects CAD-kernel healing.

Coax annular sleeve continuous-loop gate (2026-06-29): a plain hollow cylinder
is the CAD companion to the coaxial C/R teaching gate.  Use
`coax_annular_sleeve_reference_row(inner_radius, outer_radius, height)` before
promoting a cable shield, winding insulation, or busbar sleeve capacitance into
an equivalent-circuit table.  The verified slot row was
`{"name": "coax_annular_sleeve", "volume": 38.453094079939064}` for
`r_in=0.9`, `r_out=2.1`, `height=3.4`; build123d/OCCT matched the analytic
volume, while headless Cubit STEP import measured `38.451673891926546`
(`max_volume_rel_error = 3.693299710979559e-5`) and preserved one volume with
four analytic surfaces.  Use a `1e-4` external-CAD volume gate for this curved
annular STEP round trip, while keeping the analytic/build123d gate at `1e-12`.

Ribbed busbar / heat-sink continuous-loop gate (2026-06-29): a rectangular
base plate with straight raised ribs and four bolt holes outside the fin band
extends the same volume contract to motor terminals, conduction-cooled busbars,
and heat-spreader fixtures.  Use
`ribbed_busbar_heat_sink_reference_row(...)` to expose the base, straight-rib,
and base-hole terms before STEP handoff.  The reference row for the continuous
slot is
`{"name": "ribbed_busbar_heat_sink_four_holes", "volume": 13.617497357233166}`.
Keep bolt holes outside the fin footprint when you want the analytic volume to
stay readable; if a hole cuts a rib, make that overlap term explicit before
trusting the CAD round trip.

Three-phase busbar / snubber-plate continuous-loop gate (2026-06-29): a
motor-drive plate with three raised phase terminal tabs, two raised snubber
component pads, and four mounting holes extends the same volume contract to
drive-protection hardware.  Use
`three_phase_busbar_snubber_plate_reference_row(...)` to expose the base,
phase-tab, snubber-pad, and mount-hole terms before STEP handoff.  The verified
slot row was
`{"name": "three_phase_busbar_snubber_plate", "volume": 12.30740531929534}`;
build123d measured `12.307405319295338`, headless Cubit measured
`12.307405319295343`, and the Cubit import preserved one volume, 35 surfaces,
and bbox size `[9.0, 3.6, 0.8]`.  This is a compact public-safe bridge from
motor-control snubber topics to CAD: before debating EMI or switching behavior,
make the terminal/snubber geometry measurable and repeatable.

RCD snubber heat-spreader continuous-loop gate (2026-06-29): a ribbed base
plate with two raised snubber pads and four mounting holes extends the same
contract to drive-protection and thermal hardware.  Use
`rcd_snubber_heat_spreader_reference_row(...)` to expose base, straight-rib,
snubber-pad, and mount-hole terms.  The verified slot row was
`{"name": "rcd_snubber_heat_spreader", "volume": 15.52205629192717}`;
build123d measured `15.522056291927165`, headless Cubit measured
`15.522056291927173`, and the Cubit import preserved one volume, 45 surfaces,
and bbox size `[10.0, 4.0, 0.77]`.  Keep snubber pads outside the rib band
unless an explicit pad-rib overlap term is added; the first slot attempt caught
a `0.114` volume mismatch from a pad sitting on the edge rib.  This is a useful
CAD-learning gate: readable analytic decomposition should fail early when the
physical feature layout no longer matches the algebra.

RCD capacitance sweep design-table gate (slot99): when a public motor-drive
lesson varies snubber capacitance to reduce overshoot, keep the electrical
value as explicit metadata next to the CAD variant instead of inferring it from
pad area.  Use `rcd_snubber_capacitance_sweep_rows([0.047, 0.10, 0.22],
[1.05, 1.25, 1.55])`, then audit it with
`shape_parameter_sweep_summary(..., parameter_key="capacitance_uF",
metric_keys=("volume", "snubber_pad_volume"))`.  This produces design-table
rows whose capacitance, pad length, snubber-pad volume, and total heat-spreader
volume stay together before the row is passed to circuit, thermal, Cubit, or
external CAD validation.

Thermal Robin cooling plate continuous-loop gate (2026-06-29): a base plate
with straight cooling fins, two raised device pads, and four base-only mounting
holes connects the CAD volume contract to conduction/convection teaching
examples.  Use `thermal_robin_cooling_plate_reference_row(...)` to expose base,
straight-fin, device-pad, and mount-hole terms before applying a Robin boundary
or exporting to a mesh tool.  The verified slot row was
`{"name": "thermal_robin_cooling_plate", "volume": 15.11290974078757}`;
build123d measured `15.112909740787572`, headless Cubit measured
`15.112909740787561`, and the Cubit import preserved one volume, 40 surfaces,
and bbox size `[9.0, 4.5, 0.85]`.  Keep fins, pads, and holes disjoint unless
an explicit overlap term is added.  For Coreform Cubit batch scripts launched
with `coreform_cubit.com -nographics -batch`, avoid multi-line dict literals in
the playback file; Cubit evaluates the file line-by-line in this mode, so write
JSON records either as one-line dict assignments or by building the dictionary
incrementally.

Motor-housing thermal handoff gate (2026-07-11):
`build123d_motor_housing_thermal_reference` returns the analytic multi-body
volume, total separate-body surface area, body count, and curved-STEP
tolerances for a cylindrical sleeve plus radial cooling fins.  The verified
42/50/90 mm sleeve with eight 12 x 3 x 90 mm fins has nine bodies, volume
`234019.097373788 mm^3`, and area `78825.19872953116 mm^2`.  Headless Cubit
measured `233997.78602906506 mm^3` and the same area to `1.4e-14` relative;
use the recorded `1e-4` curved-STEP volume tolerance and exact body-count gate.
Keep the bodies separate until thermal contact/tie semantics are explicit.

V-type IPM rotor-coupon continuous-loop gate (2026-06-29): a rectangular
lamination coupon with two mirrored angled magnet pockets and a central bore
is a readable public-safe proxy for IPM rotor CAD before a full rotor sector.
Use `v_type_ipm_rotor_coupon_reference_row(...)` to expose the coupon,
two-pocket, and bore terms before STEP handoff.  The verified reference row is
`{"name": "v_type_ipm_rotor_coupon", "volume": 13.238339620676824}`.  Keep the
magnet pockets fully inside the coupon, clear of the bore, and clear of each
other; otherwise the analytic volume must include overlap terms and is no
longer a simple pre-FEM gate.

Use the full `shape_measurement_health_summary(...)` only when the other CAD
side also supplies area and bounding boxes.  Keep private tool provenance in
the private lane; public artifacts should describe this as an external CAD
volume check.

## Related topics
- `cubit_rosetta` — downstream meshing and label handoff
- `cae_guidelines` — clean-geometry rules for meshing

The companion mcp-server-cubit has the matching
`scripting_lab_policy` / `scripting_build123d_crossref` topics.
"""

CUBIT_ROSETTA = """# Meshing and label handoff from CAD

## What has NO build123d equivalent (keep `.jou`!)

- `imprint all` / `merge all` — build123d doesn't expose multi-body
  shared-topology operations; it uses OCCT's Compound model directly.
  If a design needs imprinted+merged faces for conformal meshing with
  hex, **stay in Cubit**.
- `mesh volume N`, `scheme tetmesh`, `size ...`, `interval N` —
  meshing is Netgen's job downstream. Pass `maxh=...` to
  `OCCGeometry(...).GenerateMesh(maxh=maxh)`.
- `block 1 volume all`, `sideset 1 surface X`, `nodeset 1 curve Y` —
  use build123d labels + Compound children + the
  `run_pipeline_multi` bridge that maps region labels to checked Netgen
  `.vol` materials. Specify and check boundary labels separately.
  Save the authoritative solver mesh as native `.vol` and validate its label
  contract. For derived MSH 4.2 post output, use the existing
  `radia.gmsh_post_export.GmshPostExport.WriteMesh` or `.write` exporter;
  the generic Netgen multi-format exporter is not the post-format contract.
- Cubit APREPRO variables (`{var = 10}`) — use plain Python variables.

## Decision help

Keep shared-topology and meshing commands in the downstream mesher.
Use upstream build123d-mcp skills for CAD modeling syntax.
"""


EXAMPLES_LAB_PATTERNS = """\
# Lab-domain CAD patterns (build123d)

Parametric archetypes for the research lab's three application
domains: induction heating (IH), accelerator magnets, and magnetic
levitation, plus PEEC filament CAD. Each pattern is tet-pipeline
friendly (build123d → Netgen → checked `.vol` → solver, with derived MSH 4.2
for Gmsh post-processing). Hex-required designs (e.g.,
large-scale Radia hex workpieces) stay in Cubit — see
`lab_policy`.

## IH coil archetypes

### 1. Single-turn ring coil (simplest)

```python
from build123d import Cylinder, Pos

r_in, r_out, h = 22.0, 28.0, 10.0   # mm
coil = Cylinder(radius=r_out, height=h) - Cylinder(radius=r_in, height=h)
coil.label = "coil"
```
Use: low-frequency IH concept demos, circuit-extraction sanity checks.

### 2. Helical multi-turn coil (realistic IH / inductor)

Run the coil script with upstream build123d-mcp:
```python
import math
from build123d import BuildSketch, Rectangle, Plane, loft

R, pitch, n_turns = 30.0, 6.0, 5.0    # mm
w, h = 3.0, 3.0                        # cross-section
n_sec = int(n_turns * 12) + 1
sketches = []
for i in range(n_sec):
    t = i / (n_sec - 1)
    angle = 2 * math.pi * n_turns * t
    z = pitch * n_turns * t
    cx, cy = R * math.cos(angle), R * math.sin(angle)
    dx, dy, dz = (
        -R * math.sin(angle) * 2 * math.pi * n_turns,
         R * math.cos(angle) * 2 * math.pi * n_turns,
         pitch * n_turns,
    )
    norm = math.sqrt(dx*dx + dy*dy + dz*dz)
    tangent = (dx/norm, dy/norm, dz/norm)
    x_dir = (tangent[1], -tangent[0], 0)
    x_norm = math.hypot(x_dir[0], x_dir[1]) or 1.0
    x_dir = (x_dir[0]/x_norm, x_dir[1]/x_norm, 0)
    plane = Plane(origin=(cx, cy, z), x_dir=x_dir, z_dir=tangent)
    with BuildSketch(plane) as sk:
        Rectangle(w, h)
    sketches.append(sk.sketch)

coil = loft(sketches); coil.label = "coil"
```
Use: IH inductor field solve, PEEC filament extraction (feed the
centerline path to `section_along_path` tool).

### 3. Pancake coil (flat spiral)

```python
import math
from build123d import BuildSketch, BuildLine, Spline, make_face, Plane, extrude

R0, dR_per_turn, n_turns, track_w, thickness = 5.0, 2.5, 6, 1.5, 1.0
n_pts = 400
pts = []
for i in range(n_pts):
    t = i / (n_pts - 1) * n_turns
    r = R0 + dR_per_turn * t
    ang = 2 * math.pi * t
    pts.append((r * math.cos(ang), r * math.sin(ang)))

with BuildLine() as center:
    Spline(*pts)
# Sweep a rectangular cross-section of width track_w along this path,
# then extrude the resulting 2D trace by the PCB thickness.
# (For CAE, a simpler extruded-strip approximation suffices.)
```
Use: PCB-style IH pancakes, wireless power TX/RX coils.

## Accelerator magnet archetypes

### 4. Dipole yoke quarter (BEM-friendly with symmetry)

```python
from build123d import BuildSketch, BuildLine, Line, CenterArc, make_face, Plane, extrude

R_bore, R_outer, L_half = 30.0, 150.0, 200.0   # mm
with BuildSketch(Plane.XZ) as yoke_sk:
    with BuildLine():
        Line((R_bore, 0), (R_outer, 0))
        CenterArc((0, 0), R_outer, 0, 90)
        Line((0, R_outer), (0, R_bore))
        CenterArc((0, 0), R_bore, 90, -90)
    make_face()
yoke = extrude(yoke_sk.sketch, amount=L_half)
yoke.label = "iron_yoke"
```
Use: Radia dipole field, beam trajectory calculation (scope upper bound
= beam tracking; MBD is out of current scope per `lab_policy`).

### 5. Quadrupole pole tip (quarter model)

```python
# Hyperbolic pole face (simplified by a parabolic approximation
# adequate for initial BEM modeling)
from build123d import BuildSketch, BuildLine, Polyline, make_face, Plane, extrude

aperture, pole_half_width, L_half = 25.0, 30.0, 300.0
with BuildSketch(Plane.XZ) as pole:
    with BuildLine():
        Polyline(
            (aperture, aperture),
            (aperture + pole_half_width, aperture),
            (aperture + pole_half_width, aperture + 50),
            (aperture, aperture + 50),
            close=True,
        )
    make_face()
pole_tip = extrude(pole.sketch, amount=L_half)
pole_tip.label = "pole_tip_q1"
```
Use: quadrupole field modeling, pole shape optimization.

## Halbach segmented PM array

### 6. Halbach ring (labels-per-segment for magnetization direction)

Use the tested generator (no hand-rolled wedge math):

```python
from radia_mcp.build123d.archetypes import halbach_ring, parse_magnetization

# 12-segment DIPOLE Halbach ring (pole_pairs=1 -> uniform transverse bore field)
hb = halbach_ring(r_in=40, r_out=55, h=20, n_segments=12, pole_pairs=1, name="hb")
# each child is a real annular wedge whose label encodes its easy-axis angle:
for seg in hb.children:
    m_deg = parse_magnetization(seg.label)     # e.g. "hb_00_m030000" -> 30.0
    # solver side: M = Br * (cos(m_deg), sin(m_deg), 0)
```

Key idea: each segment's **label encodes the magnetization (easy-axis) angle** via the
canonical ``_m<integer millidegrees>`` suffix, set by the Mallinson law ``alpha_k = (pole_pairs+1)*theta_k`` (so the dipole
array's easy axis advances at TWICE the mechanical angle, a quadrupole at 3x).  The solver (Radia)
recovers it with ``archetypes.parse_magnetization`` and sets the magnetization direction;
``radia_mcp.build123d.pipeline.run_pipeline_multi`` preserves that mapping in
checked Netgen `.vol` materials. Physical groups in derived MSH 4.2 are
post-processing metadata only. The underlying wedge is
``radia_mcp.build123d.modeling.annular_segment`` (full annulus intersected with a pie slice -- robust
for any span); ``polar_array`` tiles it.  See the `parametric_library` topic for the full op +
archetype set.

## PEEC filament CAD

### 7. Variable-cross-section helix for PEEC

Build the tapered sections using the `coil_modeling` recipe. Export the
solid as STEP and save the centerline from the same script. Call
`section_along_path(step_file, path_json)` and feed the per-segment
dimensions into `PEECBuilder.add_connected_segment(...)`.

## Magnetic levitation (scope: CAD + SimMechanics connection)

### 8. EMS attractive-force electromagnet + rail (SimMechanics ready)

```python
from build123d import Box, Cylinder, Pos, Compound

# Electromagnet (C-core)
core_w, core_h, core_d, gap = 60.0, 40.0, 50.0, 5.0
core = (Box(core_w, core_h, core_d)
        - Pos(0, 0, 0) * Box(core_w - 20, core_h - 10, core_d + 2))
core.label = "magnet_core"

# Rail (levitated body)
rail = Pos(0, -(core_h/2 + gap + 10/2), 0) * Box(core_w * 3, 10, core_d)
rail.label = "rail"

levitation = Compound(children=[core, rail])
levitation.label = "maglev_system"
```
Use: Radia force calculation per vertical position → feed to
SimMechanics as a force-vs-displacement table. Scope per lab_policy:
stops at SimMechanics connection (control loop is out of scope).

## Pattern → pipeline fit

| Pattern | Pipeline | Notes |
|---|---|---|
| Single-turn ring | tet, multi-region | `run_pipeline_multi`, label per region |
| Helical coil | tet | single region enough for field; PEEC via section helper |
| Pancake coil | tet | thin; watch min-edge quality |
| Dipole / Quad yoke | tet with symmetry planes | Radia handles quarter model natively |
| Halbach ring | tet, **multi-region** | segment labels drive magnetization |
| Tapered coil (PEEC) | post-solve (no mesh) | PEEC operates on filaments, not FEM mesh |
| Maglev EMS | tet, multi-region | rail + core, fuse or compound |
"""
ASSEMBLIES_AND_COMPOUNDS = """# Assemblies: Compound, naming, STEP round-trip

build123d represents assemblies as `Compound` objects — a tree of
`Shape`s with shared children.  The STEP exporter walks the tree,
preserving labels as block names (critical for Cubit downstream).

## Build a compound

```python
from build123d import (
    BuildPart, Box, Cylinder, Compound, Location, Mode, export_step,
)

with BuildPart() as magnet:
    Box(20, 20, 10)
    magnet.part.label = "magnet"

with BuildPart() as pole:
    Box(30, 30, 5, align=(0.5, 0.5, 0))
    pole.part.label = "pole"
pole.part.locate(Location((0, 0, 10)))

with BuildPart() as air:
    Box(100, 100, 100, align=(0.5, 0.5, 0))
    with BuildPart(mode=Mode.SUBTRACT) as _cut:
        Box(20, 20, 10)
    air.part.label = "air"

asm = Compound(children=[magnet.part, pole.part, air.part])
export_step(asm, "asm.step")
```

## Labels matter

Per-part labels (measured with build123d 0.13.0, `export_step` then
`import_step`): `Compound(children=[a, b])` exports `a` and `b` as labelled
STEP children, while `Compound([a, b])` stores the shapes without children and
the readback has no part labels. Read labels back from `compound.children`
(or the tree below it); `compound.solids()` returns the same solids with
empty labels.

In the same export path, placing one shape twice
(`i1 = Pos(...) * base; i2 = Pos(...) * base`) makes the instances share their
underlying shape, and both were exported with the last label assigned. Give instances that need their own names their own
construction, or treat the shared name as an instance group (see
`rebuild_from_reference_step`).

With `children=`, the STEP round-trip preserves `shape.label`.  After `import step "asm.step"`
in Cubit, `block N add volume all; block N name "<label>"` will show
"magnet", "pole", "air". Solver material and boundary names must satisfy the
canonical label contract (`^[a-z][a-z0-9_]*$`); preserving a STEP label does
not by itself certify that contract.

## Reverse: read assembly from STEP

```python
from build123d import import_step
compound = import_step("asm.step")
for child in compound.children:
    print(child.label, child.volume)
```
"""


CAE_WORKFLOW_TIPS = """# CAE workflow tips — getting from build123d to clean hex mesh

## Pipeline (lab standard, 2026-04-19)

```
build123d (Python) → STEP/BREP → Netgen → checked .vol (analysis); MSH 4.2 is derived post-processing output
                                              → ngsolve / radia_ngsolve
                                              → Nastran BDF / other FEA codes
```

One-call handoff:
  * `build123d_to_cubit_hex(script, target_size=1.0)` — build123d →
    STEP → `cubit_mesh_auto` → persistent headless replay.

## Hex-friendly geometry checklist

1. **Prismatic**: extruded 2D sketches sweep to pure hex trivially.
2. **Simple topology**: ≤ 8 surfaces per volume usually sweeps. The
   `cubit_mesh_auto` geometry-split rung (0.16+) auto-webcuts when
   `surfaces/volume > 7`.
3. **Clean edges**: no micro-edges (< 1e-3 of characteristic length);
   `lint_build123d_script` flags fillets/chamfers below threshold.
4. **Coincident faces**: when assembling, rigidly-join parts so
   shared faces are exactly coincident → Cubit's `imprint all;
   merge all` picks them up without tolerance drift.
5. **Named bodies**: set `part.label = "..."` for every region you
   want as a Cubit block.

## Unit convention

build123d default units are **mm**. STEP preserves units. Cubit's
mesh-size command takes the same unit scale, so `volume all size 1.0`
= 1 mm hex edge on a 30-mm-side block = ~30 hexes per edge.

For SI workflows (meters), scale the Cubit side: `volume all size
0.001` = 1 mm for a model drawn in meters. Getting this wrong is
the #1 reason "mesh is too fine / too coarse" calls come in.

## Why build123d over cadquery for this pipeline

1. Builder API is less error-prone in complex assemblies (explicit
   context > chained `Workplane`).
2. First-class `Compound` + labels survive STEP → Cubit better.
"""
PARAMETRIC_LIBRARY = r"""
# Parametric modeling library (radia_mcp.build123d.modeling + .archetypes)

A small, **tested** library of solid-modeller operations and EM-device archetypes -- the parametric
building blocks you would author in a parametric solid modeller, as clean Netgen-meshable build123d
solids with region labels.  Pure build123d (no radia_mcp dependency at runtime), so they import as a
library or run through upstream build123d-mcp.

## CAE preparation and measurement

| helper | what it makes |
|---|---|
| `shape_envelope_row(shapes, margin)` / `enclosing_box(...)` | union bbox report and labelled outer box for air/void domains |
| `enclosure_clearance_row(enclosure, inner_shapes)` / `enclosure_difference_region(...)` | bbox clearance + `outer - inner` void-region helper for boolean-disjoint multi-region meshes |
| `shape_measurement_rows(...)` / `shape_measurement_comparison_summary(...)` | JSON-friendly volume/area/topology/bbox rows and external-kernel comparison for STEP round-trip validation |

## archetypes -- EM devices (composed from the ops)

| helper | device |
|---|---|
| `cylindrical_magnet(radius, h, m_angle_deg)` / `block_magnet(length, width, h, m_angle_deg)` | a PM primitive, easy-axis angle in the label |
| `halbach_ring(r_in, r_out, h, n_segments, pole_pairs=1)` | segmented Halbach PM ring; per-segment easy axis = Mallinson `(pole_pairs+1)*theta` |
| `pole_tip(base_width, tip_width, height, depth)` | trapezoidal shaped pole piece |
| `c_core(width, height, depth, leg, gap)` | C-shaped electromagnet yoke with a pole gap |
| `multipole_yoke(n_poles, r_bore, pole_len, pole_width, yoke_thickness, depth)` | n-pole iron yoke (dipole/quad/sextupole) + return ring |
| `h_dipole(width, height, depth, leg, pole_width, gap)` | H-frame dipole yoke (window frame + 2 poles + gap) |
| `solenoid(r_in, r_out, h)` / `helmholtz_pair(r_in, r_out, h, separation)` | solenoid bundle / coaxial coil pair |
| `cos_theta_dipole(radius, conductor_w, conductor_h, length, n_per_half)` | cos-theta winding (arcsin-spaced axial bars -> pure dipole) |
| `litz_wire(n_strands, strand_radius, bundle_radius, length, pitch)` | Litz wire: n twisted helical strands, each a separate conductor region for AC-loss (skin/proximity) analysis (`litz_packing_radius` for single-layer packing) |
| `litz_single_layer_metrics(n_strands, strand_radius, strand_gap=0, serving_thickness=0)` | round Litz pre-CAD design table: centre radius, bare/served envelope, copper area, fill factors |
| `e_core(width, height, depth, leg_width, back_thickness)` | E-core transformer / inductor (back spine + 3 legs + 2 windows) |
| `slotted_stator(r_bore, r_yoke, n_slots, slot_depth, slot_span_deg, h)` | motor stator lamination (toothed ring); feeds the AGE solver |
| `spm_rotor(r_shaft, r_rotor, n_poles, magnet_thickness, magnet_span_deg, h)` | surface-PM rotor (iron hub + radial alternating-N/S magnets, easy axes in the labels) |
| `magnetization_map(compound, Br)` | close the loop: PM region labels -> `{label: (Mx, My)}` for the solver |

`slotted_stator` + `spm_rotor` compose a full PMSM cross-section in build123d that drops straight into
the AGE rotating-machine solver (`radia_ngsolve.airgap_motor_workflow`), including the hysteresis-coupled
sweep -- so the geometry, magnetization labels, and field/torque solve share one parametric source.
Verified end-to-end in `validation_test/radia_mcp/test_build123d_pmsm_field.py`: a `spm_rotor` -> `magnetization_map` ->
AGE solve makes an air-gap field whose ring-harmonic spectrum peaks at the pole-pair number `n_poles/2`
(with the 3rd space harmonic next), i.e. the rotor archetype produces the correct multipole field.

GEOMETRY -> FIELD is gated for all three lab domains: **accelerator** (Halbach dipole uniform bore
field / quadrupole null centre -- test_build123d_halbach_field), **motor** (spm_rotor n-pole air-gap
field -- test_build123d_pmsm_field), and **coil / induction heating** (helmholtz_pair uniform centre
field = (4/5)^1.5 mu0 NI/R, read back from the geometry -- test_build123d_coil_field).

The magnetization convention is verified end-to-end against physics in
`validation_test/radia_mcp/test_build123d_halbach_field.py`: a `halbach_ring` -> `magnetization_map` -> 2D A_z PM solve
gives a UNIFORM transverse bore field of `Br*ln(r_out/r_in)` (dipole), and a quadrupole Halbach
(`pole_pairs=2`) a field that grows from a null centre.  (A swept saddle coil is future work -- the
closed-path sweep is fragile in the OCCT kernel; use `cos_theta_dipole` for transverse-field windings.)

## Region labels & magnetization (the solver hand-off)

build123d keeps region labels on a Compound's **`.children`** (NOT on the flattened `.solids()`, which
drops them).  PM regions encode their easy-axis angle in the label via `archetypes.magnetization_tag`
(`"{name}_{i:02d}_m{millidegrees:06d}"`, e.g. `"pm_00_m045000"`). The suffix
encodes the angle modulo 360 degrees rounded to three decimal places, as
an integer number of millidegrees. `archetypes.parse_magnetization` returns
degrees; convert to radians before forming `M = Br*(cos(alpha), sin(alpha), 0)`.
`run_pipeline_multi` carries these canonical names to checked Netgen `.vol`
materials and its versioned label contract. Derived MSH 4.2 physical groups
serve post-processing, never the solver hand-off.

```python
from radia_mcp.build123d.modeling import annular_segment, polar_array, assembly, tube
from radia_mcp.build123d.archetypes import halbach_ring, c_core, parse_magnetization

hb = halbach_ring(40, 55, 20, 12, pole_pairs=1, name="pm")     # dipole Halbach
yoke = c_core(120, 90, 60, 18, 26, name="yoke")
machine = assembly(*hb.children, yoke, tube(10, 18, 40, "coil"), label="device")
mags = {seg.label: parse_magnetization(seg.label) for seg in hb.children}
```

Validated: validation_test/radia_mcp/test_build123d_modeling.py, validation_test/radia_mcp/test_build123d_archetypes.py (analytic volumes,
OCCT-valid, region labels, Netgen-meshable, Mallinson easy axes). The reusable
checked Netgen `.vol` pipeline and derived MSH 4.2 post exporter
live in `radia_mcp.build123d.pipeline`; the executable validation corpus lives in
`validation_test/build123d_netgen_gmsh_flow/`, with result-saved notebooks and JSON archives under
`docs/build123d_netgen_gmsh_flow/`.
"""


REBUILD_FROM_REFERENCE_STEP = """# Rebuilding a reference STEP in build123d

Goal: a parametric build123d model whose STEP readback matches a reference
STEP from another CAD system, so the model can be edited and compared.

## Read the reference first
- Measure each solid: volume, centroid, bounding box, and face counts per
  surface type (plane, cylinder, cone, torus, B-spline).
- build123d 0.15 can read `Face.radius` on a cylinder stored as a trimmed
  surface (`Geom_RectangularTrimmedSurface`). Use the OCCT adaptor for
  additional analytic data such as the cylinder axis or cone semi-angle.

Call only the accessor that matches the surface type; the others raise
`Standard_NoSuchObject`.

```python
from build123d import GeomType
from nanocct.BRepAdaptor import BRepAdaptor_Surface

s = BRepAdaptor_Surface(face.wrapped)
if face.geom_type == GeomType.CYLINDER:
    c = s.Cylinder()   # .Radius(), .Axis().Location(), .Axis().Direction()
elif face.geom_type == GeomType.CONE:
    c = s.Cone()       # .RefRadius(), .SemiAngle(), .Apex()
elif face.geom_type == GeomType.TORUS:
    c = s.Torus()      # .MajorRadius(), .MinorRadius(), .Location()
```

- Skip parts whose surfaces are mostly B-splines (knurls, vendor models);
  rebuild the analytic parts and say which parts were left out.

## Revolved parts: one (r, z) profile
Draw the profile with `BuildSketch(Plane.XZ)` and revolve it about `Axis.Z`.
Two traps when filleting profile corners:
- `sk.vertices()` inside the sketch are in the sketch's local frame
  (Z == 0); the profile's z is the local Y. Selecting by `.Z` ties every
  vertex, and the tie is broken by vertex order, so a fillet can land on a
  different corner from run to run.
- A 2D `fillet` replaces the sketch face. Select vertices again after each
  call instead of reusing an earlier list.

```python
with BuildSketch(Plane.XZ) as sk:
    with BuildLine():
        Polyline(*profile_rz, close=True)
    make_face()
    pick = lambda r, z: min(sk.vertices(), key=lambda v: (v.X - r) ** 2 + (v.Y - z) ** 2)
    fillet(pick(r_head, 0.0), head_fillet)
    fillet(pick(r_neck, z_neck), neck_fillet)   # picked after the first fillet
body = revolve(sk.sketch, Axis.Z)
```

## Tapered pockets and drafted walls
Measured with build123d 0.15 on a planar L-shaped outline with one
re-entrant corner (other outlines may behave differently; check yours):
- With `dir=(0, 0, 1)`, the tapered extrusion went in +Z for both outline
  windings. Check the bounding box to confirm the direction.
- Both tapered extrusions had planar faces and kept the re-entrant corner sharp.
- `loft([lower, upper], ruled=True)` between the outline and its inset gave
  B-spline side faces, not planes, so face counts by type did not match a
  planar reference.

For planar sides and sharp corners, build the solid from its faces:

```python
import math
from build123d import Face, Shell, Solid, Vector, Wire


def mitre_inset(points, d):
    # Move every edge of a counter-clockwise polygon inward by d; corners stay sharp.
    lines = []
    for (x0, y0), (x1, y1) in zip(points, points[1:] + points[:1]):
        ux, uy = x1 - x0, y1 - y0
        n = math.hypot(ux, uy)
        lines.append(((x0 - d * uy / n, y0 + d * ux / n), (ux, uy)))
    out = []
    for (p, u), (q, v) in zip(lines[-1:] + lines[:-1], lines):
        t = ((q[0] - p[0]) * v[1] - (q[1] - p[1]) * v[0]) / (u[0] * v[1] - u[1] * v[0])
        out.append((p[0] + t * u[0], p[1] + t * u[1]))
    # An edge that reverses means the inset has passed a collapse. This local check
    # does not detect winding or crossings between nonadjacent edges.
    for (a, b), (c, e) in zip(zip(points, points[1:] + points[:1]), zip(out, out[1:] + out[:1])):
        if (b[0] - a[0]) * (e[0] - c[0]) + (b[1] - a[1]) * (e[1] - c[1]) <= 0:
            raise ValueError(f"inset {d} collapses the outline at edge {a} -> {b}")
    return out


def frustum(bottom, z0, top, z1):
    # Solid between two polygons with matching vertex order; every face is planar.
    if len(bottom) != len(top):
        raise ValueError("bottom and top need the same number of vertices")
    lo = [Vector(x, y, z0) for x, y in bottom]
    hi = [Vector(x, y, z1) for x, y in top]
    for i in range(len(lo)):                     # planar sides need parallel edge pairs
        j = (i + 1) % len(lo)
        if (lo[j] - lo[i]).cross(hi[j] - hi[i]).length > 1e-9 * (lo[j] - lo[i]).length:
            raise ValueError(f"side {i} is not planar: bottom and top edges are not parallel")
    faces = [Face(Wire.make_polygon(lo, close=True)), Face(Wire.make_polygon(hi, close=True))]
    for i in range(len(lo)):
        j = (i + 1) % len(lo)
        faces.append(Face(Wire.make_polygon([lo[i], lo[j], hi[j], hi[i]], close=True)))
    return Solid(Shell(faces))
```

Caller preconditions, not checked: the outline is a simple polygon in
counter-clockwise order without consecutive collinear edges, and the inset
changes no topology, so the result is again a simple loop (a clockwise outline
grows outward, and a narrow neck can close into crossing edges without any
edge reversing). For `frustum`, the two outlines lie at distinct Z levels and
corresponding vertices run in the same direction.

What the recipe checks: `mitre_inset` raises when an offset edge collapses or
reverses; `frustum` raises on unequal vertex counts and on a top edge that is
not parallel to its bottom edge, so every side it builds is a planar quad. A
side whose top edge has collapsed to a point (a triangle) is not covered by
this short version. A wall that stays vertical on part of an edge needs its
own inset of 0; the top outline then steps, so the bottom outline repeats that
vertex and that side becomes a triangle.

## Patterned features can differ
A reference built from a pattern may still change one instance (one wall
without draft, one wider gap). Compare every instance, and use the
symmetric-difference pieces to find the one that differs before changing
shared parameters.

## Names, parameters and configurations
- `build123d_run` parameters are finite numbers only. Build names in the
  script (for example from a length parameter).
- Configured parts in the reference often carry the configuration in their
  name (a screw of shank 5, 8 and 12 has three names). Match that name, or
  label matching reports `missing_match`.
- Export with `Compound(children=[...])` so per-part labels reach the STEP
  part tree (`assemblies_and_compounds`).

## Report the symmetric difference, not volume alone
`build123d_diff_shapes` reports, per matched part, the volume delta, the
topology delta and the symmetric-difference volume. A misplaced feature can
keep the volume: the same fillet on another edge at the same radius from the
axis removes the same volume, so the volume delta alone cannot catch it.
Report the symmetric difference and the face counts per type next to it.
These are comparison metrics; the acceptance criterion belongs to the user.

Repeated instances with one label (one shape placed twice) are paired by
centroid when the pairing is unambiguous; otherwise they stay unresolved
with the candidate distances. Single parts whose labels differ are not
paired: rename one side.
"""


_TOPICS = {
    "overview": OVERVIEW,
    "parametric_library": PARAMETRIC_LIBRARY,
    "lab_policy": LAB_POLICY,
    "cubit_rosetta": CUBIT_ROSETTA,
    "examples_lab_patterns": EXAMPLES_LAB_PATTERNS,
    "export_import": EXPORT_IMPORT,
    "cae_guidelines": CAE_GUIDELINES,
    "coil_modeling": COIL_MODELING,
    "coil_from_polyline": COIL_FROM_POLYLINE,
    "polyline_coil": COIL_FROM_POLYLINE,  # alias
    "centerline_coil": COIL_FROM_POLYLINE,  # alias
    "coil_from_points": COIL_FROM_POLYLINE,  # alias
    "frame_sweep": COIL_FROM_POLYLINE,  # alias
    "loft_polyline": COIL_FROM_POLYLINE,  # alias
    "assemblies_and_compounds": ASSEMBLIES_AND_COMPOUNDS,
    "rebuild_from_reference_step": REBUILD_FROM_REFERENCE_STEP,
    "cae_workflow_tips": CAE_WORKFLOW_TIPS,
}


def get_build123d_documentation(topic: str = "overview") -> str:
    """Return knowledge base content for requested topic."""
    key = topic.strip().lower()
    if key == "all":
        return "\n\n".join(_TOPICS.values())
    if key in _TOPICS:
        return _TOPICS[key]
    available = ", ".join(sorted(_TOPICS.keys()))
    return f"Unknown topic '{topic}'. Available: {available}, all"
