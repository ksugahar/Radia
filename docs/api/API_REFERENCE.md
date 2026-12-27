# Radia Python API Reference

Complete reference for Radia Python API.

**Version**: 4.55.0
**Date**: 2026-05-16
**Original ESRF Documentation**: https://www.esrf.fr/home/Accelerators/instrumentation--equipment/Software/Radia/Documentation/ReferenceGuide.html

> Refer to [CHANGELOG.md](../../CHANGELOG.md) for per-release additions / removals
> since v4.6.0.  The PEEC STEP-loading subsystem
> (`coil_from_cad.FilamentsFromSTEP`, classification dispatch, RMF,
> adaptive resampling, cap-centroid anchoring) was overhauled in
> v4.48.2 -> v4.55.0; see
> [docs/peec/PEEC_CONDUCTOR_MODELING_GUIDE.md](../peec/PEEC_CONDUCTOR_MODELING_GUIDE.md)
> for the architectural overview and `radia-mcp peec_inductance(topic=...)`
> for the runnable knowledge layer.

---

## Table of Contents

- [Quick Start](#quick-start)
- [Removed APIs](#removed-apis)
- [Supported Elements](#supported-elements)
- [Geometry Objects](#geometry-objects)
- [Materials](#materials)
- [Solver](#solver)
- [Field Computation](#field-computation)
- [Mesh Import](#mesh-import)
- [NGSolve Integration](#ngsolve-integration)
- [Utilities](#utilities)
- [ESIM VTK Export](#esim-vtk-export)
- [PEEC Solver](#peec-solver)
- [ESIM (Effective Surface Impedance Method)](#esim-effective-surface-impedance-method)

---

## Quick Start

### HDiv-VIM Hexahedral Example

```python
import radia
import numpy as np
import ngsolve as ng
from ngsolve.meshes import MakeStructured3DMesh


MU_0 = 4 * np.pi * 1e-7
cube_size = 1.0
iron_mesh = MakeStructured3DMesh(
    hexes=True, nx=5, ny=5, nz=5,
    mapping=lambda x, y, z: (cube_size * (x - 0.5), cube_size * (y - 0.5), cube_size * (z - 0.5)),
)
iron = radia.SoftIron(iron_mesh, mu_r=1000.0)

ext = radia.BackgroundField(lambda p: [0, 0, MU_0 * 50000])  # B field in Tesla
with ng.TaskManager():
    result = radia.Solve(iron, sources=[ext])
```

### Netgen Mesh Example (HDiv-VIM Workflow)

```python
import radia

# Import NGSolve BEFORE radia modules
from netgen.occ import Box, Pnt, OCCGeometry
from ngsolve import Mesh

# Create tetrahedral mesh
cube = Box(Pnt(-0.5, -0.5, -0.5), Pnt(0.5, 0.5, 0.5))
cube.mat('magnetic')
mesh = Mesh(OCCGeometry(cube).GenerateMesh(maxh=0.3))

# Import to Radia for fixed-magnetization field evaluation.
# Soft-iron and nonlinear magnetic-material solves should use HDiv-VIM /
# reduced-FEM workflows rather than legacy 3-DOF tetrahedral moment paths.
mag_obj = radia.Compound.FromMesh(mesh,
                                magnetization=[0, 0, 0],
                                material_filter='magnetic')
```

---

## Removed APIs

The following APIs have been removed from Radia. Calling them will raise an error.

### Removed Functions

| Removed API | Date | Replacement | Reason |
|-------------|------|-------------|--------|
| `FldUnits()` | — | None needed | Radia always uses meters. No configuration needed. |
| `RlxPre()`, `RlxMan()`, `RlxAuto()` | — | `radia.Solve(obj, prec, maxiter, method)` | Unified solver API |
| `RlxUpdSrc()`, `SetRelaxSubInterval()` | — | `radia.Solve()` | Unified solver API |
| `SetIMASymmetry()`, `BuildIMAMatrix()`, `PreRelax()`, `Image()` | 2026-01-31 | `radia.Solve(image=...)` / `radia.InteractionMatrix(image=...)` | Unified image symmetry parameter |
| `CndLoop`, `CndRecBlock`, `CndLoopFromHelix`, `CplMagCreate`, `CplMagSolve`, `CplMagSetFrequency`, `CndHexahedron`, `CndWire`, `CndSpiral`, `MatSIBC` | 2026-02-13 | `PEECBuilder`; HDiv-VIM / reduced FEM for magnetic cores | Legacy PEEC conductor API |
| `ObjDrwVTK()`, `exportGeometryToVTK()` | — | NGSolve WebGUI / `GmshPostExport` | Old VTK visualization removed |
| `ObjDivMag()`, `ObjDivMagPln()`, `ObjCutMag()` | — | Netgen / Cubit | Mesh operations use external tools |
| `FldVTS()` | 2026-03-22 | NGSolve + `GmshPostExport` | Field visualization removed |
| `beam_tracking` module | 2026-03-22 | `radia.xsuite_bridge` + CERN Xsuite | Old in-tree engine removed; Radia field maps feed Xsuite's spatial Boris integrator through the optional `beam` extra. |
| `radia_pyvista_viewer.py` | — | NGSolve WebGUI | Visualization removed |

### Removed Libraries

| Library | Date | Replacement | Reason |
|---------|------|-------------|--------|
| ExaFMM-t (FMM acceleration, method 3) | 2026-03-06 | HACApK (H-matrix) | FMM removed from repo |
| `GmshBuilder` | 2026-03-13 | Cubit plugin (`export gmsh`) | GMSH is visualization-only, not mesh generation |

### Removed Mesh Import Paths

| Removed Path | Status |
|-------------|--------|
| Nastran BDF import (`.bdf` / `.nas`) | **Removed**. Was never a reliable path. |
| Gmsh `.msh` import for geometry creation | **Not supported**. `.msh` is export-only (visualization / other solvers). |

The **only supported mesh input format** for Radia and NGSolve is **Netgen `.vol`**:

```
Cubit → radia.cubit_to_netgen.Build(order) → mesh.Save("mesh.vol") → NGSolve Mesh("mesh.vol") → radia.Compound.FromMesh()
```

---

## Supported Elements

| Element Type | API | Faces | DOF | Use Case |
|--------------|-----|-------|-----|----------|
| **Hexahedron (face charge)** | `Hexahedron()` | 6 quad | 6 | Fixed-magnetization field kernels |
| **Tetrahedron** | `Tetrahedron()` | 4 tri | 3 | Fixed-magnetization geometry import |
| **Wedge/Prism (face charge)** | `Prism()` | 5 | 5 | Fixed-magnetization hybrid meshes |
| **Pyramid (face charge)** | `Pyramid()` | 5 | 5 | Mesh transitions for field evaluation |
| **General** | `ObjPolyhdr()` | custom | 3/5/6 | Arbitrary polyhedra |

**DOF (Degrees of Freedom)**:
- **Face-charge elements**: 6 DOF for hexahedra, 5 DOF for wedge/pyramid (sigma per face)
- **Fixed magnetization elements**: 3-vector magnetization for permanent-field evaluation only.
- Soft-iron and nonlinear magnetic-material solves are HDiv-VIM / reduced-FEM workflows.
- All meshes are expected to be generated externally (Netgen, GMSH, Cubit, etc.)

### Simplified APIs (Recommended)

```python
import radia

# Tetrahedron: just provide 4 vertices (faces auto-generated)
tet_vertices = [[0,0,0], [1,0,0], [0.5,0.866,0], [0.5,0.289,0.816]]
tetra = radia.Tetrahedron(tet_vertices, [0, 0, 1e6])

# Hexahedron: just provide 8 vertices (faces auto-generated)
hex_vertices = [
    [-0.5,-0.5,-0.5], [0.5,-0.5,-0.5], [0.5,0.5,-0.5], [-0.5,0.5,-0.5],  # bottom
    [-0.5,-0.5,0.5], [0.5,-0.5,0.5], [0.5,0.5,0.5], [-0.5,0.5,0.5]       # top
]
hexa = radia.Hexahedron(hex_vertices, [0, 0, 1e6])
```

### Face Topology Constants (for advanced usage)

```python
from netgen_mesh_import import TETRA_FACES, HEX_FACES, WEDGE_FACES, PYRAMID_FACES

# TETRA_FACES (1-indexed) - used internally by Tetrahedron
[[1, 2, 3], [1, 4, 2], [2, 4, 3], [3, 4, 1]]

# HEX_FACES (1-indexed) - used internally by Hexahedron
[[1, 4, 3, 2], [5, 6, 7, 8], [1, 2, 6, 5], [3, 4, 8, 7], [1, 5, 8, 4], [2, 3, 7, 6]]
```

---

## Geometry Objects

### Tetrahedron - Tetrahedral Element (Recommended)

```python
obj = radia.Tetrahedron(vertices, magnetization)
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `vertices` | [[x,y,z], ...] | 4 vertex coordinates |
| `magnetization` | [Mx, My, Mz] | Initial magnetization (optional, default [0,0,0]) |

Creates a tetrahedron with face topology auto-generated internally.

```python
vertices = [[0,0,0], [1,0,0], [0.5,0.866,0], [0.5,0.289,0.816]]
tet = radia.Tetrahedron(vertices, [0, 0, 1e6])

# Without magnetization (for soft magnetic materials)
tet2 = radia.Tetrahedron(vertices)
```

**Vertex ordering**:
- v1, v2, v3: Base triangle (counter-clockwise from below)
- v4: Apex (top vertex)

### Hexahedron - Hexahedral Element (Recommended)

```python
obj = radia.Hexahedron(vertices, magnetization)
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `vertices` | [[x,y,z], ...] | 8 vertex coordinates |
| `magnetization` | [Mx, My, Mz] | Initial magnetization (optional, default [0,0,0]) |

Creates a hexahedron with face topology auto-generated internally.

```python
s = 0.5
vertices = [
    [-s,-s,-s], [s,-s,-s], [s,s,-s], [-s,s,-s],  # bottom face
    [-s,-s,s], [s,-s,s], [s,s,s], [-s,s,s]        # top face
]
hex_obj = radia.Hexahedron(vertices, [0, 0, 1e6])

# Without magnetization (for soft magnetic materials)
hex2 = radia.Hexahedron(vertices)
```

**Vertex ordering**:
```
       v8--------v7
      /|        /|
     / |       / |
    v5--------v6 |
    |  v4-----|--v3
    | /       | /
    |/        |/
    v1--------v2

Bottom (v1-v4): counter-clockwise from below
Top (v5-v8): directly above bottom vertices
```

### ObjPolyhdr - General Polyhedron

```python
obj = radia.ObjPolyhdr(vertices, faces, magnetization)
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `vertices` | [[x,y,z], ...] | 3D vertex coordinates |
| `faces` | [[v1,v2,...], ...] | Face vertex indices (**1-indexed!**) |
| `magnetization` | [Mx, My, Mz] | Initial magnetization |

Use dedicated constructors (`Tetrahedron`, `Hexahedron`, `Prism`, `Pyramid`) when available; reserve `ObjPolyhdr` for custom polyhedra.

```python
vertices = [[0,0,0], [1,0,0], [0.5,0.866,0], [0,0,1], [1,0,1], [0.5,0.866,1]]
wedge = radia.Prism(vertices, [0, 0, 1e6])
```

### BackgroundField - Background Field (Callback)

```python
field_src = radia.BackgroundField(lambda p: [Bx, By, Bz])  # Uniform field
field_src = radia.BackgroundField(callback_function)        # Non-uniform field
```

The callback receives `[x, y, z]` in metres. Return a sequence or array of exactly three finite real components of B in tesla. You can also return a dictionary with `"B"` and optionally `"A"` in tesla-metres. Each value follows the same three-component format.

Requests for B or H use B. Requests for vector potential require A. Requests for magnetic scalar potential raise. Invalid return values and callback exceptions raise during field evaluation and solves.

**Uniform Background Field**:
```python
MU_0 = 4 * np.pi * 1e-7
H_ext = 50000  # A/m
ext = radia.BackgroundField(lambda p: [0, 0, MU_0 * H_ext])  # B = mu_0 * H in Tesla
```

**Non-uniform Background Field** (e.g., quadrupole):
```python
def quadrupole_field(point):
    x, y, z = point
    G = 10.0  # T/m gradient
    return [G * y, G * x, 0]

ext = radia.BackgroundField(quadrupole_field)
```

**IMPORTANT**: The callback returns **B field in Tesla**, NOT H field in A/m.

### Compound

```python
group = radia.Compound([obj1, obj2, ...])
```

### ArcCurrent - Arc/Circular Coil

```python
coil = radia.ArcCurrent(center, radii, angles, height, n_sectors, j_azim)
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `center` | [x,y,z] | Center of the arc/circle |
| `radii` | [r_min, r_max] | Inner and outer radii |
| `angles` | [phi_min, phi_max] | Start and end angles (rad) |
| `height` | float | Height of the coil cross-section |
| `n_sectors` | int | Number of azimuthal sectors |
| `j_azim` | float | Azimuthal current density (A/mm^2) |

```python
import numpy as np

# Full circular coil (R=50mm, thin cross-section)
center = [0, 0, 0]
radii = [49.5, 50.5]  # 1mm radial width
angles = [-np.pi, np.pi]  # Full circle
height = 1.0  # 1mm height
j_azim = 1000.0  # A/mm^2 (equivalent to 1000A total current)

coil = radia.ArcCurrent(center, radii, angles, height, 100, j_azim)
B = radia.Field(coil, 'b', [0, 0, 50])  # Field on axis at z=50mm
```

**Analytical Method**: Uses elliptic integral formulas for high accuracy.
See [Elliptic Integral Formulas](#elliptic-integral-formulas-for-coils) for details.

### RacetrackCoil - Racetrack Coil

```python
coil = radia.RacetrackCoil(center, radii, lengths, height, n_segments, 'man', 'z', current_density)
```

### FilamentCurrent - Filament Conductor (Line Current)

```python
filament = radia.FilamentCurrent([[x1,y1,z1], [x2,y2,z2], ...], current)
```

**Analytical Method**: Uses Biot-Savart law with closed-form solution.

---

## Materials

### LinearMaterial - Linear Isotropic

```python
mat = radia.LinearMaterial(mu_r)  # relative permeability
obj.mat = mat
```

```python
# Soft iron (mu_r = 1000)
mat = radia.LinearMaterial(1000)
cube.mat = mat
```

### LinearMaterial - Linear Anisotropic

```python
mat = radia.LinearMaterial([mu_r_par, mu_r_perp], [ex, ey, ez])
```

```python
# Easy axis in z-direction
mat = radia.LinearMaterial([5000, 100], [0, 0, 1])
```

### NonlinearMaterial(table=...) - Nonlinear (B-H Table)

```python
mat = radia.NonlinearMaterial(table=BH_data)  # [[H, B], ...] in A/m and Tesla
```

**Input Format**: Industry-standard B-H curve (H in A/m, B in Tesla).
Radia internally converts to M-H using: M = B/mu_0 - H

```python
# B-H curve: [H (A/m), B (T)]
BH_DATA = [
    [0.0, 0.0],
    [100.0, 0.1],
    [200.0, 0.3],
    [500.0, 0.8],
    [1000.0, 1.2],
    [2000.0, 1.5],
    [5000.0, 1.7],
    [10000.0, 1.8],
    [50000.0, 2.0],
    [100000.0, 2.1],
]

mat = radia.NonlinearMaterial(table=BH_DATA)
```

### NonlinearMaterial(formula=...) - Nonlinear (Formula)

```python
mat = radia.NonlinearMaterial(formula=[[ksi1, ms1], [ksi2, ms2], [ksi3, ms3]])
```

Formula: `M = ms1*tanh(ksi1*H/ms1) + ms2*tanh(ksi2*H/ms2) + ms3*tanh(ksi3*H/ms3)`

**Note**: `ksi` here is a **fitting parameter** for the tanh saturation formula (initial susceptibility of each term), not the same as the bulk susceptibility chi = mu_r - 1.

```python
# Steel37 (C<0.13%)
mat = radia.NonlinearMaterial(formula=[[1596.3, 1.1488], [133.11, 0.4268], [18.713, 0.4759]])
```

### Assign a Material

```python
obj.mat = material
```

---

## Solver

### Solve - High-Level API (Recommended)

```python
result = radia.Solve(obj, tolerance, max_iter, method=0)
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `obj` | int | Object or container |
| `tolerance` | float | Convergence threshold (0.001 = 0.1%) |
| `max_iter` | int | Maximum iterations |
| `method` | int | Legacy C++ relaxation method; only `0` = LU is supported |

| Returns | Description |
|---------|-------------|
| `result[0]` | Final residual |
| `result[3]` | Number of iterations |

### Solver Routing

| Model | Route | Call |
|-------|-------|------|
| Mesh-backed soft iron | FEEC HDiv-VIM with its symmetric CG policy | `radia.Solve(system)` |
| Legacy C++ relaxation object | Dense LU | `radia.Solve(obj, 0.001, 100, 0)` |

The old non-symmetric BiCGSTAB and HACApK relaxation methods were retired.
HDiv-VIM owns its own matrix compression, preconditioner, and symmetric linear
solver choices; those are not selected through the legacy `method` integer.

**Iteration counts**:
- Linear materials: 1-2 iterations
- Nonlinear materials: 3-6 iterations (with B-field convergence)

### Nonlinear Convergence (v1.3.15+)

Radia uses **B-field based convergence** (mucal2) for nonlinear materials:

```
rel_change = |B_new - B_old| / B_sat
```

| Parameter | Description |
|-----------|-------------|
| `B_sat` | Saturation magnetization from BH curve |
| `tolerance` | Default 0.0001 (0.01% relative change) |

This method provides fast Newton-Raphson convergence and matches industry-standard solvers.

### Solver Configuration

`radia.SolverConfig` configures the retained nonlinear state used by the legacy
C++ LU relaxation route. The convergence tolerance remains an argument of
`radia.Solve`:

```python
import radia

radia.SolverConfig(
    newton_method=True,
    newton_damping=True,
    newton_damping_max_iter=5,
    newton_damping_min_omega=0.01,
    relax_param=0.0,
    keep_magnetization=False,
)
radia.Solve(grp, 0.001, 100, 0)
```

HDiv-VIM, PEEC, and BEM own their compression, Krylov tolerance, and H-matrix
settings. Pass those settings to the corresponding solver constructor or solve
call; they are deliberately not global `SolverConfig` state.

All `SolverConfig` parameters are optional. Only specified parameters change.

| Keyword | Type | Default | Description |
|---------|------|---------|-------------|
| `relax_param` | float | 0.0 | Under-relaxation (`0` is a full step) |
| `keep_magnetization` | bool | False | Reuse the previous magnetization state |
| `newton_method` | bool | False | Use Newton-Raphson instead of Picard iteration |
| `newton_damping` | bool | True | Enable Newton line-search damping |
| `newton_damping_max_iter` | int | 5 | Maximum line-search iterations |
| `newton_damping_min_omega` | float | 0.01 | Minimum damping factor |
| `b_input_newton` | bool | False | Enable supported B-input hysteresis stepping |
| `b_input_hantila` | bool | False | Enable Hantila B-input stepping |
| `hantila_alpha` | float | 0.0 | Hantila polarization parameter (`0` selects automatic scaling) |
| `hantila_relax` | float | 0.0 | Hantila under-relaxation (`0` is a full step) |

Unknown or retired keywords fail with `ValueError`; in particular,
`hacapk_eps`, `hacapk_leaf`, `hacapk_eta`, `hmatrix_eps`, and `bicgstab_tol`
are not accepted here.

### GetSolverConfig

```python
config = radia.GetSolverConfig()
```

The returned dictionary contains the same retained nonlinear state:

| Key | Type | Description |
|-----|------|-------------|
| `relax_param` | float | Under-relaxation coefficient |
| `keep_magnetization` | bool | Magnetization-state reuse enabled |
| `newton_method` | bool | Newton-Raphson enabled |
| `newton_damping` | bool | Newton damping enabled |
| `newton_damping_max_iter` | int | Maximum line-search iterations |
| `newton_damping_min_omega` | float | Minimum damping factor |
| `b_input_newton` | bool | B-input Newton stepping enabled |
| `b_input_hantila` | bool | Hantila B-input stepping enabled |
| `hantila_alpha` | float | Hantila polarization parameter |
| `hantila_relax` | float | Hantila under-relaxation |

```python
config = radia.GetSolverConfig()
print(config["relax_param"])
print(config["newton_method"], config["newton_damping"])
```

---

## Parallelization (TaskManager)

Radia uses NGSolve's TaskManager for all parallelism. There is no OpenMP dependency.

### Thread Control

Thread count is determined by the TaskManager (default: all available cores).

```python
import ngsolve
ngsolve.SetNumThreads(8)  # Set thread count BEFORE solving
```

**Import order**: `import radia` before `import ngsolve`. Radia's `__init__.py`
imports ngsolve internally for DLL resolution (ngcore.dll), which initializes the
TaskManager.

### Solver-Specific Parallelization

| Solver | Method | Parallelization |
|--------|--------|-----------------|
| LU (method=0) | MKL `dgesv_` | `SuspendTaskManager` + `MKLThreadGuard` (MKL multi-threading) |
| HDiv-VIM | Symmetric CG with its selected preconditioner | Caller-owned NGSolve `TaskManager` plus native C++ kernels |

### GetSolveStats - Query Solve Statistics

```python
stats = radia.GetSolveStats()
```

Returns a dictionary after `radia.Solve()`:

| Key | Type | Description |
|-----|------|-------------|
| `'t_matrix_build'` | float | Matrix construction time [s] |
| `'t_linear_solve'` | float | Linear solver time [s] |
| `'t_lu_decomp'` | float | LU decomposition time [s] (LU only) |
| `'t_hmatrix_build'` | float | Retained low-level H-matrix timing counter |
| `'linear_iterations'` | int | Retained low-level linear iteration counter |
| `'nonl_iterations'` | int | Nonlinear iterations |
| `'num_threads'` | int | Number of TaskManager threads |
| `'taskmanager_enabled'` | bool | TaskManager was active |

### Other Parallelized Operations

| Operation | Parallelization |
|-----------|-----------------|
| Interaction matrix build | `ParallelFor` |
| Field computation (`Field`) | `ParallelFor` |
| Analytical polygon integrals | `ParallelFor` |

### NGSolve Compatibility

Radia and NGSolve share the same TaskManager instance, so they coexist naturally:

```python
import radia
from ngsolve import *

with TaskManager():
    radia.Solve(grp)
    V_op = LaplaceSL(j_trial.Trace() * ds) * j_test.Trace() * ds  # Also uses TaskManager
```

---

## Field Computation

### Field - Field at Point(s)

```python
field = radia.Field(obj, component, point)
```

| Component | Description |
|-----------|-------------|
| `'bx'`, `'by'`, `'bz'`, `'b'` | Magnetic flux density B (T) |
| `'hx'`, `'hy'`, `'hz'`, `'h'` | Magnetic field H (A/m) |
| `'ax'`, `'ay'`, `'az'`, `'a'` | Vector potential A (T*m) |
| `'p'`, `'phi'` | Scalar potential Phi (A) |
| `'mx'`, `'my'`, `'mz'`, `'m'` | Magnetization M |

```python
B = radia.Field(magnet, 'b', [0, 0, 0.1])    # B vector at point
Bz = radia.Field(magnet, 'bz', [0, 0, 0.1])  # Bz component
H = radia.Field(magnet, 'h', [0, 0, 0.1])    # H vector at point
A = radia.Field(magnet, 'a', [0, 0, 0.1])    # Vector potential A
Phi = radia.Field(magnet, 'p', [0, 0, 0.1])  # Scalar potential Phi
```

Straight current conductors, including those in racetrack coils and compounds,
raise an error for `'p'` and `'phi'`. Use `'h'` or `'a'` for these sources.

An open circular arc returns the swept-sector solid-angle contribution. The
contributions define a ring potential when the arcs close into a full ring
around one axis.

For a full ring with inner and outer radii `ri` and `ro`, azimuthal
current density `J`, and axial bounds `z1` and `z2`, the scalar potential
uses an equivalent axial magnetization. At points with `z1 < z < z2`
and radius `r < ro`, subtract `J * (ro - max(ri, r))` in the axial
direction from H to obtain `-grad(Phi)`. Away from the ring's boundaries,
`-grad(Phi) = H` elsewhere.

### Field - Unified Field Computation (Batch)

`radia.Field()` auto-detects single-point vs batch from input shape:
For large batches, wrap the call in `ngsolve.TaskManager()` for parallel evaluation.

```python
# Single point: shape (3,) -> returns array
B = radia.Field(obj, 'b', np.array([0, 0, 0.1]))

# Batch: shape (N, 3) -> returns (N, 3) array
points = np.array([[0, 0, 0.1], [0, 0, 0.2], [0, 0, 0.3]])
B_batch = radia.Field(obj, 'b', points)   # (3, 3) array of B values
H_batch = radia.Field(obj, 'h', points)   # (3, 3) array of H values
A_batch = radia.Field(obj, 'a', points)   # (3, 3) array of A values
phi_batch = radia.Field(obj, 'phi', points)  # (3,) array of scalar potential
```

| Field type | Returns | Units |
|------------|---------|-------|
| `'b'` | B field | Tesla |
| `'h'` | H field | A/m |
| `'a'` | Vector potential A | T*m |
| `'phi'` | Scalar potential | A |
| `'m'` | Magnetization | A/m |

**Note**: `FldBatch`, `FldA`, `FldPhi` are removed. Use `Field()` with appropriate field type and batch points.

### ClassifyPoints - Point Classification (v1.3.16+)

```python
result = radia.ClassifyPoints(obj, points, near_threshold=3.0)
```

Classifies evaluation points relative to mesh elements (for batch field computation).

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `obj` | int | | Object or container |
| `points` | [[x,y,z], ...] | | List of evaluation points |
| `near_threshold` | float | 3.0 | Near zone multiplier |

| Returns | Description |
|---------|-------------|
| `result['classification']` | List of int: 0=inside, 1=near, 2=far |
| `result['nearest_elem']` | List of int: index of nearest element |

```python
points = [[0, 0, 0], [0, 0, 0.1], [0, 0, 1.0]]
result = radia.ClassifyPoints(magnet, points)
# classification: [0, 1, 2] = [inside, near, far]
```

### Field Along a Line

```python
import numpy as np

points = np.linspace(p1, p2, n_points)
field_values = radia.Field(obj, component, points)
distances = np.linalg.norm(points - points[0], axis=1)
```

### Magnetization

```python
obj.magnetization = [Mx, My, Mz]
center = obj.center
vectors = container.magnetization
M_avg_z = np.mean([vector[2] for vector in vectors])
```

An element returns one magnetization vector. A compound returns the vectors in
the order reported by the native geometry.

---

## Mesh Import

### Supported Mesh Path

The **only** supported mesh import path for Radia magnetostatic analysis is:

```
Cubit → radia.cubit_to_netgen.Build(order) → mesh.Save("mesh.vol") → NGSolve Mesh("mesh.vol") → radia.Compound.FromMesh()
```

Nastran BDF import and Gmsh `.msh` import are **not supported** for Radia/NGSolve input.
The only input format is Netgen `.vol`.

### NGSolve Mesh Access Policy (MANDATORY)

**CRITICAL**: All NGSolve mesh access MUST use functions from `netgen_mesh_import.py`.

| Rule | Description |
|------|-------------|
| **ALWAYS** | Use `radia.Compound.FromMesh()` or `ExtractElements()` |
| **NEVER** | Directly access `mesh.ngmesh.Points()`, `mesh.vertices[]`, or `el.vertices[].nr` |

**Why?** NGSolve has TWO different indexing schemes:

| Access Method | Indexing | Valid Range |
|--------------|----------|-------------|
| `mesh.ngmesh.Points()[i]` | **1-indexed** | 1 to nv |
| `mesh.vertices[i]` | **0-indexed** | 0 to nv-1 |
| `el.vertices[i].nr` | Returns **0-indexed** | Use with `mesh.vertices[]` only |

Mixing these causes off-by-one errors that are difficult to debug.

### Compound.FromMesh

```python
import radia
from ngsolve import Mesh

mesh = Mesh("mesh.vol")
mag_obj = radia.Compound.FromMesh(mesh,
                                magnetization=[0, 0, 0],
                                material_filter='magnetic')
```

### ExtractElements - Custom Processing

```python
from radia.netgen_mesh_import import ExtractElements, ComputeElementCentroid

elements, _ = ExtractElements(mesh, material_filter='magnetic')
for el in elements:
    vertices = el['vertices']
    centroid = ComputeElementCentroid(vertices)
```

### Available Functions in netgen_mesh_import.py

| Function | Description |
|----------|-------------|
| `radia.Compound.FromMesh()` | Convert entire mesh to Radia geometry (recommended) |
| `ExtractElements()` | Extract element data for custom processing |
| `ComputeElementCentroid()` | Compute centroid from vertex list |
| `radia.Tetrahedron(...)` | Create single Radia tetrahedron |
| `radia.Hexahedron(...)` | Create single Radia hexahedron |

---

## NGSolve Integration

### Import Order (CRITICAL)

```python
# 1. Import radia (includes FieldCoefficient CoefficientFunction)
import radia

# 2. Import ngsolve
import ngsolve
from ngsolve import *

# FieldCoefficient is available as radia.FieldCoefficient (no separate module needed since v2.5.0)
```

### NGSolve Version Requirement

**Use NGSolve 6.2.2603 or later**. Version 6.2.2406~6.2.2501 had a Periodic BC regression. Version 6.2.2603+ includes `curvedelements` Load, hex/prism curving, and Periodic BC fix.

```bash
pip install ngsolve>=6.2.2603
```

### FieldCoefficient - CoefficientFunction (v2.5.0+)

`FieldCoefficient` is an NGSolve `CoefficientFunction` subclass that evaluates Radia fields at arbitrary points. It is now part of `_radia_pybind.pyd` (no separate `radia_ngsolve.pyd` needed).

```python
cf = radia.FieldCoefficient(radia_obj, field_type='b', origin=None, u=None, v=None, w=None,
                    precision=None, units='m')
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `radia_obj` | int | Radia object ID |
| `field_type` | str | `'b'`, `'h'`, `'a'`, `'m'`, or `'phi'` |
| `origin` | [x,y,z] | Origin for coordinate transform (optional) |
| `u`, `v`, `w` | [x,y,z] | Local axes for coordinate transform (optional) |
| `precision` | float | Field computation precision (optional) |
| `units` | str | Must be `'m'` |

**Dimensions**: `dim=3` for B/H/A/M (vector), `dim=1` for phi (scalar).

**Batch evaluation**: When NGSolve calls `gf.Set(cf)`, the batch `Evaluate(mir, result)` is used internally. This calls `radia.Field(obj, field_type, points)` with batch points (shape N x 3), which is TaskManager-parallelized in C++.

```python
# Basic usage
B_cf = radia.FieldCoefficient(magnet, 'b')
fes = HDiv(mesh, order=2)  # BDM2; use RT=True for Raviart--Thomas
gf = GridFunction(fes)
gf.Set(B_cf)

# Scalar potential
phi_cf = radia.FieldCoefficient(magnet, 'phi')
fes_h1 = H1(mesh, order=2)
gf_phi = GridFunction(fes_h1)
gf_phi.Set(phi_cf)

# With coordinate transform (rotated magnet)
B_rotated = radia.FieldCoefficient(magnet, 'b',
    origin=[0.1, 0, 0],
    u=[cos_a, sin_a, 0], v=[-sin_a, cos_a, 0])
```

#### VoxelCoefficient (`AsVoxelCoefficientFunction`)

Creates a trilinearly-interpolated voxel grid for fast repeated evaluation (e.g., particle trajectory tracking).

```python
B_voxel = B_cf.AsVoxelCoefficientFunction(mesh, resolution=61)
# B_voxel is a VoxelCoefficient - fast evaluation at any point
```

#### Point Cache

Pre-cache field values at known points for faster `gf.Set()`:

```python
B_cf.PrepareCache(integration_points)
gf.Set(B_cf)  # Uses cache
stats = B_cf.GetCacheStats()  # {'enabled': True, 'hits': ..., 'hit_rate': ...}
B_cf.ClearCache()
```

---

## Utilities

### Package Version

```python
version = radia.__version__
```

---


---

## PEEC Solver

The PEEC (Partial Element Equivalent Circuit) solver provides circuit parameter extraction from conductor geometries. The solver is implemented in C++ with MKL LAPACK/BLAS and exposed via pybind11.

### Overview

| Module | Description |
|--------|-------------|
| `peec_matrices.PyPEECBuilder` | C++ matrix builder (L, R, P, M_LS) |
| `peec_matrices.MNASolver` | C++ MNA multi-port solver (LAPACK zgesv_) |
| `peec_topology.PEECCircuitSolver` | Python API for port impedance/coupling |
| `fasthenry_parser.FastHenryParser` | FastHenry .inp file parser |
| Magnetic core coupling | HDiv-VIM / reduced FEM workflow |

### PyPEECBuilder - Matrix Construction

Build PEEC matrices from node-segment topology:

```python
from peec_matrices import PyPEECBuilder

builder = PyPEECBuilder()

# Add nodes at 3D positions
n1 = builder.add_node_at(0, 0, 0)         # Returns node ID (int)
n2 = builder.add_node_at(0.05, 0, 0)
n3 = builder.add_node_at(0.1, 0, 0)

# Add segments connecting nodes
builder.add_connected_segment(n1, n2, w=1e-3, h=1e-3, sigma=5.8e7)
builder.add_connected_segment(n2, n3, w=1e-3, h=1e-3, sigma=5.8e7)

# Multi-filament: subdivide cross-section for skin/proximity effect
builder.add_connected_segment(n1, n2, w=3e-3, h=3e-3, sigma=5.8e7, nwinc=3, nhinc=3)

# Add ports (measurement terminals)
port_id = builder.add_port(n1, n3)

# Build matrices with topology information
topo = builder.build_topology()
# Returns dict with: L, R, P, segment_nodes, n_nodes, ports, etc.
```

**add_node_at Parameters**:

| Parameter | Type | Description |
|-----------|------|-------------|
| `x, y, z` | float | 3D position (meters) |

**add_connected_segment Parameters**:

| Parameter | Type | Default | Description |
|-----------|------|---------|-------------|
| `node_from` | int | required | Start node ID |
| `node_to` | int | required | End node ID |
| `w` | float | required | Width (meters) |
| `h` | float | required | Height (meters) |
| `sigma` | float | 5.8e7 | Conductivity (S/m) |
| `seg_type` | str | 'normal' | Segment type |
| `nwinc` | int | 1 | Width subdivisions |
| `nhinc` | int | 1 | Height subdivisions |

### PEECCircuitSolver - Port Impedance

Solve for port impedance using MNA (Modified Nodal Analysis):

```python
from peec_topology import PEECCircuitSolver

solver = PEECCircuitSolver(topo)

# Single frequency
Z = solver.ComputePortImpedance(freq=1e6)
R = Z.real   # Resistance (Ohm)
L = Z.imag / (2 * np.pi * 1e6)  # Inductance (H)

# Multi-port Z-matrix
Z_matrix = solver.ComputeImpedanceMatrix(freq=1e6)  # (n_ports x n_ports) complex

# Coupling coefficient
result = solver.ComputeCouplingCoefficient(freq=1e6)
k = result['k']      # Coupling coefficient
L1 = result['L1']    # Self-inductance port 1
L2 = result['L2']    # Self-inductance port 2
M = result['M']      # Mutual inductance

# Frequency sweep
freqs = np.logspace(2, 6, 50)
Z_sweep = solver.frequency_sweep(freqs)

# Frequency sweep with surface impedance (Zs callback)
def Zs_func(freq, n_loop):
    """Return per-filament surface impedance array."""
    omega = 2 * np.pi * freq
    delta = np.sqrt(2 / (omega * MU_0 * sigma))
    Zs_val = (1 + 1j) / (sigma * delta)
    return np.full(n_loop, Zs_val)

Z_sweep = solver.frequency_sweep(freqs, Zs_func=Zs_func)

# Multi-port frequency sweep
Z_matrix_sweep = solver.FrequencySweepMultiport(freqs)
```

**Solver Method Selection**:

```python
solver.SetSolverMethod(0)  # LU (LAPACK zgesv_, default)
solver.SetSolverMethod(1)  # BiCGSTAB (templated, MKL BLAS)

solver.SetStabilizedBiconjugateGradientParameters(tol=1e-10, max_iter=1000)
```

### FastHenryParser - FastHenry .inp Import

Parse FastHenry input files and solve:

```python
from fasthenry_parser import FastHenryParser

parser = FastHenryParser()

# Parse from file or string
parser.ParseFile('inductor.inp')
# or:
parser.ParseString("""
.Units mm
.default sigma=5.8e7

N1 x=0 y=0 z=0
N2 x=100 y=0 z=0

E1 N1 N2 w=1 h=1 nwinc=3 nhinc=3

.external N1 N2
.freq fmin=100 fmax=1e6 ndec=5
.end
""")

# Inspect model
print(parser.GetSummary())
freqs = parser.GetFrequencies()

# Convert to PEECBuilder
builder = parser.ToPEECBuilder()
topo = builder.build_topology()

# Or one-step solve
result = parser.solve()
# Returns: {'freqs': array, 'Z_port': array, 'R': array, 'L': array, 'topology': dict}
```

**Supported Directives**:

| Directive | Example | Description |
|-----------|---------|-------------|
| `.Units` | `.Units mm` | Length unit |
| `N<name>` | `N1 x=0 y=0 z=0` | Node definition |
| `E<name>` | `E1 N1 N2 w=1 h=1` | Segment definition |
| `.external` | `.external N1 N2` | Port definition |
| `.freq` | `.freq fmin=1e3 fmax=1e6 ndec=5` | Frequency sweep |
| `.default` | `.default w=1 h=1 sigma=5.8e7` | Default parameters |
| `.equiv` | `.equiv N1 N3` | Node merge |
| `.magnetic` | Rejected by `solve()` | Magnetic core input |

**Magnetic core inputs** are parsed only for diagnostics, and
`FastHenryParser.solve()` rejects them. Use HDiv-VIM / reduced FEM for
magnetic cores and keep PEEC for conductor/shield circuit extraction.

### Magnetic Material Coupling Policy

PEEC is conductor/shield oriented. Magnetic material coupling uses the
HDiv-VIM / reduced-FEM workflow, with field exchange at the application layer.

```python
# conductor PEEC: PEECCircuitSolver(topology_dict)
# magnetic core: radia.vim / reduced FEM
```

---

## ESIM (Effective Surface Impedance Method)

The ESIM module provides specialized tools for **induction heating analysis** with nonlinear magnetic materials. It implements the Effective Surface Impedance Method for computing eddy current losses and coil-workpiece coupled impedance.

ESIM uses SciPy, a Radia runtime dependency.

### Overview

| Module | Description |
|--------|-------------|
| `ESIMCellProblemSolver` | Solve 1D cell problem for effective surface impedance |
| `BHCurveInterpolator` | B-H curve interpolation with H-dependent permeability |
| `ComplexPermeabilityInterpolator` | Complex permeability mu' - j*mu" support |
| `ESIMWorkpiece` | Workpiece geometry with surface panels |
| `InductionHeatingCoil` | Coil geometry (spiral, loop, etc.) |
| `ESIMCoupledSolver` | Coupled coil-workpiece impedance solver |
| `ESIMVTKOutput` | Field export for visualization |

### ESIMCellProblemSolver - Cell Problem Solver

Solves the 1D boundary value problem for effective surface impedance Z(H0):

```python
from radia import ESIMCellProblemSolver

solver = ESIMCellProblemSolver(
    sigma=5e6,           # Conductivity [S/m]
    frequency=50000,     # Frequency [Hz]
    mu_r=100,            # Relative permeability (constant)
    # OR
    bh_curve=bh_data,    # H-dependent permeability [[H, B], ...]
    # OR
    complex_mu=(1000, 100)  # (mu'_r, mu"_r) for magnetic loss
)

result = solver.solve(H0=5000)  # Surface field [A/m]
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `sigma` | float | Electrical conductivity [S/m] |
| `frequency` | float | Analysis frequency [Hz] |
| `mu_r` | float | Constant real relative permeability (optional) |
| `bh_curve` | list | H-dependent B-H data [[H, B], ...] (optional) |
| `complex_mu` | tuple/list | Complex permeability - see below (optional) |

**complex_mu Parameter Formats**:

| Format | Example | Description |
|--------|---------|-------------|
| Tuple `(mu'_r, mu"_r)` | `(1000, 100)` | Constant complex mu |
| List of lists | `[[H, mu'_r, mu"_r], ...]` | H-dependent complex mu |

**Returns** (dict):

| Key | Description |
|-----|-------------|
| `Z` | Complex surface impedance [Ohm] |
| `P_prime` | Total power density [W/m^2] |
| `P_ohmic` | Ohmic (Joule) loss from sigma [W/m^2] |
| `P_magnetic` | Magnetic loss from mu" [W/m^2] |
| `delta` | Effective skin depth [m] |
| `iterations` | Number of iterations (nonlinear) |

**Example - Constant Permeability**:

```python
from radia import ESIMCellProblemSolver

solver = ESIMCellProblemSolver(
    sigma=5e6,        # 5 MS/m (hot steel)
    frequency=50000,  # 50 kHz
    mu_r=100
)

result = solver.solve(H0=5000)
print(f"Z = {result['Z'].real:.4f} + j{result['Z'].imag:.4f} Ohm")
print(f"Power density = {result['P_prime']:.0f} W/m^2")
```

**Example - Nonlinear B-H Curve**:

```python
bh_curve = [
    [0, 0], [100, 0.2], [500, 0.9], [1000, 1.3],
    [2500, 1.6], [5000, 1.8], [10000, 1.95]
]

solver = ESIMCellProblemSolver(
    sigma=2e6,
    frequency=50000,
    bh_curve=bh_curve
)

result = solver.solve(H0=5000)
```

**Example - Complex Permeability (Magnetic Loss)**:

```python
# Constant complex mu
solver = ESIMCellProblemSolver(
    sigma=1e6,
    frequency=50000,
    complex_mu=(1000, 100)  # mu'_r=1000, mu"_r=100
)

# H-dependent complex mu
complex_mu_data = [
    [0, 2000, 200],      # [H, mu'_r, mu"_r]
    [1000, 1500, 150],
    [5000, 500, 50],
]
solver = ESIMCellProblemSolver(
    sigma=1e6,
    frequency=50000,
    complex_mu=complex_mu_data
)
```

### BHCurveInterpolator - B-H Curve Interpolation

Interpolates B-H curves and computes derived quantities:

```python
from radia import BHCurveInterpolator

interp = BHCurveInterpolator(bh_data)

B = interp.GetFluxDensity(H=5000)           # B at given H
mu_r = interp.get_mu_r(H=5000)     # Relative permeability
dB_dH = interp.get_dB_dH(H=5000)   # Differential permeability
```

| Method | Returns |
|--------|---------|
| `GetFluxDensity(H)` | B [T] at field H [A/m] |
| `get_mu_r(H)` | Relative permeability mu_r at H |
| `get_dB_dH(H)` | Differential dB/dH at H |
| `get_B_sat()` | Saturation B [T] |
| `get_H_sat()` | Saturation H [A/m] |

### ComplexPermeabilityInterpolator - Complex mu Support

For materials with magnetic hysteresis loss (ferrites, amorphous metals, laminated steel):

**Complex Permeability**: mu = mu' - j*mu"

| Component | Symbol | Physical Meaning |
|-----------|--------|------------------|
| Real part | mu' | Energy storage (reactive power) |
| Imaginary part | mu" | Energy loss (hysteresis, domain wall motion) |
| Loss tangent | tan(delta_m) = mu"/mu' | Ratio of loss to storage |

**Power loss from magnetic hysteresis**:
```
P_magnetic = (omega/2) * mu_0 * mu"_r * |H|^2  [W/m^3]
```

```python
from radia import ComplexPermeabilityInterpolator

# Constant complex mu
interp = ComplexPermeabilityInterpolator(
    complex_mu=(1000, 100)  # (mu'_r, mu"_r)
)

# H-dependent complex mu
complex_mu_data = [
    [0, 2000, 200],      # [H, mu'_r, mu"_r]
    [1000, 1000, 100],
    [10000, 200, 20],
]
interp = ComplexPermeabilityInterpolator(complex_mu=complex_mu_data)

mu_prime = interp.get_mu_prime(H=5000)   # Real part mu'
mu_double_prime = interp.get_mu_double_prime(H=5000)  # Imaginary part mu"
LossTangent = mu_double_prime / mu_prime
```

**Typical Material Properties**:

| Material | mu'_r | mu"_r | tan(delta_m) | Application |
|----------|-------|-------|--------------|-------------|
| MnZn Ferrite (1 kHz) | 2500 | 25 | 0.01 | Power transformers |
| MnZn Ferrite (100 kHz) | 2000 | 400 | 0.2 | Switching supplies |
| NiZn Ferrite (1 MHz) | 150 | 75 | 0.5 | EMI suppression |
| Amorphous Metal | 10000 | 100 | 0.01 | High-efficiency cores |
| Laminated Steel (60 Hz) | 4000 | 40 | 0.01 | Power transformers |

### InductionHeatingCoil - Coil Geometry

Creates coil geometry for field computation:

```python
from radia import InductionHeatingCoil

# Spiral (pancake) coil
coil = InductionHeatingCoil(
    coil_type='spiral',
    center=[0, 0, 0.02],       # [m]
    inner_radius=0.03,         # 30mm
    outer_radius=0.06,         # 60mm
    pitch=0.005,               # 5mm
    num_turns=4,
    axis=[0, 0, 1],
    wire_width=0.004,          # 4mm
    wire_height=0.002,         # 2mm
    conductivity=5.8e7,        # Copper
)
coil.SetCurrent(150)  # 150 A

# Single-turn loop coil
coil = InductionHeatingCoil(
    coil_type='loop',
    center=[0, 0, 0.015],
    radius=0.04,               # 40mm radius
    normal=[0, 0, 1],
    wire_width=0.005,
    wire_height=0.003,
)
coil.SetCurrent(300)
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `coil_type` | str | `'spiral'` or `'loop'` |
| `center` | list | Coil center [x, y, z] in meters |
| `inner_radius` | float | Inner radius (spiral only) [m] |
| `outer_radius` | float | Outer radius (spiral only) [m] |
| `radius` | float | Loop radius (loop only) [m] |
| `pitch` | float | Axial pitch per turn (spiral) [m] |
| `num_turns` | int | Number of turns (spiral) |
| `axis` / `normal` | list | Coil axis direction |
| `wire_width` | float | Wire width [m] |
| `wire_height` | float | Wire height [m] |
| `conductivity` | float | Wire conductivity [S/m] |

**Methods**:

| Method | Description |
|--------|-------------|
| `SetCurrent(I)` | Set coil current [A] |
| `get_B_field(point)` | Compute B at point [T] |
| `get_self_inductance()` | Self-inductance [H] |
| `get_ac_resistance(freq)` | AC resistance [Ohm] |

### ESIMWorkpiece - Workpiece Geometry

Represents workpiece with surface panels for ESIM analysis:

```python
from radia import CreateESIMBlock, CreateESIMCylinder

# Rectangular block workpiece
workpiece = CreateESIMBlock(
    center=[0, 0, -0.01],          # 10mm below origin
    dimensions=[0.12, 0.12, 0.02], # 120mm x 120mm x 20mm
    bh_curve=bh_curve,
    sigma=2e6,                      # 2 MS/m
    frequency=50000,
    panels_per_side=5
)

# Cylindrical workpiece
workpiece = CreateESIMCylinder(
    center=[0, 0, 0],
    radius=0.05,                    # 50mm radius
    height=0.03,                    # 30mm height
    bh_curve=bh_curve,
    sigma=2e6,
    frequency=50000,
    panels_radial=4,
    panels_axial=3
)
```

### ESIMCoupledSolver - Coupled Impedance Solver

Solves coupled coil-workpiece system and computes impedance:

```python
from radia import ESIMCoupledSolver

solver = ESIMCoupledSolver(coil, workpiece, frequency)
result = solver.solve(tol=1e-4, max_iter=30, verbose=True)
```

| Parameter | Type | Description |
|-----------|------|-------------|
| `coil` | InductionHeatingCoil | Coil object |
| `workpiece` | ESIMWorkpiece | Workpiece object |
| `frequency` | float | Analysis frequency [Hz] |

**solve() Parameters**:

| Parameter | Default | Description |
|-----------|---------|-------------|
| `tol` | 1e-4 | Convergence tolerance |
| `max_iter` | 30 | Maximum iterations |
| `verbose` | False | Print iteration info |

**Returns** (dict):

| Key | Description |
|-----|-------------|
| `P_total` | Total power to workpiece [W] |
| `Q_total` | Reactive power [var] |
| `power_factor` | Power factor |
| `impedance` | Impedance analysis dict |
| `converged` | Convergence flag |
| `iterations` | Iteration count |

**Impedance Analysis** (`result['impedance']`):

| Key | Description |
|-----|-------------|
| `L_coil_uH` | Coil inductance [uH] |
| `R_coil_mOhm` | Coil AC resistance [mOhm] |
| `R_reflected_mOhm` | Reflected resistance [mOhm] |
| `X_reflected_mOhm` | Reflected reactance [mOhm] |
| `Z_total_magnitude_mOhm` | Total |Z| [mOhm] |
| `phase_deg` | Impedance phase [deg] |
| `efficiency` | Heating efficiency |

**Example - Complete Analysis**:

```python
from radia import (
    ESIMCoupledSolver, InductionHeatingCoil, CreateESIMBlock
)

# Steel B-H curve
bh_curve = [
    [0, 0], [100, 0.2], [500, 0.9], [1000, 1.3],
    [2500, 1.6], [5000, 1.8], [10000, 1.95],
]

# Create coil
coil = InductionHeatingCoil(
    coil_type='spiral',
    center=[0, 0, 0.02],
    inner_radius=0.03,
    outer_radius=0.06,
    pitch=0.005,
    num_turns=4,
    axis=[0, 0, 1],
    wire_width=0.004,
    wire_height=0.002,
    conductivity=5.8e7,
)
coil.SetCurrent(150)

# Create workpiece
workpiece = CreateESIMBlock(
    center=[0, 0, -0.01],
    dimensions=[0.12, 0.12, 0.02],
    bh_curve=bh_curve,
    sigma=2e6,
    frequency=50000,
    panels_per_side=5
)

# Solve
solver = ESIMCoupledSolver(coil, workpiece, 50000)
result = solver.solve(tol=1e-4, max_iter=30, verbose=True)

# Results
imp = result['impedance']
print(f"Power to workpiece: {result['P_total']:.0f} W")
print(f"Coil inductance: {imp['L_coil_uH']:.3f} uH")
print(f"Reflected resistance: {imp['R_reflected_mOhm']:.3f} mOhm")
print(f"Efficiency: {imp['efficiency']*100:.1f}%")

# Resonance capacitor
C_res = 1 / (solver.omega**2 * solver.L_coil)
print(f"Resonance capacitor: {C_res*1e6:.2f} uF")
```

### ESIM VTK Export

Export ESIM results for visualization (requires `esim_vtk_export` module):

```python
from radia import (
    export_esim_workpiece_vtk,
    export_esim_coil_field_vtk,
    export_esim_combined_vtk,
)

# Export workpiece with surface fields
export_esim_workpiece_vtk(
    workpiece,
    'workpiece.vtk',
    fields=['H_tan', 'P_density', 'Z_surface']
)

# Export coil field on a plane
export_esim_coil_field_vtk(
    coil,
    'coil_field.vtk',
    plane='xy',
    z_level=0.0,
    extent=[-0.1, 0.1, -0.1, 0.1],
    resolution=50
)

# Combined export
export_esim_combined_vtk(
    coil, workpiece, result,
    'combined.vtk'
)
```

### Frequency Sweep Example

```python
from radia import ESIMCoupledSolver, InductionHeatingCoil, CreateESIMBlock

frequencies = [10000, 25000, 50000, 100000]  # 10-100 kHz

for freq in frequencies:
    workpiece = CreateESIMBlock(
        center=[0, 0, -0.01],
        dimensions=[0.08, 0.08, 0.015],
        bh_curve=bh_curve,
        sigma=sigma,
        frequency=freq,
        panels_per_side=4
    )

    solver = ESIMCoupledSolver(coil, workpiece, freq)
    result = solver.solve(tol=1e-3, max_iter=20)

    imp = result['impedance']
    print(f"{freq/1000:.0f} kHz: P={result['P_total']:.0f} W, "
          f"Eff={imp['efficiency']*100:.1f}%")
```

### Physical Background

The ESIM method is based on:

1. **Cell Problem**: 1D BVP for electromagnetic field penetration into conductor
2. **Surface Impedance**: Z = E_tan / H_tan at surface
3. **Power Density**: P' = Re(Z) * |H_tan|^2

**Skin Depth**:
```
delta = sqrt(2 / (omega * mu * sigma))
```

**Surface Impedance** (linear material):
```
Z = (1 + j) / (sigma * delta) = (1 + j) * sqrt(omega * mu / (2 * sigma))
```

**Complex Permeability Loss**:
```
P_magnetic = (omega * mu_0 * mu"_r / 2) * integral |H|^2 dV
```

---

## Transformations

### Transformations

```python
translation = radia.Translation([dx, dy, dz])
rotation = radia.Rotation([x, y, z], [nx, ny, nz], angle)
obj.Transform(translation * rotation)
obj.Move([dx, dy, dz])
obj.Rotate([x, y, z], [nx, ny, nz], angle)
obj.Mirror([x, y, z])
```

Composition creates a new transformation and applies the right operand first.
Mirror reflects through the specified point.

### Image Symmetry (IMA)

IMA exploits mirror symmetry to reduce problem size. The `image=` parameter is
supported by the current HDiv-VIM route and by the retained LU interaction-matrix
route through `radia.Solve()` and `radia.InteractionMatrix()`.

**Note**: The old API (`SetIMASymmetry`, `BuildIMAMatrix`, `PreRelax`, `Image`) has been
removed (2026-01-31). Use the unified `image=` parameter instead.

```python
# Quarter model: x-mirror (symmetric) + z-mirror (antisymmetric)
radia.Solve(container, image='+x-z')

# Pre-build matrix with IMA (for inspection)
interaction = radia.InteractionMatrix(model, image='+x-z')
matrix = interaction.ToDense()
dof = interaction.ndof
```

**IMA Sign Selection Policy**:

| Field vs Mirror Plane | IMA Sign | Description |
|----------------------|----------|-------------|
| Field **parallel** to mirror | **+** (symmetric) | Field tangent to mirror plane |
| Field **perpendicular** to mirror | **-** (antisymmetric) | Field normal to mirror plane |

**Symmetry Combinations**:

| `image=` | Model Reduction | Example Use |
|----------|----------------|-------------|
| `'+x'` | Half model | Single mirror |
| `'+x-z'` | Quarter model | Two mirrors (e.g., C-type electromagnet) |
| `'+x+y-z'` | Eighth model | Three mirrors |

**Matrix Construction**:
- Symmetric (+): `N_Image[i,j] = N[i,j] + N[i, mirror_j] @ P`
- Antisymmetric (-): `N_Image[i,j] = N[i,j] - N[i, mirror_j] @ P`

**IMA Boundary Element Note**:
Image symmetry is a solver contract of the HDiv-VIM / charge-Gram route.  Keep
full-model and image-model tests in sync for boundary elements lying on symmetry
planes; do not use the retired tetrahedral moment path as an exception.

---

## Common Issues

### 1. Coordinates Off by 1000x

**Cause**: Legacy scripts may have used millimeters. Radia always uses meters now.

**Solution**: Ensure all coordinates are specified in meters. `FldUnits()` has been removed — Radia always uses meters.

### 2. DLL Load Failed

**Cause**: Wrong import order or missing MKL DLLs

**Solution**: Import ngsolve before radia. Since v2.5.0, FieldCoefficient is in the main radia module (no separate radia_ngsolve needed).

### 3. ObjPolyhdr Face Error (Internal API)

**Cause**: 0-indexed faces when using internal ObjPolyhdr API

**Solution**: Use **1-indexed** faces (Radia convention). For Python users, prefer `Hexahedron` and `Tetrahedron` which auto-generate faces.

### 4. Solver Not Converging

**Solutions**:
1. Confirm the model uses mesh-backed soft iron and therefore reaches HDiv-VIM
2. Increase the HDiv-VIM iteration limit through its named API
3. Check B-H data is monotonic
4. Verify H-M conversion: `M = B/mu_0 - H`

---

## Units

### Unit System

Radia always uses SI units (meters) internally.

| Quantity | Unit | Notes |
|----------|------|-------|
| Length | m | Always meters |
| B (flux density) | Tesla (T) | SI |
| H (field) | A/m | SI |
| M (magnetization) | A/m | SI |
| A (vector potential) | T*m | SI |
| Current | Ampere (A) | SI |
| Current density | A/m^2 | SI |

### Design Principles

1. **Always meters**: All coordinates are in meters. `FldUnits()` has been removed.
2. **Field values are always SI**: B, H, and A are always in SI units (T, A/m, T*m)
3. **No field scaling**: Field values (B, H, A) are always in SI units

### Maxwell Relation: B = curl(A)

With the new SI internal units, the Maxwell relation `B = curl(A)` is satisfied without any unit conversion:

```python
import radia
import numpy as np

# Create magnet
magnet = radia.MagnetBox([0, 0, 0], [0.04, 0.04, 0.06], [0, 0, 954930])

# Get fields
point = [0.05, 0.03, 0.04]
B = radia.Field(magnet, 'b', point)  # Tesla
A = radia.Field(magnet, 'a', point)  # T*m

# Numerical curl
h = 1e-6
A_xp = radia.Field(magnet, 'a', [point[0]+h, point[1], point[2]])
A_xm = radia.Field(magnet, 'a', [point[0]-h, point[1], point[2]])
# ... (compute full curl)
# Result: |curl(A)| / |B| should be approximately 1.0
```

### Maxwell Relation Verification

See `validation_test/ngsolve_integration/verify_curl_A_equals_B/` for a complete verification script that:

1. Creates a permanent magnet using Hexahedron
2. Projects A onto HCurl space
3. Computes curl(A) using NGSolve
4. Compares with B projected onto HDiv space
5. Verifies `|curl(A)|/|B| ~= 1.0`

---

## Elliptic Integral Formulas for Coils

The magnetic field of circular current loops is computed using complete elliptic integrals of the first and second kind, K(k) and E(k). This provides analytical accuracy without numerical integration.

### Mathematical Background

For a circular current loop of radius R carrying current I, the field at cylindrical coordinates (rho, z) is:

```
k^2 = 4*R*rho / ((R+rho)^2 + z^2)

B_rho = (mu_0*I / 2*pi) * z / (rho * sqrt((R+rho)^2 + z^2)) *
        (-K(k) + (R^2 + rho^2 + z^2) / ((R-rho)^2 + z^2) * E(k))

B_z = (mu_0*I / 2*pi) * 1 / sqrt((R+rho)^2 + z^2) *
      (K(k) - (R^2 - rho^2 + z^2) / ((R-rho)^2 + z^2) * E(k))
```

The elliptic integrals are computed using the Hastings polynomial approximation, which provides accuracy to ~10^-8 relative error.

### On-Axis Field (Special Case)

For points on the axis (rho=0), the field simplifies to:

```
B_z = mu_0 * I * R^2 / (2 * (R^2 + z^2)^(3/2))
B_rho = 0
```

### Vector Potential

The azimuthal component of the vector potential A_phi is also computed analytically:

```
A_phi = (mu_0*I / pi) * sqrt(R/rho) * (1/k) * ((1 - k^2/2)*K(k) - E(k))
```

### Rectangular Cross-Section Coils

For coils with finite cross-section (radial width and height), Radia uses Gaussian quadrature to integrate the thin-loop formula over the cross-section. This maintains analytical accuracy while handling practical coil geometries.

---

## Analytical Magnet Classes (Python)

The `radia.analytical_magnet` module provides pure Python analytical field computation classes for use as background field sources. These are independent of Radia's C++ solver and can be used for:
- Background field computation with `radia.ObjBckgCF()`
- Standalone field calculations
- Verification and validation

### Available Classes

| Class | Description | B-field | H-field | A-field (vector potential) |
|-------|-------------|---------|---------|---------------------------|
| `SphericalMagnet` | Uniformly magnetized sphere | Exact dipole | Exact | Exact dipole |
| `CuboidMagnet` | Rectangular block magnet | Yang/Camacho formula | Exact | Exact (surface current) |
| `CurrentLoop` | Circular current loop | Ortner elliptic integral | Exact | Elliptic integral |
| `CylindricalMagnet` | Axially magnetized cylinder | Caciagli/Derby formula | Exact | Gaussian quadrature |
| `RingMagnet` | Hollow cylindrical magnet | Caciagli formula | Exact | Gaussian quadrature |

### Usage Examples

```python
from radia.analytical_magnet import SphericalMagnet, CuboidMagnet, CurrentLoop

# Spherical magnet (diameter 20mm, Mz = 955000 A/m)
sphere = SphericalMagnet(
    center=[0, 0, 0],      # mm
    diameter=20.0,          # mm
    magnetization=[0, 0, 955000]  # A/m
)
B = sphere.GetFluxDensity([15, 0, 0])  # [Bx, By, Bz] in Tesla
H = sphere.GetFieldStrength([15, 0, 0])  # [Hx, Hy, Hz] in A/m
A = sphere.GetVectorPotential([15, 0, 0])  # [Ax, Ay, Az] in T*m

# Cuboid magnet (20x20x10 mm)
cuboid = CuboidMagnet(
    center=[0, 0, 0],
    dimensions=[20, 20, 10],  # mm
    magnetization=[0, 0, 955000]  # A/m
)
B = cuboid.GetFluxDensity([25, 0, 0])
A = cuboid.GetVectorPotential([25, 0, 0])  # Exact analytical (not dipole approximation)

# Current loop (diameter 50mm, current 100A)
loop = CurrentLoop(
    center=[0, 0, 0],
    diameter=50.0,  # mm
    current=100.0,  # A
    axis='z'
)
B = loop.GetFluxDensity([0, 0, 25])
```

### Use as Background Field Source

```python
import radia
from radia.analytical_magnet import CuboidMagnet

# Define permanent magnet as background field
pm = CuboidMagnet(
    center=[0, 0, 50],      # 50mm above center
    dimensions=[40, 40, 20],
    magnetization=[0, 0, 955000]
)

# Create Radia background field object
bkg = radia.BackgroundField(pm)  # Uses pm.__call__() which returns GetFluxDensity()

# Create mesh-backed soft iron to solve
from ngsolve.meshes import MakeStructured3DMesh
iron_mesh = MakeStructured3DMesh(
    hexes=True, nx=4, ny=4, nz=4,
    mapping=lambda x, y, z: (0.04 * (x - 0.5), 0.04 * (y - 0.5), 0.02 * (z - 0.5)),
)
iron = radia.SoftIron(iron_mesh, mu_r=1000.0)

with ng.TaskManager():
    radia.Solve(iron, sources=[bkg])
```

### Vector Potential Verification

All classes satisfy curl(A) = B (verified numerically with < 0.01% error):

```python
# Numerical curl verification
import numpy as np
h = 0.1  # mm step
h_m = h / 1000.0  # meters

def numerical_curl(magnet, pt):
    A_px = magnet.GetVectorPotential([pt[0]+h, pt[1], pt[2]])
    A_mx = magnet.GetVectorPotential([pt[0]-h, pt[1], pt[2]])
    A_py = magnet.GetVectorPotential([pt[0], pt[1]+h, pt[2]])
    A_my = magnet.GetVectorPotential([pt[0], pt[1]-h, pt[2]])
    A_pz = magnet.GetVectorPotential([pt[0], pt[1], pt[2]+h])
    A_mz = magnet.GetVectorPotential([pt[0], pt[1], pt[2]-h])

    return [
        (A_py[2] - A_my[2]) / (2*h_m) - (A_pz[1] - A_mz[1]) / (2*h_m),
        (A_pz[0] - A_mz[0]) / (2*h_m) - (A_px[2] - A_mx[2]) / (2*h_m),
        (A_px[1] - A_mx[1]) / (2*h_m) - (A_py[0] - A_my[0]) / (2*h_m)
    ]

curl_A = numerical_curl(cuboid, [25, 0, 0])
B = cuboid.GetFluxDensity([25, 0, 0])
# curl_A should equal B within numerical precision
```

### Key Formulas

**CuboidMagnet Vector Potential**: Uses the equivalent surface current model:
- Surface current density: K = M x n on each face
- A = (mu_0 / 4*pi) * integral_S [K / |r - r'|] dS'
- Uses Urankar (1980) / Ravaud (2009) formula for rectangular surface integration

**CurrentLoop**: Uses Ortner et al. (2023) elliptic integral formulation for both B and A fields.

---

## References

### Elliptic Integral Formulas

1. **Simpson, J.C., Lane, J.E., Immer, C.D., Youngquist, R.C.** (2001). "Simple Analytic Expressions for the Magnetic Field of a Circular Current Loop." NASA Technical Memorandum NASA/TM-2013-217919. [NASA NTRS](https://ntrs.nasa.gov/citations/20010038494)

2. **Maxwell, J.C.** (1873). "A Treatise on Electricity and Magnetism," Vol. 2, Art. 701-706. Oxford: Clarendon Press. [Cambridge University Press Edition](https://www.cambridge.org/core/books/treatise-on-electricity-and-magnetism/130A7181ECAB0C990FBC2B88341A4141)

3. **Smythe, W.R.** (1989). "Static and Dynamic Electricity," 3rd ed., pp. 290-295. New York: Hemisphere Publishing.

### Polynomial Approximation

4. **Hastings, C., Hayward, J.T., Wong, J.P.** (1955). "Approximations for Digital Computers." Princeton University Press. [De Gruyter](https://www.degruyterbrill.com/document/doi/10.1515/9781400875597/html)

5. **Cody, W.J.** (1965). "Chebyshev Approximations for the Complete Elliptic Integrals K and E." Mathematics of Computation 19(92), pp. 105-112. [Semantic Scholar](https://www.semanticscholar.org/paper/Chebyshev-Approximations-for-the-Complete-Elliptic-Cody/e120c0220534dcee9c154478226122edf124ded5)

### Analytical Magnet Formulas

6. **Yang, Z.J., et al.** (1990). "Potential and force between a magnet and a bulk Y1Ba2Cu3O7 superconductor studied by a mechanical pendulum." Supercond. Sci. Technol. 3(12):591. - Cuboid B-field formula

7. **Camacho, J.M., Sosa, V.** (2013). "Alternative method to calculate the magnetic field of permanent magnets with azimuthal symmetry." Rev. Mex. Fis. E 59, 8-17. - Cuboid B-field validation

8. **Cichon, D.** (2019). "Stability of magnetic field computation near edges using analytical formulas." Master's thesis. - Numerical stability improvements

### Surface Current Vector Potential

9. **Urankar, L.K.** (1980). "Vector potential and magnetic field of current-carrying finite arc segment in analytical form." IEEE Trans. Magn. 16(5), 1283-1288. - Rectangular surface integral formula

10. **Ravaud, R., et al.** (2009). "Analytical calculation of the magnetic field created by permanent-magnet rings." IEEE Trans. Magn. 45(4), 1572-1576. - Surface current A-field integration

### Triangle B-field / Solid Angle Kernels

11. **Guptasarma, D.** (1999). "Computation of the time-domain response of a polarizable ground." Geophysics 64(1), 70-74. - Solid angle formula for triangle B-field

12. **van Oosterom, A., Strackee, J.** (1983). "The solid angle of a plane triangle." IEEE Trans. Biomed. Eng. 30(2), 125-126. - Efficient solid angle computation

### Potential Integrals on Triangles (PEEC)

13. **Wilton, D.R., Rao, S.M., Glisson, A.W., Schaubert, D.H., Al-Bundak, O.M., Butler, C.M.** (1984). "Potential Integrals for Uniform and Linear Source Distributions on Polygonal and Polyhedral Domains." IEEE Trans. Antennas Propag. 32(3), 276-281. - Analytical 1/R integral over triangular panels using edge-based logarithm and arctangent formulas

14. **Graglia, R.D.** (1993). "On the Numerical Integration of the Linear Shape Functions Times the 3-D Green's Function or its Gradient on a Plane Triangle." IEEE Trans. Antennas Propag. 41(10), 1448-1455. - Higher-order integration formulas

15. **Carley, M.** (2013). "Potential integrals on triangles." arXiv:1201.4938. - Alternative analytical formula for 1/r integral

### Arc Coil Analytical Formulas

16. **Kameari, A.** (1990). "Calculation of Transient 3D Eddy Current using Edge-Elements." IEEE Trans. Magn. 26(2), 466-469. - Analytical formula for arc coil B-field using incomplete elliptic integrals, and 1/r integral over rectangular cross-sections. Also provides the analytical cross-section integration formula using distances to 4 corners (R[0-3]) at each azimuthal angle.

17. **Abramowitz, M., Stegun, I.A.** (1964). "Handbook of Mathematical Functions with Formulas, Graphs, and Mathematical Tables." National Bureau of Standards, Chapter 17. - Incomplete elliptic integrals F(phi,m) and E(phi,m), arithmetic-geometric mean algorithm

18. **Nakata, T., Takahashi, N., Fujiwara, K.** (1990). "Summary of Results for TEAM Problem 7." COMPEL 9(2), 137-154. - Validation of arc coil formulas

19. **Piessens, R., de Doncker-Kapenga, E., Überhuber, C.W., Kahaner, D.K.** (1983). "QUADPACK: A Subroutine Package for Automatic Integration." Springer-Verlag. - Gauss-Kronrod 7-15 adaptive quadrature for azimuthal integration in near-field arc coil calculation

### General References

20. [ESRF Radia Reference Guide](https://www.esrf.fr/home/Accelerators/instrumentation--equipment/Software/Radia/Documentation/ReferenceGuide.html)
21. [HDiv-MMM cube uniform-field validation](../../validation_test/cube_uniform_field/hdiv/) - Current mesh-backed cube benchmark corpus

---

**Last Updated**: 2026-02-16
**License**: see the `LICENSE` file and `THIRD_PARTY_NOTICES.md`

## Retired extruded constructors

ObjMltExtPgn, ObjMltExtRtg and ObjMltExtTri are retired unsafe constructors. Do not restore Python, MATLAB or C ABI entry points.
