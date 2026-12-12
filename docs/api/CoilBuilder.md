# CoilBuilder API Reference

CoilBuilder provides a fluent interface for constructing multi-segment coil geometries. It tracks position and orientation automatically, so you only describe the coil path.

**Module:** `src/radia/coil_builder.py`

## Quick Start

```python
from coil_builder import CoilBuilder

mm = 1e-3  # Radia always uses meters

# Simple racetrack coil
coil = (CoilBuilder(current=1000)
    .SetStart([0, -25*mm, 0])
    .SetCrossSection(width=10*mm, height=20*mm)
    .AddStraight(50*mm)
    .AddArc(radius=15*mm, arc_angle=180)
    .AddStraight(50*mm)
    .AddArc(radius=15*mm, arc_angle=180))

# Use it
radia_objects = coil.to_radia()       # Radia BoxCurrent/ArcCurrent list
coil.write_step("coil.step")          # STEP export for visualization
segments, I = coil.ToWireSegments() # Wire segments for Biot-Savart
```

## Constructor

```python
CoilBuilder(current)
```

| Arg | Type | Description |
|-----|------|-------------|
| `current` | float | Coil current in Amperes |

## Builder Methods

All builder methods return `self` for method chaining.

### SetStart(position, orientation=None)

Set starting position and optional orientation.

| Arg | Type | Default | Description |
|-----|------|---------|-------------|
| `position` | list[3] | required | Starting point [x, y, z] in meters |
| `orientation` | ndarray(3,3) | identity | Row-vector orientation matrix |

### SetCrossSection(width, height)

Set rectangular conductor cross-section.

| Arg | Type | Description |
|-----|------|-------------|
| `width` | float | Radial width in meters |
| `height` | float | Axial height in meters |

### AddStraight(length, tilt=0)

Add a straight conductor segment.

| Arg | Type | Default | Description |
|-----|------|---------|-------------|
| `length` | float | required | Segment length in meters |
| `tilt` | float | 0 | Tilt angle in degrees (rotation around current direction) |

### AddArc(radius, arc_angle, tilt=0)

Add a toroidal arc segment.

| Arg | Type | Default | Description |
|-----|------|---------|-------------|
| `radius` | float | required | Centerline arc radius in meters |
| `arc_angle` | float | required | Arc angle in degrees |
| `tilt` | float | 0 | Tilt angle in degrees |

## Output Methods

### to_radia()

Convert all segments to Radia objects (`BoxCurrent`, `ArcCurrent`) with transformations.

Returns a list of owning Radia objects. Pass to `radia.Compound(...)`.

```python
coil_objects = coil.to_radia()
container = radia.Compound(coil_objects)
B = radia.Field(container, 'b', [0, 0, 0.1])
```

### write_step(filename)

Export coil geometry to STEP file. Requires `netgen.occ`.

```python
coil.write_step("my_coil.step")
```

### ToOpenCascade()

Convert to `netgen.occ` shape for programmatic OCC operations.

Returns: OCC shape object.

### ToWireSegments(n_arc=20)

Extract centerline wire segments for Biot-Savart field computation.

| Arg | Type | Default | Description |
|-----|------|---------|-------------|
| `n_arc` | int | 20 | Number of straight segments per arc |

Returns: `(segments, current)` where segments is `list[((x1,y1,z1), (x2,y2,z2))]`.

```python
from biot_savart import EvaluateFilamentMagneticField
import numpy as np

segments, current = coil.ToWireSegments()
mu_0 = 4 * np.pi * 1e-7

H = sum(EvaluateFilamentMagneticField(p1, p2, obs, current) for p1, p2 in segments)
B = mu_0 * H
```

## Symmetry Methods

### mirror(plane)

Create the true geometric mirror of the coil: every path point p maps to
M @ p (same traversal order, same current value). The magnetic moment
transforms as a pseudovector (m -> -M @ m), so for a loop with its axis
along z, `mirror('xy')` builds an upper/lower pair whose main field ADDS,
while `mirror('yz')` / `mirror('xz')` reverse the circulation seen from +z
(coil + mirror cancels the main field component).

| Arg | Values | Description |
|-----|--------|-------------|
| `plane` | `'xz'`, `'yz'`, `'xy'` | Mirror plane |

Returns: new `CoilBuilder` instance.

```python
upper = coil
lower = coil.mirror('xy')  # dipole pair partner at -z (same current)
```

### RotateCopies(axis, n_copies)

Create rotational copies around an axis. Each copy is a true active rotation
of the complete wire path and preserves segment order, current, cross-section
profile, and length.

| Arg | Type | Description |
|-----|------|-------------|
| `axis` | `'x'`, `'y'`, `'z'` | Rotation axis |
| `n_copies` | int | Number of copies (including original) |

Returns: list of `CoilBuilder` instances.

```python
quadrupole_coils = coil.RotateCopies('z', n_copies=4)
```

### close(tolerance=1e-6)

Automatically adjust arc angles to close the loop. Uses `scipy.optimize.minimize`.

```python
coil.close()
print(coil.gap)        # distance between end and start
print(coil.is_closed)  # True if gap < 1e-10
```

### CombinedOpenCascade(others=None)

Combine multiple coils into a single OCC shape for STEP export.

```python
shape = upper.CombinedOpenCascade([lower])
shape.WriteStep("both_coils.step")
```

## Properties

| Property | Type | Description |
|----------|------|-------------|
| `gap` | float | Distance between end position and start position (meters) |
| `is_closed` | bool | True if gap < 1e-10 |

## Cubit Integration

CoilBuilder works with Cubit via the `coil` APREPRO command:

```
coil "script.py" [output "path.step"] [noimport]
```

The script must define a `build_coil()` function returning a `CoilBuilder` instance:

```python
# my_coil.py
from coil_builder import CoilBuilder

def build_coil():
    mm = 1e-3
    return (CoilBuilder(current=2000)
        .SetStart([0, 0.13, 0])
        .SetCrossSection(35*mm, 105*mm)
        .AddStraight(62.5*mm)
        .AddArc(22.5*mm, 180)
        .AddStraight(62.5*mm)
        .AddArc(22.5*mm, 180))
```

In a Cubit journal file:

```
# ... mesh yoke geometry ...
coil "my_coil.py" output "coil.step"
export step "yoke_with_coil.step" overwrite
```

The `coil` command runs CoilBuilder in an external Python subprocess, generates a STEP file, and imports it into Cubit.

## Complex Example: 8-Segment Beam Steering Magnet

```python
mm = 1e-3

coil = (CoilBuilder(current=1265)
    .SetStart([218*mm, -16.4*mm, -81*mm])
    .SetCrossSection(122*mm, 122*mm)
    .AddStraight(32.9*mm)
    .AddArc(121*mm, 64.6, tilt=90)
    .AddStraight(1018.5*mm, tilt=90)
    .AddArc(121*mm, 115.4, tilt=-90)
    .AddStraight(906.9*mm, tilt=90)
    .AddArc(121*mm, 115.4, tilt=-90)
    .AddStraight(1018.5*mm, tilt=90)
    .AddArc(121*mm, 64.6, tilt=-90))

coil.write_step("beam_steering.step")
```

The `tilt` parameter rotates the cross-section around the current direction, enabling 3D coil paths that twist out of plane.

This 8-segment coil is built, assembled, and field-mapped end-to-end in the
runnable showcase notebook
[`docs/complex_coil_geometry/complex_coil.ipynb`](../complex_coil_geometry/complex_coil.ipynb)
(reproducible helper scripts kept beside the notebook in
`docs/complex_coil_geometry/`).

## Architecture

```
CoilSegment (ABC)
  StraightSegment  ->  BoxCurrent + ZXZ Euler transform
  ArcSegment       ->  ArcCurrent + ZXZ Euler transform

CoilBuilder
  State: position, orientation (3x3), cross-section
  AddStraight/AddArc -> append segment, auto-update state
  to_radia()           -> convert all segments to Radia objects
  write_step()         -> OCC Loft + STEP export
  ToWireSegments()   -> centerline discretization for Biot-Savart
```

## Orientation Convention

Row-vector format: `orientation[i, :]` = i-th basis vector.

| Row | Direction | Description |
|-----|-----------|-------------|
| `orientation[0, :]` | X-axis | Radial (toward arc center) |
| `orientation[1, :]` | Y-axis | Current direction |
| `orientation[2, :]` | Z-axis | Cross-product (axial) |

Tilt rotates around the Y-axis (current direction) before segment construction.

## Geometric frames

Orientation rows are local axes in world components. Mirror with O @ M and negate only local Z to restore handedness; retain traversal and current. Rotate with O @ R.T. Test pointwise endpoints and paths; pair symmetry can hide a bad mirror.
