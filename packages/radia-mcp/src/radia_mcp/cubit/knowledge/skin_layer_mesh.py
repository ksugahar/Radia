"""Skin-depth hexahedral mesh whose layers are CAD volumes, for curved elements."""

SKIN_LAYER_EXAMPLE = '''
"""Round bar with closed CAD shells: python -I skin_shells.py <cubit bin folder> bar.cub5   (Cubit units: mm)"""
import os, sys
sys.path.append(sys.argv[1]); os.add_dll_directory(sys.argv[1])
import cubit
cubit.init(["cubit", "-nographics", "-batch", "-noinitfile", "-nojournal"])

R, HALF = 20.0, 40.0                                 # bar radius and half length
DEPTH = [0, 0.1, 0.3, 0.7, 1.5, 3.1]                 # CAD interfaces, measured from the surface
QUARTER, AXIAL = 8, 14                               # elements per quarter circle and per half length

def run(command):
    errors = cubit.get_error_count()
    if not cubit.cmd(command) or cubit.get_error_count() > errors:
        raise RuntimeError(command)

def span(kind, entity):                              # x, y, z extents and the bounds
    b = cubit.get_bounding_box(kind, entity)
    return b[2], b[5], b[8], b

nested = []                                          # one closed cylinder inside another
for d in DEPTH:
    run(f"create cylinder height {2 * (HALF - d)} radius {R - d}")
    nested.append(cubit.get_last_id("volume"))
for outer, inner in zip(nested, nested[1:]):
    run(f"subtract volume {inner} from volume {outer} keep_tool")
extra = 0.5                                          # 45-degree cones run a little past both corners
height = DEPTH[-1] + 2 * extra
for sign in (1, -1):
    run(f"create frustum height {height} radius {R + extra} top {R + extra - height}")
    cone = cubit.get_last_id("volume")
    if sign < 0:
        run(f"rotate volume {cone} angle 180 about x")
    run(f"move volume {cone} z {sign * (height / 2 - extra - HALF)}")
    shells = " ".join(str(v) for v in cubit.get_entities("volume") if v not in (cone, nested[-1]))
    run(f"webcut volume {shells} tool volume {cone}")
    run(f"delete volume {cone}")
for plane in ("xplane", "yplane", "zplane"):
    run(f"webcut volume all with {plane}")
run("imprint volume all")
run("merge volume all")

for curve in cubit.get_entities("curve"):
    dx, dy, dz, _ = span("curve", curve)
    if dx > 1e-5 and dy > 1e-5 and dz < 1e-5:
        count = QUARTER                              # arcs
    elif dz > 1e-5 and max(dx, dy) < 1e-5:
        count = AXIAL if dz > HALF / 2 else 1        # the same count on every shell, or the sweep fails
    else:
        count = QUARTER if max(dx, dy) > R / 2 else 1    # core radii; every layer gets one element
    run(f"curve {curve} interval {count}")
    run(f"curve {curve} scheme equal")

layer = {}
for volume in cubit.get_entities("volume"):
    _, _, _, b = span("volume", volume)
    radius = max(map(abs, (b[0], b[1], b[3], b[4])))
    d = min(R - radius, HALF - max(abs(b[6]), abs(b[7])))
    layer[volume] = min(range(len(DEPTH)), key=lambda i: abs(DEPTH[i] - d))
    faces = cubit.parse_cubit_list("surface", f"in volume {volume}")
    if len(faces) == 6:
        run(f"volume {volume} scheme map")
        continue
    caps = [f for f in faces if span("surface", f)[2] < 1e-6]
    for face in caps:
        run(f"surface {face} scheme triprimitive")
    run(f"volume {volume} scheme sweep source surface {caps[0]} target surface {caps[1]}")
run("mesh volume all")
if not all(cubit.is_meshed("volume", v) for v in layer):
    raise RuntimeError("a volume has no mesh")

for i in range(len(DEPTH)):                          # one block per shell, or its faces stay flat
    run(f"block {i + 1} add volume " + " ".join(str(v) for v in layer if layer[v] == i))
    run(f'block {i + 1} name "layer{i + 1}"')
outside, inside = [], []
for face in cubit.get_entities("surface"):
    owners = cubit.parse_cubit_list("volume", f"in surface {face}")
    if len(owners) == 1:
        outside.append(face)
    elif layer[owners[0]] != layer[owners[1]]:
        inside.append(face)
for i, (name, faces) in enumerate((("skin", outside), ("inner", inside)), 1):
    run(f"sideset {i} add surface " + " ".join(map(str, faces)))
    run(f'sideset {i} name "{name}"')
run(f'save as "{sys.argv[2]}" overwrite')
print("hexes", cubit.get_hex_count())
'''

SKIN_LAYERS = """
# Skin-depth layers as CAD volumes (curved hexahedra)

Use this for a conductor whose skin depth is far below its size. Cut the layers
in CAD and mesh each shell with one element through its thickness. A mesh from
the boundary-layer tool has no CAD face between its rows, so the exporter has
nothing to curve the inner rows to. When a layer is thinner than the sagitta of
one surface element, R*(1 - cos(half angle)), flat inner faces cut through it.

## Choose the thicknesses

- delta = sqrt(1 / (pi * f * mu * sigma)). For steel the permeability depends on
  the field, so delta is a range. Make the first layer about the smallest delta
  of that range and double the thickness inward until the stack covers several
  of the largest delta.
- Check the stack in one dimension against the Bessel solution of a long round
  bar, over the whole permeability range, before building the 3-D mesh.
- That check covers the thickness only. Axial size, saturation and the solver
  need their own checks.

## Close the shells at the corners

Nest closed cylinders of decreasing radius AND length, and cut the shells
along 45-degree cones at both ends. The layers then turn the corner and the outer
surface carries only ordinary quadrilaterals. If tubes and end planes are cut
straight through instead, the thin layers reach the end faces as rings of very
long narrow quadrilaterals. They are poor boundary elements and a poor start for
pyramids and tetrahedra.

A cylinder can also be cut by `webcut volume all with cylinder radius r axis z`.
Nested solids made in build123d and imported as STEP give the same shells. The
cone and plane cuts are needed on either route.

## Curving

- The exporter curves outer faces and faces between DIFFERENT blocks. Faces
  between volumes of one block get no curving of their own. Give each shell its
  own block, export, and treat the domains as one material afterwards.
- Compare curved points inside the layers with the CAD radii. Volume and outer
  area do not show a flat inner face.
- Cubit models in mm need scaling to metres. Netgen's `Mesh.Scale` moves the
  points but not the stored curving coefficients of a loaded `.vol`. Build the
  CAD in metres, or scale both and compare mapped points.

## FEM-BEM or meshed air

| | FEM-BEM workpiece | FEM with meshed air |
|---|---|---|
| Mesh | the workpiece only | workpiece, pyramids, air, coil |
| Boundary faces | the closed outer surface only | outer surface, coil, outer box |
| Coil | incident H and A, for example from PEEC | meshed or a source field |

- Air needs no skin layers: its field varies over the gap and coil size, not
  over the skin depth. With closed shells the air mesh starts from ordinary
  quadrilaterals. Its cost comes from filling the space around the coil.
- FEM-BEM is the natural choice when the coil shape is complicated or changes.
- `radia.ih_fembem.VolumeFEMBEMSource` takes this mesh with `planes=None`. It uses
  every boundary element of the mesh, so remove the faces between shells from the
  boundary list first, and check that the curved points do not move.
- Close the coil current before computing its incident field. A path that stops
  at the two terminals gives an H with nonzero circulation on the workpiece, and
  the solver refuses it. Join the ends along the feed, or straight if the feed
  is far away, and measure how much the field on the workpiece changes.
- Its dense boundary matrices grow with the square of the number of surface
  elements. Coarsen the surface where the field is weak. The layer count adds
  no boundary unknowns.

## Example

A synthetic bar. Save the script, run it, then export with
`cubit_export_vol("bar.cub5", "bar.vol", order=2)`.

```python
""" + SKIN_LAYER_EXAMPLE + "```\n"
