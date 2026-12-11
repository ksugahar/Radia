"""Convert a fixed, synthetic cylinder at orders one and two using batch Cubit."""
import hashlib
import json
from pathlib import Path
import sys

from netgen.meshing import Mesh

app, extension, scratch, report = map(Path, sys.argv[1:])
sys.path[:0] = [str(extension), str(app / "bin")]
import cubit
from radia import cubit_to_netgen

cubit.init(["cubit", "-nographics", "-nojournal", "-batch", "-noinitfile"])
fixture = scratch / "fixed-cylinder.cub5"
for command in (
    "reset",
    "create cylinder height 1 radius 1",
    "volume 1 scheme tetmesh",
    "volume 1 size 0.35",
    "mesh volume 1",
    "block 1 volume 1",
    'block 1 name "body"',
    "nodeset 1 vertex all",
    'nodeset 1 name "corners"',
    f'save as "{fixture.as_posix()}"',
    "reset",
    f'open "{fixture.as_posix()}"',
):
    if not cubit.cmd(command):
        raise RuntimeError(f"Cubit command failed: {command}")

counts = {kind: getattr(cubit, f"get_{kind}_count")()
          for kind in ("node", "tet", "tri")}
assert all(count > 0 for count in counts.values()), counts
orders = {}
for order in (1, 2, 3, 4):
    mesh = cubit_to_netgen.build(order=order, refit=order >= 3)
    assert isinstance(mesh, Mesh) and mesh.GetCurveOrder() == order
    assert len(mesh.Elements3D()) == counts["tet"]
    assert all(len(element.vertices) == 4 for element in mesh.Elements3D())
    output = scratch / f"cylinder-p{order}.vol"
    mesh.Save(str(output))
    readback = Mesh()
    readback.Load(str(output))
    assert readback.GetCurveOrder() == order and len(readback.Elements3D()) == counts["tet"]
    orders[order] = hashlib.sha256(output.read_bytes()).hexdigest()

report.write_text(json.dumps({
    "input_sha256": hashlib.sha256(fixture.read_bytes()).hexdigest(),
    "counts": counts,
    "output_sha256": orders,
}, indent=2) + "\n", encoding="utf-8")
