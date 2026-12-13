# Order-2 Netgen fixtures

`mixed_cylinder_o2.jou` produces `tests/fixtures/cubit/mixed_cylinder_o2.vol.gz`; `tet_sphere_o2.jou` is a
second order-2 case with no committed fixture.
Run each journal in a separate empty directory with external CPython
3.12, the Radia wheel, and matching Netgen/NGSolve. Add the
`validation_test/cubit` directory to the Python module search path for the
validation helper. Playback writes `model.cub5` in the working directory.

```python
from cubit_helpers import init_cubit
from radia import cubit_to_netgen

cubit = init_cubit()
if not cubit.cmd('playback "/path/to/mixed_cylinder_o2.jou"'):
    raise RuntimeError("Cubit journal playback failed")
cubit_to_netgen.Save("model.cub5", "order2.vol", order=2)
```

For the sphere, substitute `tet_sphere_o2.jou`. Keep the companion
`order2.vol.json` with the validation record.
Compress the .vol bytes directly for consumers that expect .vol.gz. The committed fixture was made
with the earlier `export vol` command plugin, which has been removed.

| Fixture | Geometry | Volume elements recorded when the fixture was made |
| --- | --- | --- |
| Mixed cylinder | Radius 1 m, height 2 m | 111 hex, 729 tet, 37 pyramid |
| Tet sphere | Radius 1 m | 231 tet |

Read the exported geometry at its stored order. Compare the cylinder with volume 2ﾏ and area 6ﾏ,
and the sphere with volume 4ﾏ/3 and area 4ﾏ.
