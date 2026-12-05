# Order-2 Netgen fixtures

`mixed_cylinder_o2.jou` produces `tests/fixtures/cubit/mixed_cylinder_o2.vol.gz`; `tet_sphere_o2.jou` is a
second order-2 case with no committed fixture.
Run each journal in a separate empty directory through the radia-mcp export worker. The worker
plays the journal in headless Coreform Cubit 2026.8 and converts the mesh with Radia's
`radia.cubit_to_netgen`; its Python must hold the Radia wheel and the matching NGSolve fork
(`RADIA_CUBIT_WORKER_PYTHON`, else the calling interpreter; `RADIA_CUBIT_BIN` names Cubit's bin folder):

```powershell
python -c "from radia_mcp.cubit import export_runner; print(export_runner.run_export('mixed_cylinder_o2.jou', 'order2.vol', 2)['status'])"
```

For the sphere, substitute `tet_sphere_o2.jou`. The worker runs in the folder of `order2.vol`, so
each journal saves the input as `model.cub5` there, and the worker writes `order2.vol` with geometry
order 2 and its companion `order2.vol.json`. Keep the companion with the validation record.
Compress the .vol bytes directly for consumers that expect .vol.gz. The committed fixture was made
with the earlier `export vol` command plugin, which has been removed.

| Fixture | Geometry | Volume elements recorded when the fixture was made |
| --- | --- | --- |
| Mixed cylinder | Radius 1 m, height 2 m | 111 hex, 729 tet, 37 pyramid |
| Tet sphere | Radius 1 m | 231 tet |

Read the exported geometry at its stored order. Compare the cylinder with volume 2π and area 6π,
and the sphere with volume 4π/3 and area 4π.
