---
name: cubit-run
description: Run Cubit journals headlessly and export curved Netgen meshes through Radia.
---

# Cubit journal and Netgen export

Use a licensed headless Cubit worker with a Radia wheel that includes
`radia.cubit_to_netgen` and its matched Netgen and NGSolve dependencies.
The journal builds, meshes and labels the model. Pass the journal to
`cubit_export_vol(journal_path, out_path, order=2)` to save the mesh and
its companion CAD reference JSON. Use a fresh output path.

For a full export check, export orders 1 through 5 and run
`check-vol --strict-labels` against the declared label contract for every
output. Retain its worker result, file digest and Cubit diagnostics.
An export or readback failure is a failed check.

For a p-convergence study in an external Cubit Python process, use
`radia.cubit_to_netgen.build(order=1)`, then
`radia.cubit_to_netgen.curve(mesh, order)` for each requested order.
`mesh.Save(path)` saves the current geometry coefficients. Rebuild the live
mesh after changing the Cubit model.
