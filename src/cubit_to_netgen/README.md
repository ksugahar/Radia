# Cubit mesh conversion

Use an external CPython 3.12 worker to import and initialize Cubit in
headless mode, then import radia.cubit_to_netgen. The converter reads
mesh and label data through the Cubit Python API. Netgen owns the mesh,
curving, refit and periodic coefficient copying. Save using Mesh.Save.

The Windows wheel builds _cubit_evaluator from the public Cubit SDK.
The evaluator supplies native CAD callbacks for orders 3 and higher.
The worker imports it after initializing Cubit. Cubit provides the
runtime DLLs. The evaluator does not link OpenCascade or Netgen.

The Windows build helper extracts the pinned installer without running
it. Run the live cylinder check on a licensed host using external Python.
Run the Netgen-only refit reproducers with the matched fork package.
