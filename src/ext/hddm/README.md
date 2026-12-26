# Experimental HDDM solver

HDDM solves complex symmetric HCurl eddy-current systems for linear,
current-driven frequency-domain models. It partitions the element graph
with METIS and solves the interface system iteratively. Use it as an
experimental alternative to the assembled form's sparse Cholesky inverse.

```python
from ngsolve import TaskManager
from radia.hddm import HDDM

with TaskManager():
    form.Assemble()
    source.Assemble()
    solver = HDDM(form, Tolerance=1e-8, EdgesPerSubdomain=1000)
    solution.vec.data = solver.Solve(source.vec)
    print(solver.Report)
```

Construction caches element matrices. The first nonzero solve prepares
factors and subsequent solves reuse them. If material coefficients change,
assemble the form and construct a fresh solver. Run one solve at a time per
solver. HDDM uses the threads in the caller's TaskManager.

The module checks the relative true residual on free unknowns. It checks
source divergence at eligible nonconducting vertices using the maximum
ratio of the magnitude of signed edge-source sums to the corresponding
sum of magnitudes. A ratio above 0.001 raises an error with the measured
ratio. The source is used as supplied. For higher-order spaces, set
`gradientdomains` to disable high-order gradients in nonconducting domains.

The regression cases cover orders 0 and 2 on a mixed prism and tetrahedron
mesh. The binding accepts orders up to 3. Support is experimental. The
interface covers one process and volume forms with regular DOFs, without
static condensation. Nonlinear materials, voltage drive, distributed MPI,
and GPU execution are outside this interface.

Run `python docs/ih_ring.py --frequency 7000 --compare` or use 150000 Hz.
The script builds a synthetic induction heating model, writes a mesh to
the selected path, and reports workpiece heat.

## Standalone development build

Configure this directory with the nanobind-enabled NGSolve SDK on
`CMAKE_PREFIX_PATH`, `Python_EXECUTABLE` set to the corresponding Python,
and `HDDM_MKL_ROOT` and `HDDM_METIS_ROOT` set to the dependency prefixes.
Build METIS 5.1.0 as a static library with OpenMP disabled and, on Linux,
position-independent code. The module links to the SDK's shared nanobind
runtime for cross-module type registration.
