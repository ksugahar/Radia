# Experimental HDDM solver

HDDM solves complex symmetric HCurl eddy-current systems for linear,
current-driven frequency-domain models. It partitions the element graph
with METIS and solves the interface system iteratively. It is experimental.
At orders 1 to 3 try
`radia.ams.HighOrderAMS` with `nograds=True` first. HDDM is an alternative when
the gradients must stay in a conductor and the AMS iteration count grows, as
with wide elements on thin layers.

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

Write the eddy-current term with a positive imaginary part, `1j*omega*sigma`.
Setup can stop for the opposite time convention.

Construction caches element matrices. The first nonzero solve prepares
factors and subsequent solves reuse them. If material coefficients change,
assemble the form and construct a fresh solver. After a change of the space
or its FreeDofs, construct a fresh solver too; Solve refuses otherwise. Run one solve at a time per
solver. HDDM uses the threads in the caller's TaskManager.

The module checks the relative true residual on free unknowns. It checks
source divergence at eligible nonconducting vertices using the maximum
ratio of the magnitude of signed edge-source sums to the corresponding
sum of magnitudes. An element counts as conducting when the imaginary part of
its matrix acts on gradients, so a complex reluctivity alone does not make it
a conductor. `source_checked_vertices` in the report gives the number of
nonconducting vertices that the check covers, with or without source. A ratio above 0.001 raises an error with the measured
ratio. The source is used as supplied. When a coil current is refused, for
example in a round coil with flat elements, correct it:

```python
from radia.meshed_current import CorrectCoilCurrent
result = CorrectCoilCurrent(space, J, materials="coil")
print(result["stats"])          # removed_part: share of J taken away
solver.Solve(result["rhs"].vec)
```

A mesh that follows the coil is better. Without it, compare the ampere turns of
`result["current"]` with the wanted value: a thin coil can lie between the
integration points. Correct each coil load before adding loads. For
higher-order spaces, set `gradientdomains` to disable high-order gradients in
nonconducting domains: a list with one 0 or 1 per material, for example
`[int(m == "steel") for m in mesh.GetMaterials()]`.
HDDM refuses a space that keeps those gradients there.

For an unassembled form, the matrices computed at construction define the
system. HDDM keeps the form and checks any assembled matrix during Solve.
Retained element matrices alone use 16 bytes times the square of the local
DOF count per element. For one million tetrahedra, six local DOFs at order 0
use 0.576 GB, and 30 local DOFs at order 2 use 14.4 GB. Factors, solver
workspace, and an assembled form add to this memory.
FGMRES stores about 32 bytes per interface unknown per iteration, up to
120 iterations.

The regression cases cover orders 0 and 2 on a mixed prism and tetrahedron
mesh. The binding accepts orders up to 3. Support is experimental. The
interface covers one process and volume forms with regular DOFs, without
static condensation. It rejects forms with surface integrals, such as a
surface impedance or a Robin condition. Nonlinear materials, voltage drive, distributed MPI,
and GPU execution are outside this interface.

Run `python docs/ih_ring.py --frequency 7000 --compare` or use 150000 Hz.
The script builds a synthetic induction heating model, writes a mesh to
the selected path, and reports workpiece heat.

## Standalone development build

Configure this directory with the nanobind-enabled NGSolve SDK on
`CMAKE_PREFIX_PATH`, `Python3_EXECUTABLE` set to the corresponding Python,
and `HDDM_MKL_ROOT` set to the oneMKL prefix. CMake builds the pinned
METIS 5.1.0-p12 archive as a private static library. For offline builds,
set `HDDM_METIS_ARCHIVE` to a local copy of the archive. Both sources
are checked against the same SHA-256. The module links to the SDK's shared nanobind
runtime for cross-module type registration.
