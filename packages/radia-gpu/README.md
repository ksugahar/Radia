# radia-gpu

Install the Radia CPU wheel and its matching CUDA companion wheel in the same
environment. The companion requires exactly the same Radia version. Select
`Backend="gpu"` on Radia operations that support it.

The CUDA driver is provided by the host. Pinned Python dependencies provide
the CUDA 12.8 runtime libraries.

The versioned `radia.backends` entry point `gpu.v1` resolves backend
components on demand. The companion validates its native build receipts
against the installed Radia extension before loading CUDA.

The native build reads the shared numerical headers and fork ABI identity
from the installed CPU wheel.

## radia-gpu 5.7.0

The Windows x86-64 build targets sm_75, sm_80, sm_86, sm_89, sm_90, sm_100
and sm_120, with compute_75 PTX. Only sm_75 was run. The other targets and compute_75 PTX were compiled but not run. Install this companion alongside `radia==5.7.0`.

This version adds GPU field evaluation for supported Classic snapshots and
mixed-precision fields for supported prepared HDiv sources. FP32 near-field
evaluation is opt-in and limited to supported source and geometry combinations.
The mixed and FP32 field qualification bound is 1e-5 times the sum of the CPU
source field norms at each point. The relative error can be larger near a
field null.

Resident HDiv solves use `Precision="fp32"` by default: the lattice FFT charge
action, the pair products and the matrix of HEX meshes, and the touching and
near tetrahedral pair products of meshes with tetrahedra, whose matrix stays
FP64. `Precision="fp64"` selects FP64 throughout. Sums always have FP64
accumulation. The pair-product qualification limits against CPU FP64 are 1e-4
relative for linear magnetization, 1e-3 for nonlinear magnetization and 1e-5
for B on the adopted cases.
