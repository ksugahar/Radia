# radia-gpu

Install the Radia CPU wheel and its matching CUDA companion wheel in the same
environment. The companion requires exactly the same Radia version. Select
`Backend="gpu"` on Radia operations that support it.

Windows x86_64 is the release target (sm_75 to sm_120 plus PTX; agreement is
tested on sm_75). Linux GPU wheels await access approval and build qualification on Wisteria-A. The CUDA driver is provided by the host and the
CUDA 12.8 runtime libraries are provided by pinned Python dependencies.

The versioned `radia.backends` entry point `gpu.v1` resolves backend
components on demand. The companion validates its native build receipts
against the installed Radia extension before loading CUDA.

The native build reads the shared numerical headers and fork ABI identity
from the installed CPU wheel.
