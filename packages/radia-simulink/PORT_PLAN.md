# MATLAB port routing

The table describes candidate ports beyond the four approved 0.1.5
commands. MEX-required routes keep matrices, factors and preconditioners
on their selected backend. Use checked handles and verify parity against
the published Radia 5.5.x Python route, recording the exact wheel hash.
For measured routes, compare setup, warm median, transfer and total
time on identical inputs. Choose the CPU route first; GPU work follows.

| Port unit and route | Decision | Fork SDK needed by the kernel |
| --- | --- | --- |
| 1. Fields and native algebra: field and force evaluation | Measure | No for native Radia geometry and filament kernels; yes for NGSolve field operators |
| 1. Native sparse matrix assembly through PCG/solve | MEX required | Yes for current NGSolve-backed CSR; no standalone Radia resident chain verified |
| 2. Mesh authoring, OCC, refinement and Netgen APIs | Excluded | No MATLAB API |
| 2. FE space, checked .vol, boundary and material setup | Measure; explicit Python and versioned space spec permitted | Yes for native NGSolve setup; Python uses its own pinned fork wheels |
| 2. FE assembly, matrices, preconditioners and solve | MEX required | Yes |
| 3. Integral and thermal coupling: BEM/PEEC matrix chain and IH resident CUDA | MEX required | No for dense Radia Galerkin assembly alone; yes for current coupled FE/IH route; verify any SDK-free consuming solver |
| 3. Integral and thermal coupling: configuration, post-processing and thermal material inputs | Measure | Depends on the selected material and field operations |
| 4. Engineering composition: PRIMA/ports, motor ROM DLL, Modal-bulk SIBC, maglev/ports | Measure for offline ROM construction and online evaluator; MEX required for matrix assembly and consuming solves | No for motor C ABI and fixed linear replay itself; yes for listed NGSolve full-order producers; confirm resident MATLAB gateway support |
| 5. Optimisation and beam: objectives and orchestration | Measure; explicit bridge for xtrack, build123d, torch, scikit-image, trimesh or netCDF4 where needed | No for those Python dependencies themselves; solver dependencies follow the matrix chain |

## ROM inventory

| Family | Producer and evaluator | Validation gap |
| --- | --- | --- |
| PRIMA/ports | PRIMA HACApK descriptor export; Python response via DescriptorPortModel. Legacy MATLAB LTI paths. | Versioned HDF5 and same-file resident CPU/CUDA replay; FOM operating band |
| Motor ROM | Angle-periodic export; Radia-owned motor ROM C ABI and Python evaluation. | MATLAB handle adapter, CUDA replay and held-out motor FOM response |
| Modal-bulk SIBC | HCurl Foster modes and rational SIBC augmentation; existing MATLAB modal helpers. | Bounded finite realization, parity and FOM frequency response |
| IH | Offline operator assembly; resident CUDA update with linear material mode. | Define a reduced artifact and distinguish replay parity from coupled FOM error |
| Maglev/ports | Fixed and moving modal models; MATLAB family helpers. | Same-file replay, validity bounds and fixed in-domain FOM comparison |

First candidate: linear PRIMA or modal replay for the ROM path. For a
separate SDK-free matrix-chain spike, the Radia dense Galerkin assembler
is a candidate only once a compatible shared consuming solve and a
supported gateway build are identified. The motor DLL consumes ROM
tables and does not establish a full-order matrix assembly route.

## Galerkin assembly and solve

The Python P1/P2 assembly entries are
`radia._radia_pybind._AssembleSLDL_Galerkin` and
`_AssembleSLDL_Galerkin_P2` (bindings in src/lib/radia_pybind.cpp).
Use the same mesh, DOF ordering and quadrature for assembly parity.
For solve parity, the production reference is
`radia.bem_sibc_solver`'s `solve` on the same excitation, impedance,
frequency and gauge. Its consuming `_solve_with_gauge` assembles the
gauge-augmented system and calls SciPy LU. `solve_hacapk` instead uses
SciPy GMRES over the native HACApK matvec. The existing
`HACApKBEMManager` binding supplies compression and matvec, with no solve
entry. No existing shared native solver consuming this exact
gauge-augmented system was identified. A generic dense solver is a
candidate primitive, pending a shared gauge/system construction contract
and parity against the production Python solve. Defer integration to the
approved architecture-B SDK; any shared C++ change requires coordination.
