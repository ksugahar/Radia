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

First ROM: Modal-bulk SIBC. For a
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

## First ROM: Modal-bulk SIBC

Start with the public 5 mm conducting cube (conductivity 5.8e7 S/m,
permeability 4π × 1e-7 H/m). The independent full-order reference is
the scalar diffusion NGSolve FEM octant solve in
`validation_test/mixed_galerkin/cube3d/07_ngsolve_freq_sweep.py`
(SHA-256 `a7ebd16b6a850b0170ebe926f151712d5e260c5ff7f640343025605a2a6b50bb`).
Use the archived P4 L/10 and L/12 refinement setup, with symmetry planes
and Dirichlet outer faces. The proposed initial band is 1 kHz–1 MHz:
the existing reference samples 1, 10, 100 and 1000 kHz in this interval,
plus a separate 10 MHz point. The published rank-20 benchmark at 10 kHz
reports |Y| ≈ 3.443 S versus the Aitken reference ≈ 3.4319 S (+0.33%);
this is historical Modal-bulk SIBC evidence, not error from the proposed
exported ROM. Compare complex admittance (real and imaginary parts in S);
report |Y| in S and phase in radians as diagnostics. Confirm FOM mesh
convergence and sample intermediate held-out points before adopting a
ROM error limit. The cube uses scalar diffusion modes; extending to HCurl
is a separate validation case.

Use pinned Radia 5.5.x Python for offline full-order reference and ROM
production/validation. Where the application needs HCurl, produce bulk
modes with the HCurl Foster route and fit the rational SIBC contribution
over the approved band before constructing the finite realization.
For the cube use its scalar modal-bulk reference and rational surface
response. Record the method and verify against the independent FEM
response. Model setup and offline reduction/comparison may use the
explicit Python bridge. Matrix assembly through solve in the MATLAB
native route stays on the selected MEX backend. The external FOM remains
an independent Python reference.

Export `radia.rom.discrete_lti.v1` HDF5 with A_d, B_d, C, D and x0
as finite float64 datasets with explicit axes, zero-based indices where
applicable, UTF-8 port labels, SI units (voltage input, current output),
sample time in seconds, hold/discretization and declared frequency band
in Hz. Bind Radia version and wheel SHA-256, mesh and case hashes, FOM
solver settings, modal/auxiliary orders and per-output errors to the
artifact. Require checked .vol when the mesh enters MATLAB, and reject
out-of-domain or uncheckable configurations. Keep the thin online MEX
state and matrices resident behind checked handles, CPU first then
CUDA. Compare the same ROM and stimulus against Python separately from
ROM versus FOM. No tolerance adopted.
