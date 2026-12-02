# MATLAB port routing

This document records stable port contracts. Keep milestone progress and run evidence in the owning execution plan.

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

First ROM: angle-periodic motor. For a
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

## Later ROM: Modal-bulk SIBC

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

## First ROM: angle-periodic motor

Start with the public two-tooth salient-stator PM rotor in
`validation_test/radia_mcp/test_motor_cogging_torque.py`. The FOM uses
`solve_planar_magnetostatic` and `eggshell_torque_2d` through the
motor pack's planar workflow, followed by
`motor_periodic_torque_sampling_gate` on the computed trace. The first
fixture is open circuit, 1 mm stack, 0–180 mechanical degrees sampled
every 15 degrees; the repeated endpoint is excluded from spectra.
This FOM uses the NGSolve fork via the Radia 5.5.x Python environment.

| Analysis | Current motor entry and path |
| --- | --- |
| Torque vs angle and cogging | Planar magnetostatic solve plus weighted stress integration; periodic sampling and cogging cross-lane gates consume traces. Offline Python bridge with fork wheels; native assembly through solve requires the SDK and MEX. |
| Flux linkage and back-EMF | `motor_circuit_field_analysis`, `motor_phase_flux_park_alignment_gate`, `motor_back_emf_cross_lane_gate`; offline solve via fork wheels and explicit bridge. Sweep at a declared speed and angle convention. |
| Current/angle sweeps and Ld/Lq | `motor_ipm_two_run_ldlq_gate` checks an existing two-run extraction; use the planar FOM for samples. A validated full current/angle map remains a gap. |
| Losses and efficiency | `motor_electrothermal_result_chain_gate` checks handoff and `motor_hollaus_eddy` supplies method guidance. A calibrated complete loss and efficiency map remains a gap. |
| Magnet demagnetization | `motor_permanent_magnet_demagnetization_history_gate` and `motor_pm_absolute_demag_three_way_gate` check supplied evidence. A loaded-motor ROM demagnetization route remains a gap. |

Use `AnglePeriodicMotorROM` and the existing motor ROM export as the
offline Python route. Define HDF5 `radia.motor.angle_periodic.v1` with
finite float64 angle-indexed inductance (H), resistance (ohm), phase
flux linkage (Wb), cogging coenergy (J) and state tables with explicit
axes, UTF-8 labels, zero-based indices where applicable, mechanical
angles in radians, period, current envelope in A, time in seconds,
and input/mesh/wheel hashes. Validate periodic closure and applicability.
The first open-circuit FOM can bound cogging accuracy only. Loaded
current/flux and back-EMF limits require corresponding FOM traces.

The online Simulink block uses a thin CPU MEX adapter to
`radia_motor_rom.dll` with checked uint64 ownership, typed ports,
sample time, reset and cleanup; validate against same-file Python
replay before comparing to FOM. The C ABI CPU kernel itself needs no
NGSolve SDK; the shared MEX target still requires the approved SDK.
CUDA replay is a later stage and has no verified matching kernel.
Setup and post-processing use the measured route-selection rule;
angle-periodic replay keeps resident state and matrix solves in MEX.
0.1.5 scope and criteria are unchanged.

## Motor-control environment

The controller connects to a plant with an explicit drive mode. In voltage
mode the current loop sends phase voltages in V and reads phase currents in A.
In prescribed-current mode the input is phase current and the plant evaluates
flux linkage and torque for that operating point. Mechanical mode either
takes commanded mechanical angle/speed or integrates angle and speed from
electromagnetic torque, load torque, inertia and viscous friction. Positive
load torque opposes positive rotation. The speed loop uses measured speed
and sends its current reference to the current loop. Plant outputs are abc
currents, abc flux linkage (Wb), torque (N·m), mechanical angle (rad) and
speed (rad/s). Declare sample time in seconds and initial angle, speed and
currents; reset restores that state. Define update/output ordering before
closing the loop to avoid algebraic loops.

Use abc phase order and an amplitude-invariant Park transform with d-axis
aligned to the positive rotor flux, q-axis using the negative sine row,
and electrical angle equal to pole pairs times mechanical angle plus a
declared offset. Record phase sequence, sign, offset, pole pairs and
peak/RMS convention with the data. Use the inverse transform for controller
commands and qualify the convention on a fixed phase/angle fixture.

The explicit Python bridge is the offline entry for table generation.
The existing public FOM can supply an open-circuit cogging table using
the pinned Python fork wheels; MATLAB does not generate a mesh. This
table is only one input to the plant: loaded flux/current and resistance
data must also exist before a ROM can drive the closed loop. The CPU
plant will load the full angle-periodic ROM HDF5 and own the evaluator
through checked MEX handles to the existing motor DLL. The shared MEX
build needs the approved SDK. CUDA replay follows CPU parity.

| Existing component | Fit and gap |
| --- | --- |
| makeMotorAngleFamily and buildMotorAngleFamilyModel | Angle-indexed legacy model and model builder; check compatibility with the full C ABI plant and typed control ports. |
| motorAngleFamilyMexSFunction | Existing discrete block pattern; full motor DLL handle lifecycle, reset, and drive-mode contract remain open. |
| motor_rom_export.py and motor C ABI | Offline bundle export and native CPU step; versioned HDF5 reader and installed MEX parity remain open. |
| Public open-circuit FOM trace | Cogging table input; supplies neither loaded flux nor controller-ready current dynamics. |

The open-circuit exchange uses the same angle-periodic schema with a
/cogging group and content=cogging_only. A plant loader must require the
electrical and mechanical datasets before accepting an artifact for replay.
The two-tooth fixture has a permanent magnet, iron and air, with no
winding regions. Loaded flux and winding resistance require either a
declared winding extension (phase regions, turns and resistance inputs)
or a public loaded motor fixture with those inputs already defined.

### Loaded motor-control reference

Use the public two-pole IPM AGE benchmark's concentric-ring solve model
for the loaded reference. The numerical model uses the benchmark's
fundamental winding sheet and shared radii and magnet material. The
slotted and buried-magnet CAD is a separate geometry case. The three
phase axes are spaced 120 electrical degrees apart, with one pole pair
and a Park offset derived from the fundamental open-circuit phase flux.
The FOM sampling grid uses its original zero offset, recorded separately. Use 30 nominal fixture turns and calibrate
the effective current sheet to 6e6 A/m² at 10 A as in the benchmark.
Phase resistance (0.2 ohm), end-winding leakage (100 µH), rotor inertia
(2e-5 kg·m²) and viscous friction (1e-5 N·m·s) are assumed fixture inputs.
The 13 mechanical positions span one electrical and mechanical period
without duplicating the endpoint. The dq cross samples zero and ±10 A
on each axis to cover both excitation signs at the benchmark current.
The current-loop smoke commands stay within that envelope; a full
two-dimensional domain or saturated material requires further samples.

Generate the HDF5 and Python reference with tools/ipm_age_reference.py.
It uses the native AGE factorization and Radia's angle-periodic CPU
replay. The three 4 ms traces exercise prescribed current, voltage and
cascaded current/speed feedback. Preserve FOM-vs-ROM errors separately
from the future MATLAB replay parity and qualify tracking over a longer
case before adopting a performance or accuracy limit.

## NGSolve motion routes for Simulink

These are planned thin MEX routes. CPU qualification comes first;
availability of a backend-resident CUDA matrix chain must be demonstrated.

| Route | Setup and resident matrix chain | Simulink step and port work | Python parity |
| --- | --- | --- | --- |
| AGE harmonic air-gap coupling (airgap_element, airgap_machine, age_periodic_motion) | Option B may use Python to describe a checked .vol, FE space, winding and a typed gap spec: model kind, inner/outer radii ri/ro for an annulus (planar gap dimensions for a planar case), harmonics and labelled interfaces. MEX assembles the FE operator and adds its analytic harmonic DtN coupling natively, using resident projection vectors, sparse factor and low-rank correction. The matrix chain has no Python callback. | For the fixed-operator annular sweep, rotation changes the excitation phase only; each requested FOM output still needs the RHS update, reused solve and output projection. No rotation-driven remesh or refactor. Requires the approved NGSolve SDK. Category (c) only if needed to share native harmonic projection/coupling and low-rank solve with Python; MATLAB supplies scheduling and typed inputs without duplicating numerics. Treat planar parity separately. | Pin Radia 5.5.0 and hash the motor-pack source. Compare the existing Python AGE route on identical checked mesh, labels, modes, excitation and angles: matrix action and residual, phase, torque and any supported linkage. Verify one setup across the sweep. |
| Pitch-based rotor stepping (radia.periodic_step_reuse.PeriodicStepReuseSolver) | Option B may describe a checked mesh, space, timestep, pitch permutation and orientation signs. MEX owns K/M assembly, the step operator, signed state permutation and reused sparsecholesky factor or native SparseSolv AMG/AMS PCG preconditioner. Keep matrix, history and handles resident. | Per step apply the signed pitch shift, update the load/history RHS and perform the reused solve plus residual check; this is a pitch-step method with a verified permutation, not a continuous arbitrary-angle phase shift. Requires the NGSolve SDK; category (a) for existing shared native solver primitives and (c) if needed for shared resident shift/RHS orchestration. MATLAB configures and schedules the block. | Compare the Radia 5.5.0 Python solver on the same matrix/form spec, backend, timestep, signed permutation, excitation and initial state; compare shifted state, full history and true residual. Check rejection of invalid permutations or changes that invalidate setup reuse. |

For both routes, collect per-step update and solve timings separately
and record setup reuse. No new physical model, block or gate is introduced
by this plan.

## CPU MEX adapter contracts

The MEX adapters call the native implementation behind the Python
bindings. The Python orchestrators below are parity references and show
which native operations need to be composed. These command names are
proposed for the shared gateway, pending native entry qualification.

| Proposed command | Python reference and native boundary | MATLAB arguments and return |
| --- | --- | --- |
| age.setup | airgap_coupling + airgap_factorize; FE setup and the bilinear harmonic projection and Woodbury factors | Checked .vol and typed gap/space/material spec, frequency, excitation basis; returns a checked uint64 AGE handle |
| age.step | airgap_solve + airgap_torque; keep the bilinear products (no complex conjugation) and free-DOF residual check | AGE handle, mechanical angle in rad and source amplitudes; returns signed torque in N·m, the true residual and optional ring phasors |
| periodic_step.setup | PeriodicStepReuseSolver constructor, including NGSolve sparsecholesky or SparseSolv native PCG with CompactAMG/AMS | Typed space/form spec, dt in seconds, zero-based signed permutation, explicit method and initial state; returns a checked uint64 step handle |
| periodic_step.step | PeriodicStepReuseSolver.step; signed shift, history RHS and resident solve | Step handle and load input; returns residual and requested state observations. The previous state stays native. |
| reset / release (each route) | Reset mutable state to the setup initial state; release only the matching owned handle | Checked handle of the matching route and backend; reset retains valid setup and release invalidates the handle |

Use the existing explicit cpu backend token. Keep route-specific
handle ownership and reject wrong-route/stale handles and unsupported
methods. Commit a new state and increment the step counter only after
a successful residual check. A change to mesh, space, frequency, dt,
method or coupling requires new setup. Emit setup/solve counts so one
factorization or preconditioner build can be verified across steps.
The first pitch oracle uses sparsecholesky; AMG and AMS are separate
cases. Category (c) shared work is needed where the reference combines
native primitives in Python and no equivalent native entry exists
(e.g. the AGE low-rank solve and pitch history update). Do not
implement a second numerical algorithm inside the MEX adapter.

### Fixed CPU parity inputs

- AGE: reuse the two-region annulus and typed request in
  `validation_test/radia_mcp/test_age_periodic_motion.py`. Start with the
  static case (radii 0.10/0.11 m, harmonic 2, eight angles at pi/8,
  axial length 0.05 m), then repeat on its 200 Hz complex variant.
  Freeze the generated .vol and check-vol label receipt before using
  the same bytes in both routes. Store angle, signed torque and reused
  setup evidence. Record the checked residual and ring phasors where
  the Python reference exposes them; mark reference gaps explicitly.
- Pitch step: reuse the signed 12-DOF SPD ring in
  `tests/test_periodic_step_reuse.py`, dt 0.01 s, one-position shift,
  alternating signs, eight saved loads from seed 42, and zero initial
  state. Feed the sparse matrices as controlled diagnostic inputs to
  the resident native step chain; production assembly remains native.
  Persist actual loads and the zero-based mapping so MATLAB never
  regenerates a random stream. Compare full state and residual with
  Python and use the test's independent dense replay as a second check.
  Check setup count one, reset repeatability and failed-step rollback.

Use the published Radia 5.5.0 wheel by hash for both references and
record the AGE motor-pack source SHA separately. An identical shared
kernel and execution order is a candidate for one-thread bitwise
comparison. For other results record numerical differences and seek
approval before adopting a tolerance. No new release command or
qualification claim is made before the approved SDK and native entries.

The SDK-independent `native/cpu_mex/motion_adapter.cpp` marshals these
commands to a CPU native provider. Setup takes a UTF-8 HDF5 path; AGE
step takes angle and an excitation vector, and pitch step takes a load
vector. Step returns an observation column and the relative residual.
The provider must define observation layout against the typed fixture
and own handle identity, lifetime and rollback. Gateway registration,
provider implementation, link and numerical parity remain pending.

### Zero-eddy 2D pitch comparator

The 13-position magnetostatic annulus is an additional CPU comparison
case for SparseCholesky and AMG-PCG. Use the identical checked fixture
mesh, 96 free DOFs, signed pitch mapping, initial state and 13 stored
loads from the HDF5 oracle (M = 0). Compare each route to its Python
trace and to the independently reassembled rotated-mesh reference.
Record true residual, rotor-frame radial and tangential flux density
at the stored probe angles, torque, and setup and per-step times.
Report one setup per solver and retain any discrepancies. Timings are
diagnostic and no new acceptance threshold is adopted.
