# Radia MATLAB
MathWorks' official MATLAB MCP Server is the execution substrate. The MATLAB
Agentic Toolkit owns generic MATLAB workflows and the Simulink Agentic Toolkit
owns generic model inspection, editing, checking, and testing. This
package adds the Radia/NGSolve MEX capability contract, support for the
table-backed `radia-optuna` MATLAB layer with `SimulinkRunner`, and 43 generic ML/RL
gates backed by 86 self-contained MATLAB functions. The Simulink surface also
contains the validated 50 Hz TEAM 28 full-FEM force-height LUT and a numeric
HCurl Eddy Bubble reduced-state bridge in Foster modal form. The bridge
consumes trusted decay rates and modal inputs, solves harmonics in the
diagonal modal form, and builds a passive discrete state-space model; NGSolve remains the owner of
mesh assembly, high-order geometry, and DoF orientation. Acoustic FEM/BEM
remains separate.

Use `matlab_official_server_status` to inventory the installed official server
and Agentic Toolkit configuration before troubleshooting a connection. It runs
only the server's `--version` probe and does not start MATLAB. Missing servers,
failed or empty version probes, and malformed toolkit configuration report
`needs_attention`. Installed version information is not proof of the latest
upstream release. `RADIA_MATLAB_MCP_SERVER` overrides automatic discovery.

Use the official `model_read`, `model_edit`, `model_check`, and `model_test`
tools for generic Simulink work. Radia extensions own domain-specific CAE,
MEX, artifact, and validation behavior, not generic connection notices or model
operations. Keep custom-library toolkit configuration project-relative so
projects can move between development hosts without embedded workstation paths.

Call `matlab_optuna_mcp_route` first, then call `matlab_optuna_health` before
executing or releasing the MATLAB package. radia-optuna ships only a MATLAB
add-on (`.mltbx`); set `RADIA_OPTUNA_ADDON_ROOT` to the installed add-on folder
and `RADIA_OPTUNA_SOURCE` to a clean checkout at the SHA in `optuna_pin.json`.
The health gate checks the add-on receipt, MEX SHA-256, identifier and version
against the pin, compares the add-on tree with the pinned source, and derives
its counts from the pinned source's evidence ledger (public-API coverage,
oracle hashes, test-policy manifest), its gateway command table, Simulink entry
points, and upstream notices; never replace those checks with a fixed class or
function count. Every shared operation present in the
official `optuna/optuna-mcp` live `tools/list` belongs to that upstream server;
radia-mcp must not proxy or reimplement it. Radia owns the MATLAB differences:
table/MAT persistence, `OptimizationSession` lifecycle/checkpoint/selection,
Simulink pause/resume/select/apply controls and telemetry, MATLAB
parallel execution, `optuna_mex`, and CAE artifact adapters. For Simulink
optimization, use the MATLAB-native `radia.optuna` route rather than calling
MATLAB Engine once per Python Optuna trial. `Study` and `Trial` remain readable
MATLAB objects and own MAT persistence. The required independent `optuna_mex`
gateway is inspected with `radia.optuna.nativeStatus`; a missing-MEX fallback is
not permitted. The Optimization block exposes start/cancel/pause/resume/apply,
selected/current/checkpoint telemetry, attempted/pruned/failed trial counts,
and a numeric failure class while preserving failed CAE trials. Generic Python
Optuna and its official MCP server remain external
tools, not dependencies of the Radia Simulink loop. Seeded numerical comparison
uses the pinned upstream `optuna` release directly, because the verified
upstream MCP sampler tool does not expose a seed.

Use `matlab_optuna_oracle_plan` to select the checked differential suite and
obtain code for the official MathWorks MATLAB MCP Server's
`evaluate_matlab_code` operation; the plan runs the pinned source's MATLAB
tests against the installed add-on. Fixtures are regenerated only in the
radia-optuna source repository (direct pinned upstream `optuna`, and the
official `optuna/optuna-mcp` stdio transport), never by radia-mcp. Use
`matlab_optuna_benchmark_plan` for same-host, identical-input cold/warmed
measurements. Finish with `matlab_optuna_release_gate`, which requires the pinned
installed add-on identity (receipt, MEX hash, identifier; optionally the
released archive SHA-256), all policy-classified MATLAB
tests, standalone Simulink success and typed-failure paths, seven-table MAT
resume, equal seeded checksums, and MATLAB warmed medians no slower than the
pinned Python oracle. These Radia tools plan and validate the MATLAB difference;
they never proxy upstream Study/Trial tools or replace the official MATLAB
execution server.

Respect upstream stewardship when using this route. `radia-optuna` is
independent and unofficial, uses no Optuna logo, and must not imply affiliation,
sponsorship, or endorsement. Preserve the applicable Optuna/`optuna-mcp` MIT
notice for copied or redistributed upstream material. Oracle regeneration runs
the official MCP locally over stdio with a fresh temporary SQLite database;
routine tests consume the checked fixture, never open Dashboard, never touch
shared or production storage, and never automatically file an upstream issue or
pull request. Public attribution is: "Optuna, the Optuna logo and any related
marks are trademarks of Preferred Networks, Inc."

For a reusable file exchange, call `radia.vim.ExportHCurlEddyFosterJSON` from
the NGSolve/Python side and load it with
`radia.simulink.loadHCurlEddyFosterModel`. The exchange holds the Foster
decay rates, the modal input matrix and, optionally, the modal force
operator; `radia.simulink.solveHCurlEddyFosterHarmonic` and
`radia.simulink.evaluateHCurlEddyFosterForce` give the phasor response and
time-average force. The Team28 export driver is
`validation_test/maglev/team28_coilbuilder_eddy_bubble.py`. This is a
numeric reduced-model bridge, not a MATLAB reimplementation of NGSolve mesh
assembly.

The CoilBuilder moving-disk model is intentionally narrower than the numeric
state bridge: `makeTeam28CoilBuilderPlant` and
`radia_team28_coilbuilder_dynamic.slx` interpolate a validated 25-position,
50 Hz cycle-averaged force family while advancing only the slow mechanical
state. They do not resolve the carrier, advance electromagnetic states during
motion, include motion-induced EMF, or identify damping from measurement. Use
the maglev MCP `team28_cycle_averaged_motion_gate` before promoting this model;
the accepted scope is `cycle_averaged_mechanical_motion`, not
`full_electromagnetic_transient`.

The first high-level Python-free assembly path is
`radia.ngsolve.hcurl_eddy_foster_model`. It calls the MEX-native HCurl response
reduction on a `.vol` mesh, returns `M_r = V' M V`, `K_r = V' K V`, and
`P_r = V' ports`, and forms a local diffusion Foster model with user-supplied
conductivity and reluctivity. This is the MATLAB/Simulink route for the
high-order local FE projection; it is intentionally distinct from the full
HCurl-VIM Laplace/BEM inductance and rationalized SIBC path.

For moving coupling, use `radia.vim.ExportHCurlEddyFosterFamilyJSON` with a
strictly ordered height coordinate and one shared reduced R/L pair, so one
Foster mode set serves every height. MATLAB loads it with
`radia.simulink.loadHCurlEddyFosterFamily`, evaluates the selected snapshot
through `radia.simulink.interpolateHCurlEddyFosterFamily` (only the modal
input and force operators move), and exposes the result through
`buildHCurlEddyFosterFamilyModel`. The block force is the instantaneous
product `K*z(t)*i(t)`, whose cycle average is the phasor time-average force. The default policy is
linear interpolation with an error outside the sampled height range; clamping
and PCHIP are explicit opt-ins. Python/NGSolve is therefore a preprocessing
dependency for assembling the family, not a runtime dependency for MATLAB or
Simulink.

Use `matlab_radia_mex_contract` to inspect the current C++ `radia_mex` command
list and the explicit non-parity boundaries. Use `matlab_optuna_mcp_route` for
upstream-versus-Radia ownership and `matlab_optuna_simulink_contract` for the
MATLAB optimization and Simulink difference workflow. Use
`matlab_optuna_compatibility_contract` for the checked pinned-upstream Optuna
surface and version/hash provenance, and `matlab_optuna_oracle_audit` before
reporting supported parity. Never describe the MATLAB layer as a complete or
drop-in Optuna implementation unless the generated required-scope evidence
closure has zero missing, asserted, and unmapped entries; wider inventory
assertions must remain separately counted. Use `matlab_optimize_build` to generate official-MATLAB-MCP
ready code; a sequential explicit-seed build is eligible for the upstream
oracle, while a parallel build is a MATLAB integration contract. The MEX
boundary shares numerical contracts, not Python object
identity: NGSolve continues to own meshes, spaces, Piola maps, and FE
orientation.

For analytic electromagnetic sensitivities, use
`radia.topopt.optimizeAdjoint` with `Solver="mma"` or `Solver="sqp"`.
Objective and constraint gradients are mandatory and use a
design-by-constraint Jacobian. `radia.topopt.checkAdjointGradient` is an
explicit QA diagnostic, not a production finite-difference fallback. The
native HCurl material-topology path is
`radia.topopt.optimizeHCurlActivationAdjoint`; it consumes the existing MEX
complex-adjoint result and enforces the material-volume inequality in MATLAB.
