# Claude Code - Radia Project Policy

Investigations remain in Git. Text: UTF-8/LF; binary/hash-bound evidence unchanged.
## Mission
Radia is AI-native, AI-operable electromagnetic CAE through MCP. Users set analysis plans, physical assumptions and acceptance criteria; AI assists tool operation and execution. Do not market autonomous AI design. Extend NGSolve only for missing engineering capability.
Scope: (1) complete and validate HDiv-MMM topology optimization; (2) improve repository and `radia-mcp` quality, validation, build, CI, packaging and release operation.
Do not add unrelated features. No backward compatibility: keep only the latest design; delete legacy paths, aliases, flags, shims and old releases; repository health comes first.
## Repository Boundaries
Radia, Simulink and MCP (including the Cubit MCP adapter in `radia-mcp`) and cubit-to-netgen release here. MATLAB Optuna and EqnEdit64 release separately. Scope commits and CI to the owner; each PyPI distribution owns its CI lane in `tools/ci_distribution_manifest.json`, and shared files trigger multiple lanes only for real shared ABI, build or integration changes.
`radia`: Python/pybind11 CPU distribution (Windows and manylinux x86_64 wheels on PyPI, no CUDA); its code and tests never import `radia_simulink`. `radia-gpu`: the CUDA native parts as a separate distribution pinned to the exact `radia` version, released after `radia` through GitHub Releases and the lab folder, never PyPI (user 2026-12-10). `radia-gpu` builds only against `radia`'s published extension interface and never edits `radia` CPU sources; CUDA work that needs a CPU change is a separate `radia` change, released first (user 2026-12-10). The CPU route stays the oracle for GPU agreement. `packages/radia-simulink`: all MATLAB/Simulink source, build and distribution, depending on `radia` one-way, released after `radia` as a CPU MEX release that does not wait for `radia-gpu` (user 2026-12-16). `radia-mcp`: cross-package knowledge/tools, optional GPU backend. `optuna-matlab` stays independent. `radia` wheels exclude CUDA, MATLAB/MEX and Simulink artifacts; each distribution keeps its own CI lane and release gate; `radia` publishes on its hosted Windows and Linux CPU lanes (see Evidence And CI). After access approval, Wisteria-A GPU results can provide additional evidence for development.
Package rules: `packages/radia-mcp/AGENTS.md` and `packages/radia-simulink/AGENTS.md` (CLAUDE.md alongside) extend this policy for their package; read them when working there.

- `src/`, `packages/`: production; integrations belong to their package owner.
- `tests/`: protect against breakage by future changes, every push, impact-selected: surrogate tests (an adopted case's coarsest convergence level vs its stored baseline; ~1 % off analytic is fine: it guards code, not accuracy) and lint-like contracts. Docstrings state `Guards:`/`Assumes:`; never independent validation.
- `validation_test/`: formulation soundness: p-convergence against cited, CAS-checked analytic solutions, independent solvers or measurements, plus CPU/GPU and platform parity; runs on triggers (covered code or dependency change, surrogate-test failure, baseline regeneration, adoption) and every adopted case gates release on the exact wheel (failed or incomplete blocks it; release notes mark validated vs experimental features).
- `validation_records/`: adoption decisions (user-approved criterion, rationale, evidence hashes) and champion data (finest/highest-order runs, speed and scale records) with version, source SHA and conditions; marked stale, never deleted, when covered code changes; CI checks schema only. Timings never gate.
- `docs/**/*.ipynb`: executed notebooks explaining Radia's implementation; not production interfaces or benchmarks.
- Job-owned scratch (`C:\temp`): disposable prototypes and generated work. `examples/`: retired; never add files.

Do not commit logs, transient solver output, binary backups, lock copies, generated inventories or root scratch. Commercial converters stay in independent private repositories, separate from MCP servers.
## Engineering Architecture
Prefer established public abstractions over proprietary plumbing.
- NGSolve owns spaces, orientation, Piola maps, curved geometry, quadrature, assembly, `CoefficientFunction` and `GridFunction` behavior.
- Generic FE CUDA (ngscuda, device assembly, sparse direct solvers, CUDA runtime loading) lives in the Netgen/NGSolve fork; Radia keeps only Radia-specific kernels and explicit backend selection.
- Cubit and build123d own CAD authoring; Netgen/NGSolve and Cubit own solver meshing; Gmsh is the post-processing target. Modeling APIs use neutral domain names: no reference commercial-solver brands in identifiers, docs, tests or commit messages, and no vendor API compatibility claims.
### Numerical Rules
- Radia/radia-mcp must not include implementations infringing CLN patents; preserve citations and independent methods, renaming is not removal, and select reduced order by measured operating-band error. Follow [CLN implementation policy](docs/CLN_POLICY.md).
- Call eigenmode-bulk + surface-impedance coupling **Modal-bulk SIBC** (formerly Foster + SIBC), never "mixed Galerkin".
- Use SI units; magnetization is A/m. Radia C++ matrix storage is row-major unless an external API owns the layout.
- PARDISO is not used in principle: direct FE solves use `sparsecholesky`, never a PARDISO fallback; MKL serves dense BLAS/LAPACK/FFT only. Linear true residual <= RELATIVE_LIMIT (1e-6), else raise; nonlinear/validation gates stay unchanged.
- Compare vector fields with `norm(B1 - B2)`; ESRF coil-yoke HDiv/FEM validation defaults to 1 % relative RMS on its declared core stencil, separately from solver convergence.
- Radia core Green functions remain Laplace/MQS/Darwin kernels. Use HACApK for core compact interactions; do not restore core ExaFMM. NGSolve BEM and its multipole/FMM facilities may serve smooth free-space BEM and Biot-Savart work.
- CPU FE work follows caller-owned `ngsolve.TaskManager()`. CPU exceptions: `p1_newton.SolveP1Newton` and `p1_linear.SolveP1Linear` own regions and reject active TaskManager for AMS setup; helpers stay caller-owned. GPU uses NGSolve device/NVRTC, no TaskManager extension/fallback. GPU-route CPU work retains CPU rules.
- Fail loudly on unsupported geometry, labels, ABI, convergence or backend state. Never silently substitute a numerically different route.
## Interfaces
Python/MCP is the first-class AI interface. Operational workflows use MCP or human-AI collaboration through Cubit for CAD/mesh and masked blocks in the single Radia Simulink library; the effectiveness of MCP+LLM vs Simulink+MCP is an open research question. Standalone PySide/PyQt panels and notebook workbenches are retired; Radia installs no Cubit plugin, menu or toolbar, and normal Radia Python must not depend on Qt.
Python API naming follows NGSolve. Use full CamelCase names and `import radia`. Work with Python-owned objects through their methods and properties. Remove obsolete public names with their callers in the same change. CPU and GPU field evaluation share one core.

### Bibliography
The bibliography is managed separately (private). Adopted validation records cite `validation_records/references.bib`.

### CPU / GPU Execution Policy (2026-10-11)
- CPU numerical default: 1 thread for independent optimization runs; multithreading supported, explicit 8-physical-core large-solve profile. Log TaskManager/OpenMP/MKL limits. Builds separate. One MEX source carries the CPU and CUDA routes; CPU routes create no CUDA context and are never removed; the CUDA MEX release build is paused (2026-12-08) until an affordable GPU host exists, not deleted; since 2026-12-10 the build host builds the CUDA MEX for its workstation GPU only for small CPU/GPU agreement tests and GPU-only tuning timings (never released, never compared with CPU).
- Windows builds: VS Build Tools 2022/MSVC 14.44 (hosted `windows-2022` image, version checked and failing loudly), MATLAB-bundled CUDA 12.8 for the compile check; Linux x86: Intel compilers + pip MKL; Wisteria-A GPU toolchain to be confirmed after access approval. GCC on Type I is reserved for user-ordered large upstream compatibility builds. The Linux x86 CPU route uses MKL. Python GPU runtime (2026-10-21): exact-version pip NVIDIA CUDA 12.8 runtime packages, loaded lazily on GPU paths only; wheels never ship the CUDA runtime.
- GPU scope (user 2026-12-16): new CUDA work only for the `radia.Field` route on workstation GPUs; opt-in FP32 precision, |H_gpu - H_ref| <= 1e-5 sum_s|H_s| vs the CPU FP64 oracle. Other CUDA work is deferred.
- Matrix residency (2026-11-02): H-matrices and sparse matrices, including blocks, factors, preconditioners and coarse operators, stay on the selected backend from assembly through solve. No CPU/GPU matrix transfers. Transfer only needed non-matrix inputs and requested results; log bytes and cost. Raise on backend failure. NGSolve owns its assembly and solver internals.
- No implicit CPU/GPU/Python fallback: select explicitly (`Backend="gpu"|"cpu"`), record the backend and raise on failure. GPU-first; measure speed per case; record parity/artifact hashes/validation JSON; Poisson does not certify AMS/HDiv-MMM.
## Mesh And CAD
STEP is the portable CAD standard (SAT for Cubit's ACIS workflow); the solver boundary is a checked `.vol` regardless of the creation route.
- Cubit meshes reach Netgen through cubit-to-netgen (in-memory `Mesh`, licensed Cubit machine); a `.vol` is `Mesh.Save` output. build123d + Netgen is the explicit alternative. radia CI consumes committed fixtures: a missing required fixture fails the test; only explicitly optional validation inputs may skip visibly.
- Drive Cubit headless (APREPRO/Python CLI) and export through `radia_mcp.cubit`. LLM/MCP Cubit execution starts its own headless official RPC server (`clarox -nographics -rpcport`, fresh auth key, Coreform's `cubitc` client; Cubit 2026.8 or newer) and never opens a window or attaches to a user's Cubit; conversion runs only in the external worker, and journal/.cub5 handoff is artifact-only.
- cubit-to-netgen is part of `radia` (shipped in the radia wheel) with its tests and all features (curving, refit, periodicity), written in Python on Netgen fork APIs exposed with pybind11 (curving, refit and periodicity stay C++ in the fork); it reads Cubit only at run time through `import cubit` in an external Python, never Cubit's bundled Python, and Cubit-dependent tests run on the licensed build host, before pushing converter changes, never in CI; the fork carries only the minimal Netgen hooks it needs. It writes no `.vol` of its own; its standalone repository is retired. `radia_mcp.cubit` keeps a thin Cubit MCP adapter. The converter stays in Radia; the fork gains only hooks that upstream Netgen can take. `radia` owns check-vol (`radia.vol_check`), used one-way.
- Every solver-bound `.vol` passes `check-vol` with its versioned label contract before solver or Simulink initialization. Label checks validate topology/naming; DesignSpec validates physical data. Preserve canonical CAD, mesh, contracts and generation sources; remove only verified scratch or superseded output.

## Evidence And CI

### CI Execution, Validation Evidence, and Notebook Policy (2026-09-03)

**POLICY** (radia and the Netgen/NGSolve forks; 2026-12-08, supersedes the 2026-12-01 A100 rule): the A100 validation host is retired. The build host (Windows) builds and tests the Python CPU route (pybind11) as the pre-push check and runs CUDA compile checks (MATLAB-bundled nvcc 12.8: sm_80, sm_75 for its workstation GPU, and sm_100 compile-only) and, since 2026-12-10, small CPU/GPU result-agreement tests on that GPU (isolated venv, pinned pip NVIDIA CUDA 12.8 runtime; no scale runs, never a release gate) and, since 2026-12-13, GPU-only tuning timings there after Wisteria-A access approval (variants of the same GPU route against each other, never against CPU, never a speed claim or gate; FP64-bound conclusions require confirmation on Wisteria-A after access approval); MEX CPU builds and tests also run there in the Simulink phase; it hosts one self-hosted runner, used only for the GPU agreement lane (user 2026-12-10). Flow2 Type I (PBS, outside CI) runs Linux x86 CPU checks. Flow2 Type II is retired. Wisteria-A (Linux x86_64, A100 sm_80, outside CI) is the planned host for GPU development, profiling, scale agreement and timing, pending access approval. Until approval, GPU execution is limited to small CPU/GPU agreement checks on the build host workstation GPU. Its compilers, nvcc, BLAS and scheduler are to be confirmed on first use. Windows CPU wheels are built and tested by GitHub-hosted CI on `windows-2022`. `radia-gpu` ships Windows x86_64 GPU wheels (sm_75-sm_120 + PTX; tested on sm_75) qualified on the build host's workstation GPU (user 2026-12-16).
Release gate (user 2026-12-10, CPU first, small and frequent releases): a distribution is released when its exact Windows and manylinux x86_64 CPU wheels, built by hosted CI at the candidate SHA, pass their suites and every adopted validation case passes on them; release when changes accumulate. `radia-gpu` is released after `radia` with passing CPU/GPU agreement on the build host's workstation GPU at its SHA (user 2026-12-16: Wisteria-A results can provide additional evidence after access approval); after access approval, its notes may show GPU-vs-GPU workstation timings, never vs CPU; `radia-simulink` (CPU) is released after `radia` and does not wait for `radia-gpu` (user 2026-12-16). GPU acceptance never gates a push.
Deployment follows release: radia is never an editable install; the build host runs a non-editable wheel rebuilt automatically from `main` (user 2026-12-11), every other host runs the verified release wheel, and pre-push checks build and test radia in an isolated venv; radia-mcp uses an editable development install on the build host and verified wheels everywhere else; the Cubit plugin and GUI are build-only. Lab Linux wheels (Flow2) are built from the released tag SHA and stay in the lab folder. Solver releases never change/version-gate those packages; retired targets stay excluded.
The build host runs only the pre-push check; hosted CI builds release wheels. Consumers use source-bound artifacts. NGSolve: metadata pin on its fork.
NGSolve starts from checked .vol files (`Mesh.Save`); Cubit runs headless only.


normal CI optimizes for fast, high-signal feedback and does not automatically rerun a failed deterministic test. Do not keep two tests whose purpose and failure signal are the same. When CI exposes numerical uncertainty, run only the relevant validation lane and retain its result JSON.

`docs/**/*.ipynb` introduces features through saved calculation records. Saved output is sufficient; an adjacent JSON and a runtime gate are not required. A docs-only contract lane parses changed notebooks. Public examples include saved parameterized WebGUI geometry/mesh and primary-field scenes.

Checks run before push only: a fast scoped check, then push; no CI after push, except the build-host GPU agreement lane (user 2026-12-10): every push to main that touches GPU code builds the CUDA route on the build host (workstation-GPU target, sm_80 and sm_100 targets compile-only) and runs small CPU/GPU agreement tests, never a release gate and never timing (GPU-only tuning timings are run by hand, not in CI); and the hosted policy job (user 2026-12-15): every push to main runs the repository contract and policy tiers on GitHub-hosted runners, and a failure is fixed forward. Agent pushes always run the tracked pre-push hook, never `--no-verify`; `main` rejects force pushes and deletion. CPU CI and release builds stay on GitHub-hosted runners. Heavy release checks run on release candidates. Release workflows, never developer hooks, publish immutable artifacts.
No workflow selects a retired or user-desktop runner.

### Tests For AI-Authored Code

Radia is implemented only by AI agents; humans do not write code. Tests therefore target AI-typical failures, not human slips:
- Acceptance criteria (validation thresholds, reference values, tolerances) are human-owned. Changing them requires explicit user approval; agents may only propose, with evidence.
- Lifecycle: computation time is scale. A feature is adopted when its user-approved criterion passes in `validation_test/`; the coarsest level becomes a `tests/` surrogate test calling the same production entries (<= 30 s target; runtime recorded); at creation and regeneration a temporary production mutation per guarded feature must fail it and pass once restored. Lint-like contracts: policy, packaging, API, fail-loud. Development unit tests are triaged when committed: contract, validation or deletion. Keep one failing test per distinct failure signal for every guarded feature. Retire or merge a test when a kept test detects the same breakage in the same production code. Delete clearly unneeded tests. Target 30 s per test and about 20 minutes for the full `tests/` suite on the build host. The suite time is a guide. Preserve detection power first. Baselines regenerate only after validation re-certification, with review (reason, diff). Explanatory milestones go to `docs/**/*.ipynb`, validated workflows to radia-mcp.
- Verified-reference rule: test a new implementation on identical inputs against a validated program, not its own output (MEX/GPU vs `radia` Python CPU; optuna-matlab vs pinned upstream Optuna), in CI on every build. Its author never certifies expected values or baselines; reciprocal review checks oracle independence.
- Assertions report actual and expected values. Prefer behavioral tests and generated single sources of truth over string-pinned text checks.
- Never claim results that were not executed; evidence carries the source SHA and artifact hashes. Keep files small enough for an agent's context.

Every AI output passes at least one independent check: a different agent or independent evidence, actually executed and able to fail. Routine changes take one (the pre-push check, fixed forward on failure); editable MCP maintenance uses focused checks and live-tool verification. Releases, deletions and acceptance-criteria changes take at least two; criteria changes also need user approval.
Prefer cheap independent checks over exhaustive enumeration: the necessary, sufficient and minimal set, two detectors where code changes often, one where it is mature.

### Compute Host Routing

Develop CPU on the build host (pybind11) and run Linux CPU checks on Flow2 Type I. The planned Python GPU host is Wisteria-A (Linux x86_64, A100 sm_80, outside CI), pending access approval. Develop MATLAB/MEX CPU on the build host in the Simulink phase. Timings are diagnostic.
Before remote work, probe reachability, running jobs and available memory. Use an idle host and one heavy job at a time; preserve active timing jobs and never stop another session's jobs.
CPU/GPU jobs: build-host CPU <=8 physical cores/job and <=6 host-wide is unconditional: no admission, owner-pool, idle-core or load gates. Count all CI/build/validation/research trees, not compiler children; <=6 TOTAL. After access approval, GPU scale, claim timing and validation jobs will run on Wisteria-A (one timing job at a time); until approval, run only small CPU/GPU agreement checks on the build host workstation GPU. After approval, use per-kernel FP64 and bandwidth analysis to plan Wisteria-A measurements, and measure on Wisteria-A for claims; record host CPU use, avoid oversubscription. Keep artifact/architecture/ABI/runtime/owner scope; no install/config or unverified substitution. Never stop, repin or overwrite others' jobs/runtimes. Outside-frame CPU and other remote, environment, deployment/publication actions retain authorization.
Use an isolated venv; preserve other/shared runtimes, BelowNormal, owned no-breakaway containment and absolute deadlines. Memory caps need specific justification. `owner.json` records owner/source/runtime/start/deadline/job count/resources; result JSON records actual topology/affinity/NUMA/threads/memory. Runs over about 30 minutes never gate a push; never repeat one-off comparisons.
After access approval, the GPU speed bar is the CPU of the same Wisteria-A node, 16 cores, on the same inputs and in the same job (no release condition since 2026-12-16). A GPU route counts as faster only when its total, including matrix build and transfers, beats that bar. Measure speed/setup/transfers/total time; save hardware/threads/memory/versions in JSON.
Historical timings retain provenance; neutral roles only. Keep host maps/originals/hashes/IPs/paths private; never relabel hosts.

**POLICY**: Every benchmark script saves a machine-readable JSON result.

### Compute Scratch Cleanup

Remote compute jobs finish only after verified recovery and cleanup of their job-owned scratch: recover JSON, logs, commands, identities, hashes and non-reconstructible inputs to private storage, verify hashes, delete the remote copy, then verify and report the deletion. Never blanket-delete scratch: preserve active/queued jobs and CI, resolve approved absolute targets and reject escaping links/junctions. Retention needs an explicit owner, reason and cleanup trigger; compute hosts are not archives.

## Build And Release

- Hosted CI builds the Windows CPU candidate (`Build.ps1`/CMake, reviewed sources) at one SHA; workstation-GPU agreement at the same SHA backs a `radia-gpu` release; CPU-relative GPU speed claims require measurements on Wisteria-A after access approval. Never substitute dev artifacts into released runtimes or others' runtimes.
- PyPI: Windows and manylinux x86_64 CPU wheels, both built by hosted CI at one candidate SHA; lab GPU wheels stay outside PyPI.
- Dependency versions live in package metadata and CI; do not duplicate pins here. Retire old builds/fallbacks/toolchains after consumer/unique-work checks; no rollback reserves.
- Install MKL from its supported package dependency; do not bundle MKL or an Intel-specific NumPy build. `radia_motor_rom.dll` is Radia-owned. Release wheels contain no third-party DLLs except dependencies explicitly permitted by packaging policy.
- `release-quad` gate: required lane receipts for the release gate above (exact-source CI, artifact hashes, native/machine gates); deploys nothing; legacy `release_quad.py done` is not it; host bindings/skills stay private. Keep exact-wheel/scientific gates separate. Verify fresh imports after deployment. Before tagging dispatch `Radia Native Release` at that SHA; `ci-verify` requires success.

## Optuna

optuna-matlab is a CPU-only MATLAB add-on built, compared against the pinned
upstream Optuna in its own CI, and released in ksugahar/optuna-matlab. It knows nothing
about Radia: no references, dependencies or `+radia` namespace. Radia may
publish optional radia-simulink examples that call `optuna.*`, with their own
verification against the released add-on (exact version and MEX hash); they
are never an optuna-matlab release condition. radia, radia-mcp and their CI
neither use nor test optuna-matlab. Generic Python use stays with upstream Optuna and optuna-mcp.

## Git And Agents

- Never reset, clean, stash, delete, or overwrite another session's WIP.
- AI-driven flow (2026-11-29): no pull requests, no per-task branches, worktrees or WIP stacks; one persistent checkout per agent on `main`; small frequent commits, `git pull --rebase`, a fast check of what you touched, push yourself.
- One executor per change and job: the implementer runs its change-scoped pre-push check, pushes and fixes forward from `git log` (a subagent may help). No review wait, no revert-and-wait, no history rewrite. Commit only files the task owns.
- Release by SHA: a candidate is one `main` SHA in the release status file. Every lane receipt records it with artifact hashes; an agent other than the implementer verifies them and the published files, then tags that SHA, not `main` HEAD, once the user approves. A failed lane means a new fixed SHA and all lanes again; later commits never change a fixed candidate. Full lanes, `tools/ci_precheck.py` and criterion/tolerance/baseline approvals stay.

Domain knowledge lives in repo knowledge/skills, not session memory. Session roles, review transport and host maps are private local configuration, not repository policy. User assignments prevail.

## Detailed Guidance

Details: focused skills and `packages/radia-mcp/src/radia_mcp/**/knowledge/`. Fix conflicts with focused regressions. Do not expand this file into a second manual.

## Private Commercial Reference Comparisons (2026-10-07)

Commercial comparisons, including all inputs, outputs, values, figures, logs, reviews and provenance, are private lab data. Exclude them from public commits, docs, packages, releases, CI, papers, presentations and links; anonymization never permits publication. Transfer only general algorithms without comparison data, validated independently on analytical, public or publishable cases. Publication needs an explicit user policy change and license clearance. Applies to Codex and Claude; never a reason to delete, move or rewrite existing artifacts or history.
