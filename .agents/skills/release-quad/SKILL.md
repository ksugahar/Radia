---
name: release-quad
description: Prepare, verify, and hand off CPU and Python GPU release artifacts from one fixed source.
---

# Radia release

Qualify the Windows and manylinux x86_64 CPU wheels from one main SHA.
Release when changes accumulate. The CPU wheels exclude CUDA. Release
radia-simulink (CPU) after radia; it does not wait for radia-gpu. Release
radia-gpu after radia with passing CPU/GPU agreement on the build host's
workstation GPU at its own SHA (Wisteria-A results can provide additional evidence after access approval). GPU builds use the published CPU extension interface.
Release any prerequisite CPU changes through Radia first and use the CPU
implementation as the GPU agreement reference.

| Order | Role | Work and evidence |
| --- | --- | --- |
| 1 | CPU build host | Develop and debug the CPU implementation. Run the shared precheck and the affected CPU checks. Hand off the checked source for the hosted builds. |
| 2 | Hosted Windows CI | Build the Windows CPU wheel from the frozen source (`windows-2022`, MSVC 14.44 checked) and run its suite and the adopted validation cases on that exact wheel. |
| 2 | Hosted Linux CI | Build the manylinux x86_64 CPU wheel and run its suite and every adopted validation case on the installed wheel. |
| 3 | Release owner's check | Verify that every receipt and both wheels to publish belong to the frozen SHA (recomputed hashes). |
| 4 | Assigned release owner | Verify the evidence against the publication scope. Publish and distribute the accepted artifacts under each package's release workflow. |

Resolve the machine mapping privately. The build host prepares CPU candidates,
runs CUDA compile checks and the CPU/GPU agreement that qualifies radia-gpu on
its workstation GPU. Deployment runtimes take verified wheels only.
The release requires both hosted CPU receipts for the frozen SHA.
radia-gpu release notes may show workstation-GPU timings of GPU variants against
each other, with hardware and conditions recorded; never against the CPU.

## Acceptance and handoff

- Record the exact source and dependency identities, platform, compiler,
  runtime, architecture, artifact hashes, and the checks run on each artifact.
  Verify package contents and wheel RECORD where applicable.
- Retain the applicable exact-source CI results and adopted numerical checks.
  Require explicit backend selection, the existing CPU/GPU parity checks and
  the existing transfer policy. Record performance as diagnostic evidence.
- Keep MATLAB acceptance in the owning package. Check the MATLAB ABI, native
  MEX execution, shared-kernel parity and applicable Simulink model checks.
  Keep MATLAB and Simulink artifacts outside the Radia Python release gates.
- Give the manager a release manifest with source, artifact identities,
  evidence links, acceptance status and pending items. Public evidence uses
  neutral roles. Keep machine identities and private paths outside it.
- MCP, Cubit, Simulink and Optuna retain independent publication ownership and
  package gates. Use live MCP catalog discovery; do not restore a tracked generated `docs/TOOLS.md` gate.

## Publish the hosted CPU wheels

Dispatch `build-test.yml` and `linux-cpu-wheel.yml` on the fixed main SHA with
`run_adopted_validation=true`. Verify both run IDs, the adopted-case receipts,
and the SHA-256 of both wheels. Dispatch `release.yml` on main with
`dry_run=true` and both run IDs and hashes to verify the pair without uploads.
After approval, dispatch it on the exact version tag with `dry_run=false`.
The Trusted Publisher and GitHub Release jobs recheck the original artifacts.
