---
name: release-quad
description: Prepare, verify, and hand off CPU and Python GPU release artifacts from one fixed source.
---

# Radia release

Start with CPU development. Advance the fixed source through the Python GPU
builds, verify the exact artifacts on the assigned machines, and hand them to
the release owner for publication.

| Order | Role | Work and evidence |
| --- | --- | --- |
| 1 | CPU build host | Develop and debug the CPU implementation. Run the shared precheck and the affected CPU checks. Freeze the source and build the CPU release candidate. Record its artifact hashes. |
| 2 | Hosted Windows CI | Build the Windows CPU wheel from the frozen source (`windows-2022`, MSVC 14.44 checked) and run its suite and the adopted validation cases on that exact wheel. |
| 2 | Linux GPU host (lab) | Optional: build and run the GPU route on GB200 from the frozen source. A pass backs a GPU claim in the release notes; without it the GPU route is marked experimental. |
| 3 | Release owner's check | Verify that every receipt and the wheel to publish belong to the frozen SHA (recomputed hashes). |
| 4 | Assigned release owner | Verify the evidence against the publication scope. Publish and distribute the accepted artifacts under each package's release workflow. |

Resolve the machine mapping privately. The build host stops at CPU candidate
preparation and runs CUDA as a compile check only; GPU execution happens only
on GB200 (lab, outside CI). The A100 validation host and the Windows GPU
distribution are retired (2026-12-08). Deployment runtimes take verified
wheels only: `phase8 --source-sha SHA --manifest FILE` installs the
hash-verified published wheel, never an editable source. The release needs the
hosted Windows CPU receipt for the frozen SHA; a GB200 receipt for the same SHA
is needed only for a GPU claim. The controller's lane table below is being
reduced to this gate.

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

## Controller coverage

Run `python tools/release_quad.py done --source-sha SHA --manifest FILE
--release-source CHECKOUT` on the reviewed candidate. The controller verifies
the supplied receipts and artifacts without deploying any runtime. Build and
validate each lane using its owning package workflow.

The manifest uses `schema: 1`, the full `source_sha`, an exact-source
`native_ci` record with `passed: true` and `evidence`, and a `lanes` object:

| Lane | Build role | Validation role |
| --- | --- | --- |
| cpu | cpu-build | windows-validation |
| linux-python-gpu | linux-gpu | linux-gpu |
| windows-python-gpu | windows-gpu | windows-gpu |

Each lane has a `build` and `validation` record with `role`, `source_sha`,
and `evidence`. The build lists `artifacts`. Validation declares `passed: true`
and an `artifact_sha256` mapping from artifact paths to hashes for exactly
the files it accepted. GPU Python lanes require a `checks.cpu_gpu_parity`
entry. Every evidence or artifact entry has a manifest-relative
`path` and lowercase SHA-256 `sha256`. Keep the manifest and evidence private.
Pass `--public-summary FILE` to write `release-lanes.json`: the lane roles,
pass status, check names and artifact hashes, with no evidence or paths.
Commit it under the candidate's validation results next to the acceptance
record. The publish workflow requires it at the acceptance commit and requires
the published wheel to be the `windows-python-gpu` lane artifact.
Use explicit deployment tools only as part of a separately authorized operation.
