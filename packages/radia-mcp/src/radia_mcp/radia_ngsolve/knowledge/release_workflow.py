"""
Package release workflows for the Radia monorepo.

The Radia monorepo ships independently versioned solver, MCP and Simulink
distributions from one git tree. The solver release requires hosted Windows and
manylinux x86_64 CPU wheels and adopted validation on both at one SHA. The CPU wheels exclude CUDA.
radia-mcp publishes independently and deploys a verified wheel to the
designated wheel runtime and an editable source to the build host through its DUAL lane.
These release boundaries must not be collapsed into one coupled version or
deployment requirement.

This module is the canonical AI-readable record of the workflow,
the gates that must pass at each phase, the failure modes that have
historically tripped releases, and the recovery patterns.

Read this when:
* The user asks for a release / version bump / PyPI publish.
* CI on a tag ref fails after `git push --tags`.
* You see "Release / Release radia-mcp"
  workflows skip in `gh run list` (means CI never went green).
* The user reports "is X.Y.Z on PyPI yet?" and propagation seems
  stuck.

The MCP server exposes this via release_workflow(topic=...). Topics:
overview, mcp_release, phases, simulink_candidate, preflight_gates, mcp_quality_review,
ci_failure_modes, recovery, patch_bump_protocol, lab_lock_release,
version_pairs, ci_monitor_skill.
"""

RELEASE_WORKFLOW = """\
# Package-scoped releases: Radia solver release and MCP release-dual

radia-mcp releases independently of Radia. Its release-dual deployment targets
are the designated wheel runtime (verified wheel) and the build host (editable) only.
No retired host receives any deployment. Isolated CI is not deployment.
For MCP-only updates use update source -> reconnect -> check an affected live
tool, following packages/radia-mcp/docs/maintenance.md, not the solver release.
release-dual is the two-host scope, not a separate release_dual.py command.
The `mcp_release` topic is the authoritative MCP release contract. Other
sections describe the numerical solver, Simulink, or their named package lane;
they do not add MCP deployment targets or completion gates.

The Radia publication workflow verifies both hosted receipts and wheel hashes for one candidate SHA.

| Lane | Build role | Validation role | Scope |
|---|---|---|---|
| Windows CPU | github-hosted-windows | hosted Windows | Required. The `windows-2022` wheel must pass its suite and every adopted case. |
| Linux CPU | github-hosted-linux | hosted Linux | Required. The manylinux x86_64 wheel must pass its suite and every adopted case. |
| radia-gpu | lab GB200 | lab GB200 | Separate from CPU. Release after radia, with a passing GB200 run and a same-job Grace 16-core speed reference. |

The build host handles CPU development, pre-push checks and optional GPU
agreement CI. It uses MATLAB-bundled nvcc 12.8 and runs small workstation
agreement in an isolated environment. Linux x86 CPU checks use the x86
partition. A GB200 speed claim compares the GPU with 16 Grace CPU cores
on the same node, inputs and job.

Publication uses both accepted CPU wheels unchanged. Changed bytes require new
receipts. Publish radia-gpu through GitHub Releases and the lab folder.
Release radia-simulink after radia-gpu.
Topics: overview, mcp_release, phases, simulink_candidate, preflight_gates, mcp_quality_review,
ci_failure_modes, recovery, patch_bump_protocol, lab_lock_release,
version_pairs, ci_monitor_skill.

## ===
## overview — package ownership and verification targets
## ===

The Radia monorepo (`ksugahar/Radia`) ships independent distributions
to PyPI. Each distribution follows its own declared verification targets:

| Package           | Tag prefix              | What it ships                                     |
|-------------------|-------------------------|---------------------------------------------------|
| radia             | `v`                     | Windows and manylinux x86_64 CPU wheels |
| radia-mcp         | `radia-mcp-v`           | MCP guidance and workflows, including mixed omega;|
|                   |                         | Cubit MCP and the curved .vol worker              |
| radia-simulink | `radia-simulink-v` | Independently released CPU MEX, MATLAB and Simulink support |

Packages are independently released. radia-mcp uses release-dual
(designated wheel runtime wheel, build host editable). Compatibility is still checked
where an affected tool uses another package:
* radia-mcp imports radia at runtime for several tools, and a
  schema mismatch is silent until a tool crashes.
* radia-mcp owns Cubit meshing and curved `.vol` export. Radia consumes the
  checked `.vol` boundary; it does not couple solver release acceptance to the
  radia-mcp version.
* The build host keeps the only, CPU-only editable development install in a
  dedicated venv. The designated wheel runtime runs verified wheels only, never an
  editable install: `release_quad phase8` installs the published-lane wheel
  whose SHA-256 matches the verified candidate receipts, then a fresh process
  refuses editable registration and binds the installed RECORD hashes to that
  wheel, checks NGSolve/Netgen pins against package metadata,
  and runs `pip check`. A matching Python version string alone is not
  acceptance. radia-mcp keeps its independent maintained-source policy.
Solver compatibility is checked in the owning numerical lane. It does not make
radia-mcp part of solver Phase 9 or require lock-step package versions.

## ===
## mcp_release — independent MCP publication and release-dual
## ===

radia-mcp publishes through its own reviewed main commit, `radia-mcp-v<VERSION>`
tag, package CI, verified wheel, and PyPI trusted-publishing job. Its wheel must
not contain the retired `radia_mcp.cubit` namespace or `mcp-server-cubit` entry
point. Mixed omega remains in radia-mcp.

After publication, install the verified wheel on the designated wheel runtime and update
the maintained editable environment on the build host; verify registration plus
a fresh import on both. Do not replace newer reviewed source with an older public
wheel. The designated wheel runtime must also confirm the affected live source and one
harmless affected tool. Existing build-host clients may remain
`next-launch-pending` until their normal restart; this does not block
release completion. Immediate all-user reconnection is a separate explicit
operation. Do not deploy radia-mcp to any other host, invoke the solver
release installer, restore an older tree, or couple its version to another package.

## ===
## phases — numerical solver release pipeline
## ===

These phases are the internal contract of `tools/release_quad.py`. The table is
the AI-readable summary; independent package lanes are excluded.

| Phase | Action | Mandatory? | Notes |
|------:|--------|-----------|-------|
| Pre | `sync-main`: fetch -> twin-aware rebase (`--empty=drop` skips commits whose patches landed on origin as rebased twins) -> impact preflight -> push | when NAS main diverged from origin/main | added 2026-08-07 after the recurring 40-min manual rebase-archaeology sessions; refuses on a dirty tree, leaves genuine conflicts in place with instructions |
| Pre | `evidence-motor --check`: verify the motor evidence SHA pins | whenever the pinned motor sources change | CPU MEX regeneration is retired; the command refuses to regenerate |
| Pre | `deployment-plan`: print the current lanes and the solver runtime role | anytime | read-only; never contacts a host |
| 1 | Decide the solver minor vs patch increment | always | inspect solver changes since the last Radia tag |
| 2 | Bump the Radia solver's own metadata/runtime version pair | always | independent distributions keep their own version pairs and release lanes |
| **2.5** | **Pre-flight CI validation (4 gates) — ADDED 2026-05-03** | **always** | local equivalent of CI; saves 2-3 round-trips |
| 3 | Stage exactly the release files | always | NO `git add -A`; user has WIP |
| 4 | Commit the reviewed solver release files | always | do not mix unrelated package bumps into the commit |
| 5 | Create the Radia solver tag | always | package tags are created only in their owning independent lane |
| 6 | Push approved main and the solver tag | after solver gates | Radia tag CI uploads `ci-release-context` but leaves PyPI on HOLD; other packages retain independent publication gates |
| 7 | Monitor the exact solver CI run | always | use ci-monitor skill |
| 8 | `phase8 --source-sha SHA --manifest FILE`: install and verify the exact hash-verified release wheel on the validation role | when the runtime must move | never an editable install; the CPU-only build host is never a target; this phase does not install radia-mcp |
| 9 | `phase9`: read-only verified-wheel runtime consistency probe | after phase 8 | refuses an editable install or a non-release version; package-independent MCP state is outside this probe |
| DoD | `done --source-sha SHA --manifest FILE`: verify the required CPU and any supplied lab GPU receipts and exact artifacts, then write the public lane summary | always | read-only; does not deploy. Only exit 0 authorizes the release-owner handoff. The release source (the controller by default, or `--release-source`) must be the exact tracked-clean release SHA. A later validation runtime change deploys a newer verified release wheel; never restore an older tree or an editable source. |

## ===
## simulink_candidate — independent CPU MEX distribution

The Simulink package owns its CPU MEX build, acceptance and deployment on the
build host during the Simulink phase. The CUDA MEX build is paused. Simulink
artifacts and acceptance stay outside the solver release gate.

The solver candidate lane never installs, uninstalls, repoints or reconnects
radia-mcp. MCP and Cubit retain their independent release lanes.

CPU `ci-verify` resolves exact-SHA Actions workflow ownership before filtering
independent distribution checks. Shared and CPU checks remain mandatory,
including `radia-native-release-build`; missing ownership metadata fails closed.

## ===
## preflight_gates — impact-scoped pre-push validation
## ===

`tools/ci_preflight.py` is the single local entry point. By default it compares
the candidate and working tree with `origin/main`, then runs only the compact
gates owned by the affected paths:

```powershell
python tools/ci_preflight.py
```

Policy and version consistency always run. A `packages/radia-mcp/` change also
selects the publication-boundary lint, live catalog contracts, affected server
selftests, and impact-selected MCP tests. The default path does not collect or
run the solver validation corpus.

Use explicit escalation only when its evidence is needed:

```powershell
python tools/ci_preflight.py --full                 # lightweight tests/
python tools/ci_preflight.py --validation           # validation collect-only
python tools/ci_preflight.py --full --validation    # run validation_test/
```

The build host owns fast local checks and hosted Windows owns Windows CPU CI.
`radia-mcp` uses its change selector, and native/release validation is manual or
tag-scoped. A release candidate advances only after its selected gates pass for
the exact candidate SHA; a tag must not repeat unrelated package matrices.

## ===
## mcp_quality_review — how to interpret a green radia-mcp matrix
## ===

As of the 2026-06-26 release-candidate review, the radia-mcp public
surface is considered **healthy and practical** when these gates are
green:

* radia-mcp pytest matrix passes (review evidence: 229 passed).
* policy lint passes.
* version consistency passes.
* the checked meta catalog and affected servers' live `tools/list` contracts pass.
* impact-selected package tests and affected server selftests pass.

This is strong evidence for:

* tool definition and inventory consistency,
* docs / policy baseline consistency,
* radia-mcp package test health,
* package version management,
* consolidation into `packages/radia-mcp` instead of the old
  `public-safe curated corpus` layout.

Operational completion for radia-mcp requires its independent release-dual
gates:

* package CI, published-wheel verification, and dependency resolution,
* a verified non-editable wheel and fresh import on the designated wheel runtime, plus
  an editable development registration and fresh import on the build host,
* wheel-runtime live-source and harmless affected-tool verification.

Existing build-host clients can be `next-launch-pending`; they are not a release
blocker. Numerical methods still require their owning validation evidence, but
the solver lanes, Simulink, and all-user client restart are not universal MCP
publication gates.

Fast MCP fleet regressions live under `packages/radia-mcp/tests/`, including
`test_guide_health.py`; release-specific runtime evidence is emitted by the
release gate rather than tracked as a stale package-local JSON snapshot.

## ===
## ci_failure_modes — known historical CI failures + cause + fix
## ===

| Symptom (CI log line)                                                   | Root cause                                                       | Local gate that catches it     | First seen   |
|-------------------------------------------------------------------------|------------------------------------------------------------------|--------------------------------|--------------|
| `ModuleNotFoundError: No module named 'radia_mcp.legacy_reference_solver'`                  | stale test importing extracted subpackage                        | Gate 2 (collect-only sweep)    | v4.27.0      |
| `AssertionError: ... TOOLS.md is stale`                                 | TOOLS.md generator hardcodes a subpackage that no longer exists  | Gate 1 (regen + diff)          | v4.27.1      |
| `FAIL: examples/<dir>/ missing README.md`                               | Historical policy from the retired examples tier                 | do not add new `examples/`; classify as tests, validation, or docs | (multiple)|
| `--selftest: ModuleNotFoundError: No module named 'radia_mcp.<sub>'`    | .yml matrix lists removed subpackage                             | Gate 4 (--selftest import)     | (multiple)   |
| `gh release download ... no assets match the file pattern`              | binaries-release upload race vs tag-CI start                     | (CI has 6-attempt retry as of v4.26)| v4.25.1, v4.27.0|
| `Basic tests failed` w/ collected 0 tests                               | pytest config conflict (pyproject.toml vs pytest.ini)            | Gate 2 (collect-only sweep)    | (rare)       |
| `_radia_pybind import failure: DLL load failed`                         | Radia native extension built against the wrong Python/NGSolve ABI | clean solver rebuild in the owning environment | solver native CI |
| PyPI version appears although its release-tag CI did not pass           | an earlier successful main CI looked up tags by SHA after tags were added | exact per-run `ci-release-context` artifact + workflow contract tests | 4.95.30 / 1.4.24 |

## ===
## recovery — when CI on a tag fails AFTER push
## ===

CI on a tag ref running on a broken commit cannot be rescued by
pushing a fix to main.  Each CI run uploads an immutable
`ci-release-context` artifact containing its ref type, ref name, SHA, run ID,
and the release tags present on that SHA when CI started. The `Release`
workflows automatically reject a successful branch CI or a package tag added
after CI began; manual/PR CI events are ineligible. Normal publication is gated
on `workflow_run` of an exact push-triggered tag-ref CI, and the tag still
points at the broken commit.

When the exact source CI actually fails, **the only path forward is patch bump
and re-tag**, per the skill's
"PyPI is immutable" policy.  Do NOT delete + recreate a pushed tag
unless the user explicitly authorizes it (and even then, only if
the version has not gone to PyPI. Always check PyPI before choosing the next
version: releases predating the exact ref-context gate could publish from a
racing successful branch CI even when a sibling tag CI later failed.

The 2026-05-03 v4.27.x round-trip went:
  v4.27.0 (CI fail: stale legacy_reference_solver imports)
    -> fix-forward commit on main (deletes test, cleans __init__,
       fixes .yml matrix)
    -> v4.27.1 (CI fail: TOOLS.md stale)
    -> fix-forward (regen + edit gen_tools_doc.py SERVERS list)
    -> v4.27.2 (CI green, PyPI propagated)

The Phase 2.5 pre-flight gates were added after this episode to
prevent the round-trip pattern.  Total cost was 3 patch numbers
and ~30 min of CI time per cycle that the gates would have spent
~1 min locally.

## ===
## patch_bump_protocol — exact steps for retry after CI failure
## ===

```
# 1. Fix the issue on main first (commit + push). Verify locally.
# 2. Bump only the failed distribution's metadata/runtime version pair.
# 3. Compose that package's release commit on top of the fix:

git add <package-pyproject> <package-runtime-version-file> <package-changelog>
git commit -m "Release <package> <new-version> after <failed gate>"

# 4. Tag at the new commit:
git tag -a <owning-prefix><new-version> -m "..."

# 5. Push main (already up-to-date) + new tags:
git push origin main
git push origin refs/tags/<owning-prefix><new-version>

# 6. Monitor with ci-monitor.
```

Old broken tags stay in the repository as evidence. Never move or reuse a tag;
always verify PyPI state before choosing the next package version.

## ===
## lab_lock_release — package-owned lock handling
## ===

Routine radia-mcp editable source updates do not replace locked native binaries
or console launchers and therefore require no mass process termination. Reconnect
affected clients through their supported controls; build-host clients may remain
`next-launch-pending` for a release-dual update.

Native solver and Cubit artifacts use their owning release skills. Inspect the
specific locked artifact and owning process, coordinate active work, and stop
only the confirmed owner when explicitly authorized. Never kill every MCP,
Python, Cubit, MATLAB, Codex, or Claude process as a generic release phase.

## ===
## version_pairs — independent package metadata/runtime pairs
## ===

| File | Field | Read by |
|------|-------|---------|
| `pyproject.toml` | `version = "X.Y.Z"` | setuptools, pip, PyPI metadata |
| `src/radia/__init__.py` | `__version__ = "X.Y.Z"` | runtime introspection, --version flags, tests |
| `packages/radia-mcp/pyproject.toml` | `version = "X.Y.Z"` | radia-mcp wheel metadata |
| `packages/radia-mcp/src/radia_mcp/__init__.py` | `__version__ = "X.Y.Z"` | runtime, --selftest --version |

Each row is an internal pair for one independently versioned distribution. Rows
do not have to share the same version. A mismatch within a pair
causes:
* Cryptic wheel-install bugs (pip caches the wrong version).
* `tests/test_*_version_consistency.py` failures on CI.
* Users seeing `radia.__version__` not match `pip show radia`.

The owning package CI checks its pair and exits non-zero if violated. Solver
preflight may also inspect these pairs, but it does not authorize bumping or
publishing unrelated distributions.

## ===
## ci_monitor_skill — companion skill for Phase 7
## ===

The `.claude/skills/ci-monitor/SKILL.md` skill (added 2026-05-03)
watches GitHub Actions runs to completion and on failure auto-
fetches `gh run view <id> --log-failed` so the AI agent has the
diagnosis context immediately.

```
python .claude/skills/ci-monitor/monitor.py 25275890624 25275890613
# or, auto-discover:
python .claude/skills/ci-monitor/monitor.py --auto 3
```

Exit 0 = all green, exit 1 = at least one failure (with log tail
already printed for diagnosis).

This is the standard companion to release-quad Phase 7 -- after
`git push --tags` the agent should immediately call ci-monitor with
the 3 (or 2) new run IDs and not declare the release "done" until
the monitor exits 0.
"""


_TOPICS = (
    "overview",
    "mcp_release",
    "phases",
    "simulink_candidate",
    "preflight_gates",
    "mcp_quality_review",
    "ci_failure_modes",
    "recovery",
    "patch_bump_protocol",
    "lab_lock_release",
    "version_pairs",
    "ci_monitor_skill",
)


def get_release_workflow_documentation(topic: str = "") -> str:
    """Return package-scoped release workflow knowledge.

    Args:
        topic: empty for the full document, or one of the entries in
            ``_TOPICS`` for a single section.
    """
    if not topic:
        return RELEASE_WORKFLOW

    if topic not in _TOPICS:
        return (f"Unknown topic: {topic!r}. Available topics:\n"
                f"  {', '.join(_TOPICS)}\n\n"
                f"Pass empty string for the full document.")

    headers = []
    pos = 0
    while True:
        next_pos = RELEASE_WORKFLOW.find("\n## ", pos)
        if next_pos < 0:
            break
        line_end = RELEASE_WORKFLOW.find("\n", next_pos + 1)
        line = RELEASE_WORKFLOW[next_pos + 1:line_end]
        for t in _TOPICS:
            if line.startswith(f"## {t} "):
                headers.append((t, next_pos + 1))
                break
        pos = next_pos + 1

    req_starts = [off for kw, off in headers if kw == topic]
    if not req_starts:
        return f"Topic {topic!r} declared but not found in document."
    section_start = RELEASE_WORKFLOW.rfind("## ===", 0, req_starts[0])
    if section_start < 0:
        section_start = req_starts[0]

    section_end = len(RELEASE_WORKFLOW)
    last_req = req_starts[-1]
    for kw, off in headers:
        if kw != topic and off > last_req:
            delim = RELEASE_WORKFLOW.rfind("## ===", 0, off)
            section_end = delim if delim > 0 else off
            break

    return RELEASE_WORKFLOW[section_start:section_end].rstrip() + "\n"
