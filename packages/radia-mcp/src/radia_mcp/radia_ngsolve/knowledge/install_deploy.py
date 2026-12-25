"""Current Radia installation, machine-role, and deployment knowledge."""

from __future__ import annotations


INSTALL_DEPLOY = """\
# Radia install and deployment contract

Radia uses isolated build and release artifacts. Only the build host has an
editable development checkout, and it is CPU-only; the designated wheel runtime uses
verified artifacts. CI and release verification never depend on native binaries
copied from another machine.

Available topics: overview, development, ci_compute, release, mcp_release, cubit, failures.

## overview

| Machine role | Primary role | Installation rule |
|---|---|---|
| build host | Windows Python CPU builds, pre-push tests, and early debugging; CUDA compile checks and isolated small CPU/GPU agreement tests | the only editable development host |
| hosted Windows CI | Windows CPU wheel builds and tests on `windows-2022` | run-local environments |
| hosted Linux CI | manylinux x86_64 CPU wheel builds and tests | run-local environments |
| designated wheel runtime | verified runtime and wheel checks | verified wheels only, never an editable install |
| lab Linux x86 partition | Linux CPU checks | isolated jobs outside CI |
| Wisteria-A (A100) | planned GPU development, profiling, scale agreement and timing, pending access approval | isolated jobs outside CI |

Wisteria-A (A100) is the planned GPU development host, pending access approval.
Until then, GPU work is limited to small CPU/GPU agreement checks and GPU-only
tuning timings on the build-host workstation GPU. Those timings compare GPU
variants of the same route against each other and are for tuning only, with
no CPU comparison, speed claim or release gate.
Once access is approved, GPU speed comparisons use 16 CPU cores on the same Wisteria-A (A100) node,
with the same input in the same job. The Wisteria-A toolchain is confirmed at first use.

## development

Only the build host uses editable installs so Python source changes are visible
on the next import; that environment stays CPU-only. The designated wheel runtime uses
verified artifacts for testing and operations. A running
MCP process still owns already-imported modules and registered tool objects.
Reconnect affected clients; compatible same-root Python edits may use a
reviewed safe reload. Root, dependency, entry-point and schema changes require
reconnecting, not just reloading Python modules.

Native extensions are built locally against the selected Python environment.
That environment owns NGSolve, Netgen, pybind11, and pip `mkl-devel`. Do not
copy `.pyd`, `.dll`, or `.mex*` files between machines to update an editable
installation.

## ci_compute

Hosted Windows and Linux CI build and test the exact candidate CPU wheels.
The build host compiles for compute capabilities 7.5, 8.0 and 10.0 with MATLAB-bundled nvcc 12.8.
It runs small agreement checks for its workstation GPU in an isolated venv. Normal CI runs compact impact-selected tests.
Heavy studies belong to `validation_test/` and run in isolated job-owned
environments. Save JSON, hardware and thread settings, recover evidence,
and clean job scratch.

## release

For the Radia solver, use `release.yml` and the `release-quad` skill.
Hosted Windows and manylinux x86_64 wheels must share the candidate SHA.
Both wheels must pass their suites and every adopted validation case.
The Windows wheel bundles the CUDA modules, built at the same SHA. That exact
wheel must also pass the small CPU/GPU agreement tests on the build-host
workstation GPU. The Linux wheel is CPU-only. There is no separate GPU
distribution: `pip install "radia[gpu]"` adds the pinned NVIDIA runtime on
Windows, and CPU use needs no NVIDIA package.
Release radia-simulink (CPU) after radia.
Once access is approved, Wisteria-A (A100) runs provide optional release evidence.
The release workflow publishes both accepted wheels unchanged.

This is not the radia-mcp release lane; use topic `mcp_release` for that package.
After an interrupted release, inspect the selected source and fix forward;
do not automatically restore an old editable tree. Do not repair deployment by manually dropping
native files into `site-packages`.

## mcp_release

radia-mcp publishes independently through `radia-mcp-v<VERSION>` and its package
CI/PyPI workflow. Its release-dual deploys a verified wheel to the designated wheel runtime
and updates the editable development install on the build host only.
Mixed omega and Cubit MCP (`radia-mcp serve cubit-mcp`) both belong to radia-mcp.

Completion requires passing package checks, verified publication, a verified
wheel and fresh import on the designated wheel runtime, the editable development install
and fresh import on the build host, plus wheel-runtime live source and harmless
affected-tool verification. Existing build-host clients may remain
next-launch-pending until their normal restart; they do not block release completion. Failed
installation/import still blocks deployment completion. Immediate all-user
reconnection is a separate explicit request, not a reason to force restarts
during every release. Never claim an unqueried client is live-verified.

## cubit

radia-mcp owns Cubit MCP and the curved `.vol` worker (`cubit_export_vol`,
which calls `radia.cubit_to_netgen` from the Radia wheel,
run in an isolated external Python); the `.ccm` toolbar is retired. Use `check-vol` after export. Normal Radia Python does
not depend on PySide or Qt. SAT and STEP are CAD interchange inputs; checked
`.vol` is the solver boundary.

## failures

When imports resolve the wrong checkout, inspect `module.__file__`, distribution
metadata, and editable `direct_url.json` before reinstalling. When a native
module fails to load, compare the Python ABI, NGSolve/Netgen pins, MKL runtime,
and artifact hash with the build manifest. When an MCP tool list is stale after
an editable source update, reload the server code or reconnect the client; an
editable install alone cannot replace objects already held by a running process.
"""


_TOPICS = (
    "overview",
    "development",
    "ci_compute",
    "release",
    "mcp_release",
    "cubit",
    "failures",
)


def get_install_deploy_documentation(topic: str = "") -> str:
    """Return the full deployment contract or one named section."""

    if not topic:
        return INSTALL_DEPLOY
    if topic not in _TOPICS:
        return (
            f"Unknown topic: {topic!r}. Available topics: {', '.join(_TOPICS)}\n\n"
            "Pass an empty string for the full document."
        )

    marker = f"## {topic}\n"
    start = INSTALL_DEPLOY.find(marker)
    if start < 0:
        return f"Topic {topic!r} declared but not found in document."
    next_section = INSTALL_DEPLOY.find("\n## ", start + len(marker))
    end = len(INSTALL_DEPLOY) if next_section < 0 else next_section
    return INSTALL_DEPLOY[start:end].rstrip() + "\n"
