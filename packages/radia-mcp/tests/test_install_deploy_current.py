import re

from radia_mcp.radia_ngsolve.knowledge.install_deploy import (
    INSTALL_DEPLOY,
    get_install_deploy_documentation,
)
from radia_mcp.radia_ngsolve.knowledge.radia import RADIA_BUILD_AND_RELEASE
from radia_mcp.radia_ngsolve.knowledge.release_workflow import (
    RELEASE_WORKFLOW,
    get_release_workflow_documentation,
)


# The standalone MCP package test suite cannot import the monorepo controller.
EXPECTED_RELEASE_LANES = {
    "Windows CPU": ("github-hosted-windows", "hosted Windows"),
    "Linux CPU": ("github-hosted-linux", "hosted Linux"),
    "radia-gpu": ("build host", "build-host workstation GPU"),
}


def test_install_deploy_topics_match_current_machine_roles():
    overview = get_install_deploy_documentation("overview")
    ci_compute = get_install_deploy_documentation("ci_compute")

    roles = {line.split("|")[1].strip(): line for line in overview.splitlines() if line.startswith("| ")}
    assert "CUDA compile checks" in roles["build host"]
    assert "isolated small CPU/GPU agreement tests" in roles["build host"]
    assert "manylinux x86_64" in roles["hosted Linux CI"]
    assert "only editable" in roles["build host"]
    assert "windows-2022" in roles["hosted Windows CI"]
    assert "verified wheels only" in roles["designated wheel runtime"]
    assert "outside CI" in roles["Wisteria-A (A100)"]
    assert "16 CPU cores on the same Wisteria-A (A100) node" in INSTALL_DEPLOY
    assert "with the same input in the same job" in INSTALL_DEPLOY
    assert "toolchain is confirmed at first use" in INSTALL_DEPLOY
    for retired in (r"\bLAB\b", "md" + "x", "hi" + "bino", "on-demand GPU worker"):
        assert not re.search(retired, INSTALL_DEPLOY), retired
    assert "impact-selected" in ci_compute
    assert "validation_test/" in ci_compute


def test_install_deploy_does_not_publish_retired_binary_copy_routes():
    assert "push_pyds_to_" + "md" + "x" not in INSTALL_DEPLOY
    assert "download_binaries" not in INSTALL_DEPLOY
    assert "manually dropping" in INSTALL_DEPLOY
    assert "cubit-plugin-install" not in get_install_deploy_documentation("cubit")


def test_electromagnet_overview_names_the_headless_cubit_route():
    from radia_mcp.electromagnet.em_knowledge import OVERVIEW

    assert "cubit-plugin-install" not in OVERVIEW
    assert "radia[cubit]" not in OVERVIEW
    assert "cubit_export_vol" in OVERVIEW


def test_build_release_manual_matches_current_pipeline():
    text = RADIA_BUILD_AND_RELEASE

    assert "run-local virtual environment" in text
    assert "tools/ci_preflight.py" in text
    assert "`build-test.yml`" in text
    assert "`linux-cpu-wheel.yml`" in text
    release = text.split("## Release Checklist", 1)[1].split("## Wheel Build Details", 1)[0]
    assert "run_adopted_validation=true" in release
    assert "Windows" in release and "manylinux x86_64" in release
    assert "CPU/GPU agreement on the build-host workstation GPU" in release
    assert "passes at the GPU package SHA" in release
    assert "Once access is approved, Wisteria-A (A100) runs provide optional release evidence" in release
    assert "exclude CUDA" in release
    assert "CUDA MEX build is paused" in text
    assert "mkl>=2026,<2027" in text
    assert "NGSolve must be copied" not in text
    assert "robocopy" not in text
    assert "pytest -m basic" not in text
    assert "No GitHub CLI policy" not in text
    assert "binaries` release" not in text


def test_mcp_release_route_is_distinct_from_solver_release():
    mcp = get_install_deploy_documentation("mcp_release")
    solver = get_install_deploy_documentation("release")
    assert mcp.startswith("## mcp_release\n")
    assert "radia-mcp-v<VERSION>" in mcp
    assert "wheel-runtime live source" in mcp
    assert "next-launch-pending" in mcp
    assert "a verified\nwheel and fresh import on the designated wheel runtime" in mcp
    assert "editable development install\nand fresh import on the build host" in mcp
    assert "do not block release completion" in mcp
    assert "Failed\ninstallation/import still blocks" in mcp
    assert "tools/release_quad.py" not in mcp
    assert "`release.yml`" in solver
    assert "Both wheels must pass their suites and every adopted validation case" in solver
    assert "topic `mcp_release`" in solver


def test_release_workflow_does_not_restore_coupled_mcp_policy():
    mcp = get_release_workflow_documentation("mcp_release")
    quality = get_release_workflow_documentation("mcp_quality_review")
    overview = get_release_workflow_documentation("overview")
    assert "## mcp_release" in mcp
    assert "next-launch-pending" in mcp
    assert "does not block\nrelease completion" in mcp
    assert "solver\nrelease installer" in mcp
    assert "release-quad Phase 8/9 checks" not in quality
    assert "wheel-runtime live-source" in quality
    assert "radia-ngsolve, cubit, build123d" not in RELEASE_WORKFLOW
    assert "Cubit MCP and the curved .vol worker" in overview
    assert "CPU-only editable development install" in overview
    assert "binds the installed RECORD hashes to that wheel" in " ".join(overview.split())
    assert "checks NGSolve/Netgen pins against package metadata" in " ".join(overview.split())
    assert "fixed release checkout" not in overview
    assert "Bump 4 version files" not in RELEASE_WORKFLOW
    assert "Composite commit (HEREDOC, all packages" not in RELEASE_WORKFLOW
    assert "the radia-mcp Scripts/mcp-server-*.exe" not in RELEASE_WORKFLOW
    assert "Never kill every MCP" in RELEASE_WORKFLOW
    assert "Rows\ndo not have to share the same version" in RELEASE_WORKFLOW
    assert "never restore an older tree" in RELEASE_WORKFLOW
    assert "three-package reinstall" not in RELEASE_WORKFLOW
    assert "RADIA_RELEASE_PRESERVE_MCP_SOURCE" not in RELEASE_WORKFLOW
    assert "solver candidate lane never installs" in RELEASE_WORKFLOW
    assert "monorepo_lockstep" not in RELEASE_WORKFLOW
    assert "are the designated wheel runtime (verified wheel) and the build host (editable) only" in RELEASE_WORKFLOW
    lane_table = RELEASE_WORKFLOW.split("| Lane | Build role | Validation role | Scope |", 1)[1]
    rows = [
        line.split("|")[1:4]
        for line in lane_table.split("\n\n", 1)[0].splitlines()
        if line.startswith("| ")
    ]
    documented_lanes = {
        lane.strip().strip("`"): (build.strip(), validation.strip())
        for lane, build, validation in rows
    }
    assert documented_lanes == EXPECTED_RELEASE_LANES
    solver = get_install_deploy_documentation("release")
    assert "Hosted Windows and manylinux x86_64 CPU wheels" in solver
    assert "Release radia-gpu separately after radia" in solver
    assert "agreement on the build-host workstation GPU at its own SHA" in solver
    assert "16 CPU cores on the same" in RELEASE_WORKFLOW
    assert "with the same input in the same job" in RELEASE_WORKFLOW
    assert "toolchain is confirmed at first use" in RELEASE_WORKFLOW
    assert "Once access is approved, Wisteria-A (A100) runs provide optional release evidence" in RELEASE_WORKFLOW
    assert "Once access is approved, Wisteria-A (A100) runs provide optional release evidence" in solver
    for text in (INSTALL_DEPLOY, RADIA_BUILD_AND_RELEASE, RELEASE_WORKFLOW):
        assert "gb200" not in text.casefold()
        assert "compute capability 7.5 to 12.0 plus PTX" in RELEASE_WORKFLOW
    assert "Release radia-simulink (CPU) after radia" in solver
    assert "after radia-gpu" not in solver
    assert "after radia-gpu" not in RELEASE_WORKFLOW
    for retired in (r"\bLAB\b", "md" + "x", "(?i)hi" + "bino", "QUAD", "four-machine", "simulink-candidate --"):
        assert not re.search(retired, RELEASE_WORKFLOW), retired
    assert "## version_pairs" in get_release_workflow_documentation("version_pairs")


def test_host_roles_agree_across_package_guidance_and_recovery():
    from radia_mcp.guide.bug_patterns import PATTERNS

    install = " ".join(INSTALL_DEPLOY.split())
    completion = " ".join(get_release_workflow_documentation("mcp_quality_review").split())
    assert "Only the build host uses editable installs" in install
    assert "verified wheel to the designated wheel runtime" in install
    assert "verified non-editable wheel and fresh import on the designated wheel runtime" in completion
    assert "editable development registration and fresh import on the build host" in completion
    incident = next(p for p in PATTERNS if p["id"] == "lab-editable-drift-after-pip-force-reinstall")
    assert "LAB-editable" not in incident["detection"]
    assert "On LAB, repair with the verified current wheel, never an editable pointer" in incident["prevention"]
    assert "LAB wheel / 100 editable release-dual" in incident["prevention"]
    assert "Source edits no longer flow to runtime" in incident["what"]
    assert "verify-editable" not in incident["detection"]
    normalized = " ".join(RELEASE_WORKFLOW.split())
    assert "The designated wheel runtime runs verified wheels only, never an editable install" in normalized
    assert "verified wheels only, never an editable install" in install
    for retired in ("isolated exact-wheel QA", "verify-editable", "release_quad.py repoint"):
        assert retired not in normalized, retired

def test_pending_gpu_development_access():
    for guide in (INSTALL_DEPLOY, RELEASE_WORKFLOW):
        assert "planned GPU development host, pending access approval" in guide
        assert "Until then, GPU work is limited to small CPU/GPU agreement checks and GPU-only" in guide
        assert "variants of the same route against each other" in guide
        assert "no CPU comparison, speed claim or release gate" in guide
        assert "Once access is approved, GPU speed comparisons" in guide
