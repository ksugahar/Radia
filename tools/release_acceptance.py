"""Verify exact-source CPU release evidence and optional Linux GPU qualification."""
import os

RELEASE_ACCEPTANCE_HOSTS = ("validation",)
PUBLIC_RELEASE_ACCEPTANCE_ROLES = {"validation": "validation"}
CURRENT_RELEASE_ACCEPTANCE_HOSTNAMES = {
    role: os.environ.get("RADIA_ACCEPTANCE_HOSTNAME_" + role.upper(), "").strip().lower()
    for role in RELEASE_ACCEPTANCE_HOSTS
}
RELEASE_ACCEPTANCE_HOSTNAMES = {
    role: frozenset({name}) if name else frozenset()
    for role, name in CURRENT_RELEASE_ACCEPTANCE_HOSTNAMES.items()
}

# Each release lane is built and validated by a fixed role on the same source.
RELEASE_LANES = {
    "cpu": ("github-hosted-windows", "windows-validation"),
    "linux-python-cpu": ("github-hosted-linux", "linux-validation"),
    "linux-python-gpu": ("linux-gpu", "linux-gpu"),
}
REQUIRED_VALIDATION_CHECKS = {
    "cpu": ("adopted_validation",),
    "linux-python-cpu": ("adopted_validation",),
    "linux-python-gpu": ("cpu_gpu_parity",),
}
REQUIRED_CPU_LANES = frozenset(("cpu", "linux-python-cpu"))
# The deployment and promotion verifiers consume the Windows wheel.
PUBLISHED_WHEEL_LANE = "cpu"
OPTIONAL_GPU_LANE = "linux-python-gpu"
RELEASE_LANES_SUMMARY = "release-lanes.json"
RELEASE_LANES_SUMMARY_SCHEMA = "radia.release-lanes.v1"
PROMOTE_55_SOURCE = "56524b63b1b9652edf793c31ffc5b881ab6508c1"
WEDGE_EXCLUSION = {
    "case": "test_frozen_wedge_jacobi_reaches_true_residual",
    "reason": "obsolete 141-DOF frozen oracle (NGSolve prism interior 36->30 DOF); user decision 2026-11-29",
}
PROMOTE_55_SCOPE = {
    "excluded_cases": [WEDGE_EXCLUSION],
    "outside_gate": ["linux-python-gpu"],
}


def evidence_lanes(record, source_sha):
    scope = {key: record[key] for key in PROMOTE_55_SCOPE if key in record}
    if scope and (source_sha != PROMOTE_55_SOURCE or scope != PROMOTE_55_SCOPE):
        raise ValueError("Invalid publication gate scope")
    names = set(record["lanes"])
    required = {PUBLISHED_WHEEL_LANE} if scope else REQUIRED_CPU_LANES
    missing = required - names
    if missing or names - RELEASE_LANES.keys():
        raise ValueError(f"Invalid release lanes: missing {sorted(missing)}, "
                         f"unknown {sorted(names - RELEASE_LANES.keys())}")
    if scope and names.intersection(scope["outside_gate"]):
        raise ValueError("Excluded lane present in publication evidence")
    return {name: roles for name, roles in RELEASE_LANES.items() if name in names}


def verify_lane_receipts(data, source_sha, read):
    """Check the configured release-lane receipt manifest; ``read(relative_path)`` returns bytes.

    Returns the validated artifact hashes per lane. Raises ValueError on any
    missing receipt, role, source, check or hash mismatch.
    """
    import hashlib
    import re
    from pathlib import PurePosixPath

    def receipt(entry):
        rel = entry["path"]
        parts = PurePosixPath(rel).parts
        if not rel or "\\" in rel or rel.startswith("/") or ".." in parts or ":" in rel:
            raise ValueError(f"Receipt path must be relative inside the receipt directory: {rel}")
        digest = entry["sha256"]
        if not re.fullmatch(r"[0-9a-f]{64}", digest) or hashlib.sha256(read(rel)).hexdigest() != digest:
            raise ValueError(f"SHA-256 mismatch for {rel}")
        return digest

    if data["schema"] != 1 or data["source_sha"] != source_sha:
        raise ValueError("Release manifest schema or source SHA mismatch")
    native_ci = data["native_ci"]
    if native_ci["source_sha"] != source_sha or native_ci["passed"] is not True:
        raise ValueError("Exact-source native CI receipt must pass")
    receipt(native_ci["evidence"])
    lanes = data["lanes"]
    required = evidence_lanes(data, source_sha)
    validated = {}
    for name, (build_role, validation_role) in required.items():
        build, validation = lanes[name]["build"], lanes[name]["validation"]
        if build["role"] != build_role or validation["role"] != validation_role:
            raise ValueError(f"Incorrect build or validation role for {name}")
        if build["source_sha"] != source_sha or validation["source_sha"] != source_sha:
            raise ValueError(f"Source SHA mismatch for {name}")
        receipt(build["evidence"])
        if validation["passed"] is not True:
            raise ValueError(f"Validation did not pass for {name}")
        receipt(validation["evidence"])
        for check in REQUIRED_VALIDATION_CHECKS.get(name, ()):
            receipt(validation["checks"][check])
        artifacts = build["artifacts"]
        if not artifacts:
            raise ValueError(f"No artifacts for {name}")
        actual = {entry["path"]: receipt(entry) for entry in artifacts}
        if len(actual) != len(artifacts) or actual != validation["artifact_sha256"]:
            raise ValueError(f"Validated artifact set or hash mismatch for {name}")
        validated[name] = actual
    return validated


def lane_summary(data, validated):
    """Public digest of verified roles, checks and artifact hashes."""
    from pathlib import PurePosixPath

    lanes = {}
    for name, (build_role, validation_role) in evidence_lanes(data, data["source_sha"]).items():
        artifacts = {}
        for path, digest in validated[name].items():
            base = PurePosixPath(path).name
            if base in artifacts:
                raise ValueError(f"Duplicate artifact name in {name}: {base}")
            artifacts[base] = digest
        lanes[name] = {"build_role": build_role, "validation_role": validation_role, "passed": True,
                       "checks": sorted(data["lanes"][name]["validation"].get("checks", {})),
                       "artifact_sha256": artifacts}
    return {"schema": RELEASE_LANES_SUMMARY_SCHEMA, "source_sha": data["source_sha"],
            "native_ci_passed": True, "lanes": lanes,
            **{key: data[key] for key in PROMOTE_55_SCOPE if key in data}}


def verify_lane_summary(summary, source_sha):
    """Check a committed public lane summary; returns the artifact hashes per lane."""
    import re

    if summary.get("schema") != RELEASE_LANES_SUMMARY_SCHEMA or summary.get("source_sha") != source_sha:
        raise ValueError("Release lane summary schema or source SHA mismatch")
    if summary.get("native_ci_passed") is not True:
        raise ValueError("Exact-source native CI did not pass")
    lanes = summary.get("lanes", {})
    required = evidence_lanes(summary, source_sha)
    result = {}
    for name, (build_role, validation_role) in required.items():
        lane = lanes[name]
        if lane.get("build_role") != build_role or lane.get("validation_role") != validation_role:
            raise ValueError(f"Incorrect build or validation role for {name}")
        if lane.get("passed") is not True:
            raise ValueError(f"Validation did not pass for {name}")
        missing = set(REQUIRED_VALIDATION_CHECKS.get(name, ())) - set(lane.get("checks", []))
        if missing:
            raise ValueError(f"Required checks missing for {name}: {sorted(missing)}")
        artifacts = lane.get("artifact_sha256", {})
        if not artifacts or not all(re.fullmatch(r"[0-9a-f]{64}", str(v)) for v in artifacts.values()):
            raise ValueError(f"No valid artifact hashes for {name}")
        result[name] = artifacts
    return result
