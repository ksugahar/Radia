"""Revalidate two hosted CPU wheel artifacts immediately before publication."""
import argparse
import os
import shutil
import tomllib
from pathlib import Path

from ci_fork_wheels import digest
from verify_adopted_cpu_wheel import adopted_records
from verify_cpu_wheel import verify as verify_cpu_wheel
from verify_radia_promotion import GitHub, HASH, SHA, native_bundle, publication_identity, require, strict_json

LANES = {
    "windows": ("build-test.yml", "radia-cpu-check-wheel", "test-results", {"win_amd64"}),
    "linux": ("linux-cpu-wheel.yml", "radia-linux-cpu-wheel", "radia-linux-cpu-evidence",
              {"manylinux_2_27_x86_64", "manylinux_2_28_x86_64"}),
}


def verify_lane(api, lane, run_id, source, version, expected_hash, candidate, cases):
    workflow_name, wheel_artifact, evidence_artifact, platforms = LANES[lane]
    workflow = api.get(f"actions/workflows/{workflow_name}")
    run = api.get(f"actions/runs/{run_id}")
    repository_id = api.get("")["id"]
    require(run.get("id") == run_id and run.get("workflow_id") == workflow["id"], "Wrong producer workflow")
    for field in ("repository", "head_repository"):
        require(run.get(field, {}).get("id") == repository_id, "Foreign producer repository")
    require(run.get("head_sha") == source and run.get("head_branch") == "main",
            "Producer is not the exact main candidate")
    require((run.get("event"), run.get("status"), run.get("conclusion"))
            == ("workflow_dispatch", "completed", "success"), "Producer did not pass")
    for name in (wheel_artifact, evidence_artifact):
        artifacts = api.get(f"actions/runs/{run_id}/artifacts?name={name}").get("artifacts", [])
        require(len(artifacts) == 1 and artifacts[0].get("name") == name
                and artifacts[0].get("expired") is False, f"Missing unique live producer artifact: {name}")

    wheels = list((candidate / "dist" / lane).rglob("*"))
    wheels = [path for path in wheels if path.is_file()]
    require(len(wheels) == 1 and wheels[0].suffix == ".whl", "Expected exactly one wheel per lane")
    wheel = wheels[0]
    prefix = f"radia-{version}-cp312-cp312-"
    tags = set(wheel.stem.removeprefix(prefix).split("."))
    require(wheel.name.startswith(prefix) and tags <= platforms
            and (lane == "windows" or "manylinux_2_28_x86_64" in tags), "Unexpected wheel identity or platform")
    require(HASH.fullmatch(expected_hash) and digest(wheel) == expected_hash, "Wheel SHA-256 mismatch")
    bundled_gpu = lane == "windows"
    require(verify_cpu_wheel(wheel, cuda_free=not bundled_gpu, bundled_gpu=bundled_gpu,
                             source_sha=source)["version"] == version, "Wheel metadata version differs")
    evidence = candidate / "evidence" / lane
    contents = strict_json((evidence / "cpu-wheel-contents.json").read_bytes())
    require(contents.get("cuda_free") is (not bundled_gpu) and contents.get("runtime_qualified") is True
            and contents.get("wheel_sha256") == expected_hash, "CPU-only import receipt is missing or mismatched")
    report = strict_json((evidence / "adopted-cases.json").read_bytes())
    require(report.get("schema") == "radia.adopted-cpu-wheel.v1" and report.get("passed") is True,
            "Adoption gate did not pass")
    identity = {"wheel": wheel.name, "sha256": expected_hash, "source_sha": source,
                "run_id": str(run_id), "run_attempt": str(run["run_attempt"])}
    require(all(report.get(key) == value for key, value in identity.items()), "Adoption receipt identity mismatch")
    require(cases and set(report["cases"]) == cases
            and all(case.get("status") == "passed" for case in report["cases"].values())
            and report.get("counts") == {"passed": len(cases), "failed": 0, "blocked": 0},
            "Some adopted cases are absent or did not pass")
    return wheel


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--stage", action="store_true")
    parser.add_argument("--verify-native", action="store_true")
    args = parser.parse_args()
    require(not args.dry_run or not (args.stage or args.verify_native), "Dry run cannot stage publication")
    env = os.environ
    api = GitHub(env["GITHUB_REPOSITORY"])
    source = env["GITHUB_SHA"]
    require(SHA.fullmatch(source), "Expected a full candidate SHA")
    require(env["GITHUB_EVENT_NAME"] == "workflow_dispatch", "Manual dispatch required")
    if args.dry_run:
        require(env["GITHUB_REF"] == "refs/heads/main", "Dry run requires main")
    else:
        publication_identity(api, env)
    version = tomllib.loads(Path("pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
    if not args.dry_run:
        require(env["GITHUB_REF"] == f"refs/tags/v{version}", "Tag and wheel version differ")
    ancestry = api.get(f"compare/main...{source}")
    require(ancestry.get("status") in {"behind", "identical"}
            and ancestry.get("ahead_by") == 0, "Candidate is outside main")
    candidate = Path("candidate")
    cases = set(adopted_records())
    wheels = {}
    for lane in LANES:
        key = lane.upper()
        wheel = verify_lane(api, lane, int(env[f"{key}_RUN_ID"]), source, version,
                            env[f"{key}_WHEEL_SHA256"], candidate, cases)
        wheels[lane] = wheel
        print(f"Verified {wheel.name}")
    if args.verify_native:
        native_bundle(wheels["windows"].parent, candidate / "pyd-files")
    if args.stage:
        destination = Path("dist")
        destination.mkdir()
        for wheel in wheels.values():
            shutil.copy2(wheel, destination / wheel.name)


if __name__ == "__main__":
    main()
