"""Revalidate two hosted CPU wheel artifacts immediately before publication."""
import argparse
import json
import subprocess
import sys
import xml.etree.ElementTree as ET
from collections import Counter
import os
import shutil
import tomllib
from pathlib import Path

from ci_fork_wheels import digest
from verify_adopted_cpu_wheel import adopted_records
from verify_cpu_wheel import verify as verify_cpu_wheel
from verify_radia_promotion import GitHub, HASH, SHA, native_bundle, publication_identity, require, strict_json


def same_run(receipt, identity):
    """Accept an earlier attempt of the same run: only failed jobs are repeated,
    and the source, the wheel hash and the run ID still have to be equal."""
    attempt = str(receipt.get("run_attempt"))
    return (attempt.isdecimal() and 1 <= int(attempt) <= int(identity["run_attempt"])
            and {**receipt, "run_attempt": identity["run_attempt"]} == identity)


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
    require(same_run({key: report.get(key) for key in identity}, identity), "Adoption receipt identity mismatch")
    require(cases and set(report["cases"]) == cases
            and all(case.get("status") == "passed" for case in report["cases"].values())
            and report.get("counts") == {"passed": len(cases), "failed": 0, "blocked": 0},
            "Some adopted cases are absent or did not pass")
    return wheel


PARTS = {
    "numerics-a": ("solver-numerics",),
    "numerics-b": ("solver-numerics",),
    "native-field": ("native-field",),
    "smoke": ("native-smoke", "solver-heavy"),
}
REPORTS = {
    "solver-numerics": "solver-numerics.xml",
    "native-field": "native-field.xml",
    "native-smoke": "test-results.xml",
    "solver-heavy": "solver-heavy-validation/solver-heavy.xml",
}
HEAVY_EXCLUSION = "validation_test/induction_heating/test_ih_operator_physics_golden.py"


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")


def junit_cases(path):
    return list(ET.parse(path).iter("testcase"))


def junit_key(case):
    return case.get("classname", ""), case.attrib["name"]


def collect_release_inventory(output):
    # Use the same JUnit name encoding as the test runner. Collection skips
    # have no node ID and are preserved as their existing JUnit entries.
    from _pytest.junitxml import mangle_test_address, bin_xml_escape

    inventories = output / "release-inventory"
    inventories.mkdir()
    for profile in REPORTS:
        nodes = inventories / f"{profile}-nodes.json"
        xml = inventories / f"{profile}-collection.xml"
        command = [sys.executable, "tools/run_test_tier.py", "--profile", profile,
                   "--collect-only", "--release-inventory", str(nodes),
                   "--junitxml", str(xml)]
        if profile == "solver-heavy":
            command.extend(("--exclude-path", HEAVY_EXCLUSION))
        env = dict(os.environ)
        if profile in {"solver-heavy", "solver-numerics"}:
            env["RADIA_TESTS_ALLOW_PARTIAL"] = "0"
        subprocess.run(command, env=env, check=True)
        entries = []
        for node in strict_json(nodes.read_bytes()):
            *classes, name = mangle_test_address(node)
            entries.append((bin_xml_escape(".".join(classes)), bin_xml_escape(name)))
        entries.extend(junit_key(case) for case in junit_cases(xml))
        require(entries and len(entries) == len(set(entries)), f"Ambiguous JUnit identity in {profile}")
        write_json(inventories / f"{profile}-expected.json", entries)


def release_identity():
    return {"source_sha": os.environ["GITHUB_SHA"], "wheel_sha256": os.environ["WHEEL_SHA256"],
            "run_id": os.environ["GITHUB_RUN_ID"], "run_attempt": os.environ["GITHUB_RUN_ATTEMPT"]}


def bind_release_part(output):
    wheels = list(Path("dist").glob("radia-*.whl"))
    identity = release_identity()
    require(len(wheels) == 1 and digest(wheels[0]) == identity["wheel_sha256"], "Wheel SHA-256 mismatch")
    require(subprocess.check_output(["git", "rev-parse", "HEAD"], text=True, encoding="utf-8").strip()
            == identity["source_sha"], "Test checkout differs from the release source")
    write_json(output / "part.json", {**identity, "part": os.environ["RELEASE_PART"]})


def combine_release_results(inputs, output, identity, adopted_required):
    from run_test_tier import merge_junit

    build = inputs / "windows-release-build-evidence"
    shutil.copytree(build, output)
    actual = {profile: Counter() for profile in REPORTS}
    numerics = []
    for part, profiles in PARTS.items():
        folder = inputs / f"windows-release-part-{part}"
        require(folder.is_dir(), f"Missing Windows release part: {part}")
        require(same_run(strict_json((folder / "part.json").read_bytes()), {**identity, "part": part}),
                f"Release part identity mismatch: {part}")
        contents = strict_json((folder / "suite-wheel-contents.json").read_bytes())
        require(contents.get("runtime_qualified") is True
                and contents.get("wheel_sha256") == identity["wheel_sha256"],
                f"Exact wheel runtime receipt mismatch: {part}")
        shutil.copytree(folder, output / "release-parts" / part)
        for profile in profiles:
            report = folder / REPORTS[profile]
            cases = junit_cases(report)
            forbidden = ("error", "failure") if profile in {"native-field", "native-smoke"} else (
                "error", "failure", "skipped")
            require(cases and all(case.find(tag) is None for case in cases for tag in forbidden),
                    f"Unsuccessful test evidence in {part}/{profile}")
            actual[profile].update(map(junit_key, cases))
            if profile == "solver-numerics":
                numerics.append(report)
        if part in {"native-field", "smoke"}:
            for child in folder.iterdir():
                if child.name in {"part.json", "suite-wheel-contents.json"}:
                    continue
                if child.is_dir():
                    shutil.copytree(child, output / child.name)
                else:
                    shutil.copy2(child, output / child.name)
    for profile, observed in actual.items():
        expected = Counter(map(tuple, strict_json(
            (build / "release-inventory" / f"{profile}-expected.json").read_bytes())))
        require(expected and all(count == 1 for count in expected.values()) and observed == expected,
                f"{profile}: missing {list((expected - observed).items())[:10]}, "
                f"unexpected/repeated {list((observed - expected).items())[:10]}")
    merge_junit(numerics, output / REPORTS["solver-numerics"])
    if adopted_required:
        report = strict_json((output / "adopted-cases.json").read_bytes())
        require(report.get("passed") is True and report.get("sha256") == identity["wheel_sha256"]
                and same_run({"wheel_sha256": report.get("sha256"),
                              **{key: report.get(key) for key in ("source_sha", "run_id", "run_attempt")}},
                             identity),
                "Adopted cases receipt missing or mismatched")
    write_json(output / "windows-release-parts.json", {**identity, "parts": list(PARTS)})


def stage_release_build_inputs(output):
    from validation_source_gate import validated_native_inputs

    root = Path.cwd()
    build = root / "build-msvc"
    inputs = [root / path for path in sorted(validated_native_inputs(root))
              if path.startswith("build-msvc/")]
    inputs.extend([build / "CMakeCache.txt", build / "mkl_rt.3.dll",
                   *build.glob("CMakeFiles/*/CMakeCXXCompiler.cmake")])
    for source in inputs:
        target = output / source.relative_to(build)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source, target)



def release_job_cli():
    parser = argparse.ArgumentParser()
    parser.add_argument("verb", choices=("inventory", "bind", "combine", "stage-build-inputs"))
    parser.add_argument("path", type=Path)
    parser.add_argument("output", type=Path, nargs="?")
    args = parser.parse_args()
    if args.verb == "inventory":
        collect_release_inventory(args.path)
    elif args.verb == "bind":
        bind_release_part(args.path)
    elif args.verb == "stage-build-inputs":
        stage_release_build_inputs(args.path)
    else:
        combine_release_results(args.path, args.output, release_identity(),
                                os.environ["ADOPTED_REQUIRED"] == "true")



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
    if len(sys.argv) > 1 and sys.argv[1] in {"inventory", "bind", "combine", "stage-build-inputs"}:
        release_job_cli()
    else:
        main()
