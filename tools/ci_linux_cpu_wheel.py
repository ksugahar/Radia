"""Package and test the hosted CPython 3.12 Linux CPU wheel."""
import argparse
import importlib.metadata
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tomllib
import xml.etree.ElementTree as ET
from zipfile import ZipFile

from ci_fork_wheels import digest
from ci_linux_hmatrix_diagnostic import NODE, diagnose

ROOT = Path(__file__).resolve().parents[1]
JOB = Path("/job")
EVIDENCE = JOB / "evidence"
POLICY = "manylinux_2_28_x86_64"
CPU_EXCLUSIONS = (
    "validation_test/radia_mcp/test_aphi_gauge_point.py",
    "validation_test/radia_mcp/test_axi_eddy_current_drive.py",
    "validation_test/radia_mcp/test_eddy_driven_region.py",
    "validation_test/radia_mcp/test_hoibc_weingarten_curvature.py",
    "validation_test/radia_mcp/test_motor_periodic_step_reuse.py",
)


def run(*args, **kwargs):
    print("+", *args, flush=True)
    return subprocess.run([str(arg) for arg in args], check=True, **kwargs)


def python(*args, **kwargs):
    return run(sys.executable, *args, **kwargs)


def only_wheel(directory):
    wheel, = directory.glob("radia-*.whl")
    return wheel


def install_deps():
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    python("-m", "pip", "install", "--only-binary=:all:", *project["dependencies"])


def repair():
    # Limit exclusions to shared objects physically supplied by the declared
    # PyPI runtime closure. Missing or unexpected dependencies go to auditwheel.
    libraries = set()
    for name in ("netgen-mesher-radia", "ngsolve-radia", "netgen-occt",
                 "mkl", "intel-cmplr-lib-rt", "intel-openmp"):
        for file in importlib.metadata.files(name) or ():
            if re.search(r"\.so(?:\.|$)", file.name) and file.locate().is_file():
                libraries.add(file.name)
    exclusions = [arg for name in sorted(libraries) for arg in ("--exclude", name)]
    native_dir = ROOT / "src" / "radia"
    for binary in sorted(native_dir.glob("*.so")):
        run("patchelf", "--set-rpath",
            "$ORIGIN/../netgen_mesher.libs:$ORIGIN/../../..", binary)
        # These local-build receipts hash the binaries before packaging.
        binary.with_name(binary.name + ".build.json").unlink(missing_ok=True)
    python("-m", "build", "--wheel", "--no-isolation", "--outdir", JOB / "unrepaired")
    unrepaired = only_wheel(JOB / "unrepaired")
    python("tools/verify_cpu_wheel.py", unrepaired, "--cuda-free")
    python("-m", "auditwheel", "repair", "--plat", POLICY, *exclusions,
           "-w", JOB / "wheelhouse", unrepaired)
    wheel = only_wheel(JOB / "wheelhouse")
    if POLICY not in wheel.stem.split("-")[-1].split("."):
        raise RuntimeError(f"Expected a {POLICY} wheel, got {wheel.name}")
    with ZipFile(wheel) as archive:
        if any(Path(name).name.startswith("libpython") for name in archive.namelist()):
            raise RuntimeError("The wheel must not bundle libpython")
    with (EVIDENCE / "auditwheel-show.txt").open("w", encoding="utf-8") as log:
        python("-m", "auditwheel", "show", wheel, stdout=log, stderr=subprocess.STDOUT)
    (EVIDENCE / "wheel.sha256").write_text(f"{digest(wheel)}  {wheel.name}\n", encoding="utf-8")


def suite_counts(path):
    cases = list(ET.parse(path).iter("testcase"))
    if not cases:
        raise RuntimeError(f"No tests recorded in {path}")
    counts = {kind: sum(case.find(kind) is not None for case in cases)
              for kind in ("failure", "error", "skipped")}
    return {"total": len(cases), **counts}


def test():
    diagnostic = os.environ.get("DIAGNOSE_TEST", "")
    if diagnostic and diagnostic != NODE:
        raise ValueError("diagnose_test must name the authorized H-matrix pytest node")
    wheel = only_wheel(JOB / "wheelhouse")
    project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    report = {
        "schema": "radia.linux-cpu-wheel.v1",
        "source_sha": os.environ["GITHUB_SHA"],
        "run_id": os.environ["GITHUB_RUN_ID"],
        "run_attempt": os.environ["GITHUB_RUN_ATTEMPT"],
        "wheel": wheel.name,
        "sha256": digest(wheel),
        "passed": False,
        "suites": {},
    }
    try:
        if run("git", "rev-parse", "HEAD", capture_output=True, text=True).stdout.strip() != report["source_sha"]:
            raise RuntimeError("Checkout differs from the hosted run SHA")
        python("-I", "-m", "pip", "install", "--only-binary=:all:", wheel)
        python("-I", "-m", "pip", "check")
        with (EVIDENCE / "cpu-wheel-contents.json").open("w", encoding="utf-8") as log:
            python("tools/verify_cpu_wheel.py", wheel, "--cuda-free", "--verify-import", stdout=log)
        python("-I", "-c",
               "import pathlib, radia, sys; "
               "assert pathlib.Path(radia.__file__).resolve().is_relative_to(sys.prefix); "
               "from netgen.occ import OCCGeometry, Box, Pnt; "
               "OCCGeometry(Box(Pnt(0,0,0), Pnt(1,1,1))).GenerateMesh(maxh=1)")
        python("-I", "-m", "pip", "install", "--only-binary=:all:", "pytest", "pytest-xdist==3.8.0", "wheel==0.48.0",
               "setuptools>=77", *project["optional-dependencies"]["build123d"])
        python("-I", "-m", "pip", "check")
        env = dict(os.environ, RADIA_TEST_INSTALLED_WHEEL="1", RADIA_STANDALONE_TESTS="1",
                   RADIA_VALIDATION_HOST_ROLE="cpu_validation")
        if diagnostic:
            report["mode"] = "diagnostic"
            env.update(RADIA_TESTS_ALLOW_PARTIAL="0", RADIA_TEST_NGSOLVE_THREADS="1")
            report["diagnostic"] = diagnose(EVIDENCE / "hmatrix-diagnostic", env)
            return
        native = EVIDENCE / "native-smoke.xml"
        python("tools/run_test_tier.py", "--profile", "native-smoke", "--workers", "4", "--verbose",
               "--junitxml", native, env=env)
        report["suites"]["native-smoke"] = suite_counts(native)

        env.update(RADIA_TESTS_ALLOW_PARTIAL="0", RADIA_TEST_NGSOLVE_THREADS="1")
        numerics = EVIDENCE / "solver-numerics.xml"
        exclusions = [arg for path in CPU_EXCLUSIONS for arg in ("--exclude-path", path)]
        python("tools/run_test_tier.py", "--profile", "solver-numerics", "--workers", "4",
               "--junitxml", numerics, *exclusions,
               env=dict(env, PYTEST_ADDOPTS="--deselect=tests/test_lamination_api.py::test_mcp_laminated_mu_eff_is_a_thin_adapter"))
        report["suites"]["solver-numerics"] = suite_counts(numerics)
        if report["suites"]["solver-numerics"]["skipped"]:
            raise RuntimeError("The release numerical contracts had skipped tests")

        field = EVIDENCE / "native-field.xml"
        python("tools/run_test_tier.py", "--profile", "native-field", "--workers", "4",
               "--junitxml", field, env=env)
        report["suites"]["native-field"] = suite_counts(field)

        python("tools/validation_source_gate.py", "--force", "--output",
               EVIDENCE / "solver-heavy-validation", "--exclude-path",
               "validation_test/induction_heating/test_ih_operator_physics_golden.py", env=env)
        report["suites"]["solver-heavy"] = suite_counts(
            EVIDENCE / "solver-heavy-validation" / "solver-heavy.xml")
        if os.environ.get("RUN_VALIDATION_TESTS") == "true":
            markers = "not compute_host"
            if os.environ.get("RUN_SLOW_TESTS") != "true":
                markers += " and not slow"
            validation = EVIDENCE / "golden-test-results.xml"
            python("-m", "pytest", "validation_test", "--ignore=validation_test/radia_mcp",
                   "--ignore=validation_test/cubit_export", "-m", markers,
                   "--junitxml", validation, env=env)
            report["suites"]["validation"] = suite_counts(validation)
        if os.environ.get("RUN_ADOPTED_VALIDATION") == "true":
            python("tools/verify_adopted_cpu_wheel.py", "--wheel", wheel,
                   "--output", EVIDENCE / "adopted-cases.json", env=env)
        report["passed"] = True
    finally:
        (EVIDENCE / "linux-wheel.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    actions = {"install-deps": install_deps, "repair": repair, "test": test}
    parser.add_argument("action", choices=actions)
    actions[parser.parse_args().action]()


if __name__ == "__main__":
    main()
