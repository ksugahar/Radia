"""Run bounded Windows Python GPU pre-qualification in an owned checkout."""
import argparse
from contextlib import contextmanager
import csv
from datetime import datetime, timezone
import importlib.metadata as metadata
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import sysconfig
import time
import xml.etree.ElementTree as ET

from python_gpu_payload import MODULES, verify_payload

ROOT = Path(__file__).resolve().parents[1]
ARCHITECTURES = ("75", "80")
AGREEMENT = {
    "_hdiv_cuda": (
        "tests/test_hdiv_gpu_linear_material.py"
        "::test_device_linear_solve_matches_cpu_assembled_equation[0-dense]",
        "RADIA_HDIV_NATIVE_TEST_DIR",
    ),
    "_peec_fin_cuda": (
        "tests/test_fin_volume_gpu.py::test_gpu_matches_cpu_on_identical_bars",
        "RADIA_PEEC_FIN_GPU_TEST",
    ),
}


@contextmanager
def gpu_slot(path, owner, deadline):
    while True:
        try:
            lock = path.open("x", encoding="utf-8", newline="\n")
            break
        except FileExistsError:
            remaining = deadline - time.monotonic()
            if remaining <= 0:
                raise TimeoutError("GPU slot remained busy")
            time.sleep(min(5, remaining))
    try:
        with lock:
            json.dump({"owner": owner, "pid": os.getpid(),
                       "started": datetime.now(timezone.utc).isoformat()}, lock)
        yield
    finally:
        path.unlink()


def require_test_passes(path):
    cases = ET.parse(path).findall(".//testcase")
    if not cases or any(case.find(tag) is not None for case in cases
                        for tag in ("skipped", "failure", "error")):
        raise RuntimeError("Selected tests must execute and pass without skips")
    return len(cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matlab-root", type=Path, required=True)
    parser.add_argument("--host-compiler", type=Path, required=True)
    parser.add_argument("--admission", type=Path, required=True)
    parser.add_argument("--admission-sha256", required=True)
    parser.add_argument("--output", type=Path, required=True, help="New directory outside the checkout")
    parser.add_argument("--component", action="append", choices=MODULES, required=True)
    parser.add_argument("--cpu-test", action="append", required=True, help="Impact-selected pytest node")
    parser.add_argument("--gpu-lock", type=Path, required=True, help="Shared workstation GPU slot")
    parser.add_argument("--timeout", type=int, default=900, help="Whole-gate deadline in seconds")
    args = parser.parse_args()
    work = args.output.resolve()
    if work.is_relative_to(ROOT) or args.timeout <= 0:
        parser.error("Use an external output directory and a positive deadline")
    work.mkdir(parents=True, exist_ok=False)
    deadline = time.monotonic() + args.timeout
    env = os.environ.copy()
    for name in ("PYTHONHOME", "PYTHONPATH", "PYTEST_ADDOPTS", "PYTEST_PLUGINS"):
        env.pop(name, None)
    env.update(PYTHONDONTWRITEBYTECODE="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NGS_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", CMAKE_BUILD_PARALLEL_LEVEL="4")
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env["PATH"]
    result = {"source_sha": None, "passed": False, "architectures": ARCHITECTURES,
              "steps": {}, "matlab_mex": "owned by the MATLAB package",
              "python": sys.version, "components": args.component}

    def run(*command, ok=(0,)):
        remaining = deadline - time.monotonic()
        if remaining <= 0:
            raise TimeoutError("Gate deadline elapsed")
        process = subprocess.run(list(map(str, command)), cwd=ROOT, env=env,
                                 capture_output=True, text=True, encoding="utf-8",
                                 errors="replace", timeout=remaining)
        output = process.stdout + process.stderr
        if process.returncode not in ok:
            raise RuntimeError(f"{command[0]} exited {process.returncode}\n{output}")
        return output.strip()

    def step(name, action):
        started = time.monotonic()
        record = result["steps"][name] = {"status": "failed"}
        try:
            record["details"] = action()
            record["status"] = "passed"
            return True
        except (OSError, ValueError, RuntimeError, subprocess.SubprocessError, ET.ParseError) as error:
            record["error"] = str(error)
            return False
        finally:
            record["seconds"] = time.monotonic() - started

    def tests(name, nodes):
        report = work / (name + ".xml")
        log = run(sys.executable, "-m", "pytest", "-q", "--junitxml", report, *nodes)
        return {"count": require_test_passes(report), "output": log}

    matlab = args.matlab_root.resolve()
    cuda = matlab / "sys/cuda/win64/cuda"
    compiler = args.host_compiler.resolve()
    build = work / "cuda"
    staged = []

    def inputs():
        if sys.platform != "win32" or sys.prefix == sys.base_prefix:
            raise RuntimeError("Use an isolated Windows venv in an owned checkout")
        result["source_sha"] = run("git", "rev-parse", "HEAD")
        if run("git", "status", "--porcelain", "--untracked-files=all"):
            raise RuntimeError("The gate requires a clean source checkout")
        if len(set(args.component)) != len(args.component):
            raise RuntimeError("Select each component once")
        result["toolchain"] = {"nvcc": run(cuda / "bin/nvcc.exe", "--version"),
                               "msvc": run(compiler, ok=(0, 2))}
        query = run("nvidia-smi", "--query-gpu=name,driver_version,compute_cap", "--format=csv,noheader")
        gpu, driver, capability = next(csv.reader([query], skipinitialspace=True))
        if "RTX 5000" not in gpu or capability != "7.5":
            raise RuntimeError("The GPU agreement lane requires the SM 7.5 workstation GPU")
        result["gpu"] = {"name": gpu, "driver": driver, "compute_capability": capability}
        result["runtime"] = {dist.metadata["Name"]: dist.version for dist in metadata.distributions()
                             if (dist.metadata["Name"] or "").lower().startswith("nvidia-")}
        return run(sys.executable, "tools/ci_fork_wheels.py", "verify")

    def compile_cuda():
        return run(sys.executable, "tools/build_python_gpu.py", "--matlab-root", matlab,
                   "--cuda-root", cuda, "--host-compiler", compiler,
                   "--architectures", *ARCHITECTURES, "--admission", args.admission.resolve(),
                   "--admission-sha256", args.admission_sha256, "--windows-dev-fork",
                   "--components", *args.component, "--output", build)

    def agree():
        unknown = set(args.component) - AGREEMENT.keys()
        if unknown:
            raise RuntimeError(f"No registered small workstation agreement test for {sorted(unknown)}")
        selections = []
        files = []
        for component in args.component:
            binary = build / (component + sysconfig.get_config_var("EXT_SUFFIX"))
            receipt = binary.with_name(binary.name + ".build.json")
            verify_payload(binary.name, binary.read_bytes(), json.loads(receipt.read_text(encoding="utf-8")),
                           result["source_sha"], architectures=ARCHITECTURES)
            files.extend((binary, receipt))
            node, switch = AGREEMENT[component]
            env[switch] = str(build) if component == "_hdiv_cuda" else "1"
            selections.append(node)
        with gpu_slot(args.gpu_lock.resolve(), json.loads(args.admission.read_text(encoding="utf-8-sig"))["owner"], deadline):
            try:
                for source in files:
                    destination = ROOT / "src/radia" / source.name
                    with destination.open("xb") as target, source.open("rb") as incoming:
                        staged.append(destination)
                        shutil.copyfileobj(incoming, target)
                return tests("gpu_agreement", selections)
            finally:
                for destination in staged:
                    destination.unlink()

    try:
        if step("inputs", inputs):
            cpu_build = step("cpu_build", lambda: run("pwsh", "-NoProfile", "-File", ROOT / "Build.ps1",
                                                     "-RadiaOnly", "-BuildJobs", "4",
                                                     "-RequireNativeProvenance"))
            cpu = step("cpu_tests", lambda: tests("cpu_tests", args.cpu_test)) if cpu_build else False
            compiled = step("cuda_compile", compile_cuda)
            if cpu and compiled:
                result["passed"] = step("gpu_agreement", agree)
    finally:
        for name in ("inputs", "cpu_build", "cpu_tests", "cuda_compile", "gpu_agreement"):
            result["steps"].setdefault(name, {"status": "not_run"})
        (work / "result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
