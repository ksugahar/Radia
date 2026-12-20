"""Run bounded Windows Python GPU pre-qualification in an owned checkout."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import csv
import ctypes
from datetime import datetime, timezone
import hashlib
import importlib.metadata as metadata
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import sysconfig
import time
import tomllib
import xml.etree.ElementTree as ET
import zipfile

from python_gpu_payload import MODULES, verify_payload

ROOT = Path(__file__).resolve().parents[1]
COMPILE_TARGETS = ("80", "100")
AGREEMENT_MANIFEST = ROOT / "packages/radia-gpu/agreement_routes.json"


def install_verified_wheel(run, wheel, distribution, package, modules, result, kind):
    result[f"{kind}_wheel_sha256"] = hashlib.sha256(wheel.read_bytes()).hexdigest()
    run(sys.executable, "-m", "pip", "install", "--no-deps", "--force-reinstall", wheel)
    installed = metadata.distribution(distribution)
    installed_files = {path.as_posix() for path in installed.files or ()}
    hashes = result[f"installed_{kind}_sha256"] = {}
    with zipfile.ZipFile(wheel) as archive:
        members = archive.namelist()
        for module in modules:
            candidates = {f"{package}/{module}.pyd",
                          f"{package}/{module}{sysconfig.get_config_var('EXT_SUFFIX')}"}
            binaries = [member for member in members if member in candidates]
            if len(binaries) != 1:
                raise RuntimeError(f"{wheel.name} must contain exactly one native binary for {module}")
            binary, = binaries
            for member in (binary, binary + ".build.json"):
                if members.count(member) != 1:
                    raise RuntimeError(f"{wheel.name} must contain exactly one {member}")
                if member not in installed_files:
                    raise RuntimeError(f"{distribution} installation is missing {member}")
                expected = hashlib.sha256(archive.read(member)).hexdigest()
                actual = hashlib.sha256(installed.locate_file(member).read_bytes()).hexdigest()
                hashes[member] = actual
                if actual != expected:
                    raise RuntimeError(
                        f"{member} differs from {wheel.name}: installed SHA-256 {actual}, expected {expected}"
                    )
    return installed.locate_file(package)


def agreement_routes():
    manifest = json.loads(AGREEMENT_MANIFEST.read_text(encoding="utf-8"))
    if manifest["schema"] != 1:
        raise RuntimeError("Unsupported GPU agreement manifest")
    return tuple(route for route in manifest["routes"] if "pytest_node" in route)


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


def agreement_comparisons(report):
    """Read the comparisons and existing limits recorded by each agreement test."""
    comparisons = []
    for case in ET.parse(report).findall(".//testcase"):
        for prop in case.findall("./properties/property[@name='agreement_comparisons']"):
            for metric in json.loads(prop.attrib["value"]):
                quantity = metric["quantity"]
                relative, limit = float(metric["relative"]), float(metric["limit"])
                if (not re.fullmatch(r"[a-zA-Z0-9_]+", quantity)
                        or not math.isfinite(relative) or not math.isfinite(limit)
                        or relative < 0 or limit < 0):
                    raise ValueError("Invalid numerical agreement measurement")
                comparisons.append({"quantity": quantity, "relative": relative, "limit": limit})
    if not comparisons:
        raise RuntimeError("Agreement tests must report the compared quantities and limits")
    return {"comparisons": comparisons,
            "worst_relative_difference": max(comparisons, key=lambda metric: metric["relative"])}


def bound_windows_job():
    """Select one available logical processor per physical core."""
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.GetCurrentProcess.restype = ctypes.c_void_p
    process = kernel.GetCurrentProcess()
    kernel.GetProcessAffinityMask.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_size_t),
                                              ctypes.POINTER(ctypes.c_size_t)]
    kernel.SetProcessAffinityMask.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
    kernel.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_ulong]

    class Processor(ctypes.Structure):
        _fields_ = [("mask", ctypes.c_size_t), ("relationship", ctypes.c_uint),
                    ("details", ctypes.c_uint64 * 2)]

    process_mask, system_mask = ctypes.c_size_t(), ctypes.c_size_t()
    if not kernel.GetProcessAffinityMask(process, ctypes.byref(process_mask), ctypes.byref(system_mask)):
        raise ctypes.WinError(ctypes.get_last_error())
    size = ctypes.c_ulong()
    kernel.GetLogicalProcessorInformation(None, ctypes.byref(size))
    if not size.value or size.value % ctypes.sizeof(Processor):
        raise RuntimeError("Cannot read physical core topology")
    topology = (Processor * (size.value // ctypes.sizeof(Processor)))()
    if not kernel.GetLogicalProcessorInformation(topology, ctypes.byref(size)):
        raise ctypes.WinError(ctypes.get_last_error())
    selected = 0
    for core in topology:
        available = core.mask & process_mask.value
        if core.relationship == 0 and available:
            selected |= available & -available
            if selected.bit_count() == 8:
                break
    if not selected:
        raise RuntimeError("No available physical cores")
    if not kernel.SetProcessAffinityMask(process, selected) or not kernel.SetPriorityClass(process, 0x4000):
        raise ctypes.WinError(ctypes.get_last_error())
    return {"physical_cores": selected.bit_count(), "affinity_mask": hex(selected),
            "priority": "BelowNormal"}


def ci():
    """Bootstrap one job-local environment and run the ordinary gate."""
    scratch = Path(os.environ["RUNNER_TEMP"]) / (
        "gpu-agreement-" + os.environ["GITHUB_RUN_ID"] + "-" + os.environ["GITHUB_RUN_ATTEMPT"])
    scratch.mkdir(exist_ok=False)
    output = scratch / "result"
    source = os.environ["GITHUB_SHA"]
    environment = os.environ.copy()
    environment.update(PYTHONDONTWRITEBYTECODE="1", TEMP=str(scratch), TMP=str(scratch))

    def checked(*command, **kwargs):
        if not kwargs:
            kwargs.update(stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace")
        try:
            return subprocess.run(command[0] if len(command) == 1 else command,
                                  cwd=ROOT, env=environment, check=True, **kwargs)
        except subprocess.CalledProcessError as error:
            (scratch / "bootstrap.log").write_text(error.stdout or "", encoding="utf-8", newline="\n")
            raise

    try:
        bound_windows_job()
        lock = Path(environment.get("RADIA_CI_GPU_LOCK") or environment.get("RADIA_GPU_AGREEMENT_LOCK", ""))
        if not lock.is_absolute() or not lock.parent.is_dir():
            raise ValueError("Supply the absolute path to the shared workstation GPU lock")
        programs = Path(environment["PROGRAMFILES"])
        matlab = environment.get("RADIA_CI_MATLAB_ROOT") or environment.get("RADIA_GPU_AGREEMENT_MATLAB") or programs / "MATLAB/R2026a"
        architecture = environment.get("RADIA_GPU_AGREEMENT_ARCH") or "75"
        installer = Path(environment["PROGRAMFILES(X86)"]) / "Microsoft Visual Studio/Installer/vswhere.exe"
        installation = checked(str(installer), "-latest", "-products", "*", "-version", "[17.0,18.0)",
                               "-requires", "Microsoft.VisualStudio.Component.VC.Tools.x86.x64",
                               "-property", "installationPath", capture_output=True, text=True).stdout.strip()
        if not installation:
            raise RuntimeError("MSVC Build Tools 2022 was not found")
        vcvars = Path(installation) / "VC/Auxiliary/Build/vcvars64.bat"
        settings = checked(f'cmd.exe /d /c call "{vcvars}" -vcvars_ver=14.44 >nul && set',
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           text=True, errors="replace").stdout
        for line in settings.splitlines():
            name, separator, value = line.partition("=")
            if name and separator:
                environment[name.upper()] = value
        compiler = shutil.which("cl.exe", path=environment["PATH"])
        if compiler is None:
            raise RuntimeError("MSVC compiler environment was not initialized")

        venv = scratch / "venv"
        checked(sys.executable, "-m", "venv", str(venv))
        python = str(venv / "Scripts/python.exe")
        project = tomllib.loads((ROOT / "packages/radia-gpu/pyproject.toml").read_text(encoding="utf-8"))["project"]
        cuda_pins = [requirement for requirement in project["dependencies"] if requirement.startswith("nvidia-")]
        cpu_project = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
        cad_requirements = cpu_project["optional-dependencies"]["build123d"]
        checked(python, "tools/ci_fork_wheels.py", "install")
        mkl = checked(python, "-I", "-c", "from importlib.metadata import version; print(version('mkl'))",
                      capture_output=True, text=True).stdout.strip()
        checked(python, "-m", "pip", "install", "pytest", "wheel", "setuptools>=77", "cmake",
                "ninja", f"mkl-devel=={mkl}", "pybind11", "build", "twine", *cuda_pins, *cad_requirements,
                "h5py>=3.10", "numpy", "scipy", "threadpoolctl", "intel-cmplr-lib-rt>=2026,<2027")
        checked(python, "-m", "pip", "check")
        admission = scratch / "admission.json"
        admission.write_text(json.dumps({"source_sha": source, "owner": "GPU agreement CI",
                                        "gpu_build_approved": True}) + "\n", encoding="utf-8", newline="\n")
        return subprocess.run([
            python, __file__, "--matlab-root", str(matlab), "--host-compiler", compiler,
            "--admission", str(admission), "--admission-sha256", hashlib.sha256(admission.read_bytes()).hexdigest(),
            "--output", str(output), "--gpu-lock", str(lock), "--workstation-arch", architecture,
            *(argument for module in sorted({route["module"] for route in agreement_routes()})
              for argument in ("--component", module)),
            "--cpu-test", "tests/test_gpu_sparse_entry.py",
        ], cwd=ROOT, env=environment).returncode
    except (KeyError, OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        output.mkdir(exist_ok=True)
        (output / "result.json").write_text(json.dumps({
            "source_sha": source, "passed": False, "steps": {
                "bootstrap": {"status": "failed", "error": str(error)}
            }
        }) + "\n", encoding="utf-8", newline="\n")
        print(f"GPU agreement bootstrap failed ({type(error).__name__}); see the local job receipt.",
              file=sys.stderr)
        return 1
    finally:
        export_ci_artifact(scratch, output, source)


def export_ci_artifact(scratch, output, source):
    """Keep diagnostic text available while omitting runner-local identities."""
    receipt = output / "result.json"
    result = json.loads(receipt.read_text(encoding="utf-8")) if receipt.is_file() else {
        "source_sha": source, "passed": False, "steps": {
            "bootstrap": {"status": "failed", "error": "Gate exited before producing a receipt."}
        }
    }
    artifact = scratch / "artifact"
    artifact.mkdir()
    logs = artifact / "logs"
    logs.mkdir()

    # Known roots can contain spaces; replace them before masking other drive
    # and UNC paths. Never export private build JSON or process environment.
    paths = [str(ROOT), str(scratch)]
    for key in ("USERPROFILE", "COMPUTERNAME", "RADIA_CI_GPU_LOCK", "RADIA_GPU_AGREEMENT_LOCK",
                "RADIA_CI_MATLAB_ROOT", "RADIA_GPU_AGREEMENT_MATLAB", "GH_TOKEN", "GITHUB_TOKEN"):
        if value := os.environ.get(key):
            paths.append(value)

    def save_log(destination, content):
        for value in sorted(paths, key=len, reverse=True):
            for spelling in {value, value.replace("\\", "/"), value.replace("\\", "\\\\")}:
                content = re.sub(re.escape(spelling), "[redacted]", content, flags=re.IGNORECASE)
        content = re.sub(r"""(?:[A-Za-z]:[\\/]|\\\\)[^\r\n"'<>|]*?(?=:\s|\(\d|[\r\n"'<>|]|$)""",
                         "[path]", content)
        content = re.sub(r"(https?://)[^/\s@]+@", r"\1[redacted]@", content)
        content = re.sub(r"\b(?:10\.\d+\.\d+\.\d+|192\.168\.\d+\.\d+)\b", "[address]", content)
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(content, encoding="utf-8", newline="\n")

    public = {key: result[key] for key in (
        "source_sha", "passed", "architectures", "gpu", "runtime", "components", "python")
        if key in result}
    public["steps"] = {}
    for name, record in result["steps"].items():
        details = record.get("details")
        entry = {key: record[key] for key in ("status", "seconds", "reason") if key in record}
        diagnostic = record.get("error")
        if isinstance(details, str):
            diagnostic = diagnostic or details
        if isinstance(details, dict):
            diagnostic = diagnostic or details.get("output")
            for key in ("count", "comparisons", "worst_relative_difference"):
                if key in details:
                    entry[key] = details[key]
            if "receipts" in details:
                entry["receipts"] = {
                    file: {key: build[key] for key in (
                        "source_commit", "architectures", "objects", "binary_sha256", "nvcc")
                           if key in build}
                    for file, build in details["receipts"].items()
                }
        if diagnostic:
            save_log(logs / (name + ".log"), diagnostic)
        public["steps"][name] = entry
    build_logs = [*output.glob("cuda-*/*.log"), output / "cpu_build-full.log", scratch / "bootstrap.log"]
    for log in build_logs:
        if log.is_file() and not log.is_symlink():
            relative = log.relative_to(output) if log.is_relative_to(output) else Path("bootstrap-output.log")
            save_log(logs / relative, log.read_text(encoding="utf-8", errors="replace"))
    (artifact / "result.json").write_text(json.dumps(public, indent=2) + "\n",
                                          encoding="utf-8", newline="\n")


def main():
    if sys.argv[1:] == ["--ci"]:
        return ci()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--matlab-root", type=Path, required=True)
    parser.add_argument("--host-compiler", type=Path, required=True)
    parser.add_argument("--admission", type=Path, required=True)
    parser.add_argument("--admission-sha256", required=True)
    parser.add_argument("--output", type=Path, required=True, help="New directory outside the checkout")
    parser.add_argument("--component", action="append", choices=MODULES, required=True)
    parser.add_argument("--cpu-test", action="append", required=True, help="Impact-selected pytest node")
    parser.add_argument("--workstation-arch", default="75", help="Expected workstation compute capability")
    parser.add_argument("--gpu-lock", type=Path, required=True, help="Shared workstation GPU slot")
    parser.add_argument("--timeout", type=int, default=900, help="Deadline for each non-compile step in seconds")
    args = parser.parse_args()
    workstation_arch = args.workstation_arch
    if not workstation_arch.isascii() or not workstation_arch.isdecimal() or not 75 <= int(workstation_arch) <= 999 or workstation_arch == "100":
        parser.error("Select a supported workstation architecture; sm_100 is compile-only")
    architectures = (workstation_arch, *(target for target in COMPILE_TARGETS if target != workstation_arch))
    work = args.output.resolve()
    if work.is_relative_to(ROOT) or args.timeout <= 0:
        parser.error("Use an external output directory and a positive deadline")
    work.mkdir(parents=True, exist_ok=False)
    env = os.environ.copy()
    for name in ("PYTHONHOME", "PYTHONPATH", "PYTEST_ADDOPTS", "PYTEST_PLUGINS"):
        env.pop(name, None)
    env.update(PYTHONDONTWRITEBYTECODE="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1",
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", NGS_NUM_THREADS="1",
               OPENBLAS_NUM_THREADS="1", CMAKE_BUILD_PARALLEL_LEVEL="4")
    env["RADIA_TEST_INSTALLED_WHEEL"] = "1"
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env["PATH"]
    result = {"source_sha": None, "passed": False, "architectures": architectures,
              "steps": {}, "matlab_mex": "owned by the MATLAB package",
              "python": sys.version, "components": args.component}

    def run(*command, ok=(0,), timeout=None):
        with subprocess.Popen(list(map(str, command)), cwd=ROOT, env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              text=True, encoding="utf-8", errors="replace") as process:
            try:
                output, _ = process.communicate(timeout=args.timeout if timeout is None else timeout)
            except subprocess.TimeoutExpired:
                subprocess.run(["taskkill", "/PID", str(process.pid), "/T", "/F"],
                               capture_output=True, check=False)
                output, _ = process.communicate()
                raise RuntimeError(f"{command[0]} timed out\n{output}")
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
        options = ("--radia-gpu-device",) if name == "gpu_agreement" else ()
        log = run(sys.executable, "-m", "pytest", "-q", *options, "--junitxml", report, *nodes)
        details = {"count": require_test_passes(report), "output": log}
        if name == "gpu_agreement":
            if details["count"] != len(nodes):
                raise RuntimeError("Each selected GPU agreement node must execute exactly once")
            details.update(agreement_comparisons(report))
        return details

    matlab = args.matlab_root.resolve()
    cuda = matlab / "sys/cuda/win64/cuda"
    compiler = args.host_compiler.resolve()
    build = work / ("cuda-" + workstation_arch)

    def inputs():
        if sys.platform != "win32" or sys.prefix == sys.base_prefix:
            raise RuntimeError("Use an isolated Windows venv in an owned checkout")
        result["resources"] = bound_windows_job()
        result["resources"]["thread_limits"] = {
            name: int(env[name]) for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "NGS_NUM_THREADS",
                                              "OPENBLAS_NUM_THREADS", "CMAKE_BUILD_PARALLEL_LEVEL")
        }
        result["source_sha"] = run("git", "rev-parse", "HEAD")
        if run("git", "status", "--porcelain", "--untracked-files=all"):
            raise RuntimeError("The gate requires a clean source checkout")
        if len(set(args.component)) != len(args.component):
            raise RuntimeError("Select each component once")
        result["toolchain"] = {"nvcc": run(cuda / "bin/nvcc.exe", "--version"),
                               "msvc": run(compiler, ok=(0, 2))}
        query = run("nvidia-smi", "--query-gpu=name,driver_version,compute_cap", "--format=csv,noheader")
        gpu, driver, capability = next(csv.reader([query], skipinitialspace=True))
        if capability.replace(".", "") != workstation_arch:
            raise RuntimeError("The selected workstation target does not match the installed GPU")
        result["gpu"] = {"name": gpu, "driver": driver, "compute_capability": capability}
        result["runtime"] = {dist.metadata["Name"]: dist.version for dist in metadata.distributions()
                             if (dist.metadata["Name"] or "").lower().startswith("nvidia-")}
        return run(sys.executable, "tools/ci_fork_wheels.py", "verify")

    def compile_cuda(target):
        flags = [] if target == workstation_arch else ["--compile-only"]
        output = run(sys.executable, "packages/radia-gpu/build_python_gpu.py", "--matlab-root", matlab,
                   "--cuda-root", cuda, "--host-compiler", compiler,
                   "--workstation-validation", *flags, "--architectures", target,
                   "--admission", args.admission.resolve(),
                   "--admission-sha256", args.admission_sha256, "--windows-dev-fork",
                   "--components", *MODULES, "--output", work / ("cuda-" + target), timeout=2700)
        location = work / ("cuda-" + target)
        receipts = location.glob("*.build.json") if target == workstation_arch else [location / "compile-check.json"]
        return {"output": output, "receipts": {path.name: json.loads(path.read_text(encoding="utf-8"))
                                                for path in receipts}}

    def compile_workstation():
        owner = json.loads(args.admission.read_text(encoding="utf-8-sig"))["owner"]
        with gpu_slot(args.gpu_lock.resolve(), owner, time.monotonic() + args.timeout):
            return compile_cuda(workstation_arch)

    def agree():
        routes = agreement_routes()
        unknown = set(args.component) - {route["module"] for route in routes}
        if unknown:
            raise RuntimeError(f"No registered small workstation agreement test for {sorted(unknown)}")
        selections = []
        switches = set()
        files = []
        for component in args.component:
            binary = build / (component + sysconfig.get_config_var("EXT_SUFFIX"))
            receipt = binary.with_name(binary.name + ".build.json")
            verify_payload(binary.name, binary.read_bytes(), json.loads(receipt.read_text(encoding="utf-8")),
                           result["source_sha"], architectures=(workstation_arch,), ptx_architectures=())
            files.extend((binary, receipt))
        for route in routes:
            if route["module"] not in args.component:
                continue
            switches.add(route["enable_env"])
            selections.append(route["pytest_node"])
        selections = list(dict.fromkeys(selections))
        with gpu_slot(args.gpu_lock.resolve(), json.loads(args.admission.read_text(encoding="utf-8-sig"))["owner"],
                      time.monotonic() + args.timeout):
            project = work / "gpu-wheel-project"
            original = ROOT / "packages/radia-gpu"
            project.mkdir()
            project_metadata = tomllib.loads((original / "pyproject.toml").read_text(encoding="utf-8"))
            license_files = project_metadata["project"]["license-files"]
            for name in ("pyproject.toml", "setup.py", "README.md", *license_files):
                destination = project / name
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(original / name, destination)
            package = project / "src/radia_gpu"
            shutil.copytree(original / "src/radia_gpu", package, ignore=shutil.ignore_patterns("__pycache__"))
            for source in files:
                shutil.copy2(source, package / source.name)
            dist = work / "gpu-wheel"
            run(sys.executable, "-m", "build", "--wheel", "--no-isolation", "--outdir", dist, project)
            wheel, = dist.glob("*.whl")
            installed = install_verified_wheel(
                run, wheel, "radia-gpu", "radia_gpu", args.component, result, "gpu"
            )
            for switch in switches:
                env[switch] = str(installed) if switch.endswith("_DIR") else "1"
            run(sys.executable, "-m", "pip", "check")
            return tests("gpu_agreement", selections)

    def build_cpu():
        build_log = ROOT / "build-msvc/build.log"
        previous = build_log.stat().st_mtime_ns if build_log.is_file() else None
        try:
            output = run("pwsh", "-NoProfile", "-File", ROOT / "Build.ps1",
                         "-Rebuild", "-BuildJobs", "4", "-RequireNativeProvenance")
            run("pwsh", "-NoProfile", "-File", ROOT / "Build_Wheel.ps1")
            wheel, = (ROOT / "dist").glob("radia-*.whl")
            install_verified_wheel(run, wheel, "radia", "radia", ("_radia_pybind",), result, "cpu")
            return output
        finally:
            if build_log.is_file() and build_log.stat().st_mtime_ns != previous:
                shutil.copyfile(build_log, work / "cpu_build-full.log")

    try:
        if step("inputs", inputs):
            cpu_build = step("cpu_build", build_cpu)
            if not cpu_build:
                for name in ("cpu_tests", *("cuda_" + target for target in architectures), "gpu_agreement"):
                    result["steps"][name] = {"status": "not_run", "reason": "CPU build failed"}
                return 1
            cpu = step("cpu_tests", lambda: tests("cpu_tests", args.cpu_test))
            with ThreadPoolExecutor(max_workers=len(architectures)) as executor:
                workstation = executor.submit(step, "cuda_" + architectures[0], compile_workstation)
                compile_checks = [
                    executor.submit(step, "cuda_" + target, lambda target=target: compile_cuda(target))
                    for target in architectures[1:]
                ]
                compiled = workstation.result()
                agreement = step("gpu_agreement", agree) if cpu and compiled else False
                checked = [future.result() for future in compile_checks]
            result["passed"] = cpu and compiled and agreement and all(checked)
    finally:
        for name in ("inputs", "cpu_build", "cpu_tests", "cuda_" + architectures[0], *("cuda_" + target for target in architectures[1:]), "gpu_agreement"):
            result["steps"].setdefault(name, {"status": "not_run"})
        (work / "result.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
