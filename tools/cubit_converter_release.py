"""Build the licensed Windows converter or stage its release manifest and binary."""
import argparse
import ctypes
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from urllib.parse import urljoin, urlsplit
from urllib.request import urlopen
from datetime import datetime, timezone

from find_cubit import find_cubit_install

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = "cubit-converter.json"
SCHEMA = "radia.cubit-converter.v1"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def source_identity():
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()


def check_source(sha):
    dirty = subprocess.check_output(
        ["git", "status", "--porcelain", "--untracked-files=no"], cwd=ROOT, text=True
    )
    if source_identity() != sha or dirty:
        raise ValueError("A clean checkout at the requested candidate SHA is required")


def limit_host():
    from ctypes import wintypes

    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    kernel.GetCurrentProcess.restype = wintypes.HANDLE
    mask_type = ctypes.c_size_t
    kernel.GetProcessAffinityMask.argtypes = (
        wintypes.HANDLE, ctypes.POINTER(mask_type), ctypes.POINTER(mask_type)
    )
    kernel.SetProcessAffinityMask.argtypes = (wintypes.HANDLE, mask_type)
    kernel.SetPriorityClass.argtypes = (wintypes.HANDLE, wintypes.DWORD)
    handle = kernel.GetCurrentProcess()
    allowed, system = mask_type(), mask_type()
    if not kernel.GetProcessAffinityMask(handle, ctypes.byref(allowed), ctypes.byref(system)):
        raise ctypes.WinError(ctypes.get_last_error())
    cpus = [i for i in range(8 * ctypes.sizeof(mask_type)) if allowed.value & (1 << i)][:8]
    if not kernel.SetProcessAffinityMask(handle, sum(1 << i for i in cpus)):
        raise ctypes.WinError(ctypes.get_last_error())
    if not kernel.SetPriorityClass(handle, subprocess.BELOW_NORMAL_PRIORITY_CLASS):
        raise ctypes.WinError(ctypes.get_last_error())
    class BasicLimits(ctypes.Structure):
        _fields_ = [
            ("process_time", ctypes.c_int64), ("job_time", ctypes.c_int64),
            ("flags", wintypes.DWORD), ("min_working_set", mask_type),
            ("max_working_set", mask_type), ("process_limit", wintypes.DWORD),
            ("affinity", mask_type), ("priority", wintypes.DWORD),
            ("scheduling_class", wintypes.DWORD),
        ]

    class ExtendedLimits(ctypes.Structure):
        _fields_ = [
            ("basic", BasicLimits), ("io_counters", ctypes.c_uint64 * 6),
            ("process_memory", mask_type), ("job_memory", mask_type),
            ("peak_process_memory", mask_type), ("peak_job_memory", mask_type),
        ]

    kernel.CreateJobObjectW.argtypes = (ctypes.c_void_p, wintypes.LPCWSTR)
    kernel.CreateJobObjectW.restype = wintypes.HANDLE
    kernel.SetInformationJobObject.argtypes = (
        wintypes.HANDLE, ctypes.c_int, ctypes.c_void_p, wintypes.DWORD
    )
    kernel.AssignProcessToJobObject.argtypes = (wintypes.HANDLE, wintypes.HANDLE)
    job = kernel.CreateJobObjectW(None, None)
    limits = ExtendedLimits()
    # The non-inherited handle stays open for this process and owns its entire child tree.
    limits.basic.flags = 0x2000  # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
    if not job or not kernel.SetInformationJobObject(job, 9, ctypes.byref(limits), ctypes.sizeof(limits)):
        raise ctypes.WinError(ctypes.get_last_error())
    if not kernel.AssignProcessToJobObject(job, handle):
        raise ctypes.WinError(ctypes.get_last_error())
    return cpus


def build(sha, output):
    check_source(sha)
    if sys.platform != "win32" or sys.version_info[:2] != (3, 12) or sys.maxsize < 2**32:
        raise ValueError("Build requires the Windows host with 64-bit Python 3.12 and the licensed SDK")
    cubit = find_cubit_install()
    if cubit is None or not (cubit / "cmake/CubitConfig.cmake").is_file():
        raise ValueError("Licensed Cubit installation with SDK is required")
    build_info = dict(line.split("=", 1) for line in (cubit / "BUILD_INFO").read_text().splitlines()
                      if "=" in line)
    vswhere = Path(os.environ["ProgramFiles(x86)"]) / "Microsoft Visual Studio/Installer/vswhere.exe"
    vs = subprocess.check_output(
        [vswhere, "-latest", "-version", "[17.0,18.0)", "-products", "*",
         "-requires", "Microsoft.VisualStudio.Component.VC.Tools.x86.x64",
         "-property", "installationPath"], text=True
    ).strip()
    if not vs:
        raise ValueError("Visual Studio 2022 with MSVC 14.44 is required")
    dev = Path(vs) / "Common7/Tools/VsDevCmd.bat"
    env = dict(os.environ)
    settings = subprocess.check_output(
        f'call "{dev}" -arch=amd64 -host_arch=amd64 -vcvars_ver=14.44 >nul && set',
        shell=True, text=True, errors="replace", timeout=60
    )
    env.update(line.split("=", 1) for line in settings.splitlines() if "=" in line and not line.startswith("="))
    if not env.get("VCToolsVersion", "").startswith("14.44."):
        raise ValueError("MSVC 14.44 initialization failed")
    output = output.resolve()
    if output.is_relative_to(ROOT) or output.exists():
        raise ValueError("Use a new build directory outside the source checkout")
    output.mkdir(parents=True)
    cpus = limit_host()
    env.update({key: str(output) for key in ("TMP", "TEMP", "TMPDIR")})
    env.update({key: "1" for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")})
    env.pop("PYTHONPATH", None)
    (output / "owner.json").write_text(json.dumps({
        "source_sha": sha, "started_utc": datetime.now(timezone.utc).isoformat(),
        "owner": os.environ.get("USERNAME"), "priority": "BelowNormal",
        "logical_cpus": cpus, "python": sys.executable, "compiler": env["VCToolsVersion"],
    }, indent=2) + "\n", encoding="utf-8")
    log = output / "converter-build.log"
    deadline = time.monotonic() + 1800

    def run(*command):
        print(f"Running {Path(command[0]).name} {command[1]}", flush=True)
        with log.open("ab") as stream:
            subprocess.run(command, env=env, cwd=output, stdout=stream, stderr=subprocess.STDOUT,
                           check=True, timeout=max(1, deadline - time.monotonic()))

    run(sys.executable, "-m", "venv", output / "venv")
    scripts = output / "venv/Scripts"
    python = scripts / "python.exe"
    run(python, "-I", ROOT / "tools/verify_public_fe_sdk.py", "install")
    run(python, "-I", "-m", "pip", "install", "--only-binary=:all:", "cmake", "ninja")
    site = output / "venv/Lib/site-packages"
    netgen, = (site / "netgen").rglob("NetgenConfig.cmake")
    env["PATH"] = os.pathsep.join(map(str, (scripts, cubit / "bin", site / "netgen", env["PATH"])))
    build_dir = output / "build"
    run(scripts / "cmake.exe", "-S", ROOT / "src/cubit_to_netgen", "-B", build_dir,
        "-G", "Ninja", "-DCMAKE_BUILD_TYPE=Release", "-DCUBIT_TO_NETGEN=ON",
        "-DNETGEN_CURVING_PYMODULE=ON", f"-DNetgen_DIR={netgen.parent}",
        f"-DCubit_DIR={cubit / 'cmake'}", f"-DPython3_EXECUTABLE={python}")
    run(scripts / "cmake.exe", "--build", build_dir, "--parallel", str(len(cpus)))
    run(scripts / "ctest.exe", "--test-dir", build_dir, "--output-on-failure", "--no-tests=error")
    cylinder = output / "cubit-cylinder.json"
    run(python, "-B", ROOT / "src/cubit_to_netgen/tests/cubit-cylinder.py",
        cubit, build_dir, output, cylinder)
    if not cylinder.is_file():
        raise ValueError("Headless Cubit did not produce its test report")
    check_source(sha)
    binary, = build_dir.glob("cubit_to_netgen*.pyd")
    artifact = binary.read_bytes()
    package = output / "handoff"
    package.mkdir()
    (package / binary.name).write_bytes(artifact)
    receipt = {
        "schema": SCHEMA, "source_sha": sha, "cubit_sdk_version": build_info["version"],
        "cubit_sdk_config_sha256": digest((cubit / "cmake/CubitConfig.cmake").read_bytes()),
        "artifact": binary.name, "artifact_sha256": digest(artifact),
        "headless_test_sha256": digest(cylinder.read_bytes()),
    }
    (package / MANIFEST).write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(receipt))


def fetch(url, limit):
    if urlsplit(url).scheme != "https":
        raise ValueError("Converter handoff requires an HTTPS URL")
    with urlopen(url, timeout=90) as response:
        if urlsplit(response.geturl()).scheme != "https":
            raise ValueError("Converter handoff redirected away from HTTPS")
        data = response.read(limit + 1)
    if len(data) > limit:
        raise ValueError("Converter handoff exceeded the expected size limit")
    return data


def stage(sha, url, manifest_sha, destination):
    if not url or not re.fullmatch(r"[0-9a-f]{64}", manifest_sha):
        raise ValueError("Missing release converter manifest URL or SHA-256")
    manifest = fetch(url, 65536)
    if digest(manifest) != manifest_sha:
        raise ValueError("Converter manifest SHA-256 mismatch")
    record = json.loads(manifest)
    if record["schema"] != SCHEMA or record["source_sha"] != sha or source_identity() != sha:
        raise ValueError("Converter manifest does not match the checked-out candidate SHA")
    if not record["cubit_sdk_version"] or any(not re.fullmatch(r"[0-9a-f]{64}", record[key])
            for key in ("cubit_sdk_config_sha256", "artifact_sha256", "headless_test_sha256")):
        raise ValueError("Converter manifest provenance is incomplete")
    name = record["artifact"]
    if not re.fullmatch(r"cubit_to_netgen(?:\.cp312-win_amd64)?\.pyd", name):
        raise ValueError("Converter binary must be a Windows CPython 3.12 extension")
    artifact = fetch(urljoin(url, name), 64 * 1024 * 1024)
    if not artifact or digest(artifact) != record["artifact_sha256"]:
        raise ValueError("Converter binary SHA-256 mismatch")
    if list(destination.glob("cubit_to_netgen*.pyd")):
        raise ValueError("A converter already exists in the wheel staging tree")
    with (destination / name).open("xb") as stream:
        stream.write(artifact)
    print(json.dumps(record))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    build_args = commands.add_parser("build")
    build_args.add_argument("sha")
    build_args.add_argument("output", type=Path)
    stage_args = commands.add_parser("stage")
    stage_args.add_argument("sha")
    stage_args.add_argument("destination", type=Path)
    args = parser.parse_args()
    if not re.fullmatch(r"[0-9a-f]{40}", args.sha):
        parser.error("expected a full lowercase Git SHA")
    if args.command == "build":
        build(args.sha, args.output)
    else:
        stage(args.sha, os.environ.get("RADIA_CUBIT_MANIFEST_URL", ""),
              os.environ.get("RADIA_CUBIT_MANIFEST_SHA256", ""), args.destination)


if __name__ == "__main__":
    main()
