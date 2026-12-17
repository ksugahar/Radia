"""Package and qualify the verified CPU stage in two sequential MATLAB sessions."""
import argparse
import hashlib
import importlib.metadata
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import zipfile

import win32api
import win32con
import win32event
import win32job
import win32process

from minimal_cpu_oracle import generate
from qualify_toolbox import qualify
from scan_private_paths import require_clean, scan
from stage_toolbox import MANIFEST, VERSION, digest, inventory, read_json, seal, write_json

TOOLS = Path(__file__).resolve().parent
PACKAGE = TOOLS.parent
REPO = PACKAGE.parents[1]


def matlab_run(matlab, work, name, code, variables):
    prefs = work / f"prefs-{name}"
    prefs.mkdir()
    appdata = work / f"appdata-{name}"
    appdata.mkdir()
    temp = work / f"tmp-{name}"
    temp.mkdir()
    env = dict(os.environ)
    env.update(variables, MATLAB_PREFDIR=str(prefs), APPDATA=str(appdata),
               LOCALAPPDATA=str(appdata), TEMP=str(temp), TMP=str(temp),
               OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               MKL_THREADING_LAYER="SEQUENTIAL",
               PATH=str(Path(sys.prefix) / "Library/bin") + os.pathsep + env["PATH"])
    command = [str(matlab), "-wait", "-sd", str(work), "-noFigureWindows",
               "-logfile", str(work / f"{name}.log"), "-batch", code]
    job = win32job.CreateJobObject(None, "")
    limits = win32job.QueryInformationJobObject(job, win32job.JobObjectExtendedLimitInformation)
    limits["BasicLimitInformation"]["LimitFlags"] = win32job.JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
    win32job.SetInformationJobObject(job, win32job.JobObjectExtendedLimitInformation, limits)
    affinity, _ = win32process.GetProcessAffinityMask(win32api.GetCurrentProcess())
    if not affinity or affinity.bit_count() > 16:
        raise ValueError("Launch qualification under the owned eight-core job mask")
    process, thread, pid, _ = win32process.CreateProcess(
        str(matlab), subprocess.list2cmdline(command), None, None, False,
        win32con.CREATE_SUSPENDED | win32process.BELOW_NORMAL_PRIORITY_CLASS
        | win32con.CREATE_NO_WINDOW, env, str(work), win32process.STARTUPINFO())
    started = time.time()
    try:
        win32job.AssignProcessToJobObject(job, process)
        win32process.SetProcessAffinityMask(process, affinity)
        win32process.ResumeThread(thread)
        timed_out = win32event.WaitForSingleObject(process, 300_000) == win32event.WAIT_TIMEOUT
        if timed_out:
            win32job.TerminateJobObject(job, 124)
            win32event.WaitForSingleObject(process, 10_000)
        status = win32process.GetExitCodeProcess(process)
    finally:
        if win32process.GetExitCodeProcess(process) == 259:
            win32api.TerminateProcess(process, 124)
        job.Close()
        thread.Close()
        process.Close()
    write_json(work / f"{name}-process.json", {
        "pid": pid, "start_epoch": started, "exit": status, "timeout": timed_out,
        "timeout_seconds": 300, "affinity": hex(affinity), "wall_seconds": time.time() - started,
    })
    if timed_out or status:
        raise RuntimeError(f"MATLAB {name} failed; see {name}.log")


def verify_core(receipt, mex, wheel, oracle, published_wheel_sha256):
    entries = dict(line.split("  ", 1)[::-1] for line in receipt.read_text(encoding="utf-8").splitlines())
    mex_hashes = [value for name, value in entries.items() if Path(name).name == mex.name]
    pybind_hashes = [value for name, value in entries.items() if Path(name).name.startswith("_radia_pybind")]
    with zipfile.ZipFile(wheel) as archive:
        members = [name for name in archive.namelist()
                   if name.startswith("radia/_radia_pybind") and name.endswith(".pyd")]
        if len(members) != 1:
            raise ValueError("Expected one native CPU oracle extension")
        member_hash = hashlib.sha256(archive.read(members[0])).hexdigest()
    if published_wheel_sha256 is None:
        expected_oracle = pybind_hashes == [member_hash]
    else:
        expected_oracle = digest(wheel) == published_wheel_sha256
    if (mex_hashes != [digest(mex)] or not expected_oracle
            or member_hash != digest(Path(oracle.__file__))):
        raise ValueError("Installed oracle, wheel, MEX and shared-core receipt differ")


def prepare_stage(source, stage):
    source_m = PACKAGE / "matlab"
    members = inventory(source)
    if members != {
        "+radia/setup.m", "+radia/cuboidField.m", "+radia/hFromSegmentsComplex.m",
        "+radia/+simulink/configureFileGeneration.m", "radia_fld_sfun.m",
        "radia_mex.mexw64", "radia_simulink_library.slx",
    }:
        raise ValueError("Expected the verified M1/M2 stage")
    for name in members:
        if name.endswith(".m") and digest(source / name) != digest(source_m / name):
            raise ValueError(f"Stage source differs from checkout: {name}")
    shutil.copytree(source, stage)
    for origin, name in (
        (REPO / "LICENSE", "LICENSE"),
        (REPO / "LICENSE-APACHE-2.0", "LICENSE-APACHE-2.0"),
        (REPO / "src/ext/sparsesolv/LICENSE", "LICENSE-SPARSESOLV"),
        (PACKAGE / "NOTICE", "NOTICE"),
        (PACKAGE / "THIRD_PARTY_NOTICES.md", "THIRD_PARTY_NOTICES.md"),
        (TOOLS / "startWheelMatlabRuntime.m", "startWheelMatlabRuntime.m"),
    ):
        shutil.copyfile(origin, stage / name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("work", "matlab", "stage", "wheel", "core-receipt", "fld-inputs"):
        parser.add_argument(f"--{arg}", type=Path, required=True)
    parser.add_argument("--source-sha", required=True)
    parser.add_argument("--published-wheel-sha256")
    args = parser.parse_args()
    head = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()
    if args.source_sha != head or sys.prefix == sys.base_prefix:
        raise ValueError("Use the exact candidate checkout and an isolated CPU wheel venv")

    wheel_name = f"radia-{VERSION}-cp312-cp312-win_amd64.whl"
    if args.wheel.name != wheel_name or importlib.metadata.version("radia") != VERSION:
        raise ValueError(f"Expected the Windows Radia {VERSION} CPU oracle wheel")
    from radia import _radia_pybind

    work = args.work.resolve()
    work.mkdir()
    stage = work / "stage"
    prepare_stage(args.stage.resolve(), stage)
    wheel = work / wheel_name
    shutil.copyfile(args.wheel, wheel)
    core = work / "shared-core.sha256"
    shutil.copyfile(args.core_receipt, core)
    verify_core(core, stage / "radia_mex.mexw64", wheel, _radia_pybind, args.published_wheel_sha256)
    fld_inputs = work / "fld-inputs.json"
    shutil.copyfile(args.fld_inputs, fld_inputs)
    generate(fld_inputs, work)

    manifest = seal(stage, head)
    archive = work / f"radia-simulink-{VERSION}.mltbx"
    variables = {"RADIA_TOOLS": str(TOOLS), "RADIA_STAGE": str(stage),
                 "RADIA_ARCHIVE": str(archive), "RADIA_WORK": str(work),
                 "RADIA_TESTS": str(REPO / "tests/matlab"), "RADIA_PYTHON": sys.executable}
    matlab = args.matlab.resolve(strict=True)
    matlab_run(matlab, work, "package", "addpath(getenv('RADIA_TOOLS')); "
               "packageToolboxCandidate(getenv('RADIA_STAGE'),getenv('RADIA_ARCHIVE'))", variables)
    privacy = scan([archive])
    write_json(work / "private-path-scan.json", privacy)
    require_clean(privacy)
    expected = digest(archive)
    variables["RADIA_ARCHIVE_SHA"] = expected
    matlab_run(matlab, work, "installed", "addpath(getenv('RADIA_TOOLS'),getenv('RADIA_TESTS')); "
               "checkToolboxLifecycle(getenv('RADIA_ARCHIVE'),getenv('RADIA_STAGE'),"
               "getenv('RADIA_WORK'),getenv('RADIA_ARCHIVE_SHA'),getenv('RADIA_PYTHON'))", variables)
    result = read_json(work / "installed.json")
    if result["mex_sha256"] != manifest["files"]["radia_mex.mexw64"]:
        raise ValueError("Installed test used an unexpected MEX")
    result.update(schema="radia.simulink-toolbox-acceptance.v2",
                  python_oracle_sha256=digest(wheel), manifest_sha256=digest(stage / MANIFEST),
                  fld_oracle_sha256=digest(work / "fld-oracle.json"),
                  filament_oracle_sha256=digest(work / "filament-oracle.json"),
                  shared_core_sha256=digest(core), fld_inputs_sha256=digest(fld_inputs),
                  runtime_modules_sha256=digest(work / "runtime-modules.json"))
    if args.published_wheel_sha256 is not None:
        result["pypi_sha256"] = args.published_wheel_sha256
    write_json(work / "toolbox-acceptance.json", result)
    qualify(work, work / "release-assets", head, expected)


if __name__ == "__main__":
    main()
