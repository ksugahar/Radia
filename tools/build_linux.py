#!/usr/bin/env python3
"""Build CPU Python extensions on Linux with an explicit architecture-matched BLAS/toolchain.

Run with the isolated job environment's Python. SDK identity is shared with the runtime; this entry point neither installs packages nor loads modules.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
TARGETS = ("_radia_pybind", "peec_matrices", "ams", "axifem", "hddm")


# Provider, default compilers, and compiler family/version.
PROFILES = {
    # Explicit compatibility build for user-ordered large upstream changes.
    "t1-gcc-test": ("mkl", "gcc", "g++", r"(?im)^(?:gcc|g\+\+).*\b14\.\d+"),
    "t1-deploy-intel": ("mkl", "icx", "icpx", r"(?im)^Intel\b"),
    "t2-gb200": ("nvpl", "gcc", "g++", r"(?im)^(?:gcc|g\+\+).*\b14\.\d+"),
}


def check_versions(root=ROOT):
    # Load the metadata-only helper without importing radia, whose native
    # extensions do not exist before this build.
    path = root / "src" / "radia" / "_fe_sdk_identity.py"
    spec = importlib.util.spec_from_file_location("_radia_build_sdk_identity", path)
    identity = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(identity)
    return {name: version for name, version in identity.verify_fork_distributions().items()
            if version is not None}


def tool(name):
    executable = shutil.which(name)
    if executable is None:
        raise RuntimeError(f"Missing tool: {name}. Load the intended toolchain first; no compiler fallback is used")
    return executable


def run(command, **kwargs):
    print("+ " + " ".join(map(str, command)), flush=True)
    return subprocess.run(list(map(str, command)), check=True, **kwargs)


def source_identity(root):
    pathspec = ["--", "."]
    def git(*args):
        return run(["git", "-C", root, *args], capture_output=True,
                   text=True, encoding="utf-8").stdout.rstrip("\n")
    sha = git("rev-parse", "HEAD").strip().lower()
    if not re.fullmatch(r"[0-9a-f]{40}", sha):
        raise RuntimeError(f"Invalid source SHA: {sha!r}")
    status = git("status", "--porcelain=v1", "--untracked-files=all", *pathspec)
    diff = git("diff", "--binary", "HEAD", *pathspec)
    return {"source_commit": sha, "source_dirty": bool(status),
            "source_change_fingerprint_sha256": hashlib.sha256(
                (status + "\0" + diff).encode("utf-8")).hexdigest()}


def write_provenance(binary, identity):
    if identity["source_dirty"]:
        return False
    manifest = {"schema": "radia.native-build-provenance.v1", **identity,
                "binary_name": binary.name, "binary_bytes": binary.stat().st_size,
                "binary_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
                "generated_at_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    Path(str(binary) + ".build.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return True


def provider_configuration(machine, requested=None):
    architecture = machine.lower()
    expected = {"x86_64": "mkl", "amd64": "mkl", "aarch64": "nvpl", "arm64": "nvpl"}.get(architecture)
    if expected is None:
        raise RuntimeError(f"Unsupported Linux architecture: {machine}")
    if requested is not None and requested != expected:
        raise RuntimeError(f"Provider mismatch: {machine} requires {expected}, got {requested}")
    variable = "MKLROOT" if expected == "mkl" else "NVPL_ROOT"
    if not os.environ.get(variable):
        raise RuntimeError(f"Set {variable} for the explicit {expected} provider")
    root = Path(os.environ[variable])
    headers = ["mkl.h"] if expected == "mkl" else ["nvpl_blas_cblas.h", "nvpl_lapacke.h", "nvpl_fftw/fftw3.h"]
    names = ["mkl_rt"] if expected == "mkl" else ["nvpl_lapack_lp64_seq", "nvpl_blas_lp64_seq", "nvpl_fftw"]
    for header in headers:
        if not (root / "include" / header).is_file():
            raise RuntimeError(f"Missing {expected} header: {header}")
    libraries = [root / "lib" / f"lib{name}.so" for name in names]
    if not all(path.is_file() for path in libraries):
        raise RuntimeError(f"Missing explicit {expected} LP64 provider libraries")
    return {"name": expected, "integer_abi": "lp64",
            "thread_policy": "lp64-sequential" if expected == "nvpl" else "mkl-caller-controlled",
            "libraries": {str(path.resolve()): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in libraries}}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, required=True,
                        help="job-owned build directory, separate from other toolchains")
    parser.add_argument("--jobs", type=int, default=1,
                        help="admitted parallel build jobs (default: 1)")
    parser.add_argument("--cc", default=os.environ.get("CC"))
    parser.add_argument("--cxx", default=os.environ.get("CXX"))
    parser.add_argument("--profile", choices=PROFILES,
                        help="defaults to Intel on x86_64 and the historical Type II profile on aarch64. "
                             "t1-gcc-test is for compatibility testing only")
    parser.add_argument("--provider", choices=("mkl", "nvpl"), help="must match the target architecture")
    parser.add_argument("--targets", nargs="+", choices=TARGETS)
    parser.add_argument("--require-clean-source", action="store_true",
                        help="reject dirty source before configuring an acceptance build")
    args = parser.parse_args(argv)
    if sys.platform != "linux":
        parser.error("Linux only; use Build.ps1 on Windows")
    if sys.version_info[:2] != (3, 12):
        parser.error("Use Python 3.12 in an isolated job venv")
    if args.jobs < 1:
        parser.error("--jobs must be positive")

    machine = platform.machine()
    supported_targets = TARGETS[:-1] if machine.lower() in {"aarch64", "arm64"} else TARGETS
    if args.targets is None:
        args.targets = list(supported_targets)
    elif set(args.targets) - set(supported_targets):
        parser.error("HDDM requires the oneMKL provider")

    build = args.build_dir.resolve()
    if build == ROOT or build.is_relative_to(ROOT / "src"):
        parser.error("--build-dir must not replace the source directory")
    build.mkdir(parents=True, exist_ok=True)
    report_path = build / "linux-build.json"
    report = {"schema": "radia.linux-build.v1", "passed": False,
              "started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
              "source": str(ROOT), "python": sys.executable,
              "platform": platform.platform(), "jobs": args.jobs,
              "targets": args.targets, "artifacts": {},
              "environment": {k: os.environ.get(k) for k in
                              ("MKLROOT", "MKL_THREADING_LAYER", "OMP_NUM_THREADS", "NGS_NUM_THREADS")},
              "affinity": sorted(os.sched_getaffinity(0))}
    try:
        start = source_identity(ROOT)
        report["source_identity"] = start
        if args.require_clean_source and start["source_dirty"]:
            raise RuntimeError("Clean source is required for this build")
        report["versions"] = check_versions()
        profile = args.profile or ("t2-gb200" if machine.lower() in {"aarch64", "arm64"}
                                   else "t1-deploy-intel")
        provider_name, default_cc, default_cxx, compiler_pattern = PROFILES[profile]
        if args.provider is not None and args.provider != provider_name:
            raise RuntimeError(f"Profile {profile} requires {provider_name}, got {args.provider}")
        provider = provider_configuration(machine, provider_name)
        report["profile"] = profile
        report["provider"] = provider
        cc, cxx, cmake = tool(args.cc or default_cc), tool(args.cxx or default_cxx), tool("cmake")
        tool("ninja")
        compiler_version = run([cxx, "--version"], capture_output=True, text=True).stdout
        c_version = run([cc, "--version"], capture_output=True, text=True).stdout
        if not all(re.search(compiler_pattern, version) for version in (c_version, compiler_version)):
            raise RuntimeError(f"Compiler version does not match profile {profile}: "
                               f"{c_version.splitlines()[:1]}, {compiler_version.splitlines()[:1]}")
        report["compiler"] = {"cc": cc, "cxx": cxx, "version": compiler_version, "c_version": c_version}
        for target in args.targets:
            Path(str(ROOT / "src/radia" / f"{target}.so") + ".build.json").unlink(missing_ok=True)
        offline_metis = os.environ.get("HDDM_METIS_ARCHIVE")
        metis_args = [f"-DHDDM_METIS_ARCHIVE={offline_metis}"] if offline_metis else []
        run([cmake, "-S", ROOT, "-B", build, "-G", "Ninja",
             "-DCMAKE_BUILD_TYPE=Release", f"-DCMAKE_C_COMPILER={cc}",
             f"-DCMAKE_CXX_COMPILER={cxx}", f"-DPython3_EXECUTABLE={sys.executable}",
             f"-DRADIA_BLAS_PROVIDER={provider['name']}", *metis_args])
        run([cmake, "--build", build, "--target", *args.targets, "--parallel", args.jobs])
        # Import from this checkout, never an unrelated installed Radia.
        env = dict(os.environ, PYTHONPATH=str(ROOT / "src"), PYTHONNOUSERSITE="1")
        modules = ["radia" if t == "_radia_pybind" else f"radia.{t}" for t in args.targets]
        run([sys.executable, "-c", "import importlib; " +
             "; ".join(f"print(importlib.import_module({m!r}).__file__)" for m in modules)],
            env=env, cwd=build)
        for target in args.targets:
            artifact = ROOT / "src/radia" / f"{target}.so"
            report["artifacts"][target] = {"path": str(artifact),
                                          "sha256": hashlib.sha256(artifact.read_bytes()).hexdigest(),
                                          "dependencies": run(["ldd", artifact], capture_output=True, text=True).stdout}
        if source_identity(ROOT) != start:
            raise RuntimeError("Source identity changed during native build; provenance was not issued")
        for target in args.targets:
            artifact = ROOT / "src/radia" / f"{target}.so"
            report["artifacts"][target]["provenance_issued"] = write_provenance(artifact, dict(start, blas_provider=provider))
        if start["source_dirty"]:
            print("Dirty source checkout: native acceptance manifests were not issued")
        report["passed"] = True
    except (OSError, RuntimeError, subprocess.CalledProcessError, ImportError) as error:
        report["error"] = str(error)
        print(f"Build failed: {error}", file=sys.stderr)
    finally:
        report_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
        print(f"Build report: {report_path}")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
