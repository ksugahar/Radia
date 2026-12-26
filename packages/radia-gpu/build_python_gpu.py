"""Build optional Radia pybind CUDA modules from one shared numerical core.

No packages are installed, no CUDA context is created, and no numerical test
is run. Windows uses MSVC 14.44 and MATLAB-bundled CUDA 12.8; Linux uses an
explicit CUDA 12.8 nvcc and host compiler. The runtime remains pip-owned.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.metadata as metadata
import importlib.util
import json
import os
from pathlib import Path, PurePosixPath
import platform
import re
import subprocess
import sys
import sysconfig
import time
import tomllib
import zipfile

ROOT = Path(__file__).resolve().parents[2]
CORE = ROOT / "packages/radia-gpu/native"
HDIV = CORE / "hdiv"
SHARED_SOURCES = ("csr_pcg_host.hpp", "csr_pcg_cuda.cuh", "csr_pcg_python.cpp",
           "csr_pcg_python_cuda.cu", "ams_amg_kernels.cuh", "resident_amg_host.hpp",
           "resident_amg_cuda.cu", "resident_amg_python.cpp", "snapshot.hpp",
           "ams_core.cuh")
# Radia-only GPU inputs: not shared with the radia-simulink MEX builds.
SOURCES = SHARED_SOURCES + ("ams_python.cpp", "ams_python_cuda.cu", "peec_fin_host.hpp",
                            "peec_fin_python.cpp", "peec_fin_cuda.cu")
spec = importlib.util.spec_from_file_location("radia_gpu_build_payload", ROOT / "tools/python_gpu_payload.py")
payload = importlib.util.module_from_spec(spec)
spec.loader.exec_module(payload)
COMPONENTS = payload.COMPONENTS


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def capture(command):
    return subprocess.check_output(list(map(str, command)), text=True, encoding="utf-8", errors="replace").strip()


def identity():
    commit = capture(["git", "-C", ROOT, "rev-parse", "HEAD"])
    if not re.fullmatch(r"[0-9a-f]{40}", commit):
        raise RuntimeError("Invalid source commit")
    if capture(["git", "-C", ROOT, "status", "--porcelain", "--untracked-files=all"]):
        raise RuntimeError("GPU build requires a clean exact-source checkout")
    return commit


def check_toolchain(cuda_root, host, architectures, windows, *, workstation_validation=False, compile_only=False):
    nvcc = cuda_root / ("bin/nvcc.exe" if windows else "bin/nvcc")
    version = capture([nvcc, "--version"])
    if not re.search(r"release 12\.8,", version):
        raise RuntimeError("CUDA toolkit must be 12.8; no compiler override or fallback")
    targets = tuple(architectures)
    if workstation_validation:
        if compile_only:
            allowed = targets in (("75",), ("80",), ("100",))
        else:
            allowed = targets == ("75", "80") or (
                len(targets) == 1 and re.fullmatch(r"[1-9][0-9]{1,2}", targets[0])
                and int(targets[0]) >= 75 and targets[0] != "100")
        if not windows or not allowed:
            raise RuntimeError("Invalid Windows workstation validation targets")
    elif compile_only or targets != (payload.WINDOWS_ARCHITECTURES if windows else ("100",)):
        expected = " ".join(payload.WINDOWS_ARCHITECTURES) if windows else "100"
        raise RuntimeError(f"Explicit architectures must be {expected} for this release build")
    if windows:
        compiler = subprocess.run([str(host)], capture_output=True, text=True, encoding="utf-8", errors="replace")
        host_version = compiler.stdout + compiler.stderr
        if not re.search(r"19\.44\.", host_version):
            raise RuntimeError("MSVC 14.44 compiler environment is required")
    else:
        host_version = capture([host, "--version"])
        if not re.search(r"(?:g\+\+|gcc|GCC).*11\.5", host_version):
            raise RuntimeError("Explicit reviewed GCC 11.5 host compiler required")
    for key in ("NVCC_PREPEND_FLAGS", "NVCC_APPEND_FLAGS", "NVCC_CCBIN", "CL", "_CL_", "LINK", "_LINK_", "CFLAGS", "CXXFLAGS", "CPPFLAGS", "CUDAFLAGS"):
        if os.environ.get(key):
            raise RuntimeError(f"Unreviewed compiler environment: {key}")
    return nvcc, version, host_version


def windows_cuda_layout(cuda_root, matlab_root, nvcc_version):
    """Bind the bundled SDK and explicitly locate its relocated libdevice.

    Keep the profile's working CICC/include configuration; profile bypass is
    not required by this source change and needs actual compile evidence.
    Returned paths/hashes belong only in the private build receipt.
    """
    cuda_root, matlab_root = Path(cuda_root).resolve(), Path(matlab_root).resolve()
    if cuda_root != (matlab_root / "sys/cuda/win64/cuda").resolve():
        raise RuntimeError("Windows CUDA SDK must be the explicit MATLAB-bundled root")
    files = {"nvcc": cuda_root / "bin/nvcc.exe",
             "profile": cuda_root / "bin/nvcc.profile",
             "cicc": cuda_root / "nvvm/bin/cicc.exe",
             "libdevice": matlab_root / "bin/win64/libdevice.10.bc",
             "cuda_header": cuda_root / "include/cuda.h"}
    for name, path in files.items():
        if not path.is_file():
            raise RuntimeError(f"Missing MATLAB-bundled CUDA SDK input: {name}")
    release = re.search(r"release (\d+)\.(\d+),", nvcc_version)
    header = re.search(r"^\s*#\s*define\s+CUDA_VERSION\s+(\d+)\b",
                       files["cuda_header"].read_text(encoding="utf-8"), re.MULTILINE)
    if not release or not header:
        raise RuntimeError("Cannot determine bundled CUDA compiler/header ABI")
    expected = int(release[1])*1000 + int(release[2])*10
    if int(header[1]) != expected:
        raise RuntimeError("Bundled CUDA header does not match the selected nvcc release")
    flags = ["--libdevice-directory", str(files["libdevice"].parent)]
    identity = {"header_version": int(header[1]),
                "files": {name: {"path": str(path), "sha256": sha(path)}
                          for name, path in files.items()}}
    return flags, identity


def verify_windows_fork():
    fork_spec = importlib.util.spec_from_file_location("radia_gpu_fork_wheels", ROOT / "tools/ci_fork_wheels.py")
    fork = importlib.util.module_from_spec(fork_spec)
    fork_spec.loader.exec_module(fork)
    lock = json.loads(fork.LOCK.read_text(encoding="utf-8"))
    fork.verify_installed(lock)
    return lock


def verify_linux_fork(lock_path):
    """Verify wheel bytes and the installed Linux SDK before using its headers."""
    lock = json.loads(lock_path.read_text(encoding="utf-8"))
    packages = {"ngsolve-radia": "ngsolve", "netgen-mesher-radia": "netgen"}
    if lock.get("schema") != 1 or set(lock["wheels"]) != packages.keys():
        raise ValueError("Expected a Linux fork lock for NGSolve and Netgen")
    prefix = Path(sys.prefix).resolve()
    if prefix == Path(sys.base_prefix).resolve():
        raise RuntimeError("Linux fork build requires an isolated virtual environment")
    for package, module in packages.items():
        record = lock["wheels"][package]
        version = record["version"]
        source = record["source_commit"]
        if not re.fullmatch(r"[0-9a-f]{40}", source):
            raise ValueError(f"Invalid Linux fork source identity: {package}")
        wheel = lock_path.parent / record["file"]
        if (Path(record["file"]).name != record["file"] or wheel.suffix != ".whl"
                or sha(wheel) != record["sha256"]):
            raise RuntimeError(f"Linux fork wheel hash mismatch: {package}")
        dist = metadata.distribution(package)
        if dist.version != version:
            raise RuntimeError(f"Incorrect installed Linux fork version: {package}")
        spec = importlib.util.find_spec(module)
        origin = Path(spec.origin).resolve() if spec and spec.origin else None
        expected_origin = Path(dist.locate_file(f"{module}/__init__.py")).resolve()
        if origin != expected_origin or not expected_origin.is_relative_to(prefix):
            raise RuntimeError(f"Incorrect installed Linux fork import origin: {module}")
        native_count = 0
        with zipfile.ZipFile(wheel) as archive:
            for member in archive.infolist():
                path = PurePosixPath(member.filename)
                if member.is_dir() or path.parts[0].endswith(".dist-info"):
                    continue
                if path.is_absolute() or ".." in path.parts or chr(92) in member.filename:
                    raise ValueError(f"Invalid Linux fork wheel member: {member.filename}")
                if path.parts[0].endswith(".data"):
                    if len(path.parts) < 3 or path.parts[1] not in {"purelib", "platlib"}:
                        # Wheel scripts and headers outside site-packages are not SDK inputs here.
                        if len(path.parts) > 1 and path.parts[1] == "scripts":
                            continue
                        raise ValueError(f"Unsupported Linux fork wheel layout: {member.filename}")
                    path = PurePosixPath(*path.parts[2:])
                installed = Path(dist.locate_file(str(path))).resolve()
                if not installed.is_relative_to(prefix) or not installed.is_file():
                    raise RuntimeError(f"Missing installed Linux fork member: {path}")
                with archive.open(member) as stream:
                    expected = hashlib.file_digest(stream, "sha256").hexdigest()
                if sha(installed) != expected:
                    raise RuntimeError(f"Installed Linux fork member hash mismatch: {path}")
                native_count += bool(re.search(r"\.so(?:\.|$)", path.name))
        if not native_count:
            raise RuntimeError(f"No native libraries in Linux fork wheel: {package}")
    return lock


def verify_sdk():
    """Check the fork pair through the installed CPU wheel without importing Radia."""
    cpu = metadata.distribution("radia")
    path = Path(cpu.locate_file("radia/_fe_sdk_identity.py")).resolve()
    if not path.is_relative_to(Path(sys.prefix).resolve()) or not path.is_file():
        raise RuntimeError("Installed Radia wheel has no importable SDK identity")
    spec = importlib.util.spec_from_file_location("_radia_gpu_build_sdk_identity", path)
    identity = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(identity)
    return identity.verify_fork_distributions()


def headers():
    # The installed NGSolve/Netgen ABI owns pybind headers.
    import netgen
    import ngsolve
    verify_sdk()
    candidates = {Path(netgen.__file__).resolve().parent / "include"}
    dist = metadata.distribution("netgen-mesher-radia")
    for item in dist.files or ():
        if str(item).replace("\\", "/").endswith("/pybind11/pybind11.h"):
            candidates.add(Path(dist.locate_file(item)).resolve().parents[1])
    found = {p.resolve() for p in candidates if (p / "pybind11/pybind11.h").is_file()}
    if len(found) != 1:
        raise RuntimeError("Missing or ambiguous installed Netgen pybind development headers")
    return found.pop()


def admission(path, digest, commit):
    if sha(path) != digest:
        raise RuntimeError("Admission hash mismatch")
    record = json.loads(path.read_text(encoding="utf-8-sig"))
    if record.get("source_sha") != commit or not isinstance(record.get("owner"), str) or not record.get("owner"):
        raise RuntimeError("Admission must name this exact source and owner")
    if record.get("gpu_build_approved") is not True:
        raise RuntimeError("Individual GPU build admission missing")
    return record


def execute(command, out, label, commands):
    commands.append(list(map(str, command)))
    with (out / (label + ".log")).open("w", encoding="utf-8") as log:
        subprocess.run(list(map(str, command)), cwd=out, stdout=log, stderr=subprocess.STDOUT, check=True)


def installed_config(package, filename):
    """Resolve exact installed SDK metadata, never a site-global build prefix."""
    dist = metadata.distribution(package)
    matches = {Path(dist.locate_file(f)).resolve() for f in dist.files or ()
               if Path(str(f)).name == filename and Path(dist.locate_file(f)).is_file()}
    if len(matches) != 1:
        raise RuntimeError(f"Missing or ambiguous {package} CMake package: {filename}")
    return matches.pop()


def companion_dependencies():
    return tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["optional-dependencies"]["gpu"]


def cuda_libraries(cuda, windows):
    if windows:
        return {name: str(cuda / "lib/x64" / (name + ".lib"))
                for name in ("cudart", "cublas", "cusolver", "cufft")}
    import importlib.util
    spec = importlib.util.spec_from_file_location("radia_build_runtime", ROOT / "packages/radia-gpu/src/radia_gpu/_cuda_runtime.py")
    runtime = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runtime)
    libraries = runtime._library_paths(runtime._pins(companion_dependencies()))
    return {key: libraries[name]["path"] for key, name in
            [("cudart", "libcudart.so.12"), ("cublas", "libcublas.so.12"), ("cusolver", "libcusolver.so.11"), ("cufft", "libcufft.so.11")]}


def hdiv_source_hashes():
    """Bind nested CMake fragments as well as the numerical/host sources."""
    return {p.relative_to(ROOT).as_posix(): sha(p)
            for p in HDIV.rglob("*") if p.is_file()}


def build_hdiv_host(args, binary, cuda_object, cuda, out, commands):
    import nanobind

    """NGSolve owns host compile definitions/includes/link ABI; nvcc stays separate."""
    import shutil
    cmake = shutil.which("cmake")
    if not cmake:
        raise RuntimeError("CMake is required for NGSolve-owned HDiv host staging")
    ng = installed_config("ngsolve-radia", "NGSolveConfig.cmake")
    netgen = installed_config("netgen-mesher-radia", "NetgenConfig.cmake")
    libs = cuda_libraries(cuda, platform.system() == "Windows")
    build = out / "hdiv-host"
    # Imported SDK macros may evaluate these values as CMake source again.
    # Backslashes in Windows paths then become escapes (for example, \h).
    # Keep subprocess argv separate and render CMake paths with forward slashes.
    cmake_path = lambda value: Path(value).as_posix()
    configure = [cmake, "-S", cmake_path(HDIV), "-B", cmake_path(build), "-G", "Ninja",
                 "-DCMAKE_CXX_COMPILER=" + cmake_path(args.host_compiler), "-DCMAKE_BUILD_TYPE=Release",
                 "-DNGSolve_DIR=" + cmake_path(ng.parent), "-DNetgen_DIR=" + cmake_path(netgen.parent),
                 "-DPython3_EXECUTABLE=" + cmake_path(sys.executable), "-Dnanobind_DIR=" + cmake_path(nanobind.cmake_dir()),
                 "-DRADIA_CUDA_OBJECT=" + cmake_path(cuda_object), "-DRADIA_PYTHON_SUFFIX=" + sysconfig.get_config_var("EXT_SUFFIX"),
                 "-DCUDAToolkit_ROOT=" + cmake_path(cuda),
                 "-DRADIA_PUBLIC_FE=OFF",
                 "-DRADIA_OUTPUT=" + cmake_path(out)]
    configure += ["-DRADIA_" + key.upper() + "=" + cmake_path(path) for key, path in libs.items()]
    execute(configure, out, "_hdiv_cuda-host-configure", commands)
    execute([cmake, "--build", build, "--parallel", "2"], out, "_hdiv_cuda-host", commands)
    if not binary.is_file():
        raise RuntimeError("HDiv host build did not produce the exact Python ABI artifact")
    (out / "hdiv-sdk-private.json").write_text(json.dumps({str(p): sha(p) for p in (ng, netgen)}, indent=2) + "\n")
    archive = out / ("radia_hdiv_kernels.lib" if platform.system() == "Windows" else "libradia_hdiv_kernels.a")
    if not archive.is_file():
        raise RuntimeError("HDiv host build did not produce the shared numerical archive")
    with archive.open("rb") as stream:
        if stream.read(8) != b"!<arch>\n" or archive.stat().st_size <= 8:
            raise RuntimeError("Invalid HDiv numerical archive")
    # Build artifacts only: never add an archive or CUDA runtime to the wheel.
    return {"cuda_object": {"name": cuda_object.name, "sha256": sha(cuda_object)},
            "static_archive": {"name": archive.name, "sha256": sha(archive)}}



def cpu_sdk(commit, windows):
    cpu = metadata.distribution("radia")
    companion = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    expected = companion["project"]["version"]
    if cpu.version != expected:
        raise RuntimeError(f"GPU SDK requires radia {expected}; found {cpu.version}")
    extension = Path(cpu.locate_file("radia/_radia_pybind" + (".pyd" if windows else sysconfig.get_config_var("EXT_SUFFIX"))))
    if not extension.is_file():
        matches = [Path(cpu.locate_file(file)) for file in cpu.files or ()
                   if Path(file).name.startswith("_radia_pybind.") and Path(file).suffix in {".pyd", ".so"}]
        if len(matches) != 1:
            raise RuntimeError("Installed Radia wheel has no unique CPU extension")
        extension, = matches
    cpu_receipt = json.loads(Path(str(extension) + ".build.json").read_text(encoding="utf-8"))
    if (cpu_receipt.get("schema") != "radia.native-build-provenance.v1"
            or cpu_receipt.get("source_commit") != commit
            or cpu_receipt.get("source_dirty") is not False
            or cpu_receipt.get("binary_name") != extension.name
            or cpu_receipt.get("binary_sha256") != sha(extension)):
        raise RuntimeError("Installed Radia CPU extension provenance differs from the GPU build source")
    sdk_files = {Path(file).name: Path(cpu.locate_file(file)).resolve()
                 for file in cpu.files or () if Path(file).parts[-3:-1] == ("radia-sdk", "core")}
    if not sdk_files or any(not path.is_file() for path in sdk_files.values()):
        raise RuntimeError("Installed Radia wheel has no complete native SDK")
    sdk = next(iter(sdk_files.values())).parent
    return sdk, sdk_files


def main():
    windows = platform.system() == "Windows"
    components = COMPONENTS if windows else COMPONENTS + payload.LINUX_PEEC_COMPONENTS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cuda-root", type=Path, required=True)
    parser.add_argument("--host-compiler", type=Path, required=True)
    parser.add_argument("--architectures", nargs="+", required=True)
    parser.add_argument("--workstation-validation", action="store_true")
    parser.add_argument("--compile-only", action="store_true")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--admission", type=Path, required=True)
    parser.add_argument("--admission-sha256", required=True)
    parser.add_argument("--matlab-root", type=Path)
    parser.add_argument("--windows-dev-fork", action="store_true", help="Use the locked Windows development SDK")
    parser.add_argument("--linux-fork-lock", type=Path, help="Hash-pinned Linux fork wheel manifest")
    parser.add_argument("--published-cpu-sdk", action="store_true",
                        help="Use the installed CPU extension from the companion version's release tag")
    parser.add_argument("--components", nargs="+", choices=[row[0] for row in components],
                        default=[row[0] for row in components], help="Explicit subset to rebuild from this exact commit")
    args = parser.parse_args()
    commit = identity()
    record = admission(args.admission, args.admission_sha256, commit)
    if not windows and platform.system() != "Linux":
        raise RuntimeError("Unsupported build OS")
    cuda = args.cuda_root.resolve()
    if windows and (args.matlab_root is None or cuda != (args.matlab_root.resolve() / "sys/cuda/win64/cuda")):
        raise RuntimeError("Windows must use the explicitly named MATLAB-bundled CUDA")
    validation = {}
    if args.workstation_validation or args.compile_only:
        if sys.prefix == sys.base_prefix or not args.windows_dev_fork:
            parser.error("Workstation validation requires an isolated venv and the locked Windows SDK")
        validation = dict(workstation_validation=args.workstation_validation, compile_only=args.compile_only)
    nvcc, nvcc_version, host_version = check_toolchain(
        cuda, args.host_compiler, args.architectures, windows, **validation)
    cuda_sdk_flags, cuda_sdk_identity = (windows_cuda_layout(cuda, args.matlab_root, nvcc_version)
                                         if windows else ([], None))
    if windows and args.linux_fork_lock:
        parser.error("--linux-fork-lock is Linux-only")
    if not windows and args.windows_dev_fork:
        parser.error("--windows-dev-fork is Windows-only")
    lock = verify_windows_fork() if args.windows_dev_fork else (
        verify_linux_fork(args.linux_fork_lock) if args.linux_fork_lock else None
    )
    cpu_commit = commit
    if args.published_cpu_sdk:
        version = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["version"]
        cpu_commit = capture(["git", "-C", ROOT, "rev-parse", "--verify", f"refs/tags/v{version}^{{commit}}"])
    sdk, sdk_files = cpu_sdk(cpu_commit, windows)
    include = headers()
    out = args.output.resolve()
    if out == ROOT or ROOT in out.parents:
        raise RuntimeError("Build output must be outside the source checkout")
    out.mkdir(parents=True, exist_ok=False)
    source_hashes = {(CORE / name).resolve().relative_to(ROOT.resolve()).as_posix(): sha(CORE / name) for name in SOURCES}
    # HDiv sources have one owner and are also consumed by the MEX gateways.
    source_hashes.update(hdiv_source_hashes())
    source_hashes.update({p.relative_to(ROOT).as_posix(): sha(p) for p in (CORE / "fem").rglob("*") if p.is_file()})
    source_hashes["packages/radia-gpu/native/ams_amg_kernels.cuh"] = sha(CORE / "ams_amg_kernels.cuh")
    source_hashes["packages/radia-gpu/build_python_gpu.py"] = sha(__file__)
    source_hashes["tools/python_gpu_payload.py"] = sha(payload.__file__)
    sdk_hashes = {"radia-sdk/core/" + name: sha(path) for name, path in sdk_files.items()}
    linux_peec_names = {row[0] for row in payload.LINUX_PEEC_COMPONENTS}
    if linux_peec_names.intersection(args.components):
        source_hashes.update({
            path.relative_to(ROOT).as_posix(): sha(path)
            for path in (CORE / "peec_bem").iterdir()
            if path.is_file() and path.suffix in (".cu", ".cuh")
        })
    header_hashes = {p.relative_to(include).as_posix(): sha(p) for p in (include / "pybind11").rglob("*") if p.is_file()}
    commands = []
    nanobind_modules = {"_gpu_csr", "_gpu_resident_amg", "_gpu_ams", "_peec_fin_cuda"} | linux_peec_names
    nanobind_object = None
    if nanobind_modules.intersection(args.components) and not args.compile_only:
        import nanobind

        if metadata.version("nanobind") != "3.1.0":
            raise RuntimeError("GPU host bindings require nanobind==3.1.0")
        nb_root = Path(nanobind.__file__).resolve().parent
        nb_includes = [nb_root / "include", nb_root / "ext/robin_map/include"]
        nb_source = nb_root / "src/nb_combined.cpp"
        nanobind_object = out / ("nanobind.obj" if windows else "nanobind.o")
        if windows:
            nb_flags = ["/nologo", "/c", "/EHsc", "/MD", "/O2", "/std:c++20",
                        "/DNDEBUG", "/bigobj", "/utf-8", "/Fo" + str(nanobind_object)]
            nb_include_flags = ["/I" + str(path) for path in nb_includes]
            python_include = "/I" + sysconfig.get_path("include")
        else:
            nb_flags = ["-c", "-O2", "-std=c++20", "-DNDEBUG", "-fPIC",
                        "-fvisibility=hidden", "-fno-strict-aliasing", "-o", nanobind_object]
            nb_include_flags = ["-I" + str(path) for path in nb_includes]
            python_include = "-I" + sysconfig.get_path("include")
        execute([args.host_compiler, *nb_flags, *nb_include_flags, python_include, nb_source],
                out, "nanobind-host", commands)
        helper = ROOT / "src/lib/rad_nanobind_array.h"
        source_hashes[helper.relative_to(ROOT).as_posix()] = sha(helper)
    objects = {}
    ptx_architectures = list(payload.WINDOWS_PTX_ARCHITECTURES) if windows and not args.workstation_validation else []
    for module, cpp, cu in components:
        if module not in args.components:
            continue
        binary = out / (module + sysconfig.get_config_var("EXT_SUFFIX"))
        obj = out / (module + (".obj" if windows else ".o"))
        cuda_command = [nvcc, "-c", "-std=c++17", "-O2", "-ccbin", args.host_compiler,
                        "-I" + str(CORE), "-I" + str(sdk), "-o", obj, CORE / cu]
        if cpp is None:
            cuda_command += ["-DRAD_MATLAB_HOST", "-I" + sysconfig.get_path("include"),
                             "-I" + str(ROOT / "src/lib")]
            cuda_command.extend("-I" + str(path) for path in nb_includes)
        cuda_command += cuda_sdk_flags
        cuda_command += ["-gencode=arch=compute_" + arch + ",code=sm_" + arch for arch in args.architectures]
        cuda_command += [f"-gencode=arch=compute_{arch},code=compute_{arch}" for arch in ptx_architectures]
        if windows:
            cuda_command += ["-Xcompiler", "/MD"]
        if module == "_hdiv_cuda":
            cuda_command += ["--fmad=false", "-DRADIA_PYTHON_LATTICE_FFT"]
        if module in ("_fem_cuda", "_peec_fin_cuda"):
            # Preserve the arithmetic grouping of the CPU reference kernels.
            cuda_command += ["--fmad=false"]
        if not windows:
            cuda_command += ["-Xcompiler", "-fPIC"]
        execute(cuda_command, out, module + "-cuda", commands)
        if args.compile_only:
            objects[obj.name] = sha(obj)
            continue
        if module == "_hdiv_cuda":
            hdiv_artifacts = build_hdiv_host(args, binary, obj, cuda, out, commands)
        elif windows:
            command = [args.host_compiler, "/nologo", "/LD", "/EHsc", "/MD", "/O2", "/fp:precise", "/std:c++20", "/utf-8",
                       "/I" + str(sdk), "/I" + str(include), "/I" + sysconfig.get_path("include"),
                       "/Fo" + str(out / (module + "-host.obj")), CORE / cpp, obj,
                       "/link", "/OUT:" + str(binary), "/IMPLIB:" + str(out / (module + ".lib")),
                       Path(sys.base_prefix) / "libs" / f"python{sys.version_info.major}{sys.version_info.minor}.lib",
                       cuda / "lib/x64/cudart.lib"]
            if module in ("_gpu_resident_amg", "_gpu_ams", "_fem_cuda"):
                command += [cuda / "lib/x64/cublas.lib"]
            if module == "_gpu_ams":
                command += [cuda / "lib/x64/cusolver.lib"]
            if module == "_peec_fin_cuda":
                command += [cuda / "lib/x64/cublas.lib", cuda / "lib/x64/cusolver.lib"]
        else:
            # Link against exact pip runtime files; never embed a site-toolkit rpath.
            spec = __import__("importlib.util", fromlist=["util"])
            runtime_spec = spec.spec_from_file_location("radia_build_runtime", ROOT / "packages/radia-gpu/src/radia_gpu/_cuda_runtime.py")
            runtime = spec.module_from_spec(runtime_spec)
            runtime_spec.loader.exec_module(runtime)
            libraries = runtime._library_paths(runtime._pins(companion_dependencies()))
            command = [args.host_compiler, "-shared", "-fPIC", "-O2", "-std=c++20", "-I" + str(sdk), "-I" + str(include),
                       "-I" + sysconfig.get_path("include")]
            if cpp is not None:
                command.append(CORE / cpp)
            command.extend([obj, "-o", binary, libraries["libcudart.so.12"]["path"]])
            if module in ("_gpu_resident_amg", "_gpu_ams", "_fem_cuda") or module in linux_peec_names:
                command += [libraries["libcublas.so.12"]["path"]]
            if module == "_gpu_ams":
                command += [libraries["libcusolver.so.11"]["path"]]
            if module == "_peec_fin_cuda":
                command += [libraries["libcublas.so.12"]["path"], libraries["libcusolver.so.11"]["path"]]
        if module in nanobind_modules:
            include_prefix = "/I" if windows else "-I"
            command[1:1] = [*nb_include_flags, include_prefix + str(ROOT / "src/lib")]
            command.insert(command.index(obj) + 1, nanobind_object)
        if module != "_hdiv_cuda":
            execute(command, out, module + "-host", commands)
        if identity() != commit or any(sha(ROOT / name) != digest for name, digest in source_hashes.items()):
            raise RuntimeError("Source changed during build")
        if windows and any(not Path(item["path"]).is_file() or sha(item["path"]) != item["sha256"]
                           for item in cuda_sdk_identity["files"].values()):
            raise RuntimeError("Bundled CUDA SDK inputs changed during build")
        private_receipt = Path(str(binary) + ".private-build.json")
        private_receipt.write_text(json.dumps(dict(source_commit=commit, binary_sha256=sha(binary),
            admission=record, commands=commands[:], source_root=str(ROOT), cuda_root=str(cuda),
            host_compiler_path=str(args.host_compiler), pybind_include=str(include),
            ngsolve_sdk_sha256=sha(out / "hdiv-sdk-private.json") if module == "_hdiv_cuda" else None,
            hdiv_kernel_artifacts=hdiv_artifacts if module == "_hdiv_cuda" else None,
            cuda_sdk_identity=cuda_sdk_identity), indent=2) + "\n", encoding="utf-8")
        receipt = dict(schema="radia.native-build-provenance.v1", source_commit=commit, source_dirty=False,
                       cpu_sdk_source_commit=cpu_commit,
                       binary_name=binary.name, binary_sha256=sha(binary), source_hashes=source_hashes | sdk_hashes,
                       pybind_header_hashes=header_hashes, python=sys.version, platform=platform.platform(),
                       nvcc=nvcc_version, host_compiler=host_version, architectures=args.architectures, ptx_architectures=ptx_architectures,
                       fault_injection=False, device_fault_injection=False, lifecycle_diagnostic=False,
                       private_receipt_sha256=sha(private_receipt), runtime_import_checked=False,
                       generated_at_utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
        Path(str(binary) + ".build.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    if args.compile_only:
        if identity() != commit or any(sha(ROOT / name) != digest for name, digest in source_hashes.items()):
            raise RuntimeError("Source changed during compile check")
        if any(sha(Path(item["path"])) != item["sha256"] for item in cuda_sdk_identity["files"].values()):
            raise RuntimeError("Bundled CUDA SDK inputs changed during compile check")
        (out / "compile-check.json").write_text(json.dumps(
            dict(source_commit=commit, architectures=args.architectures, objects=objects,
                 nvcc=nvcc_version, host_compiler=host_version), indent=2) + "\n", encoding="utf-8")
    # Operational originals stay private; wheels select only the minimal receipt.
    (out / "admission-private.json").write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
    (out / "commands.json").write_text(json.dumps(commands, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
