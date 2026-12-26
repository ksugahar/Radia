"""Guards: formal wheel GPU inventory/identity and explicit architecture compilation.

Assumes: synthetic native bytes are packaging fixtures, never GPU numerical evidence.
"""
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import zipfile

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    directory = "packages/radia-gpu" if name == "build_python_gpu" else "tools"
    spec = importlib.util.spec_from_file_location(name, ROOT / directory / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def record(name, data, source="a" * 40):
    return dict(schema="radia.native-build-provenance.v1", source_commit=source,
                source_dirty=False, binary_name=name, binary_sha256=hashlib.sha256(data).hexdigest(),
                architectures=["75"], ptx_architectures=["75"],
                fault_injection=False, device_fault_injection=False, lifecycle_diagnostic=False,
                source_hashes={"packages/radia-gpu/native/kernel.cu": "b" * 64},
                nanobind_header_hashes={"nanobind/header.h": "c" * 64})


@pytest.mark.parametrize("module", (*load("python_gpu_payload").MODULES,
                                    "_peec_hacapk_cuda", "_peec_bem_cuda"))
def test_windows_cpu_wheel_rejects_gpu_extensions(tmp_path, module):
    wheel = tmp_path / "radia-5.4.1-cp312-cp312-win_amd64.whl"
    with zipfile.ZipFile(wheel, "w") as z:
        z.writestr("radia-5.4.1.dist-info/METADATA", "Name: radia\nVersion: 5.4.1\n")
        z.writestr(f"radia/{module}.cp312-win_amd64.pyd", b"synthetic GPU")
    with pytest.raises(ValueError, match="CPU wheel contains GPU payload"):
        load("verify_cpu_wheel").verify(wheel)


@pytest.mark.parametrize("bad_source", [False, True])
def test_stage_validates_all_members_before_copying(tmp_path, bad_source):
    payload = load("python_gpu_payload")
    out, package = tmp_path / "out", tmp_path / "package"
    out.mkdir(); package.mkdir()
    for module in payload.MODULES:
        binary = out / (module + ".cp312-win_amd64.pyd")
        binary.write_bytes(b"synthetic")
        receipt = record(binary.name, binary.read_bytes())
        if bad_source and module == "_peec_fin_cuda":
            receipt["source_commit"] = "b" * 40
        Path(str(binary) + ".build.json").write_text(json.dumps(receipt))
    if bad_source:
        with pytest.raises(ValueError, match="_peec_fin_cuda"):
            payload.stage(out, package, "a" * 40, ".cp312-win_amd64.pyd")
        assert not list(package.iterdir())
    else:
        staged = payload.stage(out, package, "a" * 40, ".cp312-win_amd64.pyd")
        binary = "_peec_fin_cuda.cp312-win_amd64.pyd"
        assert {binary, binary + ".build.json"} <= set(staged)
        for name in staged:
            assert (package / name).read_bytes() == (out / name).read_bytes()


@pytest.mark.parametrize("mutate_sdk", [False, True])
def test_builder_compiles_windows_release_targets_with_compute75_ptx(tmp_path, monkeypatch, mutate_sdk):
    builder = load("build_python_gpu")
    monkeypatch.setattr(builder, "identity", lambda: "a" * 40)
    monkeypatch.setattr(builder, "admission", lambda *a: {"owner": "fixture"})
    monkeypatch.setattr(builder.platform, "system", lambda: "Windows")
    monkeypatch.setattr(builder, "check_toolchain", lambda root, *a: (root / "bin/nvcc.exe", "release 12.8, V12.8.61", "MSVC14.44"))
    monkeypatch.setattr(builder, "verify_windows_fork", lambda: {})
    monkeypatch.setattr(builder, "verify_sdk", lambda: None)
    monkeypatch.setattr(builder, "cpu_sdk", lambda *_: (ROOT / "src/core", {}))
    package = tmp_path / "nanobind"
    for relative in ("include/nanobind/nanobind.h", "src/nb_combined.cpp", "ext/robin_map/include/tsl/robin_map.h"):
        (package / relative).parent.mkdir(parents=True, exist_ok=True)
        (package / relative).write_bytes(b"synthetic binding source")
    monkeypatch.setitem(sys.modules, "nanobind", SimpleNamespace(__file__=str(package / "__init__.py")))
    monkeypatch.setattr(builder.metadata, "version", {"nanobind": "3.1.0"}.__getitem__)
    commands = []
    def execute(cmd, out, label, saved):
        commands.append(list(map(str, cmd)))
        if mutate_sdk and label.endswith("-cuda"):
            (matlab / "bin/win64/libdevice.10.bc").write_bytes(b"changed SDK during compile fixture")
        for word in cmd:
            if str(word).startswith("/OUT:"): Path(str(word)[5:]).write_bytes(b"not executable")
    monkeypatch.setattr(builder, "execute", execute)
    matlab = tmp_path / "matlab"
    for relative in ("sys/cuda/win64/cuda/bin/nvcc.exe", "sys/cuda/win64/cuda/bin/nvcc.profile",
                     "sys/cuda/win64/cuda/nvvm/bin/cicc.exe", "bin/win64/libdevice.10.bc",
                     "sys/cuda/win64/cuda/include/cuda.h"):
        fixture = matlab / relative
        fixture.parent.mkdir(parents=True, exist_ok=True)
        fixture.write_bytes(b"#define CUDA_VERSION 12080\n" if relative.endswith("cuda.h") else b"synthetic SDK input")
    monkeypatch.setattr(sys, "argv", ["builder", "--cuda-root", str(matlab / "sys/cuda/win64/cuda"),
        "--matlab-root", str(matlab), "--host-compiler", str(tmp_path / "cl"),
        "--architectures", "75", "--output", str(tmp_path / "built"),
        "--admission", str(tmp_path / "admission"), "--admission-sha256", "a" * 64,
        "--components", "_gpu_csr"])
    if mutate_sdk:
        with pytest.raises(RuntimeError, match="SDK inputs changed during build"):
            builder.main()
        assert not list((tmp_path / "built").glob("*.build.json"))
        return
    builder.main()
    cuda = next(command for command in commands if Path(command[0]).name == 'nvcc.exe')
    assert any(Path(arg).name == 'nb_combined.cpp' for arg in commands[0])
    assert any(Path(arg).name == 'nanobind.obj' for arg in commands[-1])
    assert [arg for arg in cuda if "code=sm_" in arg] == [
        f"-gencode=arch=compute_{arch},code=sm_{arch}"
        for arch in ("75",)
    ], cuda
    assert [arg for arg in cuda if "code=compute_" in arg] == [
        "-gencode=arch=compute_75,code=compute_75"
    ], cuda
    receipts = list((tmp_path / "built").glob("*.pyd.build.json"))
    assert [json.loads(r.read_text())["ptx_architectures"] for r in receipts] == [["75"]], receipts
    assert "/MD" in cuda, cuda
    assert cuda[0] == str(matlab / "sys/cuda/win64/cuda/bin/nvcc.exe")
    assert cuda[cuda.index("--libdevice-directory") + 1] == str(matlab / "bin/win64")
    assert "--dont-use-profile" not in cuda
    private = list((tmp_path / "built").glob("*.private-build.json"))
    assert len(private) == 1
    identity = json.loads(private[0].read_text())["cuda_sdk_identity"]
    assert identity["files"]["libdevice"]["sha256"] == builder.sha(matlab / "bin/win64/libdevice.10.bc")


@pytest.mark.parametrize("architectures", [["80"], ["75", "80"], ["80", "80"], ["80", "90"], ["75", "80", "90"]])
def test_windows_release_rejects_incomplete_or_implicit_architectures(tmp_path, monkeypatch, architectures):
    builder = load("build_python_gpu")
    monkeypatch.setattr(builder, "capture", lambda cmd: "Cuda compilation tools, release 12.8, V12.8")
    with pytest.raises(RuntimeError, match="Explicit architectures"):
        builder.check_toolchain(tmp_path, tmp_path / "cl", architectures, True)


@pytest.mark.parametrize("targets,compile_only,allowed", [
    (["75"], False, True), (["75", "80"], False, True),
    (["100"], True, True), (["100"], False, False), (["75", "100"], True, False),
])
def test_windows_workstation_targets_are_explicit(tmp_path, monkeypatch, targets, compile_only, allowed):
    builder = load("build_python_gpu")
    monkeypatch.setattr(builder, "capture", lambda command: "Cuda compilation tools, release 12.8, V12.8")
    monkeypatch.setattr(builder.subprocess, "run", lambda *args, **kwargs:
                        type("Result", (), {"stdout": "19.44.35207", "stderr": ""})())
    args = (tmp_path, tmp_path / "cl", targets, True)
    options = dict(workstation_validation=True, compile_only=compile_only)
    if allowed:
        builder.check_toolchain(*args, **options)
    else:
        with pytest.raises(RuntimeError, match="Invalid Windows workstation"):
            builder.check_toolchain(*args, **options)


def test_hdiv_host_cmake_values_do_not_reinterpret_windows_path_escapes(tmp_path, monkeypatch):
    builder = load("build_python_gpu")
    compiler = tmp_path / "compiler with spaces" / "cl.exe"
    sdk = tmp_path / "installed SDK"
    sdk.mkdir()
    configs = {"ngsolve-radia": sdk / "NGSolveConfig.cmake", "netgen-mesher-radia": sdk / "NetgenConfig.cmake"}
    for path in configs.values():path.write_text("# fixture")
    monkeypatch.setattr(builder, "installed_config", lambda package, filename: configs[package])
    monkeypatch.setattr(builder.platform, "system", lambda: "Windows")
    import shutil
    monkeypatch.setattr(shutil, "which", lambda name: str(tmp_path / "cmake.exe"))
    out = tmp_path / "build with spaces"; out.mkdir()
    binary = out / "_hdiv_cuda.pyd"
    commands = []
    def execute(argv, output, label, saved):
        commands.append(argv)
        if label == "_hdiv_cuda-host":
            binary.write_bytes(b"not executable")
            (out / "radia_hdiv_kernels.lib").write_bytes(b"!<arch>\nnot a real archive member")
    monkeypatch.setattr(builder, "execute", execute)
    cuda = tmp_path / "cuda toolkit"
    (out / "hdiv.obj").write_bytes(b"not a real object")
    monkeypatch.setitem(sys.modules, "nanobind", SimpleNamespace(cmake_dir=lambda: str(sdk)))
    builder.build_hdiv_host(SimpleNamespace(host_compiler=compiler), binary,
                            out / "hdiv.obj", cuda, out, [])
    expected = {"CMAKE_CXX_COMPILER": compiler, "NGSolve_DIR": sdk, "Netgen_DIR": sdk,
                "Python3_EXECUTABLE": Path(sys.executable), "nanobind_DIR": sdk,
                "RADIA_CUDA_OBJECT": out / "hdiv.obj", "RADIA_OUTPUT": out,
                **{"RADIA_"+name.upper():cuda / "lib/x64" / (name+".lib") for name in ("cudart","cublas","cusolver","cufft")}}
    values = dict(arg[2:].split("=",1) for arg in commands[0] if isinstance(arg,str) and arg.startswith("-D"))
    for key,path in expected.items():
        assert values[key] == path.as_posix() and "\\" not in values[key], (key,values[key],path)


@pytest.mark.parametrize("failure", ["same-type", "missing", "wrong-public-name"])
def test_coexistence_rejects_colliding_or_missing_public_types(failure):
    """Guards: coexistence cannot accept an aliased Resident type.

    Assumes: these are refusal fixtures; only actual native imports certify coexistence.
    """
    checker = load("check_python_gpu_coexistence")
    amg = type("Resident", (), {})
    ams = type("Resident", (), {})
    if failure == "same-type": ams = amg
    if failure == "missing": ams = None
    if failure == "wrong-public-name": ams = type("WrongName", (), {})
    modules = {"_gpu_resident_amg": SimpleNamespace(Resident=amg),
               "_gpu_ams": SimpleNamespace(Resident=ams)}
    with pytest.raises(RuntimeError, match="distinct Resident types"):
        checker.resident_types(modules)


def test_every_cuda_build_targets_sm75_or_newer():
    """Guards: CUDA builds target sm_75 or newer architectures.

    Assumes: build commands are written as nvcc -gencode/arch literals or CMake architecture lists.
    """
    import re
    import subprocess
    root = Path(__file__).resolve().parents[1]
    # Use Git to prefilter tracked files, then apply the exact diagnostic
    # regex below. Each branch of that regex contains one of these literals.
    candidates = subprocess.run(
        ["git", "-C", str(root), "grep", "-l", "-z", "-F",
         "-e", "compute_", "-e", "sm_", "-e", "CUDA_ARCHITECTURES", "--",
         "*.py", "*.ps1", "*.m", "*.cmake", "CMakeLists.txt",
         "*/CMakeLists.txt", "*.yml"],
        capture_output=True, encoding="utf-8",
    )
    if candidates.returncode != 1:
        candidates.check_returncode()
    tracked = candidates.stdout.rstrip("\0").split("\0") if candidates.stdout else []
    older = re.compile(r"(?:compute|sm)_(?:[1-6][0-9]|7[0-4])\b|CUDA_ARCHITECTURES[^\n]*\b(?:[1-6][0-9]|7[0-4])\b")
    found = []
    for name in tracked:
        if name.startswith("tests/"):
            continue  # recorded evidence fixtures name the device they ran on
        text = (root / name).read_text(encoding="utf-8", errors="replace")
        found += [f"{name}:{number}" for number, line in enumerate(text.splitlines(), 1) if older.search(line)]
    assert found == [], found


@pytest.mark.parametrize("missing", [False, True])
def test_linux_stages_verified_peec_extensions_with_existing_payload(tmp_path, missing):
    payload = load("python_gpu_payload")
    source = "a" * 40
    suffix = ".cpython-312-aarch64-linux-gnu.so"
    out, package = tmp_path / "out", tmp_path / "package"
    out.mkdir()
    package.mkdir()
    modules = (*payload.MODULES, "_peec_hacapk_cuda", "_peec_bem_cuda")
    for module in modules:
        if missing and module == "_peec_bem_cuda":
            continue
        binary = out / (module + suffix)
        data = module.encode()
        binary.write_bytes(data)
        provenance = record(binary.name, data, source)
        provenance.update(architectures=["100"], ptx_architectures=[])
        Path(str(binary) + ".build.json").write_text(json.dumps(provenance), encoding="utf-8")
    if missing:
        with pytest.raises(FileNotFoundError, match="_peec_bem_cuda"):
            payload.stage(out, package, source, suffix, linux=True)
        assert not list(package.iterdir())
    else:
        staged = payload.stage(out, package, source, suffix, linux=True)
        assert len(staged) == 2 * len(modules)
        for name in staged:
            assert (package / name).read_bytes() == (out / name).read_bytes()


def test_gpu_dispatch_loads_only_bundled_backend(monkeypatch):
    path = ROOT / "src/radia/backends.py"
    spec = importlib.util.spec_from_file_location("backend_contract", path)
    backend = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(backend)

    def missing(name):
        raise ModuleNotFoundError(name=name)

    monkeypatch.setattr(backend, "import_module", missing)
    with pytest.raises(RuntimeError, match="does not contain GPU parts"):
        backend.LoadGPUBackend("fem_gpu")

    provider = SimpleNamespace(_load_component=lambda name: ("loaded", name))
    monkeypatch.setattr(backend, "import_module", {"radia._gpu": provider}.__getitem__)
    assert backend.LoadGPUBackend("fem_gpu") == ("loaded", "fem_gpu")

def test_assembly_rebuilds_record_for_exact_windows_payload(tmp_path, monkeypatch):
    """Guards: all six verified modules enter the Windows wheel and its RECORD."""
    monkeypatch.syspath_prepend(str(ROOT / "tools"))
    import assemble_radia_gpu_wheel as assembly
    import subprocess

    suffix = ".cp312-win_amd64.pyd"
    monkeypatch.setattr(assembly.sysconfig, "get_config_var", lambda _: suffix)
    root = tmp_path / "unpacked"
    info = root / "radia-5.7.0.dist-info"
    info.mkdir(parents=True)
    (root / "radia").mkdir()
    (root / "radia" / "__init__.py").write_text("# CPU fixture\n", encoding="utf-8")
    (info / "WHEEL").write_text("Wheel-Version: 1.0\nTag: cp312-cp312-win_amd64\n", encoding="utf-8")
    (info / "METADATA").write_text("Name: radia\nVersion: 5.7.0\n", encoding="utf-8")
    subprocess.run([sys.executable, "-m", "wheel", "pack", str(root),
                    "--dest-dir", str(tmp_path)], check=True)
    wheel, = tmp_path.glob("*.whl")
    native = tmp_path / "native"
    native.mkdir()
    for module in load("python_gpu_payload").MODULES:
        binary = native / (module + suffix)
        data = module.encode()
        binary.write_bytes(data)
        binary.with_name(binary.name + ".build.json").write_text(
            json.dumps(record(binary.name, data)), encoding="utf-8"
        )

    assembly.assemble(wheel, native, "a" * 40)
    with zipfile.ZipFile(wheel) as archive:
        members = set(archive.namelist())
        record_path, = [name for name in members if name.endswith(".dist-info/RECORD")]
        inventory = {line.split(",", 1)[0] for line in archive.read(record_path).decode().splitlines()}
        assert members == inventory
    with pytest.raises(ValueError, match="source differs"):
        assembly.verify(wheel, bundled_gpu=True, source_sha="b" * 40)

def test_cpu_import_guard_rejects_eager_bundled_import(tmp_path, monkeypatch):
    """Guards: an eager CUDA import in the installed CPU path fails verification."""
    package = tmp_path / "radia"
    package.mkdir()
    (package / "__init__.py").write_text("from . import _gpu\n", encoding="utf-8")
    (package / "_gpu.py").write_text("# synthetic CUDA frontend\n", encoding="utf-8")
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.delitem(sys.modules, "radia", raising=False)
    monkeypatch.delitem(sys.modules, "radia._gpu", raising=False)
    with pytest.raises(AssertionError, match=r"CPU import attempted to load radia\._gpu"):
        load("verify_cpu_wheel").verify_import(bundled_gpu=True)
