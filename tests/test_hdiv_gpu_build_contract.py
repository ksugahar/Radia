"""Guards: Radia-owned HDiv build closure and host/device separation.

Assumes: command fixtures are not native/GPU numerical validation.
"""
from pathlib import Path
import importlib.util
import json
import sys
import types
import pytest
ROOT = Path(__file__).resolve().parents[1]


def builder():
    spec = importlib.util.spec_from_file_location("hdiv_builder_contract", ROOT / "tools/build_python_gpu.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("archive_contents", [b"!<arch>\nsynthetic fixture", None, b"malformed", b"!<arch>\n"])
def test_hdiv_host_build_uses_installed_ngsolve_and_exact_pip_cuda(tmp_path, monkeypatch, archive_contents):
    b = builder()
    configs = {}
    for package, name in [("ngsolve-radia", "NGSolveConfig.cmake"), ("netgen-mesher-radia", "NetgenConfig.cmake")]:
        p = tmp_path / package / name
        p.parent.mkdir(); p.write_text("# independent SDK fixture")
        configs[package] = p
    monkeypatch.setattr(b, "installed_config", lambda package, name: configs[package])
    monkeypatch.setattr(b.platform, "system", lambda: "Linux")
    monkeypatch.setattr(b, "cuda_libraries", lambda *a: {n: str(tmp_path / "pip" / (n + ".so")) for n in ("cudart", "cublas", "cusolver")})
    import shutil
    monkeypatch.setattr(shutil, "which", lambda name: "/fixture/cmake")
    out = tmp_path / "out"; out.mkdir(); binary = out / "_hdiv_cuda.so"
    cuda_object = out / "cuda.o"
    cuda_object.write_bytes(b"synthetic CUDA object; never linked")
    commands = []
    def execute(command, output, label, recorded):
        recorded.append(list(map(str, command)))
        if "--build" in command:
            binary.write_bytes(b"synthetic artifact; never executed")
            if archive_contents is not None:
                (out / "libradia_hdiv_kernels.a").write_bytes(archive_contents)
    monkeypatch.setattr(b, "execute", execute)
    args = (types.SimpleNamespace(host_compiler=Path("/explicit/g++")), binary,
            cuda_object, tmp_path / "headers", tmp_path / "toolkit", out, commands)
    if archive_contents is None or len(archive_contents) <= 8 or not archive_contents.startswith(b"!<arch>\n"):
        with pytest.raises(RuntimeError, match="archive"):
            b.build_hdiv_host(*args)
        return
    artifacts = b.build_hdiv_host(*args)
    assert artifacts["cuda_object"] == {"name": "cuda.o", "sha256": b.sha(cuda_object)}
    archive = out / "libradia_hdiv_kernels.a"
    assert artifacts["static_archive"] == {"name": archive.name, "sha256": b.sha(archive)}
    configure, compile_host = commands
    assert "-DCMAKE_CXX_COMPILER=" + Path("/explicit/g++").as_posix() in configure
    assert "-DPython3_EXECUTABLE=" + Path(sys.executable).as_posix() in configure
    assert "-DNGSolve_DIR=" + configs["ngsolve-radia"].parent.as_posix() in configure
    assert "-DNetgen_DIR=" + configs["netgen-mesher-radia"].parent.as_posix() in configure
    assert all("-DRADIA_" + name.upper() + "=" + (tmp_path / "pip" / (name + ".so")).as_posix() in configure for name in ("cudart", "cublas", "cusolver"))
    assert compile_host[-2:] == ["--parallel", "2"]
    assert not any("matlab" in word.lower() or "radia-simulink" in word for command in commands for word in command)
    assert set(json.loads((out / "hdiv-sdk-private.json").read_text())) == {str(p) for p in configs.values()}


def test_missing_or_ambiguous_sdk_is_rejected(tmp_path, monkeypatch):
    b = builder()
    files = []
    monkeypatch.setattr(b.metadata, "distribution", lambda _: types.SimpleNamespace(files=files, locate_file=lambda x: tmp_path / x))
    with pytest.raises(RuntimeError, match="Missing or ambiguous"):
        b.installed_config("ngsolve-radia", "NGSolveConfig.cmake")
    for directory in ("one", "two"):
        p = tmp_path / directory / "NGSolveConfig.cmake"; p.parent.mkdir(); p.write_text("fixture")
        files.append(p.relative_to(tmp_path))
    with pytest.raises(RuntimeError, match="Missing or ambiguous"):
        b.installed_config("ngsolve-radia", "NGSolveConfig.cmake")


def test_python_entry_is_lazy_and_not_a_simulink_dependency():
    spec = importlib.util.spec_from_file_location("hdiv_cold_entry", ROOT / "src/radia/hdiv_gpu.py")
    module = importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    assert callable(module.PreparedHDivNonlinear)
    assert callable(module.prepare_hdiv_device_setup)
    with pytest.raises(ValueError, match="explicit backend"):
        module.PreparedHDivNonlinear("unused.vol", {}, backend="cpu", label_contract="unused.json", mesh_check_receipt="unused.receipt", mesh_check_receipt_sha256="a"*64, mesh_check_provenance={})
    with pytest.raises(ValueError, match="explicit backend"):
        module.prepare_hdiv_device_setup("unused.vol", backend="cpu", label_contract="unused.json", mesh_check_receipt="unused.receipt", mesh_check_receipt_sha256="a"*64, mesh_check_provenance={})


def test_cuda_translation_unit_does_not_pull_fe_or_mex_headers():
    import re
    directory = ROOT / "src/core/gpu/hdiv"
    pending = [directory / "hdiv_resident_python_cuda.cu"]; seen = set()
    while pending:
        p = pending.pop()
        if p in seen: continue
        seen.add(p); text = p.read_text()
        for include in re.findall(r'^#include [<"]([^">]+)[">]', text, re.M):
            assert include not in {"mex.h", "comp.hpp", "hdivfe.hpp", "meshaccess.hpp"}, (p, include)
            if (p.parent / include).is_file():pending.append(p.parent / include)
    assert len(seen) > 4
    assert not (ROOT / "packages/radia-simulink/native/hdiv_resident_python.cpp").exists()


def test_headers_follow_wheel_metadata_layout(tmp_path, monkeypatch):
    b=builder()
    sdk=tmp_path/"include/netgen"
    header=sdk/"pybind11/pybind11.h";header.parent.mkdir(parents=True);header.write_text("fixture")
    monkeypatch.setitem(sys.modules,"netgen",types.SimpleNamespace(__file__=str(tmp_path/"netgen/__init__.py")))
    monkeypatch.setitem(sys.modules,"ngsolve",types.SimpleNamespace())
    checked=[];monkeypatch.setattr(b,"verify_sdk",lambda: checked.append(True))
    monkeypatch.setattr(b.metadata,"distribution",lambda _:types.SimpleNamespace(files=[header.relative_to(tmp_path)],locate_file=lambda f:tmp_path/f))
    assert b.headers()==sdk.resolve()
    assert checked==[True], checked


def test_nested_cmake_fragment_is_in_native_source_identity(tmp_path, monkeypatch):
    b = builder()
    hdiv = tmp_path / "src/core/gpu/hdiv"
    nested = hdiv / "cmake/HDivKernels.cmake"
    nested.parent.mkdir(parents=True)
    nested.write_text("first numerical archive recipe")
    top = hdiv / "CMakeLists.txt"
    top.write_text("host recipe")
    monkeypatch.setattr(b, "ROOT", tmp_path)
    monkeypatch.setattr(b, "HDIV", hdiv)
    first = b.hdiv_source_hashes()
    key = "src/core/gpu/hdiv/cmake/HDivKernels.cmake"
    assert key in first and "src/core/gpu/hdiv/CMakeLists.txt" in first
    nested.write_text("different numerical archive recipe")
    second = b.hdiv_source_hashes()
    assert first[key] != second[key]
    assert first["src/core/gpu/hdiv/CMakeLists.txt"] == second["src/core/gpu/hdiv/CMakeLists.txt"]


def sdk_fixture(tmp_path):
    matlab = tmp_path / "MATLAB with spaces"
    cuda = matlab / "sys/cuda/win64/cuda"
    files = {"nvcc": cuda / "bin/nvcc.exe", "profile": cuda / "bin/nvcc.profile",
             "cicc": cuda / "nvvm/bin/cicc.exe",
             "libdevice": matlab / "bin/win64/libdevice.10.bc",
             "cuda_header": cuda / "include/cuda.h"}
    for name, path in files.items():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(b"#define CUDA_VERSION 12080\n" if name == "cuda_header" else b"non-executable source fixture")
    return matlab, cuda, files


def test_bundled_sdk_flags_preserve_profile_and_bind_actual_inputs(tmp_path, monkeypatch):
    b = builder()
    matlab, cuda, files = sdk_fixture(tmp_path)
    monkeypatch.setenv("CUDA_PATH", str(tmp_path / "unrelated SDK"))
    flags, identity = b.windows_cuda_layout(cuda, matlab, "release 12.8, V12.8.61")
    assert flags == ["--libdevice-directory", str(files["libdevice"].parent)]
    assert "--dont-use-profile" not in flags
    assert identity["header_version"] == 12080
    assert set(identity["files"]) == set(files)
    for name, path in files.items():
        assert identity["files"][name] == {"path": str(path.resolve()), "sha256": b.sha(path)}


@pytest.mark.parametrize("missing", ["nvcc", "profile", "cicc", "libdevice", "cuda_header"])
def test_bundled_sdk_missing_input_never_selects_another_sdk(tmp_path, monkeypatch, missing):
    b = builder()
    matlab, cuda, files = sdk_fixture(tmp_path)
    files[missing].unlink()
    monkeypatch.setenv("CUDA_PATH", str(tmp_path / "unrelated SDK"))
    with pytest.raises(RuntimeError, match="Missing.*" + missing):
        b.windows_cuda_layout(cuda, matlab, "release 12.8, V12.8.61")


@pytest.mark.parametrize("header,version,error", [
    ("#define CUDA_VERSION 12020", "release 12.8, V12.8.61", "does not match"),
    ("no version macro", "release 12.8, V12.8.61", "Cannot determine"),
    ("#define CUDA_VERSION 12080", "unknown nvcc", "Cannot determine")])
def test_bundled_sdk_version_mismatch_fails_before_build(tmp_path, header, version, error):
    b = builder()
    matlab, cuda, files = sdk_fixture(tmp_path)
    files["cuda_header"].write_bytes(header.encode("utf-8"))
    with pytest.raises(RuntimeError, match=error):
        b.windows_cuda_layout(cuda, matlab, version)


def test_bundled_sdk_root_is_not_a_standalone_toolkit(tmp_path):
    b = builder()
    matlab, _, _ = sdk_fixture(tmp_path)
    with pytest.raises(RuntimeError, match="explicit MATLAB-bundled root"):
        b.windows_cuda_layout(tmp_path / "standalone CUDA", matlab, "release 12.8, V12.8.61")


def test_fault_mex_stays_out_of_the_shipped_tree():
    # Guards: the build that can fail allocations on demand is test-only; no shipped path names it.
    # Assumes: wheels and MATLAB wrappers are built from packages/ and src/ only.
    hits = [str(path) for root in ("packages/radia-simulink", "src/radia") for path in (ROOT / root).rglob("*")
            if path.suffix in (".py", ".m", ".cpp", ".cu", ".txt", ".toml") and path.is_file()
            and "radia_hdiv_device_fault" in path.read_text(encoding="utf-8", errors="replace")]
    assert hits == [], hits


def test_gpu_lane_runs_the_device_boundary_without_a_skip_path():
    # Guards: a kernel or adapter change still executes pybind11/MEX parity and the MATLAB device test on its own build.
    # The producer compiles the fault MEX outside the shipped tree; qualification runs it.
    workflow = (ROOT / ".github/workflows/radia-simulink.yml").read_text(encoding="utf-8")
    build = workflow[workflow.index("\n  build-device-checks:"):]
    assert "build_fault_mex.py" in build
    assert '--output "$scratch/fault"' in build
    job = (ROOT / ".github/workflows/radia-simulink-a100.yml").read_text(encoding="utf-8")
    step = job[job.index("- name: Verify HDiv device boundary and same-kernel parity"):]
    step = step[:step.index("\n      - ")]
    assert "validation_test/hmatrix_cuda/run_device_boundary.py" in step, step
    assert "--fault-mex-build" in step and "build_fault_mex.py" not in job, step
    assert "continue-on-error" not in step and "if:" not in step, step


def test_a100_acceptance_runs_prebuilt_binaries_only():
    # Guards: qualification consumes prebuilt inputs, including the test-only IC gateway.
    build = (ROOT / ".github/workflows/radia-simulink.yml").read_text(encoding="utf-8")
    a100 = (ROOT / ".github/workflows/radia-simulink-a100.yml").read_text(encoding="utf-8")
    assert 'lifecycle_simulation.py --build-only --out "$scratch/ic"' in build
    assert 'Copy-Item -LiteralPath "$scratch/ic/radia_cuda_ic.mexw64","$scratch/ic/build.json"' in build
    assert "needs: build-device-checks" in a100 and "actions/download-artifact" in a100
    step = a100[a100.index("- name: Verify IC device-switch release lifecycle"):]
    step = step[:step.index("\n      - ")]
    assert 'lifecycle_simulation.py --binary-dir' in step and '/checks/ic' in step, step
    assert "continue-on-error" not in step and "if:" not in step, step
    compiling = [marker for marker in ("Build.ps1", "--build-only", "mexcuda", "build_python_gpu.py", "build_fault_mex.py", "cmake") if marker in a100]
    assert compiling == [], compiling
