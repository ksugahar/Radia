"""GPU adapter and runtime source contracts.

Guards: Explicit backend selection, exact pip versions/RECORD bytes (re-hashed on any
stat-identity change), conflicting
ELF providers, and resident-handle close/reject behavior without GPU fallback.
Assumes: CUDA loading and installed metadata are mocked. Temporary files are
fixtures, not native libraries. No compilation, CUDA context or solve executes.
"""
import base64
import hashlib
import importlib.util
from pathlib import Path
from types import SimpleNamespace
import tomllib

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(name):
    spec = importlib.util.spec_from_file_location(name, ROOT / "packages/radia-gpu/src/radia_gpu" / (name + ".py"))
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_exact_gpu_pins_are_read_from_installed_metadata(monkeypatch):
    runtime = load("_cuda_runtime")
    requirements = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]["optional-dependencies"]["gpu"]
    monkeypatch.setattr(runtime.metadata, "requires", lambda _: requirements)
    pins = runtime._pins()
    assert set(pins) == {name for name, _ in runtime._LIBRARIES}
    monkeypatch.setattr(runtime.metadata, "requires", lambda _: requirements[:-1])
    with pytest.raises(ImportError, match="one exact pin"):
        runtime._pins()


def test_library_record_hash_and_version_are_enforced(tmp_path, monkeypatch):
    runtime = load("_cuda_runtime")
    path = tmp_path / "libtest.so.12"
    path.write_bytes(b"fixture library bytes")
    expected = base64.urlsafe_b64encode(hashlib.sha256(path.read_bytes()).digest()).decode().rstrip("=")
    class File:
        hash = SimpleNamespace(mode="sha256", value=expected)
        def __str__(self):
            return "libtest.so.12"
    dist = SimpleNamespace(version="12.8.1", files=[File()], locate_file=lambda _: path)
    monkeypatch.setattr(runtime, "_LIBRARIES", (("cuda-fixture", ("libtest.so.12",)),))
    monkeypatch.setattr(runtime.metadata, "distribution", lambda _: dist)
    assert runtime._library_paths({"cuda-fixture": "12.8.1"})[path.name]["path"] == str(path)
    dist.version = "13.3.0"
    with pytest.raises(ImportError, match="required 12.8.1, found 13.3.0"):
        runtime._library_paths({"cuda-fixture": "12.8.1"})
    dist.version = "12.8.1"
    path.write_bytes(b"tampered")
    with pytest.raises(ImportError, match="RECORD mismatch"):
        runtime._library_paths({"cuda-fixture": "12.8.1"})


def test_conflicting_site_elf_is_rejected_before_loading(monkeypatch):
    runtime = load("_cuda_runtime")
    expected = Path("/pip/libcudart.so.12")
    libraries = {expected.name: {"path": str(expected)}}
    monkeypatch.setattr(runtime, "_maps", lambda: {Path("/site/libcudart.so.13")})
    with pytest.raises(ImportError, match="Conflicting CUDA"):
        runtime._check_loaded(libraries)
    monkeypatch.setattr(runtime, "_maps", lambda: set())
    with pytest.raises(ImportError, match="could not be verified"):
        runtime._check_loaded(libraries, require_all=True)
    monkeypatch.setattr(runtime, "_maps", lambda: {expected})
    runtime._check_loaded(libraries, require_all=True)


def test_unsupported_backend_does_not_load_native(monkeypatch):
    gpu = load("gpu")
    monkeypatch.setattr(gpu, "_native", lambda _: pytest.fail("must not load GPU"))
    with pytest.raises(ValueError, match="explicitly cpu or gpu"):
        gpu.SolveSymmetricPositiveDefinite(None, None, backend="auto")
    with pytest.raises(ValueError, match="explicit backend"):
        gpu.ResidentAMG([], None, backend="cpu")


def test_resident_handle_closes_once_and_never_falls_back(monkeypatch):
    gpu = load("gpu")
    calls = []
    class Native:
        def solve(self, *args):
            calls.append(("solve", args))
            return args[0].copy(), {"backend": "gpu"}
        def close(self):
            calls.append(("close",))
    owner = Native()
    monkeypatch.setattr(gpu, "_native", lambda _: SimpleNamespace(Resident=lambda *_: owner))
    import numpy as np
    levels = [{"a": {"n": 1, "m": 1, "row": np.array([0, 1], dtype=np.int32),
                       "col": np.array([0], dtype=np.int32), "val": np.array([1.])}}]
    with gpu.ResidentAMG(levels, None, backend="gpu") as context:
        x, info = context.Solve(np.array([2.]), max_iterations=100)
        assert x.tolist() == [2.] and info["residual_checked"]
        with pytest.raises(ValueError, match="tolerance"):
            context.Solve("rhs", tolerance=float("nan"))
    context.Close()
    assert [item[0] for item in calls] == ["solve", "close"]
    with pytest.raises(RuntimeError, match="closed"):
        context.Solve("rhs")


def test_build_entry_rejects_unreviewed_toolchain_and_admission(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("gpu_builder", ROOT / "packages/radia-gpu/build_python_gpu.py")
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    monkeypatch.setattr(builder, "capture", lambda _: "Cuda compilation tools, release 13.3, V13.3.0")
    with pytest.raises(RuntimeError, match="12.8"):
        builder.check_toolchain(tmp_path, tmp_path / "g++", ["100"], False)
    record = tmp_path / "admission.json"
    record.write_text('{"source_sha":"wrong", "owner":"CodexFlow2", "gpu_build_approved":true}')
    with pytest.raises(RuntimeError, match="exact source"):
        builder.admission(record, builder.sha(record), "a" * 40)


def test_windows_release_requires_exact_architecture_list(tmp_path, monkeypatch):
    spec = importlib.util.spec_from_file_location("gpu_builder", ROOT / "packages/radia-gpu/build_python_gpu.py")
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    monkeypatch.setattr(builder, "capture", lambda _: "release 12.8, V12.8.61")
    monkeypatch.setattr(builder.subprocess, "run", lambda *args, **kwargs:
                        SimpleNamespace(stdout="MSVC 19.44.1", stderr=""))
    # The hosted wheel build exports compiler flags that the builder refuses.
    for key in ("NVCC_PREPEND_FLAGS", "NVCC_APPEND_FLAGS", "NVCC_CCBIN", "CL", "_CL_", "LINK", "_LINK_",
                "CFLAGS", "CXXFLAGS", "CPPFLAGS", "CUDAFLAGS"):
        monkeypatch.delenv(key, raising=False)
    host = tmp_path / "cl.exe"
    targets = ["75"]
    builder.check_toolchain(tmp_path, host, targets, True)
    for invalid in (["80"], targets[:-1], targets + ["80"], targets * 2):
        with pytest.raises(RuntimeError, match="Explicit architectures"):
            builder.check_toolchain(tmp_path, host, invalid, True)


def test_shared_source_closure_resolves_without_legacy_search():
    import re
    core = ROOT / "packages/radia-gpu/native"
    peec_bindings = ("peec_bem_binding.cu", "peec_hacapk_binding.cu")
    sources = [source for source in core.iterdir() if source.is_file()]
    sources += [core / "peec_bem" / name for name in peec_bindings]
    for source in sources:
        roots = [source.parent, ROOT / "src/core"]
        if source.name.endswith("_python.cpp") or source.name in peec_bindings:
            roots.append(ROOT / "src/lib")
        for include in re.findall(r'^#include "([^"\n]+)"', source.read_text(), re.M):
            assert any((root / include).is_file() for root in roots), (source, include)
    native = ROOT / "packages/radia-simulink/native"
    for name in ("radia_cuda_ams.cu", "radia_cuda_csr_pcg.cu"):
        source = native / name
        includes = re.findall(r'^#include "([^"\n]+)"', source.read_text(), re.M)
        moved = [name for name in includes if "packages/radia-gpu/native/" in name]
        assert moved and all((source.parent / name).is_file() for name in moved), source
    assert not (native / "ams_amg_kernels.cuh").exists()
    assert (core / "ams_amg_kernels.cuh").is_file()


def test_windows_rechecks_record_bytes_on_warm_calls(tmp_path, monkeypatch):
    import sys
    runtime, windows = load("_cuda_runtime"), load("_cuda_runtime_windows")
    windows.__package__ = "gpu_runtime_fixture"
    monkeypatch.setitem(sys.modules, "gpu_runtime_fixture._cuda_runtime", runtime)
    monkeypatch.setattr(runtime, "_pins", lambda: {"cuda-fixture": "12.8.1"})
    path = tmp_path / "cudart64_12.dll"
    path.write_bytes(b"synthetic DLL payload")
    expected = base64.urlsafe_b64encode(hashlib.sha256(path.read_bytes()).digest()).decode().rstrip("=")
    class File:
        hash = SimpleNamespace(mode="sha256", value=expected)
        def __str__(self):
            return path.name
    dist = SimpleNamespace(version="12.8.1", files=[File()], locate_file=lambda _: path)
    monkeypatch.setattr(runtime.metadata, "distribution", lambda _: dist)
    monkeypatch.setattr(windows.sys, "platform", "win32")
    monkeypatch.setattr(windows, "_loaded_modules", lambda: {path})
    monkeypatch.setattr(windows.os, "add_dll_directory", lambda _: SimpleNamespace(close=lambda: None), raising=False)
    windows.prepare_cuda_runtime()
    windows.prepare_cuda_runtime()
    assert len(windows._handles) == 1
    monkeypatch.setattr(windows, "_loaded_modules", lambda: {tmp_path / "cudart64_13.dll"})
    with pytest.raises(ImportError, match="Conflicting CUDA DLL"):
        windows.prepare_cuda_runtime()
    monkeypatch.setattr(windows, "_loaded_modules", lambda: {path})
    path.write_bytes(b"tampered after the first load")
    with pytest.raises(ImportError, match="RECORD mismatch"):
        windows.prepare_cuda_runtime()


def test_record_digest_rehashes_a_same_size_rewrite_with_restored_times(tmp_path, monkeypatch):
    """Guards: RECORD bytes are re-read on every call; a same-size rewrite with
    restored atime/mtime (identical stat identity on Windows) still fails."""
    import os
    runtime = load("_cuda_runtime")
    path = tmp_path / "libtest.so.12"
    path.write_bytes(b"fixture library bytes")
    expected = base64.urlsafe_b64encode(hashlib.sha256(path.read_bytes()).digest()).decode().rstrip("=")
    class File:
        hash = SimpleNamespace(mode="sha256", value=expected)
        def __str__(self):
            return path.name
    dist = SimpleNamespace(version="12.8.1", files=[File()], locate_file=lambda _: path)
    monkeypatch.setattr(runtime, "_LIBRARIES", (("cuda-fixture", (path.name,)),))
    monkeypatch.setattr(runtime.metadata, "distribution", lambda _: dist)
    reads = []
    digest = runtime.hashlib.file_digest
    monkeypatch.setattr(runtime.hashlib, "file_digest", lambda *a: reads.append(1) or digest(*a))
    for _ in range(3):
        runtime._library_paths({"cuda-fixture": "12.8.1"})
    assert len(reads) == 3, reads
    before = path.stat()
    path.write_bytes(b"fixture library BYTES")  # same size, different bytes
    os.utime(path, ns=(before.st_atime_ns, before.st_mtime_ns))
    with pytest.raises(ImportError, match="RECORD mismatch"):
        runtime._library_paths({"cuda-fixture": "12.8.1"})
    assert len(reads) == 4, reads


def test_post_import_check_needs_a_prepared_runtime_and_reports_conflicts(tmp_path, monkeypatch):
    """Guards: the check after a native import stays loud; it only skips reading bytes read moments earlier."""
    import sys
    runtime, windows = load("_cuda_runtime"), load("_cuda_runtime_windows")
    monkeypatch.setitem(sys.modules, "gpu_runtime_fixture._cuda_runtime_windows", windows)
    runtime.__package__ = "gpu_runtime_fixture"
    monkeypatch.setattr(runtime.sys, "platform", "win32")
    with pytest.raises(ImportError, match="was not prepared"):
        runtime.check_loaded_cuda_runtime()
    path = tmp_path / "cudart64_12.dll"
    monkeypatch.setattr(windows, "_identity", {path.name: {"path": str(path)}})
    monkeypatch.setattr(windows, "_loaded_modules", lambda: {path})
    monkeypatch.setattr(runtime.hashlib, "file_digest",
                        lambda *a: pytest.fail("the check after an import must not read the libraries again"))
    runtime.check_loaded_cuda_runtime()
    monkeypatch.setattr(windows, "_loaded_modules", lambda: {tmp_path / "cudart64_13.dll"})
    with pytest.raises(ImportError, match="Conflicting CUDA DLL"):
        runtime.check_loaded_cuda_runtime()


@pytest.mark.parametrize("gpu_source, sdk_source, valid", [
    ("a" * 40, None, True),
    ("b" * 40, "a" * 40, True),
    ("b" * 40, "c" * 40, False),
    ("b" * 40, None, False),
])
def test_native_import_prepares_once_and_checks_what_the_import_mapped(
    tmp_path, monkeypatch, gpu_source, sdk_source, valid,
):
    """Guards: gpu._native verifies the library bytes before the import and the loaded closure after it."""
    import json
    import sys
    import sysconfig
    gpu = load("gpu")
    monkeypatch.setattr(gpu, "__file__", str(tmp_path / "gpu.py"))
    gpu.__package__ = "gpu_runtime_fixture"
    binary = tmp_path / ("_gpu_csr" + sysconfig.get_config_var("EXT_SUFFIX"))
    core_binary = tmp_path / "_radia_pybind.pyd"
    for path in (binary, core_binary):
        path.write_bytes(b"fixture " + path.name.encode())
        Path(str(path) + ".build.json").write_text(json.dumps({
            "schema": "radia.native-build-provenance.v1", "source_commit": "a" * 40, "source_dirty": False,
            "binary_name": path.name, "binary_sha256": hashlib.sha256(path.read_bytes()).hexdigest()}))
    gpu_receipt = Path(str(binary) + ".build.json")
    record = json.loads(gpu_receipt.read_text())
    record["source_commit"] = gpu_source
    if sdk_source is not None:
        record["cpu_sdk_source_commit"] = sdk_source
    gpu_receipt.write_text(json.dumps(record))
    core = SimpleNamespace(__file__=str(core_binary))
    monkeypatch.setitem(sys.modules, "radia", SimpleNamespace(_radia_pybind=core))
    monkeypatch.setitem(sys.modules, "radia._radia_pybind", core)
    calls, native = [], SimpleNamespace()

    def prepare():
        calls.append("prepare")
        monkeypatch.setitem(sys.modules, "gpu_runtime_fixture._gpu_csr", native)

    def check():
        assert sys.modules["gpu_runtime_fixture._gpu_csr"] is native
        calls.append("check")

    monkeypatch.setitem(sys.modules, "gpu_runtime_fixture", SimpleNamespace(__path__=[]))
    monkeypatch.setitem(sys.modules, "gpu_runtime_fixture._cuda_runtime",
                        SimpleNamespace(prepare_cuda_runtime=prepare, check_loaded_cuda_runtime=check))
    if valid:
        assert gpu._native("_gpu_csr") is native
        assert calls == ["prepare", "check"], calls
    else:
        with pytest.raises(ImportError, match="source revisions differ"):
            gpu._native("_gpu_csr")
        assert calls == []



def test_public_build_receipt_excludes_private_admission_and_commands(tmp_path, monkeypatch):
    import json
    import sys
    spec = importlib.util.spec_from_file_location("gpu_receipt_builder", ROOT / "packages/radia-gpu/build_python_gpu.py")
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    out, matlab = tmp_path / "output", tmp_path / "private-matlab-location"
    for relative in ("sys/cuda/win64/cuda/bin/nvcc.exe", "sys/cuda/win64/cuda/bin/nvcc.profile",
                     "sys/cuda/win64/cuda/nvvm/bin/cicc.exe", "bin/win64/libdevice.10.bc",
                     "sys/cuda/win64/cuda/include/cuda.h"):
        fixture = matlab / relative
        fixture.parent.mkdir(parents=True, exist_ok=True)
        fixture.write_bytes(b"#define CUDA_VERSION 12080\n" if relative.endswith("cuda.h") else b"non-executable SDK input")
    admission = tmp_path / "private-admission.json"
    admission.write_text('{"private_secret":"do-not-publish"}')
    sha = "a" * 40
    monkeypatch.setattr(builder, "identity", lambda: sha)
    monkeypatch.setattr(builder, "admission", lambda *_: {"private_secret": "do-not-publish"})
    monkeypatch.setattr(builder.platform, "system", lambda: "Windows")
    monkeypatch.setattr(builder, "check_toolchain", lambda root, *_: (root / "bin/nvcc.exe", "release 12.8, V12.8.61", "MSVC14.44"))
    package = tmp_path / "nanobind"
    for relative in ("include/nanobind/nanobind.h", "src/nb_combined.cpp", "ext/robin_map/include/tsl/robin_map.h"):
        (package / relative).parent.mkdir(parents=True, exist_ok=True)
        (package / relative).write_bytes(b"synthetic binding source")
    monkeypatch.setitem(sys.modules, "nanobind", SimpleNamespace(__file__=str(package / "__init__.py")))
    monkeypatch.setattr(builder.metadata, "version", {"nanobind": "3.1.0"}.__getitem__)
    monkeypatch.setattr(builder, "verify_sdk", lambda: None)
    monkeypatch.setattr(builder, "verify_windows_fork", lambda: {})
    monkeypatch.setattr(builder, "cpu_sdk", lambda *_: (ROOT / "src/core", {}))
    def compile_fixture(command, output, label, commands):
        if any(str(item).startswith("-gencode=") for item in command):
            assert [item for item in command if str(item).startswith("-gencode=")] == [
                *(f"-gencode=arch=compute_{arch},code=sm_{arch}"
                  for arch in ("75", "80", "86", "89", "90", "100", "120")),
                "-gencode=arch=compute_75,code=compute_75",
            ]
        commands.append(list(map(str, command)))
        for item in command:
            if str(item).startswith("/OUT:"):
                Path(str(item)[5:]).write_bytes(b"synthetic non-executable payload")
    monkeypatch.setattr(builder, "execute", compile_fixture)
    monkeypatch.setattr(sys, "argv", ["build_python_gpu.py", "--cuda-root", str(matlab / "sys/cuda/win64/cuda"),
                        "--matlab-root", str(matlab), "--host-compiler", str(tmp_path / "cl.exe"),
                        "--architectures", "75", "80", "86", "89", "90", "100", "120", "--output", str(out), "--admission", str(admission),
                        "--admission-sha256", builder.sha(admission), "--components",
                        "_gpu_csr", "_gpu_resident_amg", "_gpu_ams"])
    builder.main()
    receipts = list(out.glob("*.build.json"))
    assert len(receipts) == 3
    for receipt in receipts:
        record = json.loads(receipt.read_text())
        assert record["ptx_architectures"] == ["75"]
        assert "admission" not in record and "commands" not in record
        assert "do-not-publish" not in receipt.read_text()
        assert str(matlab) not in receipt.read_text()
        private = Path(str(receipt).removesuffix(".build.json") + ".private-build.json")
        assert record["private_receipt_sha256"] == builder.sha(private)
        assert "do-not-publish" in private.read_text()
        sdk_identity = json.loads(private.read_text())["cuda_sdk_identity"]
        assert sdk_identity["files"]["libdevice"]["path"] == str(matlab / "bin/win64/libdevice.10.bc")
    assert "do-not-publish" in (out / "admission-private.json").read_text()


@pytest.mark.parametrize("result", [
    ([2.], {"backend": "cpu"}),
    ([99.], {"backend": "gpu", "true_relative_residual": 0.}),
])
def test_resident_amg_rejects_backend_and_false_native_residual(monkeypatch, result):
    import numpy as np
    gpu = load("gpu")
    class Native:
        def solve(self, *args):
            return np.array(result[0]), result[1]
        def close(self):
            pass
    monkeypatch.setattr(gpu, "_native", lambda _: SimpleNamespace(Resident=lambda *_: Native()))
    values = np.array([1.])
    levels = [{"a": {"n": 1, "m": 1, "row": np.array([0, 1], dtype=np.int32),
                      "col": np.array([0], dtype=np.int32), "val": values}}]
    with gpu.ResidentAMG(levels, None, backend="gpu") as context:
        values[:] = 2. / 99.  # Caller mutation must not change the reference equation.
        with pytest.raises(RuntimeError, match="backend|residual"):
            context.Solve(np.array([2.]))


def test_native_core_receipt_missing_raises_import_error(tmp_path, monkeypatch):
    import sys
    import sysconfig
    gpu = load("gpu")
    monkeypatch.setattr(gpu, "__file__", str(tmp_path / "gpu.py"))
    binary = tmp_path / ("_gpu_csr" + sysconfig.get_config_var("EXT_SUFFIX"))
    binary.write_bytes(b"fixture")
    Path(str(binary) + ".build.json").write_text("{}")
    core = SimpleNamespace(__file__=str(tmp_path / "_radia_pybind.pyd"))
    monkeypatch.setitem(sys.modules, "radia", SimpleNamespace(_radia_pybind=core))
    monkeypatch.setitem(sys.modules, "radia._radia_pybind", core)
    with pytest.raises(ImportError, match="CPU artifact build provenance"):
        gpu._native("_gpu_csr")


PACKAGE = ROOT / "packages/radia-gpu"
MANIFEST = PACKAGE / "agreement_routes.json"


def test_every_shipped_module_has_an_agreement_or_explicit_exclusion(monkeypatch):
    import ast
    import json

    monkeypatch.syspath_prepend(str(ROOT / "tools"))
    from python_gpu_payload import COMPONENTS, LINUX_PEEC_COMPONENTS

    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    assert manifest["schema"] == 1
    routes = manifest["routes"]
    assert len({route["route"] for route in routes}) == len(routes)
    assert {route["module"] for route in routes} == {
        name for name, *_ in (*COMPONENTS, *LINUX_PEEC_COMPONENTS)
    }
    for route in routes:
        assert route["entry"] and route["cpu_oracle"]
        if "excluded" in route:
            assert route["excluded"] and "pytest_node" not in route
            continue
        # The agreement lane runs on Windows and accepts no skip.
        assert route["module"] in {name for name, *_ in COMPONENTS}, route["route"]
        filename, node = route["pytest_node"].split("::")
        test_path = (ROOT / filename).resolve()
        test_roots = (ROOT / "tests", ROOT / "packages/radia-gpu/tests")
        assert any(test_path.is_relative_to(directory) for directory in test_roots), filename
        assert route["criterion"] and route["enable_env"].startswith("RADIA_")
        tree = ast.parse((ROOT / filename).read_text(encoding="utf-8"))
        functions = {item.name: item for item in tree.body if isinstance(item, ast.FunctionDef)}
        name, bracket, _ = node.partition("[")
        assert name in functions, node
        # The lane compares reported node ids one by one, so each case needs its own route.
        parametrized = any(isinstance(item, ast.Attribute) and item.attr == "parametrize"
                           for decorator in functions[name].decorator_list for item in ast.walk(decorator))
        assert bracket or not parametrized, f"register each parametrized case of {node}"


def test_every_exported_solver_or_setup_has_a_route():
    import ast
    import json
    import re

    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    entries = " ".join(route["entry"] for route in manifest["routes"])
    for name in ("gpu", "hdiv_gpu"):
        tree = ast.parse((PACKAGE / f"src/radia_gpu/{name}.py").read_text(encoding="utf-8"))
        exports = next(ast.literal_eval(item.value) for item in tree.body
                       if isinstance(item, ast.Assign) and
                       any(isinstance(target, ast.Name) and target.id == "__all__" for target in item.targets))
        assert all(re.search(rf"\b{name}\.{symbol}\b", entries) for symbol in exports)


def test_prepared_solver_numeric_methods_have_coverage_records():
    import ast
    import json

    manifest = json.loads(MANIFEST.read_text(encoding="utf-8"))
    entries = " ".join(route["entry"] for route in manifest["routes"])
    non_numeric = {"Close", "GetStatistics", "Ledger"}
    classes = {
        "hdiv_gpu": ("PreparedHDivLinear", "PreparedHDivNonlinear"),
        "fem_gpu": ("DeviceSystem",),
        "gpu": ("ResidentAMG",),
    }
    for module, names in classes.items():
        tree = ast.parse((PACKAGE / f"src/radia_gpu/{module}.py").read_text(encoding="utf-8"))
        for cls in (item for item in tree.body if isinstance(item, ast.ClassDef) and item.name in names):
            for item in cls.body:
                if isinstance(item, ast.FunctionDef) and item.name[0].isupper() and item.name not in non_numeric:
                    assert f"{module}.{cls.name}.{item.name}" in entries
