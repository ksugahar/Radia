"""Release-wheel guards for local native backup artifacts."""

from pathlib import Path
import sys
import tomllib
import pytest


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('foreign', [
    'radia/matlab/entry.py', 'radia/simulink/entry.py', 'radia/spicesim/entry.py',
    'radia_simulink/__init__.py', 'radia/spicesim.py', 'radia/matlab_bridge.py',
    # Original-shape names of the retired circuit-simulator package.
    'radia/xyspice/entry.py', 'radia/xyspice.py', 'radia/pyxyspice/__init__.py',
    'radia/kernel.m', 'radia/model.slx', 'radia/kernel.mexw64',
    'radia/kernel.mexw64.build.json', 'radia/kernel.cu',
    'radia/panels/application_interface_manifest.json',
    'Requires-Dist: radia-simulink>=0.1.0', 'Requires-Dist: matlabengine; extra == "matlab"',
    'radia/equation/__init__.py', 'radia/_equation.cp312-win_amd64.pyd',
    'radia/_equation.cpython-312-x86_64-linux-gnu.so',
])
def test_cpu_wheel_rejects_foreign_product_payloads(tmp_path, foreign):
    import importlib.util
    import zipfile

    spec = importlib.util.spec_from_file_location('cpu_wheel_guard', ROOT/'tools/verify_cpu_wheel.py')
    guard = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(guard)
    wheel = tmp_path/'radia-5.3.1-py3-none-any.whl'
    metadata = 'Metadata-Version: 2.1\nName: radia\nVersion: 5.3.1\nRequires-Dist: ngsolve==6.2.2607\n'

    def write(candidate=None):
        with zipfile.ZipFile(wheel, 'w') as archive:
            archive.writestr('radia/__init__.py', '# CPU package')
            extra = candidate + '\n' if candidate and candidate.startswith('Requires-Dist:') else ''
            archive.writestr('radia-5.3.1.dist-info/METADATA', metadata + extra)
            if candidate and not extra:
                archive.writestr(candidate, 'foreign payload')

    write()
    assert guard.verify(wheel)['gpu_integration_absent'] is True
    write(foreign)
    expected = ('retired equation payload' if foreign.startswith(('radia/equation/', 'radia/_equation'))
                else 'radia-simulink integration payload')
    with pytest.raises(ValueError, match=expected):
        guard.verify(wheel)


def test_coil_builder_dependency_is_available_without_extras():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    assert "scipy>=1.12" in config["project"]["dependencies"]


def test_radia_wheel_excludes_native_backup_files():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    excluded = set(
        config["tool"]["setuptools"]["exclude-package-data"]["radia"]
    )
    assert {
        "*.locked-old.pyd",
        "*.lockedold.pyd",
        "*.pre_*.pyd",
        "*.backup*.pyd",
    } <= excluded


def test_sdist_manifest_excludes_retired_and_backup_payloads():
    from setuptools._distutils.filelist import FileList

    kept = {
        str(Path("src/radia/_radia_pybind.pyd")),
        str(Path("src/radia/radia_motor_rom.dll")),
        str(Path("src/radia/panels/cubit_toolbar/icons/export.svg")),
    }
    excluded = {
        str(Path("src/radia/_equation.pyd")),
        str(Path("src/radia/_equation.cpython-312-x86_64-linux-gnu.so")),
        str(Path("src/radia/equation/__init__.py")),
        str(Path("src/radia/_radia_pybind.locked-old.pyd")),
        str(Path("src/radia/_radia_pybind.lockedold.pyd")),
        str(Path("src/radia/_radia_pybind.pre_release.pyd")),
        str(Path("src/radia/_radia_pybind.backup1.pyd")),
        str(Path("examples/retired.py")),
        str(Path("examples/cubit/retired.vol")),
    }
    files = FileList()
    files.set_allfiles(sorted(kept | excluded))
    # Also cover files found before MANIFEST.in processing (e.g. cached lists).
    files.files = sorted(kept | excluded)
    for line in (ROOT / "MANIFEST.in").read_text(encoding="utf-8").splitlines():
        if line.strip() and not line.lstrip().startswith("#"):
            files.process_template_line(line)
    assert kept <= set(files.files)
    assert not excluded.intersection(files.files)


def test_mkl_is_external_but_the_radia_owned_motor_abi_is_documented():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    policies = (ROOT / "AGENTS.md").read_text(encoding="utf-8")

    from packaging.requirements import Requirement
    requirements = {r.name: r for r in map(Requirement, config["project"]["dependencies"])}
    mkl = requirements["mkl"]
    assert str(mkl.specifier) == "<2027,>=2026"
    assert mkl.marker.evaluate({"platform_machine": "AMD64"})
    assert not mkl.marker.evaluate({"platform_machine": "aarch64"})
    assert not requirements["intel-cmplr-lib-rt"].marker.evaluate({"platform_machine": "aarch64"})
    assert "mkl>=2024.2.0" not in policies
    assert "radia_motor_rom.dll" in policies
    assert "no third-party DLLs" in policies


def test_ci_native_artifact_excludes_backups_and_pre_push_does_not_upload():
    hook = (ROOT / "tools" / "git-hooks" / "pre-push").read_text(
        encoding="utf-8"
    )
    workflow = (ROOT / ".github" / "workflows" / "build-test.yml").read_text(
        encoding="utf-8"
    )
    assert "upload_release_asset.py" not in hook
    # The CPU native artifact is the directory written by ci_cpu_natives record,
    # which skips backup copies; check that behaviour rather than glob text.
    assert "ci_cpu_natives.py record" in workflow
    import importlib.util
    import tempfile
    spec = importlib.util.spec_from_file_location("ci_cpu_natives", ROOT / "tools" / "ci_cpu_natives.py")
    natives = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(natives)
    import hashlib
    import json
    sha = "a" * 40
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "src"
        src.mkdir()
        (src / "_radia_pybind.pyd").write_bytes(b"core")
        (src / "_radia_pybind.pyd.build.json").write_text(json.dumps(
            {"source_commit": sha, "source_dirty": False,
             "binary_sha256": hashlib.sha256(b"core").hexdigest()}), encoding="utf-8")
        (src / "radia_motor_rom.dll").write_bytes(b"rom")
        for name in ("_radia_pybind.locked-old.pyd", "_radia_pybind.lockedold.pyd",
                     "_radia_pybind.pre_20260716.pyd", "_radia_pybind.backup1.pyd"):
            (src / name).write_bytes(b"old")
        manifest = natives.record(src, Path(tmp) / "out", sha)
        recorded = sorted(entry["name"] for entry in manifest["files"])
        assert recorded == ["_radia_pybind.pyd", "_radia_pybind.pyd.build.json",
                            "radia_motor_rom.dll"], recorded


def test_retired_notebook_workbenches_are_absent_from_source():
    retired = {
        "notebook_workbench.py",
        "ih_notebook.py",
        "motor_notebook.py",
        "pcb_notebook.py",
        "streamfunction_notebook.py",
    }
    present = sorted(
        name for name in retired if (ROOT / "src" / "radia" / name).exists()
    )
    assert present == []


def test_wheel_does_not_package_generated_application_results():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    package_data = set(config["tool"]["setuptools"]["package-data"]["radia"])

    assert "panels/samples/*.sol" not in package_data
    assert "panels/samples/*.json" not in package_data


def test_retired_desktop_viewer_is_not_packaged():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    scripts = config["project"].get("scripts", {})
    gui_scripts = config["project"].get("gui-scripts", {})
    optional = config["project"]["optional-dependencies"]

    assert "radia-vol-viewer" not in scripts
    assert "radia-vol-viewer-gui" not in gui_scripts
    assert not (ROOT / "src" / "radia" / "tools" / "vol_sol_viewer.py").exists()
    assert all("pyvista" not in requirement.lower() for requirement in optional["viz"])
    assert all("pyvista" not in requirement.lower() for requirement in optional["dev"])


def test_mcp_sdk_belongs_to_independent_mcp_distribution():
    config = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    project = config["project"]
    optional = project["optional-dependencies"]

    assert all(not requirement.lower().startswith("mcp") for requirement in project["dependencies"])
    assert "mcp" not in optional
    assert all(not requirement.lower().startswith("mcp") for requirement in optional["test"])


@pytest.mark.skipif(sys.platform != "win32", reason="exercises the Windows wheel builder")
def test_repack_regenerates_record_after_metadata_edits(tmp_path):
    import base64
    import csv
    import hashlib
    import io
    import shutil
    import subprocess
    import zipfile
    import os
    import sys

    source = tmp_path / "unpacked"
    metadata = source / "probe-1.0.dist-info"
    metadata.mkdir(parents=True)
    (source / "probe.py").write_text("value = 1\n")
    (metadata / "METADATA").write_text("Metadata-Version: 2.1\nName: probe\nVersion: 1.0\n")
    (metadata / "WHEEL").write_text("Wheel-Version: 1.0\nRoot-Is-Purelib: false\nTag: cp312-cp312-win_amd64\n")
    (metadata / "RECORD").write_text("probe-1.0.dist-info/WHEEL,sha256=stale,1\nremoved.dll,sha256=stale,1\n")
    destination = tmp_path / "dist"
    destination.mkdir()
    wheel = destination / "probe-1.0-cp312-cp312-win_amd64.whl"
    script = (ROOT / "Build_Wheel.ps1").read_text(encoding="utf-8")
    block = script.split("    # Repack with wheel", 1)[1].split("    # Cleanup", 1)[0]
    block = "# Repack with wheel" + block
    def quote(path):
        return "'" + str(path).replace("'", "''") + "'"
    command = "$TempDir=" + quote(source) + "; $DistDir=" + quote(destination) + "; $NewWheelPath=" + quote(wheel) + ";\n" + block
    shell = shutil.which("pwsh")
    assert shell, "PowerShell is required to check the wheel builder"
    environment = dict(os.environ)
    # conftest may prepend a mesh tool's embedded Python for its own tests.
    # This wheel-builder test must use the interpreter running the test suite.
    environment["PATH"] = str(Path(sys.executable).parent) + os.pathsep + environment["PATH"]
    result = subprocess.run([shell, "-NoProfile", "-Command", command],
                            capture_output=True, text=True, env=environment)
    assert result.returncode == 0, (
        f"Wheel repack failed (exit {result.returncode}).\n"
        f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    )
    with zipfile.ZipFile(wheel) as archive:
        rows = list(csv.reader(io.StringIO(archive.read("probe-1.0.dist-info/RECORD").decode())))
        assert "removed.dll" not in {row[0] for row in rows}
        for name, digest, size in rows:
            if name.endswith("/RECORD"):
                assert digest == size == ""
                continue
            data = archive.read(name)
            expected = base64.urlsafe_b64encode(hashlib.sha256(data).digest()).rstrip(b"=").decode()
            assert digest == "sha256=" + expected
            assert int(size) == len(data)


def test_raw_native_distribution_is_not_pure(tmp_path):
    import runpy
    from unittest.mock import patch
    from setuptools.command.bdist_wheel import bdist_wheel

    with patch('setuptools.setup') as setup:
        runpy.run_path(str(ROOT / 'setup.py'))
    distribution = setup.call_args.kwargs['distclass']()
    assert distribution.has_ext_modules()
    command = bdist_wheel(distribution)
    command.dist_dir = str(tmp_path)
    command.ensure_finalized()
    assert command.root_is_pure is False
    import warnings
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Config variable.*is unset", category=RuntimeWarning)
        python, abi, platform = command.get_tag()
    assert python != 'py3' and abi != 'none' and platform != 'any'


@pytest.mark.parametrize('member', ['radia/lanczos_reduction.py', 'radia/spice_export.py'])
def test_cpu_wheel_keeps_generic_spice_export_modules(tmp_path, member):
    import importlib.util
    import zipfile

    spec = importlib.util.spec_from_file_location('cpu_wheel_guard', ROOT/'tools/verify_cpu_wheel.py')
    guard = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(guard)
    wheel = tmp_path/'radia-5.3.1-py3-none-any.whl'
    with zipfile.ZipFile(wheel, 'w') as archive:
        archive.writestr('radia/__init__.py', '# CPU package')
        archive.writestr('radia-5.3.1.dist-info/METADATA', 'Metadata-Version: 2.1\nName: radia\nVersion: 5.3.1\n')
        archive.writestr(member, '# generic export')
    assert guard.verify(wheel)['gpu_integration_absent'] is True


def test_cpu_release_repack_removes_cuda_and_preserves_cpu_payload(tmp_path):
    import importlib.util
    import subprocess
    from zipfile import ZipFile

    spec = importlib.util.spec_from_file_location("cpu_wheel_guard", ROOT / "tools/verify_cpu_wheel.py")
    guard = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(guard)
    unpacked = tmp_path / "radia"
    package = unpacked / "radia"
    package.mkdir(parents=True)
    (package / "__init__.py").write_text("# CPU", encoding="utf-8")
    (package / "_cuda_runtime.py").write_text("# loader", encoding="utf-8")
    (package / "_gpu_csr.so").write_bytes(b"CUDA")
    (package / "kernels.ptx").write_bytes(b"CUDA")
    metadata = unpacked / "radia-5.5.1.dist-info"
    metadata.mkdir()
    (metadata / "METADATA").write_text(
        'Metadata-Version: 2.1\nName: radia\nVersion: 5.5.1\n'
        'Provides-Extra: gpu\nRequires-Dist: nvidia-cuda-runtime-cu12; extra == "gpu"\n',
        encoding="utf-8")
    (metadata / "WHEEL").write_text("Wheel-Version: 1.0\nTag: cp312-cp312-win_amd64\n", encoding="utf-8")
    subprocess.run([sys.executable, "-m", "wheel", "pack", str(unpacked), "-d", str(tmp_path)], check=True)
    wheel, = tmp_path.glob("*.whl")
    with pytest.raises(ValueError, match="CUDA content"):
        guard.verify(wheel, cuda_free=True)
    guard.strip_cuda(wheel)
    assert guard.verify(wheel, cuda_free=True)["passed"]
    with ZipFile(wheel) as archive:
        assert archive.read("radia/__init__.py") == b"# CPU"
        record, = [name for name in archive.namelist() if name.endswith(".dist-info/RECORD")]
        assert b"_cuda_runtime" not in archive.read(record)


def test_cpu_release_rejects_cuda_linked_native_module(tmp_path):
    import importlib.util
    from zipfile import ZipFile

    spec = importlib.util.spec_from_file_location("cpu_wheel_guard", ROOT / "tools/verify_cpu_wheel.py")
    guard = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(guard)
    wheel = tmp_path / "radia-5.5.1-cp312-cp312-manylinux_2_28_x86_64.whl"
    with ZipFile(wheel, "w") as archive:
        archive.writestr("radia-5.5.1.dist-info/METADATA", "Name: radia\nVersion: 5.5.1\n")
        archive.writestr("radia/_radia_pybind.so", b"\x00libcudart.so.12\x00")
    with pytest.raises(ValueError, match="CUDA content.*_radia_pybind"):
        guard.verify(wheel, cuda_free=True)


def test_cpu_wheel_top_level(tmp_path, monkeypatch):
    """Guards: CPU wheel installs a single top-level Python package."""
    import os
    import shutil
    import subprocess
    from zipfile import ZipFile

    candidate = os.environ.get("RADIA_WHEEL_UNDER_TEST")
    if candidate:
        wheel = Path(candidate)
    else:
        project = tmp_path / "project"
        shutil.copytree(ROOT / "src", project / "src", ignore=shutil.ignore_patterns(
            "*.egg-info", "__pycache__", "*.pyd", "*.so", "*.dll", "*.dylib"))
        for name in ("pyproject.toml", "setup.py", "MANIFEST.in", "README.md",
                     "LICENSE", "NOTICE", "LICENSE-APACHE-2.0", "THIRD_PARTY_NOTICES.md"):
            shutil.copyfile(ROOT / name, project / name)
        monkeypatch.setenv("PYTHONDONTWRITEBYTECODE", "1")
        result = subprocess.run(
            [sys.executable, "setup.py", "bdist_wheel"], cwd=project,
            capture_output=True, text=True, timeout=90,
        )
        assert result.returncode == 0, result.stdout + result.stderr
        (wheel,) = (project / "dist").glob("*.whl")

    with ZipFile(wheel) as archive:
        members = set(archive.namelist())
    distribution = "-".join(wheel.name.split("-")[:2])
    assert {name.split("/", 1)[0] for name in members} == {
        "radia", f"{distribution}.data", f"{distribution}.dist-info",
    }
    assert f"{distribution}.dist-info/licenses/src/ext/ams/LICENSE" in members
