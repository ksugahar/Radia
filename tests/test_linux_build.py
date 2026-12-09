"""Source-only contracts for the Linux build route.

Guards: Dependency admission, build-stage failure propagation, artifact hashes,
and clean-source provenance, including parity with the Windows identity helper.
Assumes: Toolchain commands and installed-package metadata are mocked; actual
subprocesses are limited to temporary Git repositories and the PowerShell
provenance helper. No native compilation or numerical acceptance is performed.
"""

from importlib import metadata
import importlib.util
import json
from pathlib import Path
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("linux_builder", ROOT / "tools/build_linux.py")
builder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)


@pytest.mark.parametrize(
    ("machine", "netgen", "ngsolve"),
    [
        ("x86_64", "6.2.2608.post140.dev0", "6.2.2608.post523.dev0"),
        ("x86_64", "6.2.2608.post2000", "6.2.2608.post2000"),
        ("aarch64", "6.2.2608.post2000", "6.2.2608.post2000"),
        ("x86_64", "6.2.2608+radia.e7309812", "6.2.2608+radia.0e9c9710e.cpu"),
        ("aarch64", "6.2.2608+radia.e7309812", "6.2.2608+radia.0e9c9710e.cuda"),
    ],
)
def test_versions_use_platform_sdk_identity_and_reject_mismatch(monkeypatch, machine, netgen, ngsolve):
    pins = {"ngsolve-radia": ngsolve, "netgen-mesher-radia": netgen}

    def installed_version(name):
        if name not in pins:
            raise metadata.PackageNotFoundError(name)
        return pins[name]

    monkeypatch.setattr(builder.sys, "platform", "linux")
    monkeypatch.setattr(builder.platform, "machine", lambda: machine)
    monkeypatch.setattr(metadata, "version", installed_version)
    assert builder.check_versions() == pins
    if ngsolve.endswith(".dev0"):
        pins["netgen-mesher-radia"] = "6.2.2608.post2000"
        with pytest.raises(ImportError, match="post523.dev0"):
            builder.check_versions()
        pins["netgen-mesher-radia"] = netgen
    pins["netgen-mesher"] = "6.2.2608"
    with pytest.raises(ImportError, match="found netgen-mesher=6.2.2608"):
        builder.check_versions()


@pytest.mark.parametrize(("profile", "cc", "cxx", "failure"), [
    (None, "icx", "icpx", "missing-compiler"),
    (None, "icx", "icpx", "wrong-compiler"),
    (None, "icx", "icpx", "configure"),
    (None, "icx", "icpx", "build"),
    (None, "icx", "icpx", "import"),
    (None, "icx", "icpx", None),
    ("t1-gcc-test", "gcc", "g++", None),
])
def test_pipeline_stops_on_failure_and_records_artifacts(tmp_path, monkeypatch, failure, profile, cc, cxx):
    source = tmp_path / "checkout"
    artifacts = source / "src/radia"
    artifacts.mkdir(parents=True)
    artifact = artifacts / "_radia_pybind.so"
    artifact.write_bytes(b"fixture native module")
    mkl = tmp_path / "mkl"
    (mkl / "include").mkdir(parents=True)
    (mkl / "lib").mkdir()
    (mkl / "include/mkl.h").touch()
    (mkl / "lib/libmkl_rt.so").touch()
    monkeypatch.setenv("MKLROOT", str(mkl))
    monkeypatch.setattr(builder.platform, "machine", lambda: "x86_64")
    monkeypatch.delenv("CC", raising=False)
    monkeypatch.delenv("CXX", raising=False)
    monkeypatch.setattr(builder, "ROOT", source)
    monkeypatch.setattr(builder.sys, "platform", "linux")
    monkeypatch.setattr(builder.sys, "version_info", (3, 12))
    monkeypatch.setattr(builder.os, "sched_getaffinity", lambda _: {20}, raising=False)
    monkeypatch.setattr(builder, "check_versions", lambda: {"ngsolve": "6.2.2608"})
    monkeypatch.setattr(builder.shutil, "which", lambda name:
                        None if name == cxx and failure == "missing-compiler" else name)
    commands = []

    def run(command, **kwargs):
        command = list(map(str, command))
        commands.append(command)
        stage = ("configure" if "-S" in command else "build" if "--build" in command
                 else "import" if "-c" in command else "other")
        if stage == failure:
            raise subprocess.CalledProcessError(7, command)
        output = b"diff" if kwargs.get("capture_output") and not kwargs.get("text") else ""
        if "--version" in command:
            output = (f"{command[0]} (GCC) 14.2.1" if profile else
                      "Intel(R) oneAPI DPC++/C++ Compiler 2026.1.0")
        if "--version" in command and failure == "wrong-compiler":
            output = "clang version 20.1.0"
        if "rev-parse" in command:
            output = "a" * 40
        return subprocess.CompletedProcess(command, 0, output, "")

    monkeypatch.setattr(builder, "run", run)
    build = tmp_path / "build"
    args = ["--build-dir", str(build), "--targets", "_radia_pybind"]
    if profile:
        args += ["--profile", profile]
    result = builder.main(args)
    report = json.loads((build / "linux-build.json").read_text())
    assert result == (1 if failure else 0), report
    assert report["passed"] == (failure is None), report
    configured = [c for c in commands if "-S" in c]
    built = [c for c in commands if "--build" in c]
    imported = [c for c in commands if "-c" in c]
    if failure in {"missing-compiler", "wrong-compiler"}:
        assert not configured and not built and not imported, commands
    elif failure == "configure":
        assert configured and not built and not imported, commands
    elif failure == "build":
        assert built and not imported, commands
    else:
        assert imported, commands
    if configured:
        assert f"-DCMAKE_C_COMPILER={cc}" in configured[0], configured
        assert f"-DCMAKE_CXX_COMPILER={cxx}" in configured[0], configured
        assert report["profile"] == (profile or "t1-deploy-intel"), report
    if built:
        assert built[0][-2:] == ["--parallel", "1"], built
    if failure is None:
        import hashlib
        assert report["artifacts"]["_radia_pybind"]["sha256"] == hashlib.sha256(artifact.read_bytes()).hexdigest()
        manifest = json.loads(Path(str(artifact) + ".build.json").read_text())
        assert manifest["source_commit"] == "a" * 40
        assert manifest["binary_sha256"] == report["artifacts"]["_radia_pybind"]["sha256"]
    else:
        assert report["artifacts"] == {}, report


@pytest.mark.parametrize("profile", ["t1-upstream-gcc", "unknown"])
def test_cli_rejects_unknown_and_retired_profiles(tmp_path, capsys, profile):
    with pytest.raises(SystemExit) as error:
        builder.main(["--build-dir", str(tmp_path / "build"), "--profile", profile])
    assert error.value.code == 2
    assert "invalid choice" in capsys.readouterr().err
    assert not (tmp_path / "build").exists()


def test_dirty_source_cannot_receive_acceptance_manifest(tmp_path):
    binary = tmp_path / "native.so"
    binary.write_bytes(b"native")
    assert builder.write_provenance(binary, {"source_dirty": True}) is False
    assert not Path(str(binary) + ".build.json").exists()


def test_source_identity_matches_windows_provenance_helper(tmp_path):
    """Use the existing Windows implementation as an independent contract oracle."""
    import shutil
    if shutil.which("pwsh") is None:
        pytest.skip("PowerShell is needed for the Windows/Linux contract comparison")
    repo = tmp_path / "repo"
    repo.mkdir()
    def git(*args):
        subprocess.run(["git", "-C", str(repo), *args], check=True, capture_output=True)
    git("init")
    git("config", "user.name", "Build Contract Test")
    git("config", "user.email", "test@example.invalid")
    (repo / "source.txt").write_text("original\n", encoding="utf-8")
    git("add", "source.txt")
    git("commit", "-m", "fixture")
    helper = str(ROOT / "tools/native_build_provenance.ps1").replace("'", "''")
    quoted_repo = str(repo).replace("'", "''")
    for content in ("original\n", "changed\n"):
        (repo / "source.txt").write_text(content, encoding="utf-8")
        windows = subprocess.run(
            ["pwsh", "-NoProfile", "-Command",
             f". '{helper}'; Get-NativeBuildSourceIdentity -RepoRoot '{quoted_repo}' | ConvertTo-Json -Compress"],
            check=True, capture_output=True, text=True, encoding="utf-8")
        assert builder.source_identity(repo) == json.loads(windows.stdout)
