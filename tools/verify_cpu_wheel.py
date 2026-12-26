"""Reject GPU/product integration payloads in the independently released CPU wheel."""
from __future__ import annotations

import argparse
from email.parser import Parser
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import os
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile


# Retired circuit-simulator integration packages, under their original
# names (a short vendor prefix before "spice") and the neutral name spicesim
# they carry in the published history. The CPU package has no such module.
CIRCUIT_SIMULATOR_PACKAGE = re.compile(r'(?:py)?[a-z]{0,3}spice(?:sim)?')


CUDA_FRONTENDS = {"_cuda_runtime", "_cuda_runtime_windows", "gpu", "fem_gpu", "hdiv_gpu", "peec_bem_gpu"}
CUDA_LIBRARY = re.compile(
    rb"(?:lib)?(?:nvcuda|cuda(?:rt)?|cublas(?:lt)?|cusolver|cusparse|cudss|nvrtc|nvjitlink|cufft|curand|cudnn)"
    rb"[_0-9]*\.(?:dll|so)(?:\.[0-9.]+)?\b", re.IGNORECASE)


def cuda_member(name):
    member = PurePosixPath(name.lower())
    return (
        member.suffix in {".ptx", ".cubin", ".fatbin", ".cu", ".cuh"}
        or bool(CUDA_LIBRARY.fullmatch(member.name.encode()))
        or (member.parts and member.parts[0] == "radia" and (
            member.parts[:2] == ("radia", "_gpu") or member.stem in CUDA_FRONTENDS
            or bool(re.match(r"^_(gpu_|hdiv_cuda|fem_cuda|peec_(?:fin|hacapk|bem)_cuda)", member.name))))
    )


def cuda_metadata(line):
    line = line.lower()
    return line == "provides-extra: gpu" or (
        line.startswith("requires-dist:") and
        (re.match(r"requires-dist:\s*nvidia[-_.]", line) or re.search(r"\bextra\s*==\s*['\"]gpu['\"]", line))
    )


def strip_cuda(path):
    """Repack an owned release wheel and regenerate its RECORD."""
    with TemporaryDirectory(dir=path.parent) as temp:
        root = Path(temp)
        subprocess.run([sys.executable, "-m", "wheel", "unpack", str(path),
                        "--dest", str(root)], check=True)
        unpacked, = root.iterdir()
        metadata, = unpacked.glob("*.dist-info/METADATA")
        header, separator, body = metadata.read_text(encoding="utf-8").partition("\n\n")
        clean = "\n".join(line for line in header.splitlines() if not cuda_metadata(line))
        metadata.write_text(clean + separator + body, encoding="utf-8", newline="\n")
        for file in unpacked.rglob("*"):
            if file.is_file() and cuda_member(file.relative_to(unpacked).as_posix()):
                file.unlink()
        subprocess.run([sys.executable, "-m", "wheel", "pack", str(unpacked),
                        "--dest-dir", str(root)], check=True)
        repacked = root / path.name
        verify(repacked, cuda_free=True)
        os.replace(repacked, path)


def verify_import(*, bundled_gpu=False):
    import importlib.metadata
    import importlib.util
    class RejectGPUImport:
        def find_spec(self, fullname, path=None, target=None):
            if fullname == "radia._gpu" or fullname.startswith("radia._gpu."):
                raise AssertionError(f"CPU import attempted to load {fullname}")
            return None

    guard = RejectGPUImport()
    sys.meta_path.insert(0, guard)
    try:
        import radia
        from radia.fin_volume import SolveFinVolumeGraphicsProcessingUnit
        # Classic CPU construction and field evaluation exercise the installed native module.
        source = radia.MagnetBox([0, 0, 0], [1, 1, 1], [0, 0, 1])
        radia.Field(source, "bz", [0, 0, 2])
    finally:
        sys.meta_path.remove(guard)

    if not Path(radia.__file__).resolve().is_relative_to(Path(sys.prefix).resolve()):
        raise ValueError("Radia import is outside the wheel environment")
    if any(importlib.util.find_spec(f"radia.{name}") for name in CUDA_FRONTENDS):
        raise ValueError("CUDA frontend or loader is importable from the CPU environment")
    if any(d.metadata["Name"].lower().startswith("nvidia-") for d in importlib.metadata.distributions()):
        raise ValueError("The CPU import test environment contains CUDA runtime distributions")

    try:
        SolveFinVolumeGraphicsProcessingUnit(None, frequency=1.0, sigma=1.0, current_A=1.0)
    except RuntimeError as error:
        expected = "Install radia[gpu] for the exact CUDA runtime" if bundled_gpu else "This Radia wheel does not contain GPU parts"
        if str(error) != expected:
            raise
    else:
        raise ValueError("An explicit GPU request did not fail on the CPU wheel")



def verify_hddm_payload(names, suffix):
    names = set(names)
    metadata, = (name for name in names if name.endswith(".dist-info/METADATA"))
    licenses = metadata.removesuffix("METADATA") + "licenses/"
    required = {f"radia/hddm{suffix}", "radia/hddm.pyi",
                licenses + "LICENSE-APACHE-2.0", licenses + "THIRD_PARTY_NOTICES.md",
                licenses + "src/cubit_to_netgen/LICENSE"}
    if missing := required - names:
        raise ValueError("Missing HDDM wheel content: " + ", ".join(sorted(missing)))


def verify(path: Path, *, cuda_free=False, bundled_gpu=False, source_sha=None) -> dict:
    with zipfile.ZipFile(path) as archive:
        names = archive.namelist()
        if len(names) != len(set(names)):
            raise ValueError("Duplicate wheel archive member")
        metadata_paths = [name for name in names if name.endswith('.dist-info/METADATA')]
        if len(metadata_paths) != 1:
            raise ValueError('Expected exactly one CPU distribution metadata record')
        metadata = Parser().parsestr(archive.read(metadata_paths[0]).decode('utf-8'))
        if metadata['Name'] != 'radia':
            raise ValueError('CPU wheel must be the radia distribution')
        forbidden = []
        retired_equation = []
        gpu_payloads = []
        for name in names:
            member = PurePosixPath(name.lower())
            if member.parent == PurePosixPath('radia') and re.match(r'^_(gpu_|hdiv_cuda|fem_cuda|peec_(?:fin|hacapk|bem)_cuda)', member.name):
                gpu_payloads.append(name)
            if (member.parts[:2] == ('radia', 'equation')
                    or (member.parent == PurePosixPath('radia')
                        and member.name.startswith('_equation')
                        and member.suffix in {'.pyd', '.so', '.dylib'})):
                retired_equation.append(name)
            if (set(member.parts) & {'matlab', 'simulink', 'radia_simulink'}
                    or member.stem in {'matlab', 'simulink', 'radia_simulink'}
                    or any(CIRCUIT_SIMULATOR_PACKAGE.fullmatch(part)
                           for part in (*member.parent.parts, member.stem))
                    or member.suffix in {'.m', '.mlx', '.slx', '.mdl', '.mexw64',
                                         '.mexa64', '.mexmaci64', '.mexmaca64', '.cu', '.cuh'}
                    or any(suffix.startswith('.mex') for suffix in member.suffixes)
                    or member.name in {'matlab_bridge.py', 'vim_matlab_bridge.py',
                                       'application_interface_manifest.json'}):
                forbidden.append(name)
        for requirement in metadata.get_all('Requires-Dist', []):
            dependency = re.split(r'[\s\[<>=!~;(]', requirement, maxsplit=1)[0]
            dependency = re.sub(r'[-_.]+', '-', dependency).lower()
            if dependency in {'radia-simulink', 'matlab', 'matlabengine', 'matlab-engine-for-python'}:
                forbidden.append('Requires-Dist: ' + requirement)
        if cuda_free:
            cuda = [name for name in names if cuda_member(name)]
            for name in names:
                member = PurePosixPath(name)
                if member.suffix.lower() in {".dll", ".pyd", ".so", ".dylib"} or ".so." in member.name:
                    data = archive.read(name)
                    if CUDA_LIBRARY.search(data) or b".nv_fatbin" in data:
                        cuda.append(name)
            if cuda:
                raise ValueError("CPU wheel contains CUDA content: " + ", ".join(cuda))
        bundled = [name for name in names if name.startswith("radia/_gpu/")]
        if bundled_gpu:
            from python_gpu_payload import MODULES, verify_payload
            if not path.name.endswith("-win_amd64.whl") or path.stat().st_size > 100_000_000:
                raise ValueError("Unexpected bundled Windows wheel platform or size")
            binaries = [name for name in bundled if name.endswith(".pyd")]
            if {PurePosixPath(name).name.split(".")[0] for name in binaries} != set(MODULES) or len(binaries) != len(MODULES):
                raise ValueError("Expected exactly six bundled CUDA modules")
            if "radia/_gpu/__init__.py" not in bundled or any(
                not name.endswith((".py", ".pyd", ".pyd.build.json")) for name in bundled
            ):
                raise ValueError("Unexpected bundled CUDA package contents")
            commits = set()
            for name in binaries:
                record = json.loads(archive.read(name + ".build.json"))
                commit = record.get("source_commit", "")
                verify_payload(PurePosixPath(name).name, archive.read(name), record, commit)
                if source_sha is not None and commit != source_sha:
                    raise ValueError("Bundled CUDA module source differs from the candidate")
                commits.add(commit)
            if len(commits) != 1:
                raise ValueError("Bundled CUDA modules have different source commits")
        elif bundled:
            raise ValueError("CPU wheel contains bundled GPU content")
        if gpu_payloads:
            raise ValueError('CPU wheel contains GPU payload: ' + ', '.join(gpu_payloads))
        if retired_equation:
            raise ValueError('CPU wheel contains retired equation payload: ' + ', '.join(retired_equation))
        if forbidden:
            raise ValueError('CPU wheel contains radia-simulink integration payload: ' + ', '.join(forbidden))
    return dict(passed=True, distribution='radia', version=metadata['Version'],
                gpu_integration_absent=not bundled_gpu, runtime_qualified=False,
                retired_equation_absent=True, files=len(names))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('wheel', type=Path)
    parser.add_argument("--cuda-free", action="store_true")
    parser.add_argument("--strip-cuda", action="store_true")
    parser.add_argument("--bundled-gpu", action="store_true")
    parser.add_argument("--verify-import", action="store_true")
    args = parser.parse_args()
    if args.strip_cuda:
        strip_cuda(args.wheel)
    report = verify(args.wheel, cuda_free=args.cuda_free or args.strip_cuda, bundled_gpu=args.bundled_gpu)
    if args.verify_import:
        verify_import(bundled_gpu=args.bundled_gpu)
        report["runtime_qualified"] = True
        report["cuda_free"] = args.cuda_free or args.strip_cuda
        with args.wheel.open("rb") as stream:
            report["wheel_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
    print(json.dumps(report, indent=2))
