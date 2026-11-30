"""Stage only the hash-bound MATLAB toolbox payload described by an A100 build receipt."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import shutil

from check_python_free_toolbox import check_member

REQUIRED = {
    "+radia/setup.m",
    "radia_simulink_library.slx",
}
KINDS = {".m", ".mlx", ".slx", ".mexw64", ".dll", ".txt", ".md", ".json", ".pdf", ".png"}


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stage(receipt_path, output, source_sha):
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    if (
        receipt.get("schema") != "radia.simulink-toolbox-native.v1"
        or receipt.get("source_sha") != source_sha
        or not re.fullmatch(r"[0-9a-f]{40}", receipt.get("radia_sha", ""))
        or receipt.get("matlab_release") != "R2026a"
        or receipt.get("cuda") != "12.8"
        or not re.fullmatch(r"[0-9]+\.[0-9]+\.[0-9]+", receipt.get("version", ""))
    ):
        raise ValueError("Expected an exact-source R2026a/CUDA 12.8 A100 native receipt")
    files = receipt["files"]
    if not REQUIRED <= files.keys():
        raise ValueError("MATLAB entry points or library missing")
    mex = [name for name in files if name.lower().endswith(".mexw64")]
    dlls = [name for name in files if name.lower().endswith(".dll")]
    if len(mex) != 1 or not dlls:
        raise ValueError("Expected the shared CPU/CUDA MEX and fork SDK DLLs")

    payload = (receipt_path.parent / "payload").resolve(strict=True)
    validated = []
    seen = set()
    for name, expected in files.items():
        rel = PurePosixPath(name)
        if (
            rel.as_posix() != name or rel.is_absolute() or ".." in rel.parts
            or any(re.fullmatch(r"[A-Za-z0-9_+.-]+", part) is None for part in rel.parts)
            or rel.suffix.lower() not in KINDS or name.casefold() in seen
            or rel.name.casefold().startswith(("python", "cudart", "cublas", "cusolver", "cusparse"))
            or rel.name.casefold() in {"toolbox-manifest.json", "python_api_parity_manifest.json"}
        ):
            raise ValueError(f"Unexpected toolbox member: {name}")
        seen.add(name.casefold())
        path = payload.joinpath(*rel.parts)
        if not path.resolve(strict=True).is_relative_to(payload) or digest(path) != expected:
            raise ValueError(f"Native payload digest or path mismatch: {name}")
        check_member(name, path.read_bytes())
        validated.append((path, rel, expected))

    output.mkdir(parents=True, exist_ok=False)
    for source, rel, expected in validated:
        target = output.joinpath(*rel.parts)
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)
        if digest(target) != expected:
            raise ValueError(f"Staged payload digest mismatch: {rel}")
    manifest = {
        "schema": "radia.simulink-toolbox-manifest.v1",
        "source_sha": source_sha,
        "radia_sha": receipt["radia_sha"],
        "matlab_release": receipt["matlab_release"],
        "cuda": receipt["cuda"],
        "version": receipt["version"],
        "native_receipt_sha256": digest(receipt_path),
        "files": files,
    }
    (output / "toolbox-manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print(receipt["version"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native-receipt", type=Path, required=True)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--source-sha", required=True)
    args = parser.parse_args()
    stage(args.native_receipt, args.stage, args.source_sha)


if __name__ == "__main__":
    main()
