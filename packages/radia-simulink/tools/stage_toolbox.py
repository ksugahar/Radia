"""Seal the staged minimal CPU toolbox payload."""
import hashlib
import json
import re
from pathlib import Path

VERSION = "5.5.3"
RADIA_REQUIREMENT = f"radia=={VERSION}"
MANIFEST = "toolbox-manifest.json"
MEMBERS = {
    "+radia/setup.m",
    "+radia/cuboidField.m",
    "+radia/hFromSegmentsComplex.m",
    "+radia/+simulink/configureFileGeneration.m",
    "radia_fld_sfun.m",
    "radia_mex.mexw64",
    "radia_simulink_library.slx",
    "LICENSE",
    "NOTICE",
    "THIRD_PARTY_NOTICES.md",
    "LICENSE-APACHE-2.0",
    "LICENSE-SPARSESOLV",
    "startWheelMatlabRuntime.m",
}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, data):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(data, stream, indent=2, sort_keys=True)
        stream.write("\n")


def inventory(stage):
    members = set()
    for path in stage.rglob("*"):
        if path.is_symlink() or path.is_junction():
            raise ValueError("Toolbox stage must contain ordinary files and directories")
        if path.is_file():
            members.add(path.relative_to(stage).as_posix())
    return members


def manifest_for(stage, source_sha):
    if not re.fullmatch(r"[0-9a-f]{40}", source_sha):
        raise ValueError("Expected a full source SHA")
    if inventory(stage) - {MANIFEST} != MEMBERS:
        raise ValueError("Stage does not match the minimal CPU toolbox inventory")
    return {
        "schema": "radia.simulink-toolbox-manifest.v2",
        "version": VERSION,
        "radia_requirement": RADIA_REQUIREMENT,
        "matlab_release": "R2026a",
        "source_sha": source_sha,
        "files": {member: digest(stage / member) for member in sorted(MEMBERS)},
    }


def seal(stage, source_sha):
    manifest = manifest_for(stage, source_sha)
    write_json(stage / MANIFEST, manifest)
    return manifest
