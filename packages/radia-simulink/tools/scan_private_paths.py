"""Reject embedded build paths without printing matching strings or member names."""

import argparse
import io
import json
import os
import re
import zipfile
from collections import Counter
from pathlib import Path

PATTERNS = {
    "drive_absolute": rb"(?<![a-z0-9])(?:[a-z]:[/\\]|[a-z]%3a(?:%2f|%5c))",
    "unc": rb"(?<![a-z0-9:])(?:\\\\|//)[a-z0-9_.?$-]+[/\\][a-z0-9_.$-]+",
    "user_profile": rb"(?:^|[/\\])(?:users|home|documents and settings)[/\\][^/\\\x00\r\n]+",
    "scratch": rb"(?:^|[/\\])(?:temp|tmp|appdata|private-operations|private-validation)[/\\]",
}


def scan(paths, account_names=()):
    patterns = dict(PATTERNS)
    if account_names:
        names = "|".join(re.escape(name) for name in account_names if name.strip())
        if names:
            patterns["account"] = rb"(?<![a-z0-9_])(?:" + names.encode() + rb")(?![a-z0-9_])"
    compiled = {name: re.compile(pattern, re.IGNORECASE) for name, pattern in patterns.items()}
    counts = Counter()
    files = 0

    def inspect(data):
        views = [data]
        for encoding in ("utf-16-le", "utf-16-be"):
            for offset in (0, 1):
                views.append(data[offset:].decode(encoding, errors="replace").encode("utf-8"))
        counts.update(name for name, pattern in compiled.items()
                      if any(pattern.search(view) for view in views))

    def visit(data, depth=0, toolbox=False):
        nonlocal files
        files += 1
        if not toolbox and not data.startswith((b"PK\x03\x04", b"PK\x05\x06")):
            inspect(data)
            return
        if depth >= 8:
            raise ValueError("Archive nesting exceeds private-path scan limit")
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                for member in archive.infolist():
                    inspect(member.filename.encode())
                    inspect(member.comment)
                    if not member.is_dir():
                        visit(archive.read(member), depth + 1)
                inspect(archive.comment)
        except (zipfile.BadZipFile, RuntimeError, NotImplementedError):
            raise ValueError("Unable to inspect every archive member for private paths") from None

    for path in paths:
        visit(path.read_bytes(), toolbox=path.suffix.lower() == ".mltbx")
    return {"files_scanned": files, "matches_by_category": dict(sorted(counts.items()))}


def require_clean(report):
    if report["matches_by_category"]:
        raise ValueError("Artifact failed private-path scan: " + json.dumps(report, sort_keys=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("paths", nargs="+", type=Path)
    parser.add_argument("--object-list", type=Path)
    args = parser.parse_args()
    if args.object_list:
        objects = args.object_list.read_text(encoding="utf-8").splitlines()
        if not objects or any(not Path(path).is_file() for path in objects):
            parser.error("Object list is empty or references a missing object")
        args.paths.extend(map(Path, objects))
    paths = [member for path in args.paths for member in
             (sorted(path.rglob("*")) if path.is_dir() else [path]) if member.is_file()]
    if not paths:
        parser.error("No artifacts to scan")
    report = scan(paths, os.environ.get("RADIA_PRIVATE_BUILD_ACCOUNTS", "").split(","))
    print(json.dumps(report, sort_keys=True))
    return bool(report["matches_by_category"])


if __name__ == "__main__":
    raise SystemExit(main())
