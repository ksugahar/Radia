"""Isolated headless Cubit worker for Radia's in-memory Netgen converter.

The worker opens a Cubit model or builds one from a journal. Radia converts
the saved model into a Netgen archive and writes its provenance companion.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time
import traceback
from pathlib import Path

PERIODIC_FIELDS = ("periodic_name", "periodic_master", "periodic_slave", "periodic_unit",
                   "periodic_patches", "periodic_tx", "periodic_ty", "periodic_tz", "periodic_match")
_PERIODIC_TEXT = {"periodic_name", "periodic_master", "periodic_slave", "periodic_unit", "periodic_patches"}


def periodic_arguments(periodic: dict | None) -> str:
    """Check the named periodic request (all nine fields or none) and render it as text."""
    if not periodic:
        return ""
    unknown = set(periodic) - set(PERIODIC_FIELDS)
    if unknown:
        raise ValueError(f"unknown periodic field(s): {sorted(unknown)}")
    missing = [name for name in PERIODIC_FIELDS if periodic.get(name) in (None, "")]
    if missing:
        raise ValueError(f"named periodic export needs all nine fields; missing {missing}")
    parts = []
    for name in PERIODIC_FIELDS:
        value = str(periodic[name])
        if any(ch in value for ch in '"\r\n'):
            raise ValueError(f"{name} must not contain quotes or newlines")
        parts.append(f'{name} "{value}"' if name in _PERIODIC_TEXT else f"{name} {value}")
    return " ".join(parts)


def run(args: argparse.Namespace) -> dict:
    out = Path(args.out).resolve()
    periodic = json.loads(args.periodic) if args.periodic else None
    kelvin_options = json.loads(args.kelvin) if args.kelvin else {}
    # Pairs for a Kelvin block the journal built itself: its R and center.
    kelvin_pairs = json.loads(args.kelvin_pairs) if getattr(args, "kelvin_pairs", "") else None
    from radia_mcp.cubit import kelvin as _kelvin
    wants_kelvin = _kelvin.validate_options(kelvin_options)["add_kelvin"]
    if kelvin_pairs is not None:
        _kelvin.pair_fields(kelvin_pairs)
        if wants_kelvin:
            raise ValueError("Kelvin pairs from the journal and add_kelvin cannot be combined")
    if (wants_kelvin or kelvin_pairs is not None) and periodic:
        raise ValueError("one named periodic group per export: kt periodic fields and "
                         "Kelvin pairs cannot be combined")
    if wants_kelvin or kelvin_pairs is not None or periodic:
        # Named periodic groups publish only to a fresh path; never delete files.
        existing = [str(p) for p in (out, Path(str(out) + ".json"), Path(str(out) + ".partial.vol"))
                    if os.path.lexists(p)]
        if existing:
            raise FileExistsError(f"a periodic (Kelvin or kt) export needs a fresh output path; "
                                  f"these already exist: {existing}")
    import ngsolve  # noqa: F401  -- load the fork runtime before the converter
    import netgen
    if os.name == 'nt':
        os.add_dll_directory(os.path.dirname(netgen.__file__))
    cubit_bin = str(Path(args.cubit_bin).resolve())
    sys.path.append(cubit_bin)
    if os.name == 'nt':
        os.add_dll_directory(cubit_bin)
    source = Path(args.journal).resolve()
    from_cub5 = source.suffix.lower() == ".cub5"
    if any(character in source.as_posix() for character in '"\r\n'):
        raise ValueError("Cubit source path contains a quote or newline")
    import cubit
    flags = ["cubit", "-nographics", "-batch", "-noinitfile"]
    if not from_cub5 or wants_kelvin:
        # Cubit resolves this flag from its working directory even on Windows.
        flags.extend(["-journalfile", os.path.relpath(out.parent / "source.jou")])
    else:
        flags.append("-nojournal")
    cubit.init(flags)
    started = time.perf_counter()
    snapshot = None
    if not from_cub5 or wants_kelvin:
        action = "open" if from_cub5 else "playback"
        if not cubit.cmd(f'{action} "{source.as_posix()}"'):
            raise RuntimeError(f"Cubit {action} failed: {source}")
    kelvin_info = _kelvin.apply_options(kelvin_options) if kelvin_options else None
    if wants_kelvin:
        if not kelvin_info:
            raise RuntimeError("the journal already built a Kelvin block, so its offset is unknown "
                               "here; leave the Kelvin step to the export options")
    if kelvin_pairs is not None:
        kelvin_info = kelvin_pairs
    if not from_cub5 or wants_kelvin:
        snapshot = Path(str(out) + ".cub5")
        if os.path.lexists(snapshot) or not cubit.cmd(f'save as "{snapshot.as_posix()}" journal'):
            raise RuntimeError(f"Cubit could not save {snapshot}")
        source = snapshot
    from radia_mcp.cubit import vol_mesh
    options = vol_mesh._options(kelvin_info if wants_kelvin or kelvin_pairs else None, None, periodic)
    native = vol_mesh._native()
    companion = native.Save(source, out, args.order, *options, refit=args.refit)
    companion_path = Path(str(out) + ".json")
    return {"status": "ok", "vol": str(out), "sha256": companion["provenance"]["vol_sha256"],
            "companion_json": str(companion_path), "companion": companion,
            "companion_sha256": hashlib.sha256(companion_path.read_bytes()).hexdigest(),
            "converter": native.__file__, "source_cub5": str(source),
            "generated_cub5": bool(snapshot),
            "kelvin": kelvin_info, "netgen": getattr(netgen, "__version__", None),
            "elapsed_s": round(time.perf_counter() - started, 3)}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Curved .vol export through Radia's Cubit converter")
    parser.add_argument("--cubit-bin", required=True)
    parser.add_argument("--journal", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--order", type=int, required=True)
    parser.add_argument("--refit", action=argparse.BooleanOptionalAction)
    parser.add_argument("--result", required=True)
    parser.add_argument("--token", required=True, help="run token echoed into the status file")
    parser.add_argument("--periodic", default="", help="JSON object with the nine periodic_* fields")
    parser.add_argument("--kelvin", default="", help="JSON object with the Kelvin options")
    parser.add_argument("--kelvin-pairs", default="",
                        help="JSON object {R, center} of a Kelvin block the journal built")
    args = parser.parse_args(argv)
    try:
        status = run(args)
        code = 0
    except Exception as exc:  # reported through the status file, never swallowed
        status = {"status": "error", "error_type": type(exc).__name__, "error": str(exc),
                  "traceback": traceback.format_exc()[-4000:]}
        code = 1
    status["token"] = args.token
    Path(args.result).write_text(json.dumps(status, indent=1, default=str), encoding="utf-8")
    return code


if __name__ == "__main__":
    sys.exit(main())
