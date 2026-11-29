"""Check installed CPU field MEX against the same native kernel in pybind11."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(mex_dir: Path, matlab_dir: Path, report: dict) -> None:
    import matlab
    import matlab.engine
    import numpy as np
    import radia._radia_pybind as native

    segments = np.array([
        [[-0.6, 0.2, 0.1], [0.7, 0.4, -0.2]],
        [[0.4, -0.5, 0.3], [-0.8, -0.1, 0.6]],
    ])
    points = np.array([[0.1, 0.3, 0.8], [-0.3, -0.5, 1.1], [0.5, 0.2, -0.7]])
    real = np.array([1.5, -0.4])
    imag = np.array([-0.25, 1.25])
    mex = mex_dir / "radia_mex.mexw64"
    report.update(
        mex=str(mex),
        mex_sha256=sha256(mex),
        reference_native=native.__file__,
        reference_native_sha256=sha256(Path(native.__file__)),
        inputs_sha256=hashlib.sha256(
            b"".join(a.tobytes() for a in (segments, points, real, imag))
        ).hexdigest(),
        cases=[],
    )

    engine = matlab.engine.start_matlab("-nodesktop -nosplash")
    try:
        engine.restoredefaultpath(nargout=0)
        engine.addpath(str(matlab_dir), str(mex_dir), nargout=0)
        resolved = Path(engine.which("radia_mex")).resolve()
        if resolved != mex:
            raise RuntimeError(f"MATLAB resolved {resolved}, expected {mex}")
        wrapper = matlab_dir / "+radia" / "hFromSegmentsComplex.m"
        resolved_wrapper = Path(engine.which("radia.hFromSegmentsComplex")).resolve()
        if resolved_wrapper != wrapper:
            raise RuntimeError(f"MATLAB resolved {resolved_wrapper}, expected {wrapper}")
        report["matlab_version"] = engine.version()
        engine.workspace["segments"] = matlab.double(
            segments.ravel(order="F").tolist(), size=segments.shape
        )
        engine.workspace["points"] = matlab.double(points.tolist())
        engine.workspace["realCurrent"] = matlab.double(real.tolist())
        engine.workspace["imagCurrent"] = matlab.double(imag.tolist())
        call = "radia.hFromSegmentsComplex(segments, points, realCurrent, imagCurrent"
        for threads, suffix in ((1, ""), (2, ", 2"), (1, ", 1")):
            expected = native._HFromSegmentsComplex(segments, points, real, imag, threads)
            report["cases"].append({"threads": threads, "default": not suffix, "bitwise": False})
            engine.eval(f"[Hre,Him] = {call}{suffix});", nargout=0)
            actual = (engine.workspace["Hre"], engine.workspace["Him"])
            for observed, reference in zip(actual, expected, strict=True):
                observed_bits = np.array(observed, dtype=np.float64, order="C").view(np.uint64)
                reference_bits = np.ascontiguousarray(reference).view(np.uint64)
                np.testing.assert_array_equal(observed_bits, reference_bits)
            report["cases"][-1]["bitwise"] = True
            if not suffix:
                engine.eval(
                    "try; [Hre,Him] = radia_mex('biot_savart.h_segments_complex','cpu',zeros(2,6), points, "
                    "realCurrent, imagCurrent, 0); error('test:ExpectedError', 'Accepted zero threads'); "
                    "catch failure; assert(strcmp(failure.identifier,'radia:mex:DispatchFailed')); end",
                    nargout=0,
                )
                report["invalid_threads_rejected"] = True
    finally:
        engine.quit()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mex-dir", type=Path, required=True)
    parser.add_argument("--matlab-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    report = {"schema": "radia.cpu-field-mex-parity.v1", "passed": False}
    try:
        check(args.mex_dir.resolve(), args.matlab_dir.resolve(), report)
        report["passed"] = True
    except Exception as error:
        report["error"] = str(error)
        raise
    finally:
        (args.out / "result.json").write_text(
            json.dumps(report, indent=2) + "\n", encoding="utf-8", newline="\n"
        )


if __name__ == "__main__":
    main()
