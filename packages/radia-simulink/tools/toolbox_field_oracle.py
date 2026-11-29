"""Evaluate the W1 field fixture with the installed Python CPU oracle."""
import json
import runpy
from pathlib import Path
import sys

import numpy as np
from radia._radia_pybind import _HFromSegmentsComplex


def main(output):
    segments = np.array([[[-.6, .2, .1], [.7, .4, -.2]], [[.4, -.5, .3], [-.8, -.1, .6]]])
    points = np.array([[.1, .3, .8], [-.3, -.5, 1.1], [.5, .2, -.7]])
    real = np.array([1.5, -.4])
    imag = np.array([-.25, 1.25])
    result = _HFromSegmentsComplex(segments, points, real, imag, 1)
    real_bits, imag_bits = ([f"{value:016x}" for value in array.ravel(order="F").view(np.uint64)]
                            for array in result)
    fixture = {
        "segments": segments.ravel(order="F").tolist(),
        "points": points.ravel(order="F").tolist(),
        "real": real.tolist(),
        "imag": imag.tolist(),
        "real_bits": real_bits,
        "imag_bits": imag_bits,
        "threads": 1,
    }
    with Path(output).open("x", encoding="utf-8", newline="\n") as file:
        json.dump(fixture, file)
        file.write("\n")


if __name__ == "__main__":
    main(sys.argv[1])
    if len(sys.argv) == 3:
        validation = Path(__file__).resolve().parents[3] / "validation_test/ic_cuda/run.py"
        fixture = runpy.run_path(str(validation))["make_fixture"]()
        with Path(sys.argv[2]).open("x", encoding="utf-8", newline="\n") as file:
            json.dump({name: value.tolist() for name, value in fixture.items()}, file)
            file.write("\n")
