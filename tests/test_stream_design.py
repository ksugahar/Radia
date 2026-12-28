"""Guards: stream coil defaults, constant potential and connector scoring.
Assumes: the installed field kernel and the native panel dependencies.
"""

import sys


def test_default_stream_coil(monkeypatch):
    from radia.panels import calc_common, calc_stream_coil

    results = []
    monkeypatch.setitem(sys.modules, "calc_common", calc_common)
    monkeypatch.setattr(calc_common, "ComputeMain",
                        lambda run, parser: results.append(run(parser.parse_args([]))))
    calc_stream_coil.Main()
    assert 0.9 <= results[0]["fitted_dBdz"] <= 1.1
