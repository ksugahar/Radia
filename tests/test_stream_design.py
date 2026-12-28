"""Guards: stream coil defaults, constant potential and connector scoring.
Assumes: the installed field kernel and the native panel dependencies.
"""

import sys

import numpy as np
import pytest


def test_default_stream_coil(monkeypatch):
    from radia.panels import calc_common, calc_stream_coil

    results = []
    monkeypatch.setitem(sys.modules, "calc_common", calc_common)
    monkeypatch.setattr(calc_common, "ComputeMain",
                        lambda run, parser: results.append(run(parser.parse_args([]))))
    calc_stream_coil.Main()
    assert 0.9 <= results[0]["fitted_dBdz"] <= 1.1


def test_compressed_constant_potential():
    from radia.panels.calc_streamfunction import _project_constant_potential
    from radia.stream_function import StreamTSVD

    field = np.array([[1., -1.], [-1., 1.]])
    u = np.array([[1.], [-1.]]) / np.sqrt(2)
    base = StreamTSVD(u, np.array([2.]), u + 1e-4, 1, "aca_qr_tsvd")
    null = np.ones((2, 1))
    corrected = _project_constant_potential(base, field, null)
    np.testing.assert_allclose((corrected.U * corrected.S) @ corrected.V.T, field)
    with pytest.raises(ValueError, match="Constant potential"):
        _project_constant_potential(base, field + np.eye(2), null)


def test_cost_shortens_actual_connector():
    from radia.panels.calc_streamfunction import _field_aware_chain, _wire_field_flat

    square = np.array([[0., 0., 0.], [1., 0., 0.], [1., 1., 0.],
                       [0., 1., 0.], [0., 0., 0.]])
    loops = [square, square + [3., 0., 0.]]
    points = np.array([[0.5, 0.5, 1.], [3.2, 0.6, 1.]])
    target = _wire_field_flat(np.vstack(loops), points, True)
    args = (loops, [1., 1.], points, target, True)
    _, _, baseline = _field_aware_chain(*args)
    _, _, weighted = _field_aware_chain(*args, connector_cost=10.)
    assert weighted < baseline
    assert weighted == pytest.approx(2.)
