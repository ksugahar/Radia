"""Guards: the straight-coil command emits the checked R/L result.

Assumes: a linear square conductor and a prescribed filament return.
"""

import json

import numpy as np
import pytest

from radia.panels.calc_nonlocal_sibc import main
from radia.bem.swept_surface import WriteSweptSurface


def test_straight_coil_cli(tmp_path, capsys):
    surface = tmp_path / "coil.vol"
    contour = [[0, 0], [.001, 0], [.001, .001], [0, .001]]
    frames = [[[0, 0, z], [1, 0, 0], [0, 1, 0]] for z in (0, .01)]
    caps = [[0, 1, 2], [0, 2, 3]]
    WriteSweptSurface(surface, contour, frames, caps, omega=2*np.pi*7000, conductivity=5.8e7)
    source = tmp_path / "return.npz"
    points = np.column_stack((np.full(10, .003), np.zeros(10), np.linspace(.0005, .0095, 10)))
    np.savez(source, points=points, strengths=np.tile([0, 0, -.001], (10, 1)), self_L=1e-9)

    main([str(surface), "--frequency", "7000", "--conductivity", "5.8e7", "--return-source", str(source)])

    result = json.loads(capsys.readouterr().out)
    np.testing.assert_allclose([result["R_ohm"], result["L_H"]],
                               [0.0001578657171004884, 2.3248068359189836e-09], rtol=.005)
    assert result["relative_residual"] <= 1e-6

def test_sampled_compressed_validation(tmp_path, monkeypatch):
    """Guards: sampling is explicit and cannot certify a missed local defect."""
    from radia.bem import nonlocal_sibc as sibc

    surface = tmp_path / "compressed.vol"
    contour = [[0, 0], [.001, 0], [.001, .001], [0, .001]]
    frames = [[[0, 0, z], [1, 0, 0], [0, 1, 0]] for z in (0, .01)]
    omega = 2 * np.pi * 7000
    WriteSweptSurface(surface, contour, frames, [[0, 1, 2], [0, 2, 3]],
                      omega=omega, conductivity=5.8e7)
    args = (surface, omega, 5.8e7)
    options = {"aca_eps": 1e-8}
    full = sibc.SolveSweptSurface(*args, validation_rows="all", **options)
    sampled = sibc.SolveSweptSurface(*args, validation_rows=4, **options)
    assert full["validation"] == "full"
    assert full["relative_residual"] <= 1e-6
    assert sampled["validation"] == "sampled"
    assert sampled["validation_rows_checked"] == 4 and sampled["validation_seed"] is not None
    assert sampled["relative_residual"] is None
    assert sampled["sampled_residual_estimate"] <= 1e-6
    assert sampled["compressed_residual"] <= 1e-6
    np.testing.assert_allclose([sampled["R"], sampled["L"]], [full["R"], full["L"]], rtol=1e-8)
    total = full["validation_rows_total"]
    for invalid in (0, total, 1.5):
        with pytest.raises(ValueError, match="validation_rows"):
            sibc.SolveSweptSurface(*args, validation_rows=invalid, **options)
    with pytest.raises(ValueError, match="compressed"):
        sibc.SolveSweptSurface(*args, validation_rows=4)

    chosen = sibc._ValidationRows(total, 4)
    omitted = next(row for row in range(total) if row not in chosen)
    original = sibc._DirectSingleLayerRows

    def inject(operator, vector, rows, progress):
        field = original(operator, vector, rows, progress)
        field[rows == omitted] += 1
        return field

    class LocalDefectDetected(Exception):
        pass

    def check_first_full_residual(index, data):
        if "residual" in data:
            assert data["residual"] > 1e-6
            raise LocalDefectDetected

    monkeypatch.setattr(sibc, "_DirectSingleLayerRows", inject)
    with pytest.raises(LocalDefectDetected):
        sibc.SolveSweptSurface(*args, diagnostic_sink=check_first_full_residual, validation_rows="all", **options)
    missed = sibc.SolveSweptSurface(*args, validation_rows=4, **options)
    assert missed["validation"] == "sampled" and missed["relative_residual"] is None

    monkeypatch.setattr(sibc, "_ValidationRows", lambda total, requested: np.array([omitted], dtype=np.int32))
    with pytest.raises(RuntimeError, match="run full validation"):
        sibc.SolveSweptSurface(*args, validation_rows=1, **options)


def test_default_validation_rows():
    from radia.bem.nonlocal_sibc import _ValidationRows

    np.testing.assert_array_equal(_ValidationRows(1024, None), np.arange(1024))
    sampled = _ValidationRows(1025, None)
    assert len(np.unique(sampled)) == 1024
    assert sampled.min() >= 0 and sampled.max() < 1025
    np.testing.assert_array_equal(_ValidationRows(1025, "all"), np.arange(1025))
