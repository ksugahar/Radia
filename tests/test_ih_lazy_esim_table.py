"""Regression contracts for the meridian demand-filled impedance grid."""

import os

import numpy as np
import pytest
from scipy.interpolate import RegularGridInterpolator

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("requires the native Radia package", allow_module_level=True)

from radia import esim_lazy_table


def test_demand_fill_cache_hits_and_material_invalidation(tmp_path, monkeypatch):
    calls = []

    class Cell:
        def __init__(self, *, sigma, frequency):
            self.sigma = sigma
            self.frequency = frequency

        def solve(self, field):
            calls.append((self.sigma, self.frequency, field))
            return {"converged": True,
                    "Z": complex(self.sigma + np.log(field), self.frequency)}

    monkeypatch.setattr(esim_lazy_table.esim_cell_problem, "ESIMCellProblemSolver", Cell)
    options = dict(temperature_knots=[20, 40, 80], field_knots=[10, 100, 1000],
                   cells=[{"sigma": 1}, {"sigma": 2}, {"sigma": 3}],
                   frequency=7000, cache_dir=tmp_path, workers=2)
    temperatures, fields = [20, 30], [10, 50]
    cold = esim_lazy_table.LazyESIMTable(**options)
    actual = cold.EvaluateImpedance(temperatures, fields, 7000)
    full_grid = np.array([sigma + np.log(options["field_knots"]) + 7000j
                          for sigma in (1, 2, 3)])
    lookup = RegularGridInterpolator(
        (options["temperature_knots"], np.log(options["field_knots"])), full_grid)
    assert actual == pytest.approx(lookup((temperatures, np.log(fields))))
    assert set(calls) == {(i, 7000, h) for i in (1, 2) for h in (10, 100)}

    calls.clear()
    warm = esim_lazy_table.LazyESIMTable(**options)
    assert np.array_equal(warm.EvaluateImpedance(temperatures, fields, 7000), actual)
    assert calls == []
    warm.EvaluateImpedance([80], [1000], 7000)
    assert calls == [(3, 7000, 1000)]

    options["cells"][0]["sigma"] = 5
    changed = esim_lazy_table.LazyESIMTable(**options)
    assert changed.cache_key != cold.cache_key
    assert changed.EvaluateImpedance([20], [10], 7000)[0] == actual[0] + 4
    assert calls[-1] == (5, 7000, 10)
    with pytest.raises(ValueError, match="outside the table grid"):
        changed.EvaluateImpedance([90], [10], 7000)
    with pytest.raises(ValueError, match="coil frequency"):
        changed.EvaluateImpedance([20], [10], 8000)


def test_vectorized_real_permeability_matches_scalar():
    from radia.esim_cell_problem import BHCurveInterpolator

    curve = BHCurveInterpolator([[0., 0.], [10., .1], [100., .4], [1000., .7]])
    amplitude = np.array([0., 1e-14, 9., 10., 30., 1000., 1001., 1e7])
    assert np.array_equal(curve.PermeabilityArray(amplitude),
                          np.array([curve.Permeability(h) for h in amplitude]))
