"""Guards: a cold core and hot shell use their own constitutive properties."""

import numpy as np
import pytest

from radia.em_material import CurieScaledBH, EMMaterial
from radia.esim_cell_problem import ESIMFiniteSlabSolver
from radia.esim_depth import TemperatureCellBatch


def test_batched_cells_match_scalar_at_fixed_nodes():
    material = CurieScaledBH(
        EMMaterial("synthetic", 2e6, 2, [[0, 0], [100, .002], [10000, .01]]),
        [[20, 2e6], [800, 1e6]], [[750, 1.]])
    nodes = np.tile(np.linspace(0, .005, 65), (3, 1))
    temperatures = np.array([np.full(65, 20.), np.linspace(700, 800, 65),
                             np.linspace(700, 750, 65)])
    cylinder = [True, True, False]
    field = np.array([21., 400., 2000.])
    batch = TemperatureCellBatch(nodes, temperatures, cylinder, material, 7000)
    for amplitude in (field, field*1.03):
        impedance, power, _ = batch.Solve(amplitude)
        for i, radial in enumerate(cylinder):
            scalar = ESIMFiniteSlabSolver(.005, frequency=7000, material=material,
                                         geometry="cylinder" if radial else "slab")
            expected = scalar.SolveTemperature(amplitude[i], temperatures[i], nodes=nodes[i])
            assert impedance[i] == pytest.approx(expected["Z"], rel=1e-6)
            assert power[i] == pytest.approx(expected["P_prime"], rel=1e-6)


def test_two_layer_depth_temperature_surrogate():
    material = CurieScaledBH(EMMaterial("synthetic", 2e6, 10),
                             [[20, 2e6], [750, 2e6], [750.01, 1e6]], [[750, 1]])
    nodes = np.linspace(0, .005, 33)
    profile = np.where(nodes > nodes[24], 800., 20.)
    profile[24] = 750.
    solver = ESIMFiniteSlabSolver(.005, frequency=7000, geometry="cylinder",
                                 material=material)
    result = solver.SolveTemperature(100, profile, nodes=nodes)
    assert result["Z"] == pytest.approx(complex(.000226694628615597,
                                                .0001891942637597235), rel=1e-6)
    profile[24] = np.nextafter(750., np.inf)
    shifted = solver.SolveTemperature(100, profile, nodes=nodes)
    np.testing.assert_array_equal(shifted["mesh_points"], nodes)
    assert shifted["Z"] == pytest.approx(result["Z"], rel=1e-8)
