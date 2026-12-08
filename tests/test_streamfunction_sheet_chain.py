"""Guards: field-scored sheet grouping improves the delivered two-sheet wire."""

import os

import numpy as np
import pytest


@pytest.mark.skipif(os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1",
                    reason="the panel import requires the Radia native runtime")

def test_sheet_grouped_chain_beats_global_orders():
    from radia.panels.calc_streamfunction import (
        _best_fit_current,
        _field_aware_chain,
        _wire_field_flat,
    )

    theta = np.linspace(0, 2 * np.pi, 9)
    ring = np.column_stack((0.08 * np.cos(theta), 0.08 * np.sin(theta),
                            np.zeros(len(theta))))
    ring[-1] = ring[0]
    loops = [ring + [x, 0, z] for x in (-0.3, 0.3) for z in (-0.04, 0.04)]
    sheets = [0, 1, 0, 1]
    points = np.array([[-0.1, 0.11, 0.02], [0.13, -0.08, -0.015],
                       [0.02, 0.15, -0.01], [0.18, 0.04, 0.012]])
    reference = np.vstack([loops[i] for i in (0, 2, 1, 3)])
    target = _wire_field_flat(reference, points, True)

    def error(path):
        field = _wire_field_flat(path, points, True)
        return np.linalg.norm(_best_fit_current(field, target) * field - target)

    args = (loops, np.ones(len(loops)), points, target, True)
    original, _, _ = _field_aware_chain(*args, n_cut=1, passes=1)
    grouped, _, _ = _field_aware_chain(*args, n_cut=1, passes=1, sheets=sheets)
    assert np.count_nonzero(np.diff(grouped[:, 2])) == 1
    assert error(grouped) < error(original)
