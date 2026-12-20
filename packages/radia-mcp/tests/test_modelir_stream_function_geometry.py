"""Guards: marching squares preserves analytic contour and winding geometry."""

import numpy as np
import pytest

from radia_mcp.modelir.routes.stream_function import (
    _check_chart_spacing, _require_turn_count, _chain_lobes, _check_strength, _half_step_levels, _lobe_labels, extract_contours, single_stroke,
)
from radia_mcp.streamfunction.coil_design import WindingFailure, WindingGap


def test_concentric_level_sets():
    axis = np.linspace(-1.0, 1.0, 202)
    potential = axis[:, None] ** 2 + axis[None, :] ** 2
    for radius in (0.403, 0.713):
        loop, = extract_contours(axis, axis, potential, radius**2)
        np.testing.assert_array_equal(loop[0], loop[-1])
        np.testing.assert_allclose(np.linalg.norm(loop, axis=1), radius, atol=4e-5)
        assert np.count_nonzero(np.linalg.norm(np.diff(loop, axis=0), axis=1)) == len(loop) - 1


def test_single_stroke_and_lead_gap():
    axis = np.linspace(-0.05, 0.05, 82)
    potential = axis[:, None] ** 2 + axis[None, :] ** 2
    loops = [
        extract_contours(axis, axis, potential, radius**2)[0]
        for radius in (0.012, 0.021, 0.031)
    ]
    chain = single_stroke(loops, cut_coordinate=-0.049)
    assert len(chain) == sum(len(loop) - 1 for loop in loops)
    assert not np.allclose(chain[0], chain[-1])
    spatial = np.column_stack((chain, np.zeros(len(chain))))
    lead = spatial.copy()
    lead[:, 2] = 0.001
    assert WindingGap([spatial], leads=[lead], lead_trim=0) == pytest.approx(1.0)


def test_reject_open_marching_squares_contour():
    axis = np.linspace(-1.0, 1.0, 20)
    with pytest.raises(WindingFailure, match="boundary"):
        extract_contours(axis, axis, np.broadcast_to(axis[:, None], (20, 20)), 0.0)


@pytest.mark.parametrize("larger_gap", [False, True], ids=["low-loss", "larger-gap"])
def test_cylindrical_gradient_stage_ordering(tmp_path, larger_gap):
    pytest.importorskip("pxr")
    pytest.importorskip("radia")
    from radia_mcp.modelir import DesignProblem, ModelIR, Output, Source
    from radia_mcp.modelir.solve import SolveModelIR
    from radia_mcp.modelir.usd_io import write_model

    half_length, n_u, n_v = (0.12, 128, 65) if larger_gap else (0.15, 256, 129)
    gap = 0.0205 if larger_gap else 0.005
    abscissas = (0.0,) if larger_gap else (-0.004, 0.004)
    u = np.linspace(0, 0.2 * np.pi, n_u, endpoint=False).tolist()
    v = np.linspace(-half_length, half_length, n_v).tolist()
    zs = np.linspace(-0.027, 0.027, 13)
    evaluation = [[0.004, 0.003, float(z)] for z in np.linspace(-0.025, 0.025, 12)]
    problem = DesignProblem(
        winding_surface={"kind": "cylinder", "u": u, "v": v,
                         "radius": 0.1, "basis_stride": 4, "axisymmetric": True},
        target_field={
            "points": [[x, 0, float(z)] for z in zs for x in abscissas],
            "gradient_direction": [0, 0, 1], "field_direction": [0, 0, 1],
            "gradient_strength": 0.01, "relative_tolerance": 0.12, "correction_steps": 8 if larger_gap else 10,
        },
        conductor_gap=gap,
        jmax=40000,
        evaluation_points=evaluation,
    )
    path = tmp_path / "design.usda"
    write_model(path, ModelIR("Cylindrical patch", design_problem=problem))
    result = SolveModelIR(path, tmp_path / "design.json")
    design = result["design"]
    stages = design["strength"]
    assert 0 < stages["contouring"] <= stages["continuous"]
    assert 0 < stages["corrected"] <= stages["continuous"]
    if design["uncorrected_meets_design_tolerance"]:
        assert stages["corrected"] >= stages["uncorrected_single_stroke"]
    assert design["correction_selected"] == (design["selected_correction_iteration"] > 0)
    if larger_gap:
        assert stages["contouring_ratio"] < 0.92  # Around 0.9, with headroom for discretization.
        assert design["correction_selected"]
        assert stages["corrected"] > stages["uncorrected_single_stroke"]
        assert design["evaluation_error"] < design["uncorrected_evaluation_error"]

    assert design["reproducibility"]["evaluation_points"] == len(evaluation)
    assert design["reproducibility"]["design_points"] == len(problem.target_field["points"])
    assert design["lobe_count"] == 2
    assert design["loop_count"] == design["turns_used"]
    assert design["turns_used"] >= np.floor(design["N_gap"]) - 1

    write_model(path, ModelIR(
        "Returned winding",
        sources=[Source(**design["winding"])],
        outputs=[Output("evaluation", "B_at_point", points=evaluation)],
    ))
    replay = SolveModelIR(path)
    np.testing.assert_allclose(replay["fields"][0]["B"], result["fields"][0]["B"])

def test_periodic_seam_is_one_closed_loop():
    u = np.linspace(0, 2 * np.pi, 96, endpoint=False)
    v = np.linspace(-1, 1, 81)
    potential = np.cos(u[:, None]) - v[None, :] ** 2
    loop, = extract_contours(u, v, potential, 0.75, period=2 * np.pi)
    np.testing.assert_array_equal(loop[0], loop[-1])
    assert loop[:, 0].min() < 0.4 and loop[:, 0].max() > 5.9


def test_opposite_lobes_keep_their_current_order():
    axis = np.linspace(-1, 1, 81)
    u, v = np.meshgrid(axis, axis, indexing="ij")
    grid = np.maximum(0.25**2 - (u + 0.45)**2 - v**2, 0)
    grid -= np.maximum(0.25**2 - (u - 0.45)**2 - v**2, 0)
    labels = _lobe_labels(grid, False)
    levels, current = _half_step_levels(grid, 4)
    assert sorted(levels) == pytest.approx([-1.5 * current, -0.5 * current,
                                           0.5 * current, 1.5 * current])
    tagged = [item for level in levels for item in extract_contours(axis, axis, grid, level, labels=labels)]
    assert len({label for label, _ in tagged}) == 2
    chain = _chain_lobes(tagged, -1.0, None, lambda uv: uv)
    assert np.count_nonzero(np.diff(chain[:, 0] > 0)) == 1
    for sign in (-1, 1):
        section = chain[sign * chain[:, 0] > 0]
        assert np.sign(np.sum(np.cross(
            np.column_stack((section, np.zeros(len(section)))),
            np.column_stack((np.roll(section, -1, axis=0), np.zeros(len(section)))),
        )[:, 2])) == -sign


def test_strength_gate_rejects_inflated_value():
    from radia_mcp.modelir.entry import _error_message

    _check_strength("Corrected", 0.9, 1.0)
    with pytest.raises(WindingFailure, match="1.1.*1") as caught:
        _check_strength("Corrected", 1.1, 1.0)
    assert _error_message(caught.value)[0] == "radia:execution:failed"

def test_one_turn_mutation_is_rejected():
    _require_turn_count(7, 8.2, {})
    with pytest.raises(WindingFailure, match="Turn count 1.*N_gap"):
        _require_turn_count(1, 8.2, {8: "gap"})


def test_coarse_contouring_grid_is_rejected():
    axis = np.array([0.0, 0.005, 0.010])
    _check_chart_spacing(axis, axis, None, 0.010)
    with pytest.raises(ValueError, match="grid spacing"):
        _check_chart_spacing(axis, axis, None, 0.005)


def test_gap_wide_cut_keeps_seven_nested_turns():
    gap = 0.005
    angle = np.linspace(0, 2 * np.pi, 513)
    loops = [radius * np.column_stack((np.cos(angle), np.sin(angle)))
             for radius in np.linspace(0.025, 0.067, 7)]
    chart = single_stroke(loops, cut_coordinate=-0.08, gap=gap)
    chain = np.column_stack((chart, np.zeros(len(chart))))
    _require_turn_count(len(loops), 8, {})
    assert WindingGap([chain], separation=2 * gap) >= 1000 * gap


def test_helical_jog_geometry_and_infeasible_spacing():
    from radia_mcp.modelir.routes.stream_function import _axial_jog_length

    spacing, gap, period = 0.0051, 0.005, 0.2 * np.pi
    length = _axial_jog_length(spacing, gap, period)
    assert spacing * length / np.hypot(spacing, length) > gap
    with pytest.raises(WindingFailure, match="s_min=.*no finite jog length"):
        _axial_jog_length(gap, gap, period)
    with pytest.raises(WindingFailure, match="requires L=.*circumference"):
        _axial_jog_length(spacing, gap, length / 2)

def test_fine_grid_current_uses_physical_axial_spacing():
    from radia_mcp.modelir.routes.stream_function import _max_chart_current

    u = np.linspace(0, 0.2 * np.pi, 64, endpoint=False)
    z = np.array([-0.15, -0.07, -0.02, 0.0, 0.08, 0.15])
    potential = np.broadcast_to(1135.0 * z, (len(u), len(z)))
    assert _max_chart_current(potential, u, z, 0.2 * np.pi) == pytest.approx(1135.0)
