"""Guards: rejection of invalid PEEC geometry before matrix assembly.

Assumes: the CPU PEEC extension is available.
"""

import pytest

from radia.peec_matrices import PEECBuilder


@pytest.mark.parametrize("field", ["length", "width", "height"])
@pytest.mark.parametrize("value", [0.0, -1.0, float("inf"), float("nan")])
def test_peec_invalid_dimension(field, value):
    geometry = dict(length=0.1, width=0.002, height=0.002)
    geometry[field] = value
    with pytest.raises(ValueError, match="PEEC segment dimensions"):
        PEECBuilder().add_segment([0, 0, 0], [1, 0, 0], **geometry)


@pytest.mark.parametrize("field", ["center", "direction"])
@pytest.mark.parametrize("value", [float("inf"), float("nan")])
def test_peec_nonfinite_vector(field, value):
    geometry = dict(center=[0, 0, 0], direction=[1, 0, 0])
    geometry[field] = [value, 0, 0]
    with pytest.raises(ValueError, match=f"PEEC segment {field}"):
        PEECBuilder().add_segment(**geometry, length=0.1, width=0.002, height=0.002)


def test_peec_degenerate_wire():
    with pytest.raises(ValueError, match="PEEC wire separation"):
        PEECBuilder().create_wire([0, 0, 0], [0, 0, 0], 0.002, 0.002, 1)


def test_peec_degenerate_loop():
    with pytest.raises(ValueError, match="PEEC loop radius"):
        PEECBuilder().create_loop([0, 0, 0], 0.0, [0, 0, 1], 0.002, 0.002, 4)


def test_peec_coincident_connected_nodes():
    builder = PEECBuilder()
    node = builder.add_node_at(0, 0, 0)
    with pytest.raises(ValueError, match="PEEC segment node separation"):
        builder.add_connected_segment(node, node, 0.002, 0.002)


@pytest.mark.parametrize("vertices, message", [
    ([[0, 0, 0], [1, 0, 0], [2, 0, 0]], "panel area"),
    ([[0, 0, 0], [1, 0, 0], [0, float("nan"), 0]], "panel vertices"),
])
def test_peec_invalid_panel(vertices, message):
    with pytest.raises(ValueError, match=message):
        PEECBuilder().add_panel(vertices)


@pytest.mark.parametrize("backend", ["cpu", "gpu"])
@pytest.mark.parametrize("field, value", [
    ("lengths", [0.0]), ("widths", [float("nan")]), ("heights", [float("inf")]),
    ("centers", [[float("inf"), 0.0, 0.0]]),
    ("directions", [[float("nan"), 0.0, 1.0]]),
])
def test_peec_filament_validation_precedes_backend_selection(backend, field, value):
    from radia.peec_hacapk_solver import PEECHACApKSolver

    geometry = dict(centers=[[0.0, 0.0, 0.0]], directions=[[0.0, 0.0, 1.0]],
                    lengths=[0.1], widths=[0.002], heights=[0.002], sigmas=[5.8e7])
    geometry[field] = value
    with pytest.raises(ValueError, match=f"PEEC filament {field}"):
        PEECHACApKSolver(**geometry, Backend=backend)
