import pytest

from radia_mcp.modelir.face_to_node import project_face_constants


POINTS = [(0, 0, 0), (2, 0, 0), (2, 1, 0), (0, 1, 0), (0, -3, 0)]


def test_single_face_identity():
    assert project_face_constants(POINTS, [([0, 1, 2, 3], 303.15)]) == {
        node: 303.15 for node in range(4)
    }


def test_shared_edge_node_average():
    assert project_face_constants([(0, 0), (1, 0), (2, 0)],
                                  [([0, 1], 10), ([1, 2], 20)]) == {0: 10, 1: 15, 2: 20}


def test_mixed_face_area_per_node_weight():
    # Quad area 2 and triangle area 3 give per-node weights 0.5 and 1.
    values = project_face_constants(POINTS, [([0, 1, 2, 3], 10), ([1, 0, 4], 40)])
    assert values == {0: 30, 1: 30, 2: 10, 3: 10, 4: 40}


def test_duplicate_face_is_rejected():
    with pytest.raises(ValueError, match="unique"):
        project_face_constants(POINTS, [([0, 1], 10), ([1, 0], 20)])
