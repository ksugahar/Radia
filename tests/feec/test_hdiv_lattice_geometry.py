"""Guards: Cartesian HEX admission and the exterior charge-face contract."""

from itertools import product

import numpy as np
import pytest

from radia.vim._lattice_geometry import ClassifyLatticeGeometry


def _fixture(anchors):
    reference = np.array(list(product((0.0, 0.5, 1.0), repeat=3)))[:, ::-1]
    cells = np.array([reference + anchor for anchor in anchors])
    faces = []
    for anchor in anchors:
        for axis in range(3):
            for side in (0, 1):
                neighbor = list(anchor)
                neighbor[axis] += 2 * side - 1
                if tuple(neighbor) not in anchors:
                    faces.append(reference[reference[:, axis] == side] + anchor)
    return cells, np.array(faces)


def test_lattice_geometry_admits_translated_sparse_rectangle():
    cells, faces = _fixture({(0, 0, 0), (1, 0, 0), (1, 1, 0)})
    shift = np.array([17, -23, 4])
    geometry = ClassifyLatticeGeometry(
        0.25 * cells + shift, 0.25 * faces + shift, order=1, curved=False
    )
    assert geometry.pitch == 0.25
    assert geometry.shape == (2, 2, 1)
    assert len(geometry.faces) == 14


@pytest.mark.parametrize("defect", ["curved", "warped", "rotated", "duplicate", "mask"])
def test_lattice_geometry_rejects_ineligible_input(defect):
    cells, faces = _fixture({(0, 0, 0), (1, 0, 0)})
    if defect == "warped":
        cells[0, 13, 0] += 0.01
    elif defect == "rotated":
        cells[..., 0] += 0.5 * cells[..., 1]
    elif defect == "duplicate":
        cells[1] = cells[0]
    elif defect == "mask":
        faces = faces[:-1]
    with pytest.raises(ValueError, match="Lattice"):
        ClassifyLatticeGeometry(cells, faces, order=1, curved=defect == "curved")
