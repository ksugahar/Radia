"""Guard the Abe potential reference on disconnected coil surfaces."""

from collections import Counter

import numpy as np
from netgen.occ import Axes, Glue, OCCGeometry, WorkPlane, Z
from ngsolve import H1, Mesh, TaskManager, specialcf

from radia.panels import calc_streamfunction as sf


def test_abe_grounding_removes_each_sheet_offset_before_contouring():
    sheets = [WorkPlane(Axes((0, 0, z), n=Z)).RectangleC(0.3, 0.3).Face()
              for z in (-0.1, 0.1)]
    with TaskManager():
        coil = Mesh(OCCGeometry(Glue(sheets)).GenerateMesh(maxh=0.075))
        fes = H1(coil, order=1, definedon=coil.Boundaries(".*"))
        reduction, boundary_count = sf._build_abe_R(coil, fes, 1)
        vertices = np.array([list(v.point) for v in coil.vertices])
        triangles = sf._surface_triangles(coil)
        points = np.array([[0.01, 0.02, 0], [-0.02, 0.01, 0.02]])
        response = sf._assemble_biot_savart(fes, specialcf.normal(3), points, [0, 1, 2])

    assert boundary_count == 2
    sheets = vertices[:, 2] > 0
    grounded = np.diff(reduction.indptr) == 0
    reference = reduction @ np.arange(1, reduction.shape[1] + 1, dtype=float)
    shifted = reference + np.where(sheets, 8.0, 0.0)
    field = response @ reference
    np.testing.assert_allclose(response @ shifted, field, atol=2e-14 * np.linalg.norm(field), rtol=0)

    def ground(potential):
        result = potential.copy()
        for sheet in (~sheets, sheets):
            anchors = sheet & grounded
            assert anchors.any(), "Each sheet needs a grounded boundary loop"
            result[sheet] -= potential[anchors][0]
        return result

    def deliver(potential):
        loops = []
        for level in sf._contour_levels(potential, 4):
            segments = sf._contour_segments(vertices, potential, triangles, level)
            loops.extend(sf._segs_to_polylines(segments, 1e-7))
        assert loops
        chain, _, _ = sf._single_stroke_chain(loops)
        return loops, float(np.linalg.norm(np.diff(chain, axis=0), axis=1).sum())

    expected = ground(reference)
    edges = Counter(tuple(sorted(edge)) for tri in triangles
                    for edge in zip(tri, tri[1:] + tri[:1]))
    boundary = sorted({v for edge, uses in edges.items() if uses == 1 for v in edge})
    np.testing.assert_array_equal(reference[boundary], 0.0)
    actual = ground(shifted)
    np.testing.assert_array_equal(expected[grounded], 0.0)
    np.testing.assert_array_equal(actual[grounded], 0.0)
    expected_loops, expected_length = deliver(expected)
    actual_loops, actual_length = deliver(actual)
    assert expected_length == actual_length
    assert len(expected_loops) == len(actual_loops)
    for a, b in zip(expected_loops, actual_loops):
        np.testing.assert_array_equal(a, b)
