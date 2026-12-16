"""Contracts for native classic field source snapshots."""

import numpy as np
import pytest

import radia
from radia import _radia_pybind as native


POINTS = np.array([[0.015, 0.01, -0.004], [0.06, 0.05, 0.03], [0, 0, 0], [3, -4, 5]])
VERTICES = np.array([
    [-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
    [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
]) * 0.0125


def _bits_equal(actual, expected):
    np.testing.assert_array_equal(np.asarray(actual).view(np.uint64),
                                  np.asarray(expected).view(np.uint64))


def _filament():
    return radia.FilamentCurrent([[0, 0, 0], [0.04, 0, 0], [0.06, 0.05, 0]], 2.)


@pytest.mark.parametrize("kind, rows, make", [
    ("hexahedra", 1, lambda: radia.Hexahedron(VERTICES.tolist(), [2e5, 1e5, -1e5])),
    ("filaments", 2, _filament),
    ("current_blocks", 1, lambda: radia.BoxCurrent([0, 0, 0], [.1, .1, .1], [1e6, 0, 0])),
    ("arcs", 1, lambda: radia.ArcCurrent([0, 0, 0], [.02, .03], [0, 2*np.pi],
                                          .01, 12, "man", "z", 2e6)),
    ("arcs", 1, lambda: radia.ArcCurrent([0, 0, 0], [.02, .03], [.3, np.pi],
                                          .01, 12, "man", "z", 2e6)),
    ("arcs", 4, lambda: radia.RacetrackCoil([0, 0, 0], [.02, .03], [.04, .05],
                                             .01, 12, "man", "z", 2e6)),
])
def test_source_schema_and_exact_evaluation(kind, rows, make):
    """Guards: v1 buffer shapes and bitwise B/H output of each classic source.
    Assumes: Field is the established CPU oracle for the same native handle.
    """
    obj = make()
    snapshot = radia.ExportFieldSources(obj)
    assert snapshot.SchemaVersion == 1
    buffers = snapshot.Buffers
    widths = {"nodes": 5, "transforms": 23, "multiplicities": 1, "hexahedra": 84,
              "filaments": 31, "current_blocks": 9, "arcs": 9, "arc_accuracy": 3, "instance_nodes": 1,
              "instance_transforms": 23, "length_repair": 4}
    assert set(buffers) == set(widths)
    for name, width in widths.items():
        buffer = buffers[name]
        assert buffer.ndim == 2 and buffer.shape[1] == width
        dtype = np.int64 if name in ("nodes", "multiplicities", "instance_nodes") else np.float64
        assert buffer.dtype == dtype
        assert buffer.flags.c_contiguous and not buffer.flags.writeable
    assert len(buffers[kind]) == rows
    assert buffers["nodes"][0, 2] == -1
    for selector in ("BH", "b", "h", "bZhx"):
        _bits_equal(snapshot.Evaluate(selector, POINTS), radia.Field(obj, selector, POINTS))
    assert snapshot.Evaluate("bz", POINTS[:0]).shape == (0,)
    assert snapshot.Evaluate("BH", POINTS[0]).shape == (6,)
    assert isinstance(snapshot.Evaluate("hz", POINTS[0]), float)
    with pytest.raises(ValueError):
        snapshot.Evaluate("A", POINTS)


def test_snapshot_units_and_owned_recapture():
    """Guards: SI current/field units and capture lifetime across edits and disposal.
    Assumes: the finite-segment Biot–Savart law applies away from the wire.
    """
    current = 3.5
    half_length = .04
    distance = .02
    obj = radia.FilamentCurrent([[-half_length, 0, 0], [half_length, 0, 0]], current)
    snapshot = radia.ExportFieldSources(obj)
    data = snapshot.Buffers["filaments"]
    assert data[0, 6] == current
    with pytest.raises(ValueError):
        data.setflags(write=True)
    point = [0, distance, 0]
    before = snapshot.Evaluate("BzHz", point)
    # The infinite wire bounds the finite wire at the same transverse distance.
    transverse_distance = abs(distance - data[0, 1])
    assert 0 < before[1] < current / (2*np.pi*transverse_distance)
    assert before[0] == before[1]*(4*np.pi*1e-7)
    obj.ScaleCurrent(2.)
    updated = radia.ExportFieldSources(obj)
    _bits_equal(updated.Evaluate("BzHz", point), 2*before)
    del obj
    _bits_equal(snapshot.Evaluate("BzHz", point), before)
    assert data[0, 6] == current


def test_transform_replay_and_instance_order():
    """Guards: nested transforms, field sign, reflection and legacy multiplicity.
    Assumes: the legacy native field accumulator defines evaluation order.
    """
    wire = _filament()
    wire.Transform(radia.Translation([.02, .01, -.03]))
    wire.Transform(radia.Mirror([.001, .003, .002]))
    native._test_field_source_reflection(wire, 3, 1)
    group = radia.Compound([wire])
    group.Rotate([0, 0, 0], [.2, .3, 1.], .53)
    snapshot = radia.ExportFieldSources(group)
    rows = snapshot.Buffers
    assert rows["multiplicities"][:, 0].tolist() == [1, 3, 1, 1]
    assert rows["transforms"][1, 22] == -1
    assert rows["transforms"][2, 21] == -1
    assert rows["instance_nodes"][:, 0].tolist() == [2, 3, 2, 3, 2, 3]
    _bits_equal(snapshot.Evaluate("BH", POINTS), radia.Field(group, "BH", POINTS))


def test_out_of_scope_leaf_reports_ordinal_path():
    """Guards: unsupported leaves abort capture with the complete child path.
    Assumes: the legacy background callback is outside classic snapshot scope.
    """
    background = radia.BackgroundField(lambda point: (0., 0., 0.))
    root = radia.Compound([_filament(), radia.Compound([background])])
    with pytest.raises(ValueError, match=r"Unsupported field source at root/1/0$"):
        radia.ExportFieldSources(root)

@pytest.fixture
def exact_geometry():
    radia.SetLengthRandomization(False)
    try:
        yield
    finally:
        radia.SetLengthRandomization(True)


def test_classic_fields_near_edges_and_corners(exact_geometry):
    """Guards: stable analytic fields close to a magnet edge and a current corner.
    Assumes: the 40-digit rectangle-potential oracle in validation_test/field.
    """
    magnet = radia.Hexahedron((VERTICES * .4).tolist(), [2e5, -4e5, 8.5e5])
    current = radia.BoxCurrent([0, 0, 0], [.01, .01, .01], [3e6, -2e6, 5e6])
    cases = (
        (magnet, [-.0050005, .0050005, .00155],
         [547894.4926558088, -279645.54774736735, -150811.13204623322]),
        (current, [.0050005, .005001, .0050015],
         [-5390.674564291211, 1537.542675025899, 3849.421808585086]),
    )
    for source, point, expected in cases:
        actual = radia.Field(source, "H", point)
        np.testing.assert_allclose(actual, expected, rtol=2e-12, atol=0.)
        _bits_equal(radia.ExportFieldSources(source).Evaluate("H", point), actual)


def test_far_current_bar_extended_corner_line(exact_geometry):
    """Guards: far B/H selection and bitwise replay at an extended corner line.
    Assumes: the 40-digit rectangle-potential oracle in validation_test/field.
    """
    source = radia.BoxCurrent([0., 0., 0.], [.02, .002, .002], [3e6, -2e6, 5e6])
    point = [3.01, .0010001, .0010002]
    oracle = [-1.6343454480148714e-06, .003512652116830177, .0014060414540008797]
    field = radia.Field(source, "H", point)
    assert np.linalg.norm(field-oracle) <= 4.3e-13, (field, oracle)
    _bits_equal(radia.ExportFieldSources(source).Evaluate("H", point), field)
