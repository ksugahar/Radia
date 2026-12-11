"""FieldCoefficient.PrepareCache evaluates in parallel blocks with unchanged values."""
import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
import radia  # noqa: E402


@pytest.mark.parametrize("inside_taskmanager", [True, False])
def test_parallel_cache_values_equal_direct_evaluation(inside_taskmanager):
    radia._test_reset_registry()
    arc = radia.ArcCurrent([0.5, 0.5, 1.3], [.05, .20], [0.0, 1.2], .15, 40, 'man', 'z', 5.44e5)
    bar = radia.BoxCurrent([0.5, 0.5, -0.3], [0.2, 0.6, 0.1], [0, 5.44e5, 0])
    coil = radia.Compound([arc, bar])
    mesh = ng.Mesh(ng.unit_cube.GenerateMesh(maxh=0.3))
    rng = np.random.default_rng(7)
    # More points than one 256-point block, and not a multiple of it.
    points = rng.uniform(0.05, 0.95, size=(1537, 3))
    located = mesh(points[:, 0], points[:, 1], points[:, 2])
    physical = np.asarray(ng.CF((ng.x, ng.y, ng.z))(located)).reshape(-1, 3)
    field = radia.FieldCoefficient(coil, "h")
    if inside_taskmanager:
        with ng.TaskManager():
            field.PrepareCache(physical.tolist())
    else:
        field.PrepareCache(physical.tolist())
    cached = np.asarray(field(located)).reshape(-1, 3)
    stats = field.GetCacheStats()
    assert stats["size"] == len(points)
    assert stats["hits"] >= 0.99 * len(points)
    # Cached values come from the same serial batch kernel, block by block, so
    # they equal a single serial batch bit for bit.  (radia.Field with a point list
    # takes the parallel path and is a different reference.)
    serial = radia.FieldCoefficient(coil, "h")
    serial_values = np.asarray(serial(located)).reshape(-1, 3)
    np.testing.assert_array_equal(cached, serial_values)
    direct = np.asarray(radia.Field(coil, "h", physical.tolist()))
    np.testing.assert_allclose(cached, direct, rtol=1e-13, atol=0.0)
