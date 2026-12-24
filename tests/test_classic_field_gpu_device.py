"""GPU agreement for Classic field source snapshots."""

import numpy as np
import pytest

import radia

from .test_classic_field_source_snapshot import POINTS, VERTICES, exact_geometry


@pytest.mark.gpu_device
def test_classic_snapshot_gpu_field_matches_cpu(exact_geometry):
    """Guards: GPU Classic magnet and current replay against the CPU field.

    Assumes: the snapshot owns the same rectangular sources and transforms.
    """
    import os

    if not os.environ.get("RADIA_HDIV_NATIVE_TEST_DIR"):
        pytest.skip("Optional GPU lane requires RADIA_HDIV_NATIVE_TEST_DIR")
    from radia._gpu import Field

    from .test_hdiv_gpu_images_device import FIELD_REL

    magnets = radia.Hexahedron(VERTICES.tolist(), [2e5, 1e5, -1e5])
    current = radia.BoxCurrent([0.02, 0.01, -0.005], [.1, .1, .1], [1e6, 0, 0])
    model = radia.Compound([magnets, current])
    snapshot = radia.ExportFieldSources(model)
    reference = np.asarray(radia.Field(model, "HB", POINTS))
    individual = [np.asarray(radia.Field(obj, "HB", POINTS)) for obj in (magnets, current)]
    for precision in ("fp64", "mixed", "fp32"):
        actual = Field(snapshot, "HB", POINTS, Backend="gpu", Precision=precision)
        assert np.isfinite(actual).all()
        for start in (0, 3):
            section = slice(start, start + 3)
            observed = actual[:, section]
            expected = reference[:, section]
            error = np.linalg.norm(observed - expected, axis=1)
            if precision == "fp64":
                tolerance = FIELD_REL * np.linalg.norm(expected, axis=1)
            else:
                tolerance = 1e-5 * sum(np.linalg.norm(field[:, section], axis=1) for field in individual)
            assert np.all(error <= tolerance), (
                f"{precision} {'H' if start == 0 else 'B'}: actual={observed!r}, "
                f"expected={expected!r}, error={error!r}, tolerance={tolerance!r}"
            )
