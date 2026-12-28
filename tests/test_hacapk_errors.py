"""Guards: H-matrix build failures unwind and leave the manager reusable."""
import ngsolve as ng
import numpy as np
import pytest

from radia import _radia_pybind as native


def test_cluster_depth_error_and_single_leaf_retry():
    # Midpoint partitioning identical centroids peels off one entry per level.
    points = np.zeros((80, 3))
    matrix = np.eye(len(points))
    manager = native.HACApKBEMManager(points, matrix)
    previous_threads = ng.ngsglobals.numthreads
    ng.SetNumThreads(2)
    try:
        with ng.TaskManager():
            with pytest.raises(RuntimeError, match="cluster tree exceeds the maximum depth"):
                manager.BuildHMatrix(leaf_size=1, print_level=0)
            assert manager.BuildHMatrix(leaf_size=128, print_level=0)
            vector = np.arange(len(points), dtype=float)
            np.testing.assert_array_equal(manager.MatVec(vector), vector)
    finally:
        ng.SetNumThreads(previous_threads)
