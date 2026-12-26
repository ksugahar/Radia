"""Guards: batch field selectors agree with single-point evaluation.

Assumes: a magnet and filament provide regular interior and exterior probes.
"""

from pathlib import Path
import re
import subprocess
import sys

import ngsolve as ng
import numpy as np
import pytest

from tests import radia_subprocess_env

import radia


@pytest.mark.parametrize("selector", ["b", "h", "a", "phi", "m", "mx", "bx", "bh", "bzax"])
def test_batch_matches_scalar(selector):
    magnet = radia.MagnetBox([0., 0., 0.], [0.2, 0.3, 0.4], [3e4, 1e4, 2e5])
    coil = radia.FilamentCurrent([[0.4, -0.1, -0.1], [0.4, 0.1, 0.1]], 25.)
    source = magnet if selector == "phi" else radia.Compound([magnet, coil])
    points = np.random.default_rng(2048).uniform(-0.5, 0.5, (3, 128)).T
    points[:4] *= 0.1
    expected = np.asarray([radia.Field(source, selector, p) for p in points])
    serial = radia.Field(source, selector, points)
    with ng.TaskManager():
        parallel = radia.Field(source, selector, points)
        small = radia.Field(source, selector, points[:2])
    for actual, want in ((serial, expected), (parallel, expected), (small, expected[:2])):
        assert actual.shape == want.shape
        difference = np.linalg.norm(actual - want)
        reference = np.linalg.norm(want)
        assert difference <= 1e-14 * reference, (
            f"{selector}: difference {difference:.3e}, reference norm {reference:.3e}"
        )
    assert radia.Field(source, selector, points[:0]).shape == expected[:0].shape


def test_background_callback_batch_with_task_manager():
    """A subprocess bounds the failure if worker threads deadlock on Python's GIL."""
    code = """
import os
import threading
import ngsolve as ng
import numpy as np
import radia

ng.SetNumThreads(int(os.environ.get("RADIA_TEST_NGSOLVE_THREADS", "4")))
caller = threading.get_ident()
threads = []

def background(point):
    threads.append(threading.get_ident())
    return [point[0], 0., 0.]

source = radia.Compound([radia.Compound([radia.BackgroundField(background)])])
points = np.column_stack((np.linspace(-.2, .2, 128), np.zeros((128, 2))))
with ng.TaskManager():
    result = radia.Field(source, 'b', points)
np.testing.assert_allclose(result[:, 0], points[:, 0], rtol=1e-12)
np.testing.assert_array_equal(result[:, 1:], 0)
assert len(threads) == len(points) and set(threads) == {caller}, set(threads)
"""
    env = radia_subprocess_env()
    completed = subprocess.run([sys.executable, "-c", code], env=env,
                               text=True, capture_output=True, timeout=30)
    assert completed.returncode == 0, completed.stdout + completed.stderr


def test_field_binding_does_not_own_task_region():
    """Guards: a Field call never starts a task pool, regardless of point count."""
    source = Path(__file__).resolve().parents[1] / "src/lib/radia_pybind.cpp"
    binding = source.read_text(encoding="utf-8").split("namespace radia_field {", 1)[1]
    binding = binding.split("} // namespace radia_field", 1)[0]
    starts_task_region = r"\b(?:RegionTaskManager|EnterTaskManager|TaskManager::Enter)\b"
    assert not re.search(starts_task_region, binding)
