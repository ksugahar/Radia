import tempfile
import unittest
from pathlib import Path

import pytest

pytest.importorskip("pxr")

from pxr import Usd

from radia_mcp.modelir.usd_io import read_observations, write_observations


class ObservationRoundTrip(unittest.TestCase):
    def test_stable_bytes_and_small_exact_weight(self):
        observations = {
            "geometry.boxes": [{"name": "plate", "material": "copper", "origin": [0, 0, 0.001],
                                "size": [0.05, 0.025, 0.0005]}],
            "physics": ["electrostatic", "solid_mechanics"],
            "geometry.spatial_formulation": "planar",
            "boundary['hot'].electric_potential.time_multiplier[6]": {
                "time_s": 0.0000125, "weight": 2.56805e-17,
            },
            "material['copper'].density": 8960.0,
        }
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)
            write_observations(path / "first.usda", observations)
            self.assertTrue(Usd.SchemaRegistry().FindAppliedAPIPrimDefinition("PhysicalQuantityAPI"))
            readback = read_observations(path / "first.usda")
            self.assertEqual(readback, observations)
            write_observations(path / "second.usda", readback)
            self.assertEqual((path / "first.usda").read_bytes(), (path / "second.usda").read_bytes())
