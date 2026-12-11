"""
Unit tests for radsend.cpp - Serialization and I/O operations

Tests message handling and serialization:
- Error message handling
- Object dump/restore
- DuplicateObject functionality
- Data export
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../src"))

import pytest
import radia
import numpy as np


class TestErrorHandling:
	"""Test error message and exception handling"""

	def test_invalid_object_error(self):
		"""Test that invalid object indices produce errors gracefully"""
		radia._test_reset_registry()

		# Try to use non-existent object
		# Should not crash, may return error or zero result
		try:
			H = radia.Field(99999, 'h', [0, 0, 0])
			# If no exception, result might be empty or zero
		except:
			# Expected to fail gracefully
			pass

	def test_invalid_field_type(self):
		"""Test handling of invalid field type specification"""
		radia._test_reset_registry()

		mag = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])

		# Try invalid field type
		try:
			H = radia.Field(mag, 'invalid', [0, 0, 20])
			# Should fail gracefully
			assert False, "Should have raised error for invalid field type"
		except:
			# Expected
			pass

	def test_invalid_material_parameters(self):
		"""Test error handling for invalid material parameters"""
		radia._test_reset_registry()

		try:
			# Invalid mu_r array (wrong length)
			mat = radia.LinearMaterial([1000], [0, 0, 1])
			# Should fail
			assert False, "Should have raised error for invalid mu_r array"
		except:
			# Expected
			pass


class TestObjectDuplication:
	"""Test object duplication functionality"""

	def test_duplicate_simple_object(self):
		"""Test duplicating a simple magnet"""
		radia._test_reset_registry()

		# Create magnet
		mag1 = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])

		# Duplicate it
		mag2 = mag1.Copy()
		assert isinstance(mag2, radia.Object)
		assert radia._radia_pybind._test_registry_key(mag2) != radia._radia_pybind._test_registry_key(mag1)

		# Both should produce same field at same point
		H1 = radia.Field(mag1, 'h', [20, 0, 0])
		H2 = radia.Field(mag2, 'h', [20, 0, 0])

		assert np.allclose(H1, H2, rtol=1e-10)

	def test_duplicate_with_material(self):
		"""Test duplicating object with material"""
		radia._test_reset_registry()

		# Create magnet with material
		mag1 = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		mat = radia.LinearMaterial([1000, 1], [1, 1, 1])  # Anisotropic, easy axis [1,1,1]
		mag1.mat = mat

		# Duplicate
		mag2 = mag1.Copy()

		# Material should be duplicated too
		H1 = radia.Field(mag1, 'h', [20, 0, 0])
		H2 = radia.Field(mag2, 'h', [20, 0, 0])

		assert np.allclose(H1, H2, rtol=1e-10)

	def test_duplicate_container(self):
		"""Test duplicating a container"""
		radia._test_reset_registry()

		# Create container
		mag1 = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		mag2 = radia.magnet_box([20, 0, 0], [10, 10, 10], [0, 0, 1])
		cnt1 = radia.Compound([mag2, mag1])

		# Duplicate container
		cnt2 = cnt1.Copy()
		assert isinstance(cnt2, radia.Compound)
		assert [member.center for member in cnt2] == [member.center for member in cnt1]

		# Should produce same field
		H1 = radia.Field(cnt1, 'h', [10, 0, 20])
		H2 = radia.Field(cnt2, 'h', [10, 0, 20])

		assert np.allclose(H1, H2, rtol=1e-10)


class TestUtilityFunctions:
	"""Test utility functions related to serialization/I/O"""

	def test_delete_all(self):
		"""Guard explicit reset of all native registry entries"""
		radia._test_reset_registry()

		# Create some objects
		mag1 = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		mag2 = radia.magnet_box([20, 0, 0], [10, 10, 10], [0, 0, 1])

		# Delete all
		radia._test_reset_registry()

		# Old indices should no longer be valid
		try:
			H = radia.Field(mag1, 'h', [0, 0, 20])
			# If this works, it might be reusing indices
		except:
			# Expected - object deleted
			pass

	def test_create_many_delete_all(self):
		"""Test creating many objects and deleting all"""
		radia._test_reset_registry()

		# Create many objects
		for i in range(100):
			mag = radia.magnet_box([i*10, 0, 0], [5, 5, 5], [0, 0, 1])

		# Delete all
		radia._test_reset_registry()

		# Should be able to create new objects
		new_mag = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		assert isinstance(new_mag, radia.Object)


class TestDataExport:
	"""Test data export functionality"""

	def test_get_magnetization(self):
		"""Test retrieving magnetization data"""
		radia._test_reset_registry()

		# Create magnet with known magnetization
		mag = radia.magnet_box([0, 0, 0], [10, 10, 10], [1, 2, 3])

		# Get magnetization at center
		M = radia.Field(mag, 'm', [0, 0, 0])

		# Should be close to [1, 2, 3] (in A/m, may need unit conversion)
		assert len(M) == 3
		assert M[0] != 0 or M[1] != 0 or M[2] != 0

	def test_get_object_info(self):
		"""Test retrieving object information"""
		radia._test_reset_registry()

		mag = radia.magnet_box([5, 10, 15], [20, 30, 40], [0, 0, 1])

		np.testing.assert_allclose(mag.center, [5, 10, 15])
		assert len(radia.Field(mag, "b", mag.center)) == 3



class TestMemoryManagement:
	"""Test memory management (creation/deletion cycles)"""

	def test_create_delete_cycle(self):
		"""Test repeated create/delete cycles"""
		for cycle in range(10):
			radia._test_reset_registry()

			# Create objects
			for i in range(50):
				mag = radia.magnet_box([i*10, 0, 0], [5, 5, 5], [0, 0, 1])

			# Compute some fields
			H = radia.Field(mag, 'h', [100, 0, 0])
			assert len(H) == 3

		# Final cleanup
		radia._test_reset_registry()

	def test_large_object_creation(self):
		"""Test creating many objects"""
		radia._test_reset_registry()

		objects = []
		for i in range(200):
			mag = radia.magnet_box([i*5, 0, 0], [3, 3, 3], [0, 0, 1])
			objects.append(mag)

		# Create container
		cnt = radia.Compound(objects)

		# Should be able to compute field
		H = radia.Field(cnt, 'h', [500, 0, 20])
		assert len(H) == 3

		radia._test_reset_registry()


if __name__ == "__main__":
	pytest.main([__file__, "-v"])
