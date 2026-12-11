"""
Unit tests for radgroup.cpp - Object grouping operations

Tests Compound functionality:
- Group creation
- Adding/removing objects
- Group transformations
- Nested groups
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../src"))

import pytest
import radia
import numpy as np


class TestGroupCreation:
	"""Test basic group creation and structure"""

	def test_empty_group(self):
		"""Test creating an empty group"""
		radia._test_reset_registry()
		group = radia.Compound([])
		assert isinstance(group, radia.Compound) and len(group) == 0

	def test_single_object_group(self):
		"""Test group with single object"""
		radia._test_reset_registry()
		mag = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		group = radia.Compound([mag])
		assert isinstance(group, radia.Compound)

	def test_multiple_objects_group(self):
		"""Test group with multiple objects"""
		radia._test_reset_registry()

		mags = []
		for i in range(5):
			mag = radia.magnet_box([i*20, 0, 0], [10, 10, 10], [0, 0, 1])
			mags.append(mag)

		group = radia.Compound(mags)
		assert isinstance(group, radia.Compound)

		# Test field evaluation on group
		H = radia.Field(group, 'h', [50, 0, 0])
		assert len(H) == 3, "Should return 3D field vector"

	def test_nested_groups(self):
		"""Test creating nested groups"""
		radia._test_reset_registry()

		# Create two sub-groups
		group1_mags = [
			radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1]),
			radia.magnet_box([20, 0, 0], [10, 10, 10], [0, 0, 1])
		]
		group1 = radia.Compound(group1_mags)

		group2_mags = [
			radia.magnet_box([0, 20, 0], [10, 10, 10], [0, 0, 1]),
			radia.magnet_box([20, 20, 0], [10, 10, 10], [0, 0, 1])
		]
		group2 = radia.Compound(group2_mags)

		# Create parent group
		parent_group = radia.Compound([group1, group2])
		assert parent_group.members == (group1, group2)

		# Test field from nested group
		H = radia.Field(parent_group, 'h', [10, 10, 0])
		assert len(H) == 3


class TestGroupTransformations:
	"""Test transformations applied to groups"""

	def test_translate_group_manually(self):
		"""Test that creating magnets at translated positions gives correct field."""
		radia._test_reset_registry()

		# Magnet at origin
		mag1 = radia.magnet_box([0, 0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])
		H1 = radia.Field(mag1, 'h', [0.05, 0, 0])

		radia._test_reset_registry()

		# Same magnet at translated position
		mag2 = radia.magnet_box([0, 1.0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])
		H2 = radia.Field(mag2, 'h', [0.05, 1.0, 0])

		# Fields should be identical (same relative geometry)
		assert np.allclose(H1, H2, rtol=1e-10)

	def test_rotate_group(self):
		"""Test rotating entire group"""
		radia._test_reset_registry()

		# Create asymmetric group
		mag1 = radia.magnet_box([10, 0, 0], [5, 5, 5], [1, 0, 0])
		mag2 = radia.magnet_box([20, 0, 0], [5, 5, 5], [1, 0, 0])
		group = radia.Compound([mag1, mag2])

		# Rotate 90 degrees around z-axis
		group.Rotate([0, 0, 0], [0, 0, 1], np.pi/2)

		# After rotation, magnets should be along y-axis
		# Field at rotated position should make sense
		H = radia.Field(group, 'h', [0, 15, 0])
		assert len(H) == 3

	def test_multiple_transformations(self):
		"""Test combining multiple transformations"""
		radia._test_reset_registry()

		mag = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		group = radia.Compound([mag])

		# Translate
		group.Move([10, 0, 0])

		# Rotate
		group.Rotate([0, 0, 0], [0, 0, 1], np.pi/4)

		# Should still compute field
		H = radia.Field(group, 'h', [20, 0, 0])
		assert len(H) == 3


class TestGroupMaterialApplication:
	"""Test applying materials to groups"""

	def test_material_to_group(self):
		"""Test applying material to entire group"""
		radia._test_reset_registry()

		# Create group without material
		mags = []
		for i in range(3):
			mag = radia.magnet_box([i*15, 0, 0], [10, 10, 10], [0, 0, 1])
			mags.append(mag)
		group = radia.Compound(mags)

		# Apply material to group (anisotropic material with easy axis in [1,1,1] direction)
		mat = radia.LinearMaterial([1000, 1], [1, 1, 1])  # Easy axis direction
		group.mat = mat

		# Field should be computed
		H = radia.Field(group, 'h', [20, 0, 0])
		assert len(H) == 3
		assert not np.allclose(H, [0, 0, 0])  # Should have non-zero field


class TestGroupFieldEvaluation:
	"""Test field evaluation from groups"""

	def test_field_from_group_vs_individual(self):
		"""Compare field from group vs sum of individual objects"""
		radia._test_reset_registry()

		# Create individual magnets
		mag1 = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		mag1.mat = radia.LinearMaterial([1000, 1], [1, 1, 1])  # Anisotropic, easy axis [1,1,1]

		mag2 = radia.magnet_box([20, 0, 0], [10, 10, 10], [0, 0, 1])
		mag2.mat = radia.LinearMaterial([1000, 1], [1, 1, 1])  # Anisotropic, easy axis [1,1,1]

		# Field from individual objects
		H1 = np.array(radia.Field(mag1, 'h', [30, 0, 0]))
		H2 = np.array(radia.Field(mag2, 'h', [30, 0, 0]))
		H_sum = H1 + H2

		# Field from group
		group = radia.Compound([mag1, mag2])
		H_group = np.array(radia.Field(group, 'h', [30, 0, 0]))

		# Should be equal (superposition principle)
		assert np.allclose(H_sum, H_group, rtol=1e-10)

	def test_batch_field_from_group(self):
		"""Test batch Field with groups"""
		radia._test_reset_registry()

		mags = []
		for i in range(5):
			mag = radia.magnet_box([i*15, 0, 0], [10, 10, 10], [0, 0, 1])
			mag.mat = radia.LinearMaterial([1000, 1], [1, 1, 1])  # Anisotropic, easy axis [1,1,1]
			mags.append(mag)

		group = radia.Compound(mags)

		# Evaluate at multiple points using unified Field with (N,3) array
		points = np.array([[x, 0, 0] for x in [10, 20, 30, 40]], dtype=float)
		H_batch = np.asarray(radia.Field(group, 'h', points))

		assert H_batch.shape == (4, 3), "Should return (4, 3) array"


class TestGroupEdgeCases:
	"""Test edge cases and error handling"""

	def test_group_with_duplicate_objects(self):
		"""Test group containing same object multiple times"""
		radia._test_reset_registry()

		mag = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])

		# Create group with duplicates (should handle gracefully)
		group = radia.Compound([mag, mag, mag])
		assert isinstance(group, radia.Compound)

	def test_deeply_nested_groups(self):
		"""Test deeply nested group hierarchy"""
		radia._test_reset_registry()

		# Create deep nesting: group -> group -> group -> magnet
		mag = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		level1 = radia.Compound([mag])
		level2 = radia.Compound([level1])
		level3 = radia.Compound([level2])

		# Should still compute field
		H = radia.Field(level3, 'h', [20, 0, 0])
		assert len(H) == 3


if __name__ == "__main__":
	pytest.main([__file__, "-v"])
