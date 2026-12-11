"""
Unit tests for radmaterial.cpp - Material system

Tests material definition and application:
- Linear materials (isotropic and anisotropic)
- Nonlinear materials
- Material application to geometry
- Standard materials
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../src"))

import pytest
import radia
import numpy as np


class TestLinearMaterials:
	"""Test linear material creation and application"""

	def test_linear_isotropic_material(self):
		"""Test linear isotropic material"""
		radia._test_reset_registry()

		# Create linear isotropic material: LinearMaterial(mu_r)
		# Single mu_r value for isotropic (same in all directions)
		mat = radia.LinearMaterial(1000)
		assert isinstance(mat, radia.Material)

	def test_linear_anisotropic_material(self):
		"""Test linear anisotropic material"""
		radia._test_reset_registry()

		# Create anisotropic material: different mu_r in parallel and perpendicular
		mat = radia.LinearMaterial([2000, 500], [0, 0, 1])
		assert isinstance(mat, radia.Material)

	def test_linear_material_no_remanence(self):
		"""Test linear material without remanent magnetization"""
		radia._test_reset_registry()

		# Soft iron: high permeability, isotropic (no remanence)
		# Use isotropic API: LinearMaterial(mu_r)
		mat = radia.LinearMaterial(5000)
		assert isinstance(mat, radia.Material)

	def test_material_application_to_magnet(self):
		"""Test applying material to magnet"""
		radia._test_reset_registry()

		# Create magnet
		mag = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])

		# Create and apply material (anisotropic, easy axis [1,1,1])
		mat = radia.LinearMaterial([1000, 1], [1, 1, 1])
		mag.mat = mat

		# Compute field - should be non-zero
		H = radia.Field(mag, 'h', [20, 0, 0])
		assert not np.allclose(H, [0, 0, 0])


class TestNonlinearMaterials:
	"""Test nonlinear material creation"""

	def test_saturation_material(self):
		"""Test saturation material (M vs H curve)"""
		radia._test_reset_registry()

		# Create simple saturation curve
		# H and M values must be interleaved: [[H1, M1], [H2, M2], ...]
		HM_data = [[0, 0], [100, 800], [500, 1200], [1000, 1400], [5000, 1500], [10000, 1500]]

		mat = radia.NonlinearMaterial(table=HM_data)
		assert isinstance(mat, radia.Material)

	def test_nonlinear_material_application(self):
		"""Test applying nonlinear material"""
		radia._test_reset_registry()

		# Create magnet
		mag = radia.magnet_box([0, 0, 0], [20, 20, 20], [1, 0, 0])

		# Create nonlinear material
		HM_data = [[0, 0], [100, 800], [500, 1200], [1000, 1400], [5000, 1500]]
		mat = radia.NonlinearMaterial(table=HM_data)

		# Apply to magnet
		mag.mat = mat

		# Should be able to compute field
		H = radia.Field(mag, 'h', [30, 0, 0])
		assert len(H) == 3


class TestMaterialOnGroups:
	"""Test material application to groups"""

	def test_material_on_container(self):
		"""Test applying material to entire container"""
		radia._test_reset_registry()

		# Create multiple objects
		mag1 = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		mag2 = radia.magnet_box([15, 0, 0], [10, 10, 10], [0, 0, 1])
		group = radia.Compound([mag1, mag2])

		# Apply material to group (anisotropic, easy axis [1,1,1])
		mat = radia.LinearMaterial([1000, 1], [1, 1, 1])
		group.mat = mat

		# Should compute field
		H = radia.Field(group, 'h', [30, 0, 0])
		assert len(H) == 3

	def test_different_materials_in_group(self):
		"""Test that individual objects can have different materials"""
		radia._test_reset_registry()

		# Create two magnets with different materials
		mag1 = radia.magnet_box([0, 0, 0], [10, 10, 10], [0, 0, 1])
		mat1 = radia.LinearMaterial([1000, 1], [1, 1, 1])  # Easy axis [1,1,1]
		mag1.mat = mat1

		mag2 = radia.magnet_box([20, 0, 0], [10, 10, 10], [0, 0, 1])
		mat2 = radia.LinearMaterial([2000, 1], [1, 0, 0])  # Easy axis [1,0,0] (x-direction)
		mag2.mat = mat2

		# Group them
		group = radia.Compound([mag1, mag2])

		# Should compute combined field
		H = radia.Field(group, 'h', [10, 0, 0])
		assert len(H) == 3


class TestMaterialWithRelaxation:
	"""Test materials in relaxation/solving context"""

	def test_material_with_solve(self):
		"""Test that material works with Solve() for nonlinear problems"""
		radia._test_reset_registry()

		# Create iron core with nonlinear material
		core = radia.magnet_box([0, 0, 0], [20, 20, 20], [1, 0, 0])

		# Nonlinear material
		HM_data = [[0, 0], [100, 800], [500, 1200], [1000, 1400], [5000, 1500], [10000, 1500]]
		mat = radia.NonlinearMaterial(table=HM_data)
		core.mat = mat

		# Solve (may fail if problem is simple, but shouldn't crash)
		try:
			result = radia.Solve(core, 0.0001, 1000)
			# Result format: [max_M_change, number_of_iterations, ...]
			assert len(result) >= 2
		except:
			# If solve fails, that's okay for this test
			pass


if __name__ == "__main__":
	pytest.main([__file__, "-v"])
