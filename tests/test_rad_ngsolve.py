"""
rad_ngsolve Module Test
Tests the NGSolve integration with Radia (FieldCoefficient is now in the main radia module)
"""

import sys
import pytest

import ngsolve


class TestRadNGSolve:
	"""Test suite for FieldCoefficient (integrated into radia module)"""

	def test_import(self):
		"""Test 1: Module import"""
		print("\n[Test 1] Importing FieldCoefficient...")

		from radia import FieldCoefficient
		print(f"  [OK] FieldCoefficient imported")

		# Check it has the right attributes
		assert hasattr(FieldCoefficient, '__call__')
		print(f"  [OK] FieldCoefficient has expected methods")

	def test_radiafield_api(self):
		"""Test 2: FieldCoefficient API check"""
		print("\n[Test 2] Checking FieldCoefficient API...")

		from radia import FieldCoefficient
		import radia

		radia._test_reset_registry()
		magnet = radia.MagnetBox([0, 0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])

		# Create FieldCoefficient
		bf = FieldCoefficient(magnet, 'b')
		assert callable(bf), "FieldCoefficient must be callable"
		assert hasattr(bf, 'dim'), "FieldCoefficient must have dim attribute"
		assert bf.dim == 3
		print(f"  [OK] FieldCoefficient('b') created, dim={bf.dim}")

		# Test other field types
		hf = FieldCoefficient(magnet, 'h')
		assert callable(hf) and hf.dim == 3
		print(f"  [OK] FieldCoefficient('h') works")

		af = FieldCoefficient(magnet, 'a')
		assert callable(af) and af.dim == 3
		print(f"  [OK] FieldCoefficient('a') works")

		mf = FieldCoefficient(magnet, 'm')
		assert callable(mf) and mf.dim == 3
		print(f"  [OK] FieldCoefficient('m') works")

		pf = FieldCoefficient(magnet, 'phi')
		assert callable(pf) and pf.dim == 1
		print(f"  [OK] FieldCoefficient('phi') works, dim={pf.dim}")

		radia._test_reset_registry()

	def test_integration_with_radia(self):
		"""Test 3: Integration with Radia magnetic field"""
		print("\n[Test 3] Testing integration with Radia...")

		from radia import FieldCoefficient
		import radia

		radia._test_reset_registry()

		# Create a simple permanent magnet (M in A/m, Br=1.2T -> M=954930 A/m)
		magnet = radia.MagnetBox([0, 0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])
		print(f"  [OK] Radia magnet created: ID={magnet}")

		# Create FieldCoefficient
		B_cf = FieldCoefficient(magnet, 'b')
		print(f"  [OK] FieldCoefficient created")

		# Verify callable
		assert callable(B_cf)
		print(f"  [OK] FieldCoefficient is callable")

		# Verify Radia field values at external point
		B_ext = radia.Field(magnet, 'b', [0.05, 0, 0])
		assert abs(B_ext[2]) > 1e-5, f"Expected non-zero Bz, got {B_ext[2]}"
		print(f"  [OK] Field at (0.05,0,0): Bz = {B_ext[2]:.6e} T")

		# Cleanup
		radia._test_reset_registry()
		print(f"  [OK] Radia objects cleaned up")

	def test_all_field_types(self):
		"""Test 4: All field types (b, h, a, m, phi)"""
		print("\n[Test 4] Testing all field types...")

		from radia import FieldCoefficient
		import radia

		radia._test_reset_registry()

		magnet = radia.MagnetBox([0, 0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])

		# Test all field types
		for ftype in ['b', 'h', 'a', 'm', 'phi']:
			field = FieldCoefficient(magnet, ftype)
			assert callable(field)
			assert field.field_type == ftype
			expected_dim = 1 if ftype == 'phi' else 3
			assert field.dim == expected_dim
			print(f"  [OK] FieldCoefficient('{ftype}') works, dim={field.dim}")

		radia._test_reset_registry()


if __name__ == '__main__':
    sys.exit(pytest.main([__file__]))
