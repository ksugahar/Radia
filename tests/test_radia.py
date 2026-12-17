"""
Radia Python Module Test Suite
Tests basic functionality of the radia.pyd module
"""

import sys
from pathlib import Path

import pytest

# Find project root (works from any test subdirectory)
current_file = Path(__file__).resolve()
if 'tests' in current_file.parts:
	# Find the 'tests' directory and go up one level
	tests_index = current_file.parts.index('tests')
	project_root = Path(*current_file.parts[:tests_index])
else:
	# Fallback
	project_root = current_file.parent


from tests._radia_test_imports import installed_wheel

# Add build directory to path
build_dir = project_root / 'build' / 'Release'
if not installed_wheel() and build_dir.exists():
	sys.path.insert(0, str(build_dir))

if sys.platform == 'win32':
	import codecs

	sys.stdout = codecs.getwriter('utf-8')(sys.stdout.buffer, 'strict')
	sys.stderr = codecs.getwriter('utf-8')(sys.stderr.buffer, 'strict')

@pytest.mark.basic
def test_import():
	"""Test 1: Module import"""
	print("=" * 60)
	print("Test 1: Module Import")
	print("=" * 60)
	try:
		import radia
		print("[OK] SUCCESS: radia module imported successfully")
		print(f"  Module location: {radia.__file__}")
		# Module imported successfully - test passes
		assert radia is not None
	except ImportError as e:
		print(f"[FAIL] FAILED: Cannot import radia module")
		print(f"  Error: {e}")
		print(f"  sys.path: {sys.path}")
		pytest.fail(f"Cannot import radia module: {e}")

@pytest.mark.basic
def test_version():
	"""Test 2: Version information"""
	import radia
	print("\n" + "=" * 60)
	print("Test 2: Version Information")
	print("=" * 60)
	version = radia.__version__
	print(f"[OK] SUCCESS: Radia version: {version}")
	assert version is not None

@pytest.mark.basic
def test_basic_geometry():
	"""Test 3: Basic geometry creation"""
	import radia
	print("\n" + "=" * 60)
	print("Test 3: Basic Geometry Creation")
	print("=" * 60)
	# Create a simple rectangular block with magnetization
	magnetization = [0, 0, 1000]  # 1000 A/m in z-direction
	block = radia.MagnetBox([0, 0, 0], [10, 10, 10], magnetization)
	print(f"[OK] SUCCESS: Created rectangular block")
	print(f"  Block ID: {block}")
	assert isinstance(block, radia.Object)
	print(f"[OK] SUCCESS: Magnetization set to {magnetization}")

@pytest.mark.basic
def test_material():
	"""Test 4: Material definition"""
	import radia
	print("\n" + "=" * 60)
	print("Test 4: Material Definition")
	print("=" * 60)
	# Create a material (Steel37 equivalent using NonlinearMaterial(formula=...))
	mat = radia.NonlinearMaterial(formula=[[1596.3, 1.1488], [133.11, 0.4268], [18.713, 0.4759]])
	print(f"[OK] SUCCESS: Created material")
	print(f"  Material ID: {mat}")
	assert isinstance(mat, radia.Material)

	# Create object and apply material
	block = radia.MagnetBox([0, 0, 0], [10, 10, 10], [0, 0, 0])
	block.mat = mat
	print(f"[OK] SUCCESS: Applied material to object")

@pytest.mark.basic
def test_field_calculation():
	"""Test 5: Magnetic field calculation"""
	import radia
	print("\n" + "=" * 60)
	print("Test 5: Magnetic Field Calculation")
	print("=" * 60)
	# Create a simple magnet
	block = radia.MagnetBox([0, 0, 0], [10, 10, 10], [0, 0, 1000])

	# Calculate field at a point
	point = [0, 0, 20]  # 20mm above the magnet
	field = radia.Field(block, 'b', point)
	print(f"[OK] SUCCESS: Calculated magnetic field")
	print(f"  Point: {point} mm")
	print(f"  Field: Bx={field[0]:.6f}, By={field[1]:.6f}, Bz={field[2]:.6f} T")

	# Verify field is reasonable (should be positive in z-direction)
	assert field[2] > 0, "Field direction should be positive in z-direction"
	print(f"[OK] Field direction is correct (Bz > 0)")

@pytest.mark.basic
def test_meshless_soft_iron_solve_rejected():
	"""Test 6: Mesh-less soft-iron Solve is rejected"""
	import radia
	print("\n" + "=" * 60)
	print("Test 6: Relaxation Solver")
	print("=" * 60)
	# Create a simple magnetic system
	try:
		block = radia.MagnetBox([0, 0, 0], [10, 10, 10], [0, 0, 0])
		mat = radia.NonlinearMaterial(formula=[[1596.3, 1.1488], [133.11, 0.4268], [18.713, 0.4759]])
		block.mat = mat

		# Solve the system
		precision = 0.001
		max_iter = 1000
		with pytest.raises(RuntimeError, match="[Mm]esh-less soft iron"):
			radia.Solve(block, precision, max_iter, 0)
		print("[OK] SUCCESS: Mesh-less soft-iron solve was rejected")
	finally:
		radia._test_reset_registry()

@pytest.mark.basic
def test_transformation():
	"""Test 7: Geometric transformation"""
	import radia
	print("\n" + "=" * 60)
	print("Test 7: Geometric Transformation")
	print("=" * 60)
	# Create object
	block = radia.MagnetBox([0, 0, 0], [10, 10, 10], [0, 0, 0])

	# Create translation transformation
	trans = radia.Translation([10, 0, 0])
	print(f"[OK] SUCCESS: Created translation transformation")
	assert isinstance(trans, radia.Transformation)

	# Apply transformation
	block.Transform(trans)
	print(f"[OK] SUCCESS: Applied transformation to object")

@pytest.mark.basic
def test_cleanup():
	"""Test 8: Memory cleanup"""
	import radia
	print("\n" + "=" * 60)
	print("Test 8: Memory Cleanup")
	print("=" * 60)
	# Delete all objects
	radia._test_reset_registry()
	print(f"[OK] SUCCESS: All objects deleted")

def main():
	"""Run all tests"""
	print("\n")
	print("+" + "=" * 58 + "+")
	print("|" + " " * 14 + "RADIA MODULE TEST SUITE" + " " * 21 + "|")
	print("+" + "=" * 58 + "+")
	print()

	# Test 1: Import
	radia = test_import()
	if radia is None:
		print("\n[FAIL] CRITICAL: Cannot proceed without module import")
		return False

	# Run tests
	tests = [
		("Version", test_version),
		("Basic Geometry", test_basic_geometry),
		("Material", test_material),
		("Field Calculation", test_field_calculation),
		("Solver", test_solve),
		("Transformation", test_transformation),
		("Cleanup", test_cleanup),
	]

	results = []
	for name, test_func in tests:
		try:
			result = test_func(radia)
			results.append((name, result))
		except Exception as e:
			print(f"\n[FAIL] EXCEPTION in {name}: {e}")
			results.append((name, False))

	# Summary
	print("\n" + "=" * 60)
	print("TEST SUMMARY")
	print("=" * 60)

	passed = sum(1 for _, result in results if result)
	total = len(results)

	for name, result in results:
		status = "[PASS]" if result else "[FAIL]"
		print(f"  {status}: {name}")

	print("-" * 60)
	print(f"  Total: {passed}/{total} tests passed ({passed/total*100:.1f}%)")
	print("=" * 60)

	if passed == total:
		print("\n*** ALL TESTS PASSED! ***")
		return True
	else:
		print(f"\n[WARNING] {total - passed} test(s) failed")
		return False

if __name__ == "__main__":
	success = main()
	sys.exit(0 if success else 1)
