"""
Advanced Radia Test
Tests more complex magnetic field calculations
All coordinates in meters, magnetization in A/m.
"""

import sys
import math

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
build_dir = project_root / 'build' / 'lib' / 'Release'
if not installed_wheel() and build_dir.exists():
	sys.path.insert(0, str(build_dir))

def test_dipole_magnet():
	"""Create and test a simple dipole magnet"""
	print("\n" + "=" * 60)
	print("TEST: Dipole Magnet")
	print("=" * 60)

	import radia

	# Create two blocks with opposite magnetization (dipole)
	print("\n1. Creating dipole magnet...")
	gap = 0.020  # 20 mm in meters
	block_size = [0.050, 0.050, 0.020]  # 50x50x20 mm in meters

	# Upper pole (magnetized downward)
	upper = radia.MagnetBox([0, 0, gap/2 + block_size[2]/2], block_size, [0, 0, 0])
	upper.magnetization = [0, 0, -1000]
	print(f"   Upper pole created: ID={upper}")

	# Lower pole (magnetized upward)
	lower = radia.MagnetBox([0, 0, -(gap/2 + block_size[2]/2)], block_size, [0, 0, 0])
	lower.magnetization = [0, 0, 1000]
	print(f"   Lower pole created: ID={lower}")

	# Create container
	container = radia.Compound([upper, lower])
	print(f"   Container created: ID={container}")

	# Calculate field in the gap
	print("\n2. Calculating field along Z-axis in the gap...")
	z_points = [-0.010, -0.005, 0, 0.005, 0.010]
	print(f"\n   {'Z (m)':>10} {'Bx (T)':>12} {'By (T)':>12} {'Bz (T)':>12}")
	print(f"   {'-'*10} {'-'*12} {'-'*12} {'-'*12}")

	for z in z_points:
		field = radia.Field(container, 'b', [0, 0, z])
		print(f"   {z:10.4f} {field[0]:12.6f} {field[1]:12.6f} {field[2]:12.6f}")

	# Check field uniformity
	center_field = radia.Field(container, 'b', [0, 0, 0])
	print(f"\n   [OK] Center field (Bz): {center_field[2]:.6f} T")

	# Cleanup
	radia._test_reset_registry()
	print(f"\n   [OK] Test completed")

def test_quadrupole():
	"""Create and test a quadrupole magnet"""
	print("\n" + "=" * 60)
	print("TEST: Quadrupole Magnet")
	print("=" * 60)

	import radia

	print("\n1. Creating quadrupole magnet (4 poles)...")
	size = [0.020, 0.020, 0.100]  # 20x20x100 mm in meters
	offset = 0.025  # 25 mm in meters

	# Create 4 blocks arranged in quadrupole configuration
	# Magnetization pattern creates quadrupole field
	poles = []

	# Pole 1: +X position, magnetized in +Y
	p1 = radia.MagnetBox([offset, 0, 0], size, [0, 0, 0])
	p1.magnetization = [0, 1000, 0]
	poles.append(p1)

	# Pole 2: +Y position, magnetized in -X
	p2 = radia.MagnetBox([0, offset, 0], size, [0, 0, 0])
	p2.magnetization = [-1000, 0, 0]
	poles.append(p2)

	# Pole 3: -X position, magnetized in -Y
	p3 = radia.MagnetBox([-offset, 0, 0], size, [0, 0, 0])
	p3.magnetization = [0, -1000, 0]
	poles.append(p3)

	# Pole 4: -Y position, magnetized in +X
	p4 = radia.MagnetBox([0, -offset, 0], size, [0, 0, 0])
	p4.magnetization = [1000, 0, 0]
	poles.append(p4)

	container = radia.Compound(poles)
	print(f"   Quadrupole created with 4 poles")

	# Calculate field along X-axis
	print("\n2. Calculating field along X-axis...")
	x_points = [0, 0.002, 0.004, 0.006, 0.008, 0.010]
	print(f"\n   {'X (m)':>10} {'Bx (T)':>12} {'By (T)':>12} {'Gradient':>12}")
	print(f"   {'-'*10} {'-'*12} {'-'*12} {'-'*12}")

	prev_bx = None
	for x in x_points:
		field = radia.Field(container, 'b', [x, 0, 0])
		if prev_bx is not None and x > 0:
			gradient = (field[0] - prev_bx) / 0.002  # T/m
		else:
			gradient = 0
		print(f"   {x:10.4f} {field[0]:12.6f} {field[1]:12.6f} {gradient:12.6f}")
		prev_bx = field[0]

	# Cleanup
	radia._test_reset_registry()
	print(f"\n   [OK] Test completed")

def test_meshless_iron_core_rejected():
	"""Mesh-less nonlinear iron cores must use the mesh-backed HDiv route."""
	print("\n" + "=" * 60)
	print("TEST: Iron Core Magnet")
	print("=" * 60)

	import radia

	print("\n1. Creating iron core with coil...")

	# Create iron core (40x40x100 mm in meters)
	core = radia.MagnetBox([0, 0, 0], [0.040, 0.040, 0.100], [0, 0, 0])
	print(f"   Core created: ID={core}")

	# Create iron material (Steel37 equivalent)
	mat_iron = radia.NonlinearMaterial(formula=[[1596.3, 1.1488], [133.11, 0.4268], [18.713, 0.4759]])
	core.mat = mat_iron
	print(f"   Iron material applied")

	# Set external field (simulating coil)
	core.magnetization = [0, 0, 500]
	print(f"   External field applied")

	print("\n2. Verifying mesh-less relaxation is rejected...")
	precision = 0.001
	max_iter = 1000
	with pytest.raises(RuntimeError, match="[Mm]esh-less soft iron"):
		radia.Solve(core, precision, max_iter, 0)

	# Cleanup
	radia._test_reset_registry()
	print(f"\n   [OK] Test completed")

def test_field_integral():
	"""Test field integral calculation"""
	print("\n" + "=" * 60)
	print("TEST: Field Integral")
	print("=" * 60)

	import radia

	print("\n1. Creating simple magnet...")
	# 20x20x50 mm in meters
	magnet = radia.MagnetBox([0, 0, 0], [0.020, 0.020, 0.050], [0, 0, 0])
	magnet.magnetization = [0, 0, 1000]

	print("\n2. Calculating field integrals...")

	# Field at several points
	z_start = -0.030  # -30 mm in meters
	z_end = 0.030     # 30 mm in meters
	n_points = 21

	print(f"\n   Integrating field from Z={z_start} to Z={z_end} m")

	integral_bz = 0.0
	dz = (z_end - z_start) / (n_points - 1)

	for i in range(n_points):
		z = z_start + i * dz
		field = radia.Field(magnet, 'b', [0, 0, z])
		integral_bz += field[2] * dz

	print(f"   Int(Bz*dz) = {integral_bz:.6f} T*m")

	# Cleanup
	radia._test_reset_registry()
	print(f"\n   [OK] Test completed")

def main():
	"""Run all advanced tests"""
	print("\n")
	print("+" + "=" * 58 + "+")
	print("|" + " " * 12 + "RADIA ADVANCED TEST SUITE" + " " * 21 + "|")
	print("+" + "=" * 58 + "+")

	try:
		import radia
		print(f"\nRadia version: {radia.__version__}")

		tests = [
			test_dipole_magnet,
			test_quadrupole,
			test_iron_core,
			test_field_integral,
		]

		for test in tests:
			try:
				test()
			except Exception as e:
				print(f"\n[FAIL] Test failed: {e}")
				import traceback
				traceback.print_exc()

		print("\n" + "=" * 60)
		print("[OK] ADVANCED TESTS COMPLETED")
		print("=" * 60)

	except ImportError as e:
		print(f"\n[ERROR] Cannot import radia module")
		print(f"  {e}")
		sys.exit(1)

if __name__ == "__main__":
	main()
