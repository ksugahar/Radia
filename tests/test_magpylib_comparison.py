#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Comparison test between Radia and magpylib
Tests circular (cylindrical) magnet field calculations
All Radia coordinates in meters, magnetization in A/m.
magpylib uses mm for position and T for polarization/field.
"""

# Add project root's build directory to path
import sys
from pathlib import Path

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

import numpy as np
import pytest

def test_cylindrical_magnet_comparison():
	"""
	Compare Radia and magpylib field calculations for a cylindrical magnet.

	Both libraries should give similar results for the magnetic field around
	a uniformly magnetized cylindrical permanent magnet.
	"""
	print("=" * 70)
	print("RADIA vs MAGPYLIB COMPARISON TEST")
	print("=" * 70)
	print("\nTest: Cylindrical permanent magnet field calculation\n")

	# Import libraries
	try:
		import radia
		print("[OK] Radia imported successfully")
	except ImportError as e:
		print(f"[ERROR] Failed to import Radia: {e}")
		pytest.fail(f"Radia not available: {e}")

	try:
		import magpylib as magpy
		print(f"[OK] magpylib imported successfully (version {magpy.__version__})")
	except ImportError as e:
		print(f"[SKIP] magpylib not available: {e}")
		print("       Install with: pip install magpylib")
		pytest.skip("magpylib not installed")

	print("\n" + "-" * 70)
	print("Magnet Configuration")
	print("-" * 70)

	# Magnet parameters in meters for Radia
	radius = 0.010  # 10 mm in meters
	height = 0.020  # 20 mm in meters

	# Use NdFeB-like material properties for realistic comparison
	# Typical NdFeB: Br = 1.2 T (remanence)
	remanence_T = 1.2  # Tesla (typical NdFeB)

	# IMPORTANT: Radia uses A/m for magnetization
	# M = Br / mu_0
	mu_0 = 4 * np.pi * 1e-7
	M_Am = remanence_T / mu_0  # ~954930 A/m

	# magpylib uses mm for geometry and T for polarization
	radius_mm = radius * 1000  # Convert m to mm for magpylib
	height_mm = height * 1000  # Convert m to mm for magpylib

	print(f"  Shape: Cylinder")
	print(f"  Radius: {radius*1000:.1f} mm ({radius} m)")
	print(f"  Height: {height*1000:.1f} mm ({height} m)")
	print(f"  Material: NdFeB-like")
	print(f"  Remanence Br: {remanence_T} T")
	print(f"  Magnetization M: {M_Am:.0f} A/m (Z-direction)")

	# Create magnet in Radia
	print("\n" + "-" * 70)
	print("Creating magnet in Radia...")
	print("-" * 70)

	# Use the native regular-polygon cylinder for this parity check.
	# Magnetization in A/m, geometry in meters
	n_phi = 32  # azimuthal subdivisions (32->0.5% error, 64->0.1%, 128->0.03%)

	radia_mag = radia._radia_pybind._test_analytic_cylinder([0, 0, 0], radius, height, n_phi, 'z', [0, 0, M_Am])
	print(f"[OK] Radia cylindrical magnet created (ID: {radia_mag})")
	print(f"     Subdivisions: {n_phi} segments (azimuthal)")
	print(f"     Magnetization: {M_Am:.0f} A/m")

	# Create magnet in magpylib
	print("\n" + "-" * 70)
	print("Creating magnet in magpylib...")
	print("-" * 70)

	# magpylib uses mm for position, T for polarization
	# polarization = Br (remanence) in Tesla
	magpy_mag = magpy.magnet.Cylinder(
		polarization=(0, 0, remanence_T),  # in Tesla
		dimension=(2*radius_mm, height_mm)  # (diameter, height) in mm
	)
	print(f"[OK] magpylib cylindrical magnet created")
	print(f"     Polarization (Br): {remanence_T} T")

	# Test points in meters for Radia
	print("\n" + "-" * 70)
	print("Calculating fields at test points...")
	print("-" * 70)

	# Test points in meters
	test_points_m = []

	# Points along Z-axis (above magnet)
	for z in [0.025, 0.030, 0.040, 0.050]:
		test_points_m.append([0, 0, z])

	# Points in radial direction at z=0 plane
	for r in [0.015, 0.020, 0.030]:
		test_points_m.append([r, 0, 0])

	# Points in XZ plane
	for x in [0.010, 0.020]:
		for z in [0.020, 0.030]:
			test_points_m.append([x, 0, z])

	print(f"  Number of test points: {len(test_points_m)}")
	print(f"  Point locations:")
	for i, pt in enumerate(test_points_m[:5]):
		print(f"    {i+1}. ({pt[0]*1000:.1f}, {pt[1]*1000:.1f}, {pt[2]*1000:.1f}) mm")
	if len(test_points_m) > 5:
		print(f"    ... and {len(test_points_m)-5} more points")

	# Calculate fields with both libraries
	print("\n" + "-" * 70)
	print("Field Comparison Results")
	print("-" * 70)
	print(f"{'Point (mm)':<20} {'Radia Bz (mT)':<15} {'magpylib Bz (mT)':<18} {'Difference':<12} {'Error %':<10}")
	print("-" * 70)

	max_error_percent = 0.0
	total_abs_error = 0.0
	bz_rad_first = 0.0
	bz_mag_first = 0.0

	for i, pt_m in enumerate(test_points_m):
		# Radia field calculation (coordinates in meters, returns field in Tesla)
		b_radia = radia.Field(radia_mag, 'b', pt_m)
		bx_rad, by_rad, bz_rad = b_radia[0] * 1000, b_radia[1] * 1000, b_radia[2] * 1000  # Convert T to mT

		# magpylib field calculation (coordinates in mm, returns field in T)
		pt_mm = [pt_m[0] * 1000, pt_m[1] * 1000, pt_m[2] * 1000]
		b_magpy = magpy_mag.getB(pt_mm)
		bx_mag, by_mag, bz_mag = b_magpy[0] * 1000, b_magpy[1] * 1000, b_magpy[2] * 1000  # Convert T to mT

		# Compare Bz (main component for axially magnetized cylinder)
		diff = bz_rad - bz_mag

		# Calculate relative error
		if abs(bz_mag) > 1e-6:  # Avoid division by zero
			error_percent = abs(diff / bz_mag) * 100
		else:
			error_percent = 0.0

		max_error_percent = max(max_error_percent, error_percent)
		total_abs_error += abs(diff)

		# Store first point for ratio calculation
		if i == 0:
			bz_rad_first = bz_rad
			bz_mag_first = bz_mag

		pt_str = f"({pt_m[0]*1000:.0f},{pt_m[1]*1000:.0f},{pt_m[2]*1000:.0f})"
		print(f"{pt_str:<20} {bz_rad:<15.6f} {bz_mag:<18.6f} {diff:<12.6f} {error_percent:<10.2f}")

	# Summary statistics
	print("-" * 70)
	avg_abs_error = total_abs_error / len(test_points_m)
	print(f"\nSummary:")
	print(f"  Maximum relative error: {max_error_percent:.2f}%")
	print(f"  Average absolute error: {avg_abs_error:.6f} mT")

	# Analysis note
	print("\n" + "=" * 70)
	print("ANALYSIS")
	print("=" * 70)
	print(f"\nImportant: Unit systems:")
	print(f"  - Radia: Uses A/m for magnetization, meters for geometry")
	print(f"    -> For permanent magnets: M = Br/mu_0 (in A/m)")
	print(f"    -> Field output: B in Tesla")
	print(f"  - magpylib: Uses Tesla for polarization, mm for geometry")
	print(f"    -> Polarization = Br (in Tesla)")
	print(f"    -> Field output: B in Tesla")
	print(f"\nBoth libraries model the same physics with different unit conventions.")
	print(f"\nExpected agreement: Within a few percent")
	if bz_mag_first > 0:
		ratio = bz_rad_first / bz_mag_first
		diff_percent = abs(ratio - 1.0) * 100
		print(f"Observed ratio at first point: {ratio:.3f}x ({diff_percent:.1f}% difference)")
	else:
		print(f"Observed values at first point: Radia={bz_rad_first:.2f} mT, magpylib={bz_mag_first:.2f} mT")

	# Determine if libraries agree within tolerance
	# Should agree within 10% for proper unit conversion
	tolerance_percent = 10.0
	if bz_mag_first > 0:
		ratio = bz_rad_first / bz_mag_first
		diff_percent = abs(ratio - 1.0) * 100
		passed = diff_percent < tolerance_percent
	else:
		passed = False

	# Cleanup Radia
	radia._test_reset_registry()

	print("\n" + "=" * 70)
	if passed:
		print(f"[PASS] Radia and magpylib agree within {tolerance_percent}% tolerance")
		print(f"       Difference: {diff_percent:.2f}%")
		print("=" * 70)
	else:
		print(f"[FAIL] Radia and magpylib differ by {diff_percent:.2f}%")
		print(f"       Exceeds {tolerance_percent}% tolerance")
		print(f"       Check magnetization unit conversion!")
		print("=" * 70)

	# Use assertion for pytest
	assert passed, f"Radia and magpylib differ by {diff_percent:.2f}%, exceeds {tolerance_percent}% tolerance"

def main():
	"""Run the comparison test"""
	try:
		test_cylindrical_magnet_comparison()
		print("\n*** COMPARISON TEST PASSED ***\n")
		sys.exit(0)
	except pytest.skip.Exception as e:
		print(f"\n*** TEST SKIPPED: {e} ***\n")
		sys.exit(0)
	except (AssertionError, Exception) as e:
		print(f"\n*** COMPARISON TEST FAILED: {e} ***\n")
		sys.exit(1)

if __name__ == '__main__':
	main()
