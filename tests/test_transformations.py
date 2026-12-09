"""
Unit tests for radtransform.cpp - Transformation operations

Tests transformation creation and application:
- Translation (TrfTrsl)
- Rotation (TrfRot)
- Combined transformations (TrfCmbL)
- Transformation application (TrfOrnt)

TrfOrnt(obj, tr) MOVES the field source: subsequent field evaluations see the
object at the transformed position (classic Radia semantics; the field of the
moved object, not an extra copy).  Until 2026-07-10 polyhedron elements
(ObjHexahedron etc., incl. radia.magnet_box) silently IGNORED their transform
list, which is why older revisions of this file claimed TrfOrnt "adds a
symmetry copy" -- that description matched the bug, not the intended
behavior.  See tests/test_radiafield_transformed_container.py for the full
regression suite of that fix.
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../src"))

import pytest
import radia
import numpy as np


class TestTranslation:
	"""Test translation transformations"""

	def test_create_translation(self):
		"""Test creating translation transformation"""
		radia.UtiDelAll()

		# Create translation vector (in meters)
		tr = radia.TrfTrsl([0.010, 0.020, 0.030])
		assert tr > 0, "Translation should have valid index"

	def test_apply_translation(self):
		"""TrfOrnt translation moves the source: the field at the translated
		observation point equals the field of a magnet built at the
		translated position."""
		radia.UtiDelAll()

		# Magnet built directly at the translated position (reference)
		mag_ref = radia.magnet_box([0, 0, 0.05], [0.01, 0.01, 0.01], [0, 0, 954930])
		H_ref = radia.Field(mag_ref, 'h', [0.05, 0, 0.05])

		radia.UtiDelAll()

		# Magnet at origin, then TrfOrnt-translated by the same offset
		mag = radia.magnet_box([0, 0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])
		radia.TrfOrnt(mag, radia.TrfTrsl([0, 0, 0.05]))
		H_moved = radia.Field(mag, 'h', [0.05, 0, 0.05])

		assert np.linalg.norm(np.subtract(H_moved, H_ref)) <= \
			1e-10 * np.linalg.norm(H_ref)

	def test_multiple_translations(self):
		"""Two successive TrfOrnt translations compose (total offset)."""
		radia.UtiDelAll()

		mag_ref = radia.magnet_box([0.010, 0.020, 0], [0.01, 0.01, 0.01],
		                         [0, 0, 954930])
		H_ref = radia.Field(mag_ref, 'h', [0.010, 0.020, 0.030])

		radia.UtiDelAll()

		mag = radia.magnet_box([0, 0, 0], [0.01, 0.01, 0.01], [0, 0, 954930])
		radia.TrfOrnt(mag, radia.TrfTrsl([0.010, 0, 0]))
		radia.TrfOrnt(mag, radia.TrfTrsl([0, 0.020, 0]))

		H = radia.Field(mag, 'h', [0.010, 0.020, 0.030])
		assert len(H) == 3
		assert np.linalg.norm(np.subtract(H, H_ref)) <= \
			1e-10 * np.linalg.norm(H_ref)


class TestRotation:
	"""Test rotation transformations"""

	def test_create_rotation(self):
		"""Test creating rotation transformation"""
		radia.UtiDelAll()

		# Rotation around z-axis by 90 degrees
		tr = radia.TrfRot([0, 0, 0], [0, 0, 1], np.pi/2)
		assert tr > 0

	def test_apply_rotation_90deg(self):
		"""TrfOrnt 90-degree rotation moves the source: the rotated model
		reproduces the field of a magnet built directly at the rotated
		position/orientation."""
		radia.UtiDelAll()

		# Reference: magnet along y-axis with y-magnetization
		mag_ref = radia.magnet_box([0, 0.01, 0], [0.005, 0.005, 0.005], [0, 1, 0])
		H_ref = radia.Field(mag_ref, 'h', [0, 0.015, 0])

		radia.UtiDelAll()

		# Magnet along x-axis with x-magnetization, rotated +90deg about z
		mag = radia.magnet_box([0.01, 0, 0], [0.005, 0.005, 0.005], [1, 0, 0])
		radia.TrfOrnt(mag, radia.TrfRot([0, 0, 0], [0, 0, 1], np.pi / 2))
		H_rot = radia.Field(mag, 'h', [0, 0.015, 0])

		assert np.linalg.norm(np.subtract(H_rot, H_ref)) <= \
			1e-9 * np.linalg.norm(H_ref)

	def test_rotation_180deg(self):
		"""TrfOrnt 180-degree rotation about z moves the magnet to -x."""
		radia.UtiDelAll()

		mag_ref = radia.magnet_box([-0.010, 0, 0], [0.005, 0.005, 0.005],
		                         [-1, 0, 0])
		H_ref = radia.Field(mag_ref, 'h', [-0.015, 0, 0])

		radia.UtiDelAll()

		mag = radia.magnet_box([0.010, 0, 0], [0.005, 0.005, 0.005], [1, 0, 0])
		tr = radia.TrfRot([0, 0, 0], [0, 0, 1], np.pi)
		radia.TrfOrnt(mag, tr)

		H = radia.Field(mag, 'h', [-0.015, 0, 0])
		assert len(H) == 3
		assert np.linalg.norm(np.subtract(H, H_ref)) <= \
			1e-9 * np.linalg.norm(H_ref)

	def test_rotation_around_arbitrary_point(self):
		"""Test rotation around non-origin point"""
		radia.UtiDelAll()

		mag = radia.magnet_box([0.010, 0, 0], [0.005, 0.005, 0.005], [1, 0, 0])

		# Rotate around point [0.010, 0, 0] (magnet center)
		tr = radia.TrfRot([0.010, 0, 0], [0, 0, 1], np.pi/2)
		radia.TrfOrnt(mag, tr)

		# Verify field computation succeeds
		H = radia.Field(mag, 'h', [0.010, 0, 0.020])
		assert len(H) == 3


class TestCombinedTransformations:
	"""Test combining multiple transformations"""

	def test_combine_two_translations(self):
		"""Test TrfCmbL with two translations: creation succeeds and the
		combined transform can be applied and evaluated."""
		radia.UtiDelAll()

		# Create two translations (in meters)
		tr1 = radia.TrfTrsl([0.010, 0, 0])
		tr2 = radia.TrfTrsl([0, 0.020, 0])

		# Combine them
		tr_combined = radia.TrfCmbL(tr1, tr2)
		assert tr_combined > 0

		# Apply to magnet (moves the source by the combined offset)
		mag = radia.magnet_box([0, 0, 0], [0.005, 0.005, 0.005], [0, 0, 954930])
		radia.TrfOrnt(mag, tr_combined)

		# Verify field computation succeeds
		H = radia.Field(mag, 'h', [0.010, 0.020, 0.020])
		assert len(H) == 3

	def test_combine_rotation_and_translation(self):
		"""Test combining rotation and translation: the combined transform
		can be created, applied, and evaluated."""
		radia.UtiDelAll()

		# First rotate, then translate (in meters)
		tr_rot = radia.TrfRot([0, 0, 0], [0, 0, 1], np.pi/2)
		tr_trsl = radia.TrfTrsl([0.050, 0, 0])

		# Combine
		tr_combined = radia.TrfCmbL(tr_rot, tr_trsl)

		# Apply to magnet (moves the source)
		mag = radia.magnet_box([0.010, 0, 0], [0.005, 0.005, 0.005], [1, 0, 0])
		radia.TrfOrnt(mag, tr_combined)

		# Verify field computation succeeds
		H = radia.Field(mag, 'h', [0.050, 0.010, 0])
		assert len(H) == 3

	# test_multiply_transformation REMOVED (2026-01-31)
	# TrfMlt has been removed - use IMA symmetry instead
	# See docs/solver/IMA_SYMMETRY_DESIGN.md for the correct approach


# TestInversion REMOVED (2026-03-06)
# TrfInv() takes no arguments in current API - it creates an identity/inversion
# transform, not an inverse of a specific transform handle. The previous test
# incorrectly passed a transform handle to TrfInv().


class TestTransformationOnGroups:
	"""Test transformations applied to groups (containers).

	TrfOrnt on a group moves ALL members together; field evaluation applies
	the group transform to the observation point / field without mutating
	any member (thread-safe for batch evaluation -- see
	tests/test_radiafield_transformed_container.py).
	"""

	def test_transform_container(self):
		"""Translating a container moves the fields of all its members."""
		radia.UtiDelAll()

		mag1r = radia.magnet_box([0, 0.050, 0], [0.005, 0.005, 0.005],
		                       [0, 0, 954930])
		mag2r = radia.magnet_box([0.010, 0.050, 0], [0.005, 0.005, 0.005],
		                       [0, 0, 954930])
		group_ref = radia.ObjCnt([mag1r, mag2r])
		H_ref = radia.Field(group_ref, 'h', [0.005, 0.050, 0.020])

		radia.UtiDelAll()

		mag1 = radia.magnet_box([0, 0, 0], [0.005, 0.005, 0.005], [0, 0, 954930])
		mag2 = radia.magnet_box([0.010, 0, 0], [0.005, 0.005, 0.005], [0, 0, 954930])
		group = radia.ObjCnt([mag1, mag2])
		radia.TrfOrnt(group, radia.TrfTrsl([0, 0.050, 0]))

		H = radia.Field(group, 'h', [0.005, 0.050, 0.020])
		assert len(H) == 3
		assert np.linalg.norm(np.subtract(H, H_ref)) <= \
			1e-10 * np.linalg.norm(H_ref)

	def test_rotate_container(self):
		"""Rotating a container moves the fields of all its members."""
		radia.UtiDelAll()

		mag1r = radia.magnet_box([0, 0.010, 0], [0.005, 0.005, 0.005], [0, 1, 0])
		mag2r = radia.magnet_box([0, 0.020, 0], [0.005, 0.005, 0.005], [0, 1, 0])
		group_ref = radia.ObjCnt([mag1r, mag2r])
		H_ref = radia.Field(group_ref, 'h', [0, 0.015, 0])

		radia.UtiDelAll()

		mag1 = radia.magnet_box([0.010, 0, 0], [0.005, 0.005, 0.005], [1, 0, 0])
		mag2 = radia.magnet_box([0.020, 0, 0], [0.005, 0.005, 0.005], [1, 0, 0])
		group = radia.ObjCnt([mag1, mag2])
		radia.TrfOrnt(group, radia.TrfRot([0, 0, 0], [0, 0, 1], np.pi/2))

		H = radia.Field(group, 'h', [0, 0.015, 0])
		assert len(H) == 3
		assert np.linalg.norm(np.subtract(H, H_ref)) <= \
			1e-9 * np.linalg.norm(H_ref)


# TestTransformationSymmetry REMOVED (2026-01-31)
# TrfMlt has been removed - use IMA symmetry instead
# See docs/solver/IMA_SYMMETRY_DESIGN.md for the correct approach
#
# For symmetric structures (quadrupole, arrays), use:
# 1. Explicit element creation (recommended)
# 2. IMA symmetry for plane symmetry with SetIMASymmetry() and BuildIMAMatrix()


if __name__ == "__main__":
	pytest.main([__file__, "-v"])
