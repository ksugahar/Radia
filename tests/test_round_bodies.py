"""Verify radia.round_bodies solid round-magnet builders (cylinder, sphere).

Magnetization is in A/m (M = Br/mu0)."""
import math
import pytest

radia = pytest.importorskip("radia")

from radia import round_bodies

MU0 = 4.0e-7 * math.pi
BR = 1.2
M = BR / MU0


def _cyl_axial_analytic(R, L, z):
    a = (z + L / 2) / math.sqrt((z + L / 2) ** 2 + R ** 2)
    b = (z - L / 2) / math.sqrt((z - L / 2) ** 2 + R ** 2)
    return 0.5 * BR * (a - b)


def test_cylinder_axial_z():
    R, L = 10.0, 20.0
    c = round_bodies.CylinderMagnet([0, 0, 0], R, L, [0, 0, M], axis="z", nseg=72)
    for z in (0.0, 5.0, 10.0, 20.0, 30.0):
        b = radia.Field(c, "bz", [0, 0, z])
        a = _cyl_axial_analytic(R, L, z)
        assert abs(b - a) / abs(a) < 3e-3, (z, b, a)


def test_cylinder_axis_x():
    """axis='x' cylinder: on-axis Bx == the same axial closed form (symmetry)."""
    R, L = 10.0, 20.0
    c = round_bodies.CylinderMagnet([0, 0, 0], R, L, [M, 0, 0], axis="x", nseg=72)
    for x in (0.0, 10.0, 30.0):
        b = radia.Field(c, "bx", [x, 0, 0])
        a = _cyl_axial_analytic(R, L, x)
        assert abs(b - a) / abs(a) < 3e-3, (x, b, a)


def test_sphere_center_demag():
    """Uniformly magnetized sphere center field == (2/3)Br (demag N=1/3)."""
    s = round_bodies.SphereMagnet([0, 0, 0], 10.0, [0, 0, M], nz=80, nseg=48)
    b = radia.Field(s, "bz", [0, 0, 0])
    a = 2.0 / 3.0 * BR
    assert abs(b - a) / a < 2e-3, (b, a)
