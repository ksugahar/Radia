"""Solid round permanent-magnet GEOMETRY for Radia (cylinder, sphere).

Cylinders use extruded regular polygons and spheres use stacked disks.

UNITS
-----
Magnetization is in A/m.  For a
remanence Br [T] pass ``M = Br / mu0`` (mu0 = 4*pi*1e-7), i.e. Br * 7.9577e5.

VERIFIED (R=10, L=20, Br=1.2; run via PowerShell -- see tests/test_round_bodies.py):
  * cyl_mag axial on-axis field == equivalent-solenoid analytic to ~1e-3
    (N-gon faceting, convergent in nseg).
  * sphere_mag center field == (2/3)Br (demag N=1/3) to ~6e-4 (convergent in nz).
"""

import math
import radia

# Work-plane axes for each extrusion axis
_PERP = {"z": (0, 1), "x": (1, 2), "y": (2, 0)}


def _ngon(cu, cv, R, n):
    """Regular n-gon of circum-radius R centred at (cu, cv) in a 2D plane."""
    return [[cu + R * math.cos(2.0 * math.pi * i / n),
             cv + R * math.sin(2.0 * math.pi * i / n)] for i in range(n)]


def _mesh_disk(axial_center, height, polygon, axis, magnetization):
    from netgen.occ import Axes, OCCGeometry, Pnt, Vec, WorkPlane, X, Y, Z
    from ngsolve import Mesh

    axis_index = "xyz".index(axis)
    local_x = _PERP[axis][0]
    directions = X, Y, Z
    origin = [0.0, 0.0, 0.0]
    origin[axis_index] = axial_center - height / 2.0
    displacement = [0.0, 0.0, 0.0]
    displacement[axis_index] = height
    plane = WorkPlane(Axes(Pnt(*origin), n=directions[axis_index],
                           h=directions[local_x])).MoveTo(*polygon[0])
    for point in polygon[1:]:
        plane = plane.LineTo(*point)
    solid = plane.Close().Face().Extrude(Vec(*displacement))
    points_u, points_v = zip(*polygon)
    maxh = max(height, max(points_u) - min(points_u), max(points_v) - min(points_v))
    mesh = Mesh(OCCGeometry(solid).GenerateMesh(maxh=maxh))
    return radia.Compound.FromMesh(mesh, magnetization=magnetization)


def cyl_mag(center, radius, height, magnetization, axis="z", nseg=72):
    """Solid cylinder magnet as an extruded regular ``nseg``-gon.

    The polygon faceting error in the field
    is O(1/nseg^2) (nseg=72 -> ~1e-3).

    Args:
        center: [x, y, z] centre of the cylinder.
        radius: cylinder radius (circum-radius of the N-gon).
        height: full length along ``axis``.
        magnetization: [Mx, My, Mz] in A/m (global frame).
        axis: extrusion axis "x" | "y" | "z".
        nseg: number of polygon sides (>= 3).

    Returns:
        Owning Radia compound.
    """
    axis = axis.lower()
    if axis not in _PERP:
        raise ValueError("axis must be 'x', 'y' or 'z'")
    if nseg < 3:
        raise ValueError("nseg must be >= 3")
    iu, iv = _PERP[axis]
    ia = {"x": 0, "y": 1, "z": 2}[axis]
    poly = _ngon(center[iu], center[iv], radius, nseg)
    return _mesh_disk(center[ia], height, poly, axis, magnetization)


def sphere_mag(center, radius, magnetization, nz=80, nseg=48, axis="z"):
    """Solid sphere magnet as a stack of extruded polygonal disks.

    Each z-slice is a meshed polygon of radius sqrt(R^2 - z_mid^2). The slices
    are assembled into an owning Radia compound.  Staircase error O(1/nz^2) + faceting O(1/nseg^2)
    (nz=80, nseg=48 -> ~6e-4 on the centre field).

    Args:
        center: [x, y, z] centre of the sphere.
        radius: sphere radius.
        magnetization: [Mx, My, Mz] in A/m (global frame).
        nz: number of stacked disks along ``axis``.
        nseg: polygon sides per disk.
        axis: stacking axis "x" | "y" | "z".

    Returns:
        Owning Radia compound.
    """
    axis = axis.lower()
    if axis not in _PERP:
        raise ValueError("axis must be 'x', 'y' or 'z'")
    ia = {"x": 0, "y": 1, "z": 2}[axis]
    iu, iv = _PERP[axis]
    R = float(radius)
    disks = []
    for k in range(nz):
        a0 = -R + 2.0 * R * k / nz
        a1 = -R + 2.0 * R * (k + 1) / nz
        amid = 0.5 * (a0 + a1)
        dz = a1 - a0
        rk = math.sqrt(max(R * R - amid * amid, 0.0))
        if rk < 1.0e-9:
            continue
        poly = _ngon(center[iu], center[iv], rk, nseg)
        disks.append(_mesh_disk(center[ia] + amid, dz, poly, axis, magnetization))
    return radia.Compound(disks)
