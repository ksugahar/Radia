"""Guards: mapped HEX BDM1 exterior H against an independent volume dipole.
Assumes: all probes lie outside the prescribed magnetization mesh.
"""
import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
from ngsolve.meshes import MakeStructured3DMesh

import radia
from radia.mesh_curve import StraightCurveOrder


def test_mapped_hex_exterior_quadrature():
    mesh = StraightCurveOrder(MakeStructured3DMesh(
        hexes=True, nx=1, ny=1, nz=1,
        mapping=lambda x, y, z: (x, y, z + 0.45*x*y*z)), 2)
    points = np.array(((0.62, 0.62, 1.46), (0.85, 0.82, 1.49), (0.15, 0.20, 1.42)))

    with ng.TaskManager():
        source = radia.MagnetizationSource(mesh, (0., 0., 1000.), order=1, curve_order=2)
        actual = np.asarray(radia.Field(source, "h", points, algorithm="direct"))
        magnetization = source.magnetization
        expected = []
        for point in points:
            displacement = ng.CF(tuple(point)) - ng.CF((ng.x, ng.y, ng.z))
            radius_squared = displacement * displacement
            kernel = (3 * displacement * (magnetization * displacement) / radius_squared
                      - magnetization) / (4 * np.pi * radius_squared * ng.sqrt(radius_squared))
            expected.append(ng.Integrate(kernel, mesh, order=64))

    expected = np.asarray(expected)
    relative_rms = np.linalg.norm(actual - expected) / np.linalg.norm(expected)
    assert relative_rms <= 1e-8, f"relative RMS H error {relative_rms:.12g}; expected <= 1e-8"
