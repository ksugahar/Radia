"""Reduced-A Newton on a periodic Kelvin exterior.

Guards: Newton and Picard give the same iron field and stored iron energy
with the exterior metric and periodic HCurl coupling enabled.
Assumes: the coil drives the iron within the straight B-H segment so both
solvers use the same constitutive law despite different sampling schemes.
"""

import os

import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("Kelvin Newton parity requires NGSolve", allow_module_level=True)

import numpy as np
import ngsolve as ng
from netgen import occ

from radia.kelvin_source import BiotSavartFluxDensityCoefficientFunction
from radia.vector_potential_solver import MU_0, VectorPotentialSolver

RADIUS = 1.0
CENTER = (3.0, 0.0, 0.0)
MU_R = 5.0
BH = [(b / (MU_R * MU_0), b) for b in (0.0, 0.5, 1.0, 1.5)]
TOL = 1e-8
EPS = 1e-4


def make_mesh():
    physical = occ.Sphere(occ.Pnt(0, 0, 0), RADIUS)
    physical.faces.name = "kelvin_int"
    iron = occ.Sphere(occ.Pnt(0, 0, 0), 0.35)
    iron.mat("iron")
    iron.maxh = 0.15
    air = physical - iron
    air.mat("air")
    exterior = occ.Sphere(occ.Pnt(*CENTER), RADIUS)
    exterior.mat("kelvin")
    exterior.faces.name = "kelvin_ext"
    geometry = occ.Glue([air, iron, exterior])
    faces = {face.name: face for solid in geometry.solids for face in solid.faces}
    faces["kelvin_int"].Identify(
        faces["kelvin_ext"], "periodic", occ.IdentificationType.PERIODIC)
    mesh = occ.OCCGeometry(geometry).GenerateMesh(maxh=0.32, grading=0.6)
    return ng.Mesh(mesh)


def coil_field():
    angles = np.linspace(0, 2 * np.pi, 9)
    loop = np.column_stack((0.45 * np.cos(angles), 0.45 * np.sin(angles),
                            np.full_like(angles, 0.45)))
    return BiotSavartFluxDensityCoefficientFunction([list(zip(loop[:-1], loop[1:]))], [1e4])


def make_solver(mesh, source):
    exterior = dict(kelvin_region="kelvin", kelvin_radius=RADIUS, kelvin_center=CENTER)
    solver = VectorPotentialSolver(
        mesh, order=1, iron_domains="iron", **exterior)
    solver.SetSourceCoefficientFunction(source)
    return solver


def iron_integral(mesh, field):
    return ng.Integrate(field, mesh, definedon=mesh.Materials("iron"), order=8)


def test_kelvin_newton_matches_picard():
    with ng.TaskManager():
        mesh = make_mesh()
        source = coil_field()
        newton = make_solver(mesh, source)
        picard = make_solver(mesh, source)
        options = dict(tol=TOL, solver="direct", eps=EPS, verbose=False)
        newton.SolveNonlinearNewton(BH, **options)
        picard.solve_nonlinear(BH, **options)
        assert picard._last_nonlinear_stats["converged"]
        actual, expected = newton.GetFluxDensity(), picard.GetFluxDensity()
        difference = actual - expected
        squared_norm = iron_integral(mesh, ng.InnerProduct(expected, expected))
        field_error = np.sqrt(iron_integral(mesh, ng.InnerProduct(difference, difference))
                              / squared_norm)
        factor = 1 / (2 * MU_R * MU_0)
        expected_energy = factor * squared_norm
        actual_energy = factor * iron_integral(mesh, ng.InnerProduct(actual, actual))
        energy_error = abs(actual_energy / expected_energy - 1)
        print(f"iron field relative L2={field_error:.9g}, "
              f"iron energy Newton={actual_energy:.12g} J, "
              f"Picard={expected_energy:.12g} J, relative error={energy_error:.9g}")
        assert field_error <= TOL, (field_error, TOL)
        assert energy_error <= TOL, (energy_error, TOL)
