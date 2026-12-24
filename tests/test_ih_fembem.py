"""Focused checks for the revolved induction-heating discretization."""

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import csr_matrix

ng = pytest.importorskip("ngsolve")

from radia.ih_fembem import (
    RevolveLayeredMesh, VolumeFEMBEMSource, _HarmonicFactor, _RevolvedBoundary,
    _RotationInverse, _check_revolved_boundary, _csr,
)


MERIDIAN = [(0.015, -0.015), (0.030, -0.015), (0.030, 0.015), (0.015, 0.015)]


@pytest.mark.parametrize("planes", [4, 7])
def test_revolved_mesh_refuses_invalid_planes(planes):
    with pytest.raises(ValueError, match="even number of planes"):
        RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, planes)


def test_revolved_mesh_refuses_folded_layers():
    with pytest.raises(ValueError, match="layer"):
        RevolveLayeredMesh(MERIDIAN, [0.008], 0.008, 6)


def test_rotation_boundary_preserves_complex_phase():
    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        boundary = _RevolvedBoundary(mesh, 1, 6, dense_bytes_limit=2**25)
        rhs = np.random.default_rng(19).standard_normal(boundary.flux.ndof)
        phase = np.exp(0.7j)
        np.testing.assert_allclose(boundary.Apply(phase * rhs), phase * boundary.Apply(rhs),
                                   rtol=1e-12, atol=1e-12)


def test_harmonic_factor_keeps_signed_imaginary_offsets():
    stiffness = csr_matrix([[3, 1j], [-1j, 4]])
    mass = csr_matrix([[2, -0.4j], [0.4j, 3]])
    rng = np.random.default_rng(11)
    rhs = rng.normal(size=(2, 5)) + 1j * rng.normal(size=(2, 5))
    ng.SetNumThreads(2)
    with ng.TaskManager():
        factor = _HarmonicFactor(stiffness, mass)
        solution = factor.Solve(rhs)
        opposite = factor.Solve(rhs, transpose=True)
    reference = lu_factor((stiffness + 1j * mass).toarray())
    np.testing.assert_allclose(solution, lu_solve(reference, rhs), atol=1e-13)
    np.testing.assert_allclose(opposite, lu_solve(reference, rhs, trans=1), atol=1e-13)


@pytest.mark.parametrize("planes", [6, 8])
def test_rotation_inverse_matches_unreduced_coupled_operator(planes):
    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.02, planes)
        boundary = _RevolvedBoundary(mesh, 1, planes, dense_bytes_limit=2**25)
        u, v = boundary.volume.TnT()
        mu0 = 4e-7 * np.pi
        k = _csr(ng.BilinearForm(ng.curl(u) * ng.curl(v) / (20 * mu0) * ng.dx).Assemble().mat)
        m = _csr(ng.BilinearForm((2 * np.pi * 7000 * 5e6) * u * v * ng.dx).Assemble().mat)
        rng = np.random.default_rng(7)
        loop = np.zeros(k.shape[0])
        loop[boundary.volume_orbits] = rng.normal(size=boundary.volume_orbits.shape[1])
        rhs = rng.normal(size=len(loop)) + 1j * rng.normal(size=len(loop))
        result = _RotationInverse(boundary, k, m, loop)(rhs)
    trace = boundary.trace
    coupled = ((k + 1j * m) @ result + loop * (loop @ result)
               + trace.T @ boundary.Apply(trace @ result) / mu0)
    np.testing.assert_allclose(coupled, rhs, rtol=1e-9, atol=1e-9)


@pytest.mark.parametrize("order", [1, 2])
def test_point_rules_in_heat_load_and_assembly(order):
    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        rule = ng.comp.IntegrationRuleSpace(mesh, order=2 * order)
        rules = rule.GetIntegrationRules()
        assert ng.ET.PRISM in rules and ng.ET.HEX in rules
        coefficient = ng.GridFunction(rule)
        points = coefficient.vec.FV().NumPy()
        points[:] = np.random.default_rng(17).uniform(1, 2, len(points))
        space = ng.H1(mesh, order=order)
        u, v = space.TnT()
        expression = coefficient * u * v
        scalar = ng.SymbolicBFI(expression, simd_evaluate=False)
        for kind, quadrature in rules.items():
            scalar.SetIntegrationRule(kind, quadrature)
        reference = ng.BilinearForm(space)
        reference += scalar
        expected = _csr(reference.Assemble().mat)
        simd = ng.BilinearForm(expression * ng.dx(intrules=rules))
        actual = _csr(simd.Assemble().mat)
        assert abs(actual - expected).max() < 1e-12 * abs(expected).max()
        source = object.__new__(VolumeFEMBEMSource)
        source.loss, source._loss_rules = coefficient, rules
        load = ng.LinearForm(space)
        load += source.heat_load(v)
        linear = ng.GridFunction(space)
        linear.Set(1 + 10 * ng.z)
        weak = load.Assemble().vec.InnerProduct(linear.vec)
        integral = ng.Integrate(coefficient * linear * ng.dx(intrules=rules), mesh)
        assert weak == pytest.approx(integral, rel=1e-12)
        points[:] = np.roll(points, 1)
        assert abs(_csr(simd.Assemble().mat) - expected).max() > 1e-5 * abs(expected).max()


def test_source_boundary_refuses_wrong_plane_count():
    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        with pytest.raises(ValueError, match="plane count|rotation period|rotation sectors"):
            _check_revolved_boundary(mesh, 8)


@pytest.mark.parametrize("mutation", ["missing_strip", "wrong_label"])
def test_source_boundary_refuses_missing_or_mislabeled_faces(mutation):
    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = RevolveLayeredMesh(MERIDIAN, [0.001], 0.008, 6)
        boundary = list(mesh.Elements(ng.BND))
        if mutation == "missing_strip":
            per_sector = len(boundary) // 6
            boundary = [face for i, face in enumerate(boundary) if i % per_sector != 0]
            expected = "missing exterior faces"
        else:
            boundary[0] = SimpleNamespace(faces=boundary[0].faces, mat="surface")
            expected = "Boundary labels"
        altered = SimpleNamespace(Elements=lambda region: boundary if region == ng.BND else mesh.Elements(region))
        with pytest.raises(ValueError, match=expected):
            _check_revolved_boundary(altered, 6)
