"""Guards: the public reduced HDiv equations agree with full weak assembly."""

import numpy as np
import pytest


def test_prepared_hdiv_reduced_weak_forms():
    import ngsolve as ng
    from ngsolve.meshes import MakeStructured3DMesh
    import radia
    from radia.vim._nonlinear import _EnergyMaterialQuadrature, _bh_inverse_data

    mesh = MakeStructured3DMesh(hexes=False, nx=1, ny=1, nz=1)
    fes = ng.HDiv(mesh, order=1)
    h = np.array([0., 10., 100., 1000., 10000.])
    table = np.column_stack((h, radia.MU0 * (h + 1e6 * h / (h + 300.))))
    identity = np.eye(fes.ndof)
    state = np.linspace(-30., 40., fes.ndof)
    direction = np.cos(np.arange(fes.ndof))
    with ng.TaskManager():
        owner = radia.vim.PrepareHDivMaterialOperator(
            fes, table, Backend="cpu", GramBackend="exact-dense", ExactDenseMemoryMB=64)
        B, G, _ = radia.vim.ChargeGram(fes, gram_backend="exact-dense", exact_dense_memory_mb=64)
        # Assemble the charge-space reference from independent native entries.
        dense_charge = np.array([[G.entry(i, j) for j in range(G.ndof())]
                                 for i in range(G.ndof())])
        gram = B.T @ dense_charge @ B.toarray()
        projected, stats = owner.ProjectDemagnetization(identity)
        np.testing.assert_allclose(projected, gram, atol=1e-12)
        assert stats["host_to_device_bytes"] == 0

        q = _EnergyMaterialQuadrature(fes, table)
        energy = q.update(state)
        trial, test = fes.TnT()
        gradient = ng.LinearForm(fes)
        gradient += (q.field * test) * q.measure
        gradient.Assemble()
        tangent = ng.BilinearForm(fes)
        tangent += q.bilinear_integrator((q.tangent * trial) * test)
        tangent.Assemble()
        dense_tangent = np.zeros_like(gram)
        rows, cols, vals = tangent.mat.COO()
        np.add.at(dense_tangent, (np.asarray(rows), np.asarray(cols)), np.asarray(vals))

        reduced = owner.PrepareReducedAssembly(identity)
        actual_energy, residual, jacobian = reduced.Evaluate(state)
        np.testing.assert_allclose(actual_energy, energy + .5 * state @ gram @ state)
        np.testing.assert_allclose(residual, gram @ state + gradient.vec.FV().NumPy(),
                                   rtol=1e-10, atol=1e-10)
        np.testing.assert_allclose(jacobian, gram + dense_tangent, rtol=1e-10, atol=1e-11)
        plus = reduced.Evaluate(state + 1e-3 * direction, Tangent=False)[1]
        minus = reduced.Evaluate(state - 1e-3 * direction, Tangent=False)[1]
        np.testing.assert_allclose((plus - minus) / 2e-3, jacobian @ direction,
                                   rtol=1e-7, atol=1e-9)

        elements = [el.nr for el in mesh.Elements(ng.VOL)]
        sample = owner.PrepareReducedAssembly(identity, Elements=elements[:1],
                                               Weights=np.array([2.]))
        e, r = reduced.EvaluateMaterialByElement(state, elements)
        sampled_energy, sampled_residual, _ = sample.Evaluate(state)
        np.testing.assert_allclose(sampled_energy, 2 * e[0] + .5 * state @ gram @ state)
        np.testing.assert_allclose(sampled_residual, 2 * r[0] + gram @ state, atol=1e-10)
        np.testing.assert_allclose(e.sum(), energy)
        np.testing.assert_allclose(r.sum(axis=0), gradient.vec.FV().NumPy(), atol=1e-10)

        polynomial, integral, derivative, _, barrier, cap, hcap, offset = _bh_inverse_data(*table.T)
        amplitude = np.array([0., cap / 2, cap, cap * 1.01])
        points = np.column_stack((amplitude, np.zeros((len(amplitude), 2))))
        field, _, differential, density = owner.EvaluateMaterial(points)
        clipped = np.minimum(amplitude, cap)
        extra = amplitude - clipped
        np.testing.assert_allclose(field[:, 0], polynomial(clipped) + barrier * extra)
        np.testing.assert_allclose(differential, np.where(extra > 0, barrier, derivative(clipped)))
        np.testing.assert_allclose(density, integral(clipped) - offset + hcap * extra + .5 * barrier * extra**2)
        np.testing.assert_allclose(owner.EvaluateMagnetization(field), points, atol=1e-8)

        load = owner.AssembleLoad(ng.CF((1., 0., 0.)))
        linear = owner.SolveWithReluctivity(load, 1.)
        linear_residual = gram @ linear + _mass_action(fes, linear) - load
        assert np.linalg.norm(linear_residual) <= 1e-6 * np.linalg.norm(load)
        nonlinear = owner.Solve(load)
        nonlinear_residual = reduced.Evaluate(nonlinear, Tangent=False, ReducedLoad=load)[1]
        assert np.linalg.norm(nonlinear_residual) <= 1e-6 * np.linalg.norm(load)
        with pytest.raises(ValueError, match="distinct"):
            owner.PrepareReducedAssembly(identity, Elements=[elements[0]] * 2, Weights=np.ones(2))


def _mass_action(fes, state):
    import ngsolve as ng

    trial, test = fes.TnT()
    mass = ng.BilinearForm(fes)
    mass += (trial * test) * ng.dx
    mass.Assemble()
    field = ng.GridFunction(fes)
    field.vec.FV().NumPy()[:] = state
    result = field.vec.CreateVector()
    mass.mat.Mult(field.vec, result)
    return result.FV().NumPy().copy()
