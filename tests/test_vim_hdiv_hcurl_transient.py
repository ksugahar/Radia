"""Guards: reciprocal BDF1 history, original rows and discrete work balance."""

import json

import ngsolve as ng
import numpy as np
import pytest
from netgen.occ import Box, Glue, OCCGeometry, Pnt
from scipy.linalg import null_space

from radia import MU0
from radia.vim import PrepareHDivTransientEddy, SaveTransientArtifact
from radia.vim._hdiv_material_operator import _apply
from radia.vim._transient import _load


pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def _mesh():
    inner = Box(Pnt(0, 0, 0), Pnt(1, 1, 1))
    outer = Box(Pnt(1, 0, 0), Pnt(2, 1, 1))
    inner.mat("inner")
    outer.mat("outer")
    return ng.Mesh(OCCGeometry(Glue([inner, outer])).GenerateMesh(maxh=1.3))


def test_bdf1_matches_original_dense_joint_block(tmp_path):
    mesh = _mesh()
    materials = {"inner": {"magnetic": 2., "conductivity": 1.e6},
                 "outer": {"magnetic": 2., "conductivity": 2.e6}}
    h = .1
    owner = PrepareHDivTransientEddy(mesh, materials, TimeStep=h, Backend="cpu")
    space = owner.MagneticSpace
    current = owner.CurrentSpace
    z = null_space(current.Incidence.toarray())
    columns = np.eye(space.ndof)
    trial, test = space.TnT()
    mass = ng.BilinearForm(space)
    mass += (trial * test) * ng.dx
    mass.Assemble()
    a = np.column_stack([_apply(mass.mat, v) + _apply(owner._demag.mat, v) for v in columns])
    inductance = current.Inductance(Backend="cpu", Compression="dense")
    l = z.T @ inductance @ z
    r = z.T @ (current.Resistance @ z)
    c = np.array([[owner._coupling.GetEntry(i, j) for j in range(len(current.ActiveDofs))]
                  for i in range(space.ndof)]) @ z
    coupled = np.block([[a, -c], [MU0 * c.T / h, r+l/h]])
    m_prev, j_prev, external_prev = np.zeros(space.ndof), np.zeros(z.shape[1]), np.zeros(z.shape[1])
    for strength in (1., 2., -.5):
        field_h = ng.CF((0., 0., strength))
        field_a = ng.CF((-.5 * MU0 * strength * ng.y, .5 * MU0 * strength * ng.x, 0.))
        b = _load(space, field_h)
        external = z.T @ _load(current.Space, field_a)[current.ActiveDofs]
        m, j = np.split(np.linalg.solve(
            coupled, np.r_[b, (l @ j_prev + MU0 * c.T @ m_prev - external + external_prev) / h]),
            [space.ndof])
        step = owner.Advance(field_h, field_a, Tolerance=1e-8)
        np.testing.assert_allclose(step["m"], m, atol=1e-10, rtol=1e-6)
        np.testing.assert_allclose(step["j"], z @ j, atol=1e-9, rtol=1e-6)
        assert step["energy_balance_mixed_norm"] < 1
        assert step["energy_balance_residual_w"] == pytest.approx(0., abs=1e-10)
        assert sum(step["regional_joule_loss_w"].values()) == pytest.approx(step["joule_loss_w"])
        m_prev, j_prev, external_prev = m, j, external
    artifact = tmp_path / "step.json"
    SaveTransientArtifact(step, artifact)
    receipt = json.loads(artifact.read_text(encoding="utf-8"))["result"]
    np.testing.assert_array_equal(receipt["j"], step["j"])


def test_fixed_geometry_material_and_input_contract():
    mesh = _mesh()
    materials = {"inner": {"magnetic": 1., "conductivity": 1.e6},
                 "outer": {"magnetic": 1., "conductivity": 1.e6}}
    with pytest.raises(ValueError, match="TimeStep"):
        PrepareHDivTransientEddy(mesh, materials, TimeStep=0., Backend="cpu")
    with pytest.raises(ValueError, match="mesh labels"):
        PrepareHDivTransientEddy(mesh, {}, TimeStep=1., Backend="cpu")
    with pytest.raises(ValueError, match="Backend"):
        PrepareHDivTransientEddy(mesh, materials, TimeStep=1., Backend="gpu")
    owner = PrepareHDivTransientEddy(mesh, materials, TimeStep=.1, Backend="cpu")
    with pytest.raises(ValueError, match="real three-component"):
        owner.Advance((0., 0., 0.), ng.CF((0., 1j, 0.)))
    zero = owner.Advance((0., 0., 1.), (0., 0., 0.))
    assert zero["time_s"] == .1
    assert zero["m"].size == 0
    np.testing.assert_array_equal(zero["j"], 0.)
    assert zero["joule_loss_w"] == 0.


def test_air_has_no_magnetization_and_keeps_eddy_current():
    mesh = _mesh()
    materials = {"inner": {"magnetic": 2., "conductivity": 1.e6},
                 "outer": {"magnetic": 1., "conductivity": 2.e6}}
    owner = PrepareHDivTransientEddy(mesh, materials, TimeStep=.1, Backend="cpu")
    step = owner.Advance((0., 0., 1.), (-.5*MU0*ng.y, .5*MU0*ng.x, 0.),
                         MagneticFluxDensity=True)
    air = mesh.Materials("outer")
    assert ng.Integrate(step["M"]*step["M"], mesh, definedon=air) == 0.
    assert ng.Integrate(step["J"]*step["J"], mesh, definedon=air) > 0.
    assert step["regional_material_energy_j"]["outer"] == 0.
    assert step["regional_joule_loss_w"]["outer"] > 0.
    assert step["magnetic_relative_residual"] < 1e-6


def test_linear_shell_recovers_interface_normal_jump():
    """Guard the static normal jump between unequal permeabilities."""
    from netgen.occ import Sphere

    inner = Sphere(Pnt(0., 0., 0.), .1)
    inner.mat("inner")
    shell = Sphere(Pnt(0., 0., 0.), .13) - inner
    shell.mat("shell")
    mesh = ng.Mesh(OCCGeometry(Glue([inner, shell])).GenerateMesh(maxh=.13))
    materials = {"inner": {"magnetic": 4., "conductivity": 1.e6},
                 "shell": {"magnetic": 2., "conductivity": 0.}}
    applied = (0., 0., 1.)
    owner = PrepareHDivTransientEddy(mesh, materials, TimeStep=.1, Backend="cpu", InitialH=applied)
    step = owner.Advance(applied, (0., 0., 0.))
    xyz = ng.CF((ng.x, ng.y, ng.z))
    radius = ng.sqrt(xyz * xyz)
    axial = ng.CF(applied)
    dipole = (axial - 3 * ng.z * xyz / radius**2) / radius**3
    expected = mesh.MaterialCF({
        "inner": (4 * 2197/4128) * axial,
        "shell": 2 * (2197/3096 * axial - 2197/12384000 * dipole),
    })
    actual = mesh.MaterialCF({"inner": 4/3, "shell": 2.}) * step["M"]
    error = actual - expected
    relative = np.sqrt(ng.Integrate(error*error, mesh, order=8)
                       / ng.Integrate(expected*expected, mesh, order=8))
    assert relative < .04, (relative, .04)
