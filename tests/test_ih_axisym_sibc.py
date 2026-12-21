"""Independent spherical-harmonic check of the meridian reaction operator."""

import os

import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("requires the native NGSolve runtime", allow_module_level=True)

import numpy as np
from scipy.constants import mu_0

from radia.bem_axisym_sibc import AxisymmetricSIBC

pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def test_uniform_axial_field_on_impedance_sphere():
    radius = 0.02
    frequency = 5000
    impedance = 0.0002 * (1 + 1j)
    applied = 100
    # l=1 exterior Laplace mode: D eigenvalue -1/6, S=R/3,
    # and the negative surface Laplacian eigenvalue is 2/R².
    gamma = impedance / (2j * np.pi * frequency * mu_0)
    response = 1 / (2 / 3 + 2 * gamma / (3 * radius))
    expected_power = (0.5 * impedance.real * abs(applied * response)**2
                      * 8 * np.pi * radius**2 / 3)
    errors = []
    for panels in (12, 24, 48):
        angle = np.linspace(-np.pi / 2, np.pi / 2, panels + 1)
        points = radius * np.column_stack([np.cos(angle), np.sin(angle)])
        points[[0, -1], 0] = 0
        bem = AxisymmetricSIBC(points)
        result = bem.Solve(-applied * points[:, 1], impedance, frequency)
        errors.append(abs(result["power"] / expected_power - 1))
    assert errors[2] < errors[1] < errors[0]
    assert errors[-1] < 0.01


def test_bored_meridian_requires_and_responds_to_linked_flux():
    # A confined solenoid links the bore while its external H_t is zero.
    angle = np.arange(32) * (2*np.pi/32)
    rz = np.column_stack([.03 + .006*np.cos(angle), .006*np.sin(angle)])
    bem = AxisymmetricSIBC(rz, closed=True, carrier_anchor=(.03, 0.))
    potential = np.zeros(len(rz))
    flux = np.full(len(rz), 1e-6*(1+0.2j))
    with pytest.raises(ValueError, match="coil-linked flux"):
        bem.Solve(potential, .001*(1+1j), 1000)
    reaction = bem.Solve(potential, .001*(1+1j), 1000, incident_flux=flux)
    assert reaction["power"] > 0
    assert abs(reaction["loop_current"]) > 0
    dropped = bem.Solve(potential, .001*(1+1j), 1000, incident_flux=flux*0)
    assert dropped["power"] == 0


@pytest.mark.parametrize("closed", [False, True])
def test_exterior_reduction_preserves_diagonal_impedance(closed):
    """Guards: exterior reaction sign and the linked-flux row."""
    if closed:
        angle = np.arange(16) * (2 * np.pi / 16)
        points = np.column_stack([.03 + .006 * np.cos(angle), .006 * np.sin(angle)])
        bem = AxisymmetricSIBC(points, closed=True, carrier_anchor=(.03, 0))
        flux = np.full(len(points), 1e-6 * (1 + .2j))
    else:
        points = np.array([[0, -.02], [.01, -.02], [.01, .02], [0, .02]])
        bem = AxisymmetricSIBC(points)
        flux = None
    incident = -100 * points[:, 1] * (1 + .3j)
    frequency = 7000
    impedance = np.linspace(.001, .002, len(bem.edges)) * (1 + .7j)
    direct = bem.Solve(incident, impedance, frequency, incident_flux=flux)
    h0, reaction = bem.ReduceExterior(incident, incident_flux=flux)
    trace_per_field = impedance * bem.areas / (4j * np.pi**2 * frequency)
    reduced = np.linalg.solve(np.eye(len(h0)) + reaction * trace_per_field, h0)
    np.testing.assert_allclose(reduced, direct["ht"], rtol=1e-9, atol=1e-9)


def test_fem_bem_uniform_linear_bar():
    """Guards: cylindrical diffusion, reaction sign, and volumetric work."""
    import ngsolve as ng
    from netgen.geom2d import SplineGeometry
    from scipy.integrate import quad
    from scipy.special import jv

    from radia.em_material import CurieScaledBH, EMMaterial
    from radia.ih_axisym_esim import MeridianFEMBEMSource, _ordered_boundary

    radius, height = .01, .03
    frequency, sigma, mu_r = 7000, 2e6, 5
    omega = 2 * np.pi * frequency
    mu = mu_0 * mu_r
    k = np.sqrt(-1j * omega * sigma * mu)
    field = 1000 * (1 + .2j)

    def potential(r):
        return mu * field * jv(1, k * r) / (k * jv(0, k * radius))

    geo = SplineGeometry()
    geo.AddRectangle((0, 0), (radius, height), bcs=["outer", "outer", "outer", "axis"])
    mesh = ng.Mesh(geo.GenerateMesh(maxh=.002))
    points, _, _ = _ordered_boundary(mesh, {"outer"})
    bem = AxisymmetricSIBC(points)
    left, right = points[bem.edges].transpose(1, 0, 2)
    nodes, weights = np.polynomial.legendre.leggauss(12)
    r = left[:, :1] + (right - left)[:, :1] * (nodes + 1)[None, :] / 2
    trace = bem.lengths * ((r * potential(r)) @ weights) / 2
    ht = field * (right[:, 1] - left[:, 1]) / bem.lengths
    _, reaction = bem.ReduceExterior(np.zeros(len(points)))
    phi = np.r_[0, -np.cumsum(bem.lengths * (ht + reaction @ trace))]
    incident = np.linalg.solve(bem.mass, bem._exterior @ phi)
    material = CurieScaledBH(EMMaterial("synthetic", sigma, mu_r),
                             [[20, sigma]], [[750, 1.]])
    source = MeridianFEMBEMSource(
        mesh, {"outer"}, (incident, frequency, None, None), material)
    source.Update(ng.CF(20.))
    exact = np.pi * height * sigma * omega**2 * quad(
        lambda r: r * abs(potential(r))**2, 0, radius, epsabs=1e-30)[0]
    assert source.power == pytest.approx(exact, rel=1e-3)
    assert source.deposited_power == pytest.approx(source.power, rel=1e-6)


@pytest.mark.parametrize("refresh_interval", [None, 2.0])
def test_meridian_esim_heat_entry(tmp_path, refresh_interval):
    from netgen.geom2d import SplineGeometry
    from netgen.occ import Axes, Cylinder, OCCGeometry, Pnt, Z
    from ngsolve import GridFunction, H1, Mesh, z

    from radia import ih_thermal
    from radia.em_material import CurieScaledBH, EMMaterial
    from radia.ih_axisym_esim import SolvePEECAxisymmetricESIMHeat

    solid = Cylinder(Axes(Pnt(0, 0, 0), Z), r=0.02, h=0.04)
    solid.mat("workpiece")
    solid.faces.name = "surface"
    source = str(tmp_path / "source.vol")
    OCCGeometry(solid).GenerateMesh(maxh=0.005).Save(source)
    mesh = Mesh(source)
    gf = GridFunction(H1(mesh, order=1))
    files = []
    for component, coefficient in (("real", -1000), ("imag", -500)):
        path = str(tmp_path / f"{component}.sol")
        gf.Set(coefficient * z)
        gf.Save(path)
        ih_thermal.WriteFieldSidecar(
            path, mesh_path=source, mesh=mesh, fes_order=1,
            quantity=ih_thermal.INCIDENT_POTENTIAL_QUANTITY, unit="A",
            boundaries=["surface"],
            extra={"geometry": "3d", "component": component,
                   "frequency_Hz": 5000, "producer": "calc_inductance",
                   "phasor_pair": "test-coil-potential"})
        files.append(path)

    geo = SplineGeometry()
    geo.AddRectangle((0, 0), (0.02, 0.04),
                     bcs=["surface", "surface", "surface", "axis"])
    geo.SetMaterial(1, "workpiece")
    target = str(tmp_path / "target.vol")
    geo.GenerateMesh(maxh=0.005).Save(target)
    contract = {"schema": "radia.vol-label-contract.v1",
                "required": {"materials": ["workpiece"],
                             "boundaries": ["surface"]}}
    material = CurieScaledBH(EMMaterial("synthetic", 2e6, 2.0),
                             [[20, 2e6], [1000, 1e6]], [[750, 1.0]])

    options = dict(
        wp_vol=target, workpiece_contract=contract,
        source_vol=source, source_contract=contract,
        incident_real_sol=files[0], incident_imag_sol=files[1],
        heat_flux_boundaries="surface", material=material,
        esim_tolerance=1e-4, power_tolerance=1e-4,
        geometry_tolerance=0.0015, dt=1.0, t_end=5.0, h_conv=0,
        linear_solver="sparsecholesky", probe_point=(0.018, 0.02),
        _write_solution=False)
    with pytest.raises(RuntimeError, match="did not converge in impedance and power"):
        SolvePEECAxisymmetricESIMHeat(**options, max_esim_iterations=1)
    result = SolvePEECAxisymmetricESIMHeat(
        **options, max_esim_iterations=30, em_refresh_interval=refresh_interval)
    assert result["q_source"] == "axisymmetric-peec-bem-esim"
    assert result["n_steps"] == 5
    assert len(result["step_wall_seconds"]) == 5
    assert result["T_probe_history_C"][-1] > result["T_probe_history_C"][0]
    assert result["q_volume_int_W"] > 0
    assert result["q_volume_int_W"] == pytest.approx(
        result["qsurf_projection"]["meridian_esim"]["power_W"])
    audit = result["qsurf_projection"]["meridian_esim"]
    assert audit["deposited_power_W"] == pytest.approx(audit["power_W"])
    assert set(audit["cells"]) == {"planar_depth_T", "cylinder_depth_T"}
    assert len(audit["update_work"]) == audit["updates"]
    if refresh_interval is not None:
        assert audit["updates"] == 3
        assert audit["em_refresh_interval_s"] == 2.
    for update in audit["update_work"]:
        assert update["bem_solves"] >= 3
        assert update["band_solves"] == len(update["active_panels_by_band_solve"])
