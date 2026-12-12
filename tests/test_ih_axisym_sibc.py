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


@pytest.mark.parametrize("real_cell", [False, True], ids=["surrogate", "finite-slab"])
def test_meridian_esim_heat_entry(tmp_path, real_cell):
    from netgen.geom2d import SplineGeometry
    from netgen.occ import Axes, Cylinder, OCCGeometry, Pnt, Z
    from ngsolve import GridFunction, H1, Mesh, z

    from radia import ih_thermal
    from radia.esim_cell_problem import ESIMFiniteSlabSolver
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
    temperatures = []

    class Cell:
        def __init__(self, temperature):
            self.temperature = temperature

        def solve(self, field):
            return {"converged": True,
                    "Z": 0.002 * (1 + 1j) * (1 + 0.01 * self.temperature)
                    * (1 + field / 100_000)}

    def cell_factory(temperature, frequency):
        assert frequency == 5000
        temperatures.append(temperature)
        if real_cell:
            return ESIMFiniteSlabSolver(
                half_thickness=0.02, sigma=5.8e7/(1 + 0.004*(temperature - 20)),
                frequency=frequency, mu_r=1)
        return Cell(temperature)

    options = dict(
        wp_vol=target, workpiece_contract=contract,
        source_vol=source, source_contract=contract,
        incident_real_sol=files[0], incident_imag_sol=files[1],
        heat_flux_boundaries="surface", cell_factory=cell_factory,
        esim_tolerance=1e-4, power_tolerance=1e-4,
        geometry_tolerance=0.0015, dt=0.1, t_end=3*0.1, h_conv=0,
        linear_solver="sparsecholesky", probe_point=(0.018, 0.02),
        _write_solution=False)
    if not real_cell:
        with pytest.raises(RuntimeError, match="did not converge in impedance and power"):
            SolvePEECAxisymmetricESIMHeat(**options, max_esim_iterations=1)
    result = SolvePEECAxisymmetricESIMHeat(**options, max_esim_iterations=30)
    assert result["q_source"] == "axisymmetric-peec-bem-esim"
    assert result["n_steps"] == 3
    assert len(result["step_wall_seconds"]) == 3
    assert result["T_probe_history_C"][-1] > result["T_probe_history_C"][0]
    assert result["q_surf_int_W"] > 0
    assert result["q_surf_int_W"] == pytest.approx(
        result["qsurf_projection"]["meridian_esim"]["power_W"])
    assert max(temperatures) > min(temperatures)
