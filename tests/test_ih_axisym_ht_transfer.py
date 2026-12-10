"""Transfer the PEEC-BEM field moment onto a checked meridian mesh."""

import os

import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("requires the native NGSolve runtime", allow_module_level=True)

import numpy as np

from radia import ih_thermal

pytestmark = pytest.mark.usefixtures("ngsolve_taskmanager")


def test_meridian_bins_preserve_squared_field_moment():
    theta = np.arange(64) * (2 * np.pi / 64)
    ring = np.column_stack((np.cos(theta), np.sin(theta), np.zeros_like(theta)))
    points = np.concatenate([ring, ring + [0, 0, 2]])
    left = np.arange(len(ring))
    right = np.roll(left, -1)
    top = left + len(ring)
    next_top = right + len(ring)
    tris = np.concatenate([np.column_stack([left, right, top]),
                           np.column_stack([right, next_top, top])])
    amplitude = 3 + points[:, 0]
    profile = ih_thermal.AxisymmetricSurfaceProfile(
        points, tris, amplitude**2, bin_width=2)
    values, _ = profile.evaluate([[1, 1]])
    assert values[0] == pytest.approx(9.5)
    faceted_area = 4 * len(ring) * np.sin(np.pi / len(ring))
    assert profile.power == pytest.approx(9.5 * faceted_area)


def test_axisymmetrize_ht_preserves_squared_amplitude(tmp_path):
    from netgen.geom2d import SplineGeometry
    from netgen.occ import Axes, Cylinder, OCCGeometry, Pnt, Z
    from ngsolve import GridFunction, H1, Mesh, x

    solid = Cylinder(Axes(Pnt(0, 0, 0), Z), r=1, h=2)
    solid.mat("workpiece")
    solid.faces.name = "side"
    solid.faces.Max(Z).name = "top"
    solid.faces.Min(Z).name = "bottom"
    source_vol = str(tmp_path / "source.vol")
    OCCGeometry(solid).GenerateMesh(maxh=0.22).Save(source_vol)
    source = Mesh(source_vol)
    field = GridFunction(H1(source, order=1))
    field.Set(3 + x)
    source_sol = str(tmp_path / "source.sol")
    field.Save(source_sol)
    ih_thermal.write_field_sidecar(
        source_sol, mesh_path=source_vol, mesh=source, fes_order=1,
        quantity=ih_thermal.HT_QUANTITY, unit=ih_thermal.HT_UNIT,
        boundaries=["side"], extra={"producer": "calc_inductance",
                                    "frequency_Hz": 1000})

    geometry = SplineGeometry()
    geometry.AddRectangle((0, 0), (1, 2), bcs=["bottom", "side", "top", "axis"])
    geometry.SetMaterial(1, "workpiece")
    target_vol = str(tmp_path / "target.vol")
    geometry.GenerateMesh(maxh=0.22).Save(target_vol)
    target_sol = str(tmp_path / "target.sol")
    ih_thermal.axisymmetrize_ht(
        source_sol, target_sol, target_vol, target_boundaries=["side"],
        source_contract={"schema": "radia.vol-label-contract.v1",
                         "required": {"materials": ["workpiece"],
                                      "boundaries": ["side", "top", "bottom"]}},
        target_contract={"schema": "radia.vol-label-contract.v1",
                         "required": {"materials": ["workpiece"],
                                      "boundaries": ["side", "top", "bottom",
                                                     "axis"]}})

    mesh, ht, audit = ih_thermal.load_field(
        target_sol, quantity=ih_thermal.HT_QUANTITY)
    record = audit["sidecar_record"]
    assert record["geometry"] == "axisymmetric-rz"
    assert record["frequency_Hz"] == 1000
    transfer = record["transfer"]
    assert transfer["bin_squared_amplitude_integral_A2"] == pytest.approx(
        transfer["source_squared_amplitude_integral_A2"], rel=1e-12)
    ids = ih_thermal.boundary_vertex_numbers(mesh, ["side"])
    np.testing.assert_allclose(ht.vec.FV().NumPy()[ids], np.sqrt(9.5),
                               atol=0.045, rtol=0)
