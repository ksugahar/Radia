"""Round-trip the wave port and reduced-dimensional geometry schema."""

import pytest

pytest.importorskip("pxr")

from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Registers the ModelIR APIs.


def test_port_sweep_generated_region_shell_and_planar_space():
    stage = Usd.Stage.CreateInMemory()
    values = {
        "/Port": ("BoundaryConditionAPI", {
            "boundary:kind": ("port", None),
            "boundary:portNumber": (2, None),
            "boundary:portType": ("waveguide", None),
        }),
        "/Study": ("StudyAPI", {
            "study:sweepScale": ("linear", None),
            "study:sweepStart": (8e9, "Hz"),
            "study:sweepStop": (12e9, "Hz"),
            "study:sweepStep": (1e8, "Hz"),
        }),
        "/Air": ("RegionAPI", {
            "region:generatedShape": ("box", None),
            "region:generatedBoundsMin": ((-1, -2, -3), "m"),
            "region:generatedBoundsMax": ((1, 2, 3), "m"),
        }),
        "/Sphere": ("RegionAPI", {
            "region:generatedShape": ("sphere", None),
            "region:generatedCenter": ((0, 1, 2), "m"),
            "region:generatedRadius": (0.25, "m"),
        }),
        "/Shell": ("RegionAPI", {"region:thickness": (0.003, "m")}),
        "/Model": ("ModelSpaceAPI", {
            "space:planeOrigin": ((0, 0.1, 0), "m"),
            "space:planeXAxis": ((1, 0, 0), "1"),
            "space:planeNormal": ((0, -1, 0), "1"),
            "space:axisOrigin": ((0, 0.1, 0), "m"),
            "space:axisDirection": ((0, 0, 1), "1"),
        }),
    }
    for path, (api, attrs) in values.items():
        prim = stage.DefinePrim(path, "Scope")
        assert prim.ApplyAPI(api)
        for name, (value, _) in attrs.items():
            assert prim.GetAttribute(name).Set(value)

    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    for path, (_, attrs) in values.items():
        for name, (value, unit) in attrs.items():
            attr = reopened.GetPrimAtPath(path).GetAttribute(name)
            actual = tuple(attr.Get()) if isinstance(value, tuple) else attr.Get()
            assert actual == value
            assert attr.GetCustomDataByKey("unit") == unit
