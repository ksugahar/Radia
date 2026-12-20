import json

import pytest

from radia_mcp.modelir import ModelIR, OpenBoundary


def test_open_boundary_round_trip():
    boundary = OpenBoundary("shell_transform", (1, 2, 3), 4, 6, "air", "shell", "exterior")
    model = ModelIR("example", open_boundary=boundary)
    assert ModelIR.from_dict(json.loads(json.dumps(model.to_dict()))) == model
    assert ModelIR.from_dict({"name": "legacy"}).open_boundary is None
    boundary.validate_enclosure([(1, 2, 3)])
    with pytest.raises(ValueError, match="strictly enclose"):
        boundary.validate_enclosure([(5, 2, 3)])


def test_open_boundary_radii():
    assert OpenBoundary("kelvin", (0, 0, 0), 1).outer_radius is None
    with pytest.raises(ValueError, match="must exceed"):
        OpenBoundary("shell_transform", (0, 0, 0), 1, 1)


def test_usd_open_boundary_round_trip():
    usd = pytest.importorskip("pxr.Usd")
    from radia_mcp.modelir.usd_io import read_open_boundary, write_open_boundary

    stage = usd.Stage.CreateInMemory()
    assert read_open_boundary(stage) is None
    boundary = OpenBoundary(
        "shell_transform", (1, 2, 3), 4, 6, "/Model/Air", "/Model/Shell", "/Model/Exterior"
    )
    write_open_boundary(stage, boundary)
    assert read_open_boundary(stage) == boundary
