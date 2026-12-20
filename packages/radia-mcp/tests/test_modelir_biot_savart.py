"""Guards: ModelIR coil fields agree with on-axis analytic references."""

import math

import pytest

pytest.importorskip("pxr")
pytest.importorskip("radia")

from radia_mcp.modelir import ModelIR, Output, Source
from radia_mcp.modelir.solve import SolveModelIR
from radia_mcp.modelir.usd_io import write_model


@pytest.mark.parametrize("kind", ["circular_loop", "finite_solenoid"])
def test_on_axis_field(tmp_path, kind):
    radius = 0.1
    length = 0.18
    ampere_turns = 120.0
    mu0 = 4e-7 * math.pi
    points = [[0.0, 0.0, z] for z in (0.0, 0.07, 0.2)]
    geometry = {"kind": kind, "radius": radius, "width": 1e-5, "height": 1e-5}
    if kind == "finite_solenoid":
        geometry.update(length=length, quadrature_order=32)
    model = ModelIR(
        kind,
        sources=[Source("coil", "coil", "air", n_turns=60, current=2.0, geometry=geometry)],
        outputs=[Output("axis", "B_at_point", points=points)],
    )
    path = tmp_path / "case.usda"
    out = tmp_path / "result.json"
    write_model(path, model)
    field = SolveModelIR(path, out)["fields"][0]
    errors = []
    for (_, _, z), b, h in zip(points, field["B"], field["H"], strict=True):
        if kind == "circular_loop":
            expected = mu0 * ampere_turns * radius**2 / (2 * (radius**2 + z**2)**1.5)
        else:
            # Integrate the circular-loop expression along the winding.
            near, far = z - length / 2, z + length / 2
            expected = mu0 * ampere_turns / (2 * length) * (
                far / math.hypot(radius, far) - near / math.hypot(radius, near)
            )
        errors.append(math.dist(b, [0, 0, expected]) / expected)
        assert math.dist(h, [0, 0, expected / mu0]) / (expected / mu0) <= 1e-6
    print(f"{kind} max relative B error: {max(errors):.9g}")
    assert max(errors) <= 1e-6
    assert out.is_file()
