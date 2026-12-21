"""Guards: ModelIR coil fields agree with on-axis analytic references."""

import math

import pytest

pytest.importorskip("pxr")
radia = pytest.importorskip("radia")

from radia_mcp.modelir import ModelIR, Output, Source
from radia_mcp.modelir.solve import SolveModelIR, _arc_supports_exact_geometry
from radia_mcp.modelir.usd_io import write_model


@pytest.fixture
def exact_arcs():
    if not _arc_supports_exact_geometry(getattr(radia, "ArcCurrent", None)):
        pytest.skip("radia:environment:unavailable (ArcCurrent lacks Perturb)")


@pytest.mark.usefixtures("exact_arcs")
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


@pytest.mark.usefixtures("exact_arcs")
@pytest.mark.parametrize("kind", ["circular_loop", "finite_solenoid"])
def test_coil_frames_rotate_field_and_round_trip(tmp_path, kind):
    import numpy as np
    from scipy.spatial.transform import Rotation
    from radia_mcp.modelir.usd_io import read_model

    rotation = Rotation.from_euler("xyz", [31, -22, 17], degrees=True)
    matrix = rotation.as_matrix()
    points = np.array([[0, 0, 0.07], [0.026, -0.019, 0.09]])
    geometry = dict(kind=kind, radius=0.1, width=0.002, height=0.002,
                    length=0.18, quadrature_order=16)
    path = tmp_path / "frame.usda"

    def field(record, samples):
        model = ModelIR("oriented coil", sources=[Source("coil", "coil", "air", current=12, geometry=record)],
                        outputs=[Output("samples", "B_at_point", points=samples.tolist())])
        write_model(path, model)
        assert read_model(path).sources[0].geometry == record
        result, = SolveModelIR(path)["fields"]
        assert set(result) == {"name", "points", "B", "H"}
        return result

    baseline = field(geometry, points)
    assert baseline == field({**geometry, "axis": [0, 0, 1], "radial_reference": [1, 0, 0]}, points)
    oriented = field({**geometry, "axis": matrix[:, 2].tolist(),
                      "radial_reference": matrix[:, 0].tolist()}, rotation.apply(points))
    for quantity in ("B", "H"):
        expected = rotation.apply(baseline[quantity])
        error = np.linalg.norm(oriented[quantity] - expected, axis=1)
        assert np.all(error <= 1e-10 * np.linalg.norm(expected, axis=1))
    with pytest.raises(ValueError, match="orthogonal unit"):
        field({**geometry, "axis": [0, 0, 2]}, points)
    with pytest.raises(ValueError, match="orthogonal unit"):
        field({**geometry, "radial_reference": [0, 0, 1]}, points)


@pytest.mark.usefixtures("exact_arcs")
def test_exact_loop_field_against_elliptic_integrals(tmp_path):
    import numpy as np
    from scipy.special import ellipe, ellipk

    radius, width, height, current = 0.1, 0.001, 0.002, 2.0
    points = [[0, 0, 0.07], [0.06, 0, 0.09], [0.18, 0, -0.04]]
    model = ModelIR(
        "Finite-section circular loop",
        sources=[Source("loop", "coil", "air", current=current, geometry={
            "kind": "circular_loop", "radius": radius, "width": width, "height": height,
        })],
        outputs=[Output("field", "B_at_point", points=points)],
    )
    path = tmp_path / "loop.usda"
    write_model(path, model)
    actual = SolveModelIR(path)["fields"][0]["B"]

    # Average the exact filament field over the rectangular conductor section.
    nodes, weights = np.polynomial.legendre.leggauss(32)
    wire_radius = radius + width * nodes[:, None] / 2
    for (r, _, z), field in zip(points, actual, strict=True):
        dz = z - height * nodes[None, :] / 2
        alpha, beta = (wire_radius + r)**2 + dz**2, (wire_radius - r)**2 + dz**2
        parameter = 4 * wire_radius * r / alpha
        k, e = ellipk(parameter), ellipe(parameter)
        br = np.zeros_like(alpha) if r == 0 else dz / r * (
            -k + (wire_radius**2 + r**2 + dz**2) / beta * e
        )
        bz = k + (wire_radius**2 - r**2 - dz**2) / beta * e
        filaments = 2e-7 * current * np.array([br, np.zeros_like(br), bz]) / np.sqrt(alpha)
        expected = filaments @ (weights / 2) @ (weights / 2)
        error = np.linalg.norm(field - expected) / np.linalg.norm(expected)
        print(f"r={r}, z={z}: relative field error={error:.6g}")
        assert error <= 1e-9


def test_exact_loop_reports_old_radia_as_unavailable(tmp_path, monkeypatch):
    from radia_mcp.modelir.entry import modelir_solve

    def old_arc(center, radii, phi, height, segments, mode, axis, density):
        pytest.fail("The unavailable constructor must not be called")

    monkeypatch.setattr(radia, "ArcCurrent", old_arc)
    path = tmp_path / "loop.usda"
    model = ModelIR("Compatibility check", sources=[Source(
        "loop", "coil", "air", current=2.0,
        geometry={"kind": "circular_loop", "radius": 0.1, "width": 0.001, "height": 0.002},
    )])
    write_model(path, model)
    result = modelir_solve(str(path))
    assert result.is_error
    message = result.content[0].text
    assert message.startswith("radia:environment:unavailable ")
    assert "after 5.6.0" in message and "Perturb" in message
