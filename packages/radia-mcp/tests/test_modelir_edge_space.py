"""Conformance of the second-order magnetic edge space."""

from itertools import combinations

import numpy as np
import pytest

pytest.importorskip("pxr")

import radia_mcp.modelir.usd_io
from pxr import Sdf, Usd
from radia_mcp.modelir.field_geometry import validate_field_geometry
from radia_mcp.modelir.names import scan_names


EDGE = "field:edgeSpace"
SPACE = "second_order_serendipity"


def stage_with_field(version="1.2.0"):
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    model.ApplyAPI("ModelNameAPI")
    model.GetAttribute("model:name").Set("Magnetic edge space")
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    field = stage.DefinePrim("/Model/Field")
    field.ApplyAPI("FieldAPI")
    return stage, field


@pytest.mark.parametrize("case, error", [
    ("missing_facts", None),
    ("magnetodynamic_A", None),
    ("magnetic_scalar", "vector-potential"),
    ("planar", "three_dimensional"),
    ("invalid", "second_order_serendipity"),
    ("missing_api", "FieldAPI"),
    ("old_version", None),
])
def test_edge_validation(case, error):
    stage, field = stage_with_field("1.1.0" if case == "old_version" else "1.2.0")
    field.GetAttribute(EDGE).Set("invalid" if case == "invalid" else SPACE)
    if case in {"magnetic_scalar", "magnetodynamic_A"}:
        field.GetAttribute("field:formulation").Set(case)
    if case == "planar":
        model = stage.GetDefaultPrim()
        model.ApplyAPI("ModelSpaceAPI")
        model.GetAttribute("space:kind").Set(case)
    if case == "missing_api":
        field.RemoveAPI("FieldAPI")
    if case == "old_version":
        assert scan_names(stage)["rejected"]
    elif error is None:
        assert not scan_names(stage)["rejected"]
        validate_field_geometry(stage)
    else:
        with pytest.raises(ValueError, match=error):
            validate_field_geometry(stage)


def edge_basis(point, prism, gradients=True):
    x, y, z = point
    axes = np.eye(3)
    gz = axes[2]
    if prism:
        coords = (1 - x - y, x, y)
        derivatives = (-axes[0] - axes[1], *axes[:2])
    else:
        coords = (1 - x - y - z, x, y, z)
        derivatives = (-axes.sum(axis=0), *axes)
    edges = list(combinations(range(len(coords)), 2))
    whitney = {
        (a, b): coords[a] * derivatives[b] - coords[b] * derivatives[a]
        for a, b in edges
    }
    products = [coords[a] * derivatives[b] + coords[b] * derivatives[a]
                for a, b in edges]
    faces = [term for a, b, c in combinations(range(len(coords)), 3)
             for term in (coords[c] * whitney[a, b], coords[a] * whitney[b, c])]
    if not prism:
        return np.array([*whitney.values(), *(products if gradients else []), *faces])
    height = (1 - z, z)
    return np.array([
        *(h * w for h in height for w in whitney.values()),
        *(coord * gz for coord in coords),
        *(h * g + coords[a] * coords[b] * sign * gz
          for h, sign in zip(height, (-1, 1)) for (a, b), g in zip(edges, products)),
        *(z * (1 - z) * g + coord * (1 - 2 * z) * gz
          for coord, g in zip(coords, derivatives)),
        *(h * face for h in height for face in faces),
        *(z * (1 - z) * w for w in whitney.values()),
        *(coords[a] * coords[b] * gz for a, b in edges),
    ])


def nodal_prism(point):
    x, y, z = point
    coords = (1 - x - y, x, y)
    return np.array([
        *(coord * h * (2 * coord + 2 * h - 3)
          for h in (1 - z, z) for coord in coords),
        *(4 * coords[a] * coords[b] * h
          for h in (1 - z, z) for a, b in combinations(range(3), 2)),
        *(4 * coord * z * (1 - z) for coord in coords),
    ])


def derivative(function, point):
    step = 1e-25
    return np.stack([function(point + 1j * step * axis).imag / step for axis in np.eye(3)])


def curl(function, point):
    dx, dy, dz = derivative(function, point)
    return np.stack((dy[:, 2] - dz[:, 1], dz[:, 0] - dx[:, 2], dx[:, 1] - dy[:, 0]))


@pytest.mark.parametrize("prism, gradients, count, curl_count", [
    (True, True, 28, 14),
    (False, True, 20, 11),
    (False, False, 14, 11),
])
def test_basis_and_curls(prism, gradients, count, curl_count):
    points = np.random.default_rng(371).uniform(0, 1 / 3, (48, 3))

    def basis(point):
        return edge_basis(point, prism, gradients)

    matrix = np.concatenate([basis(point).T for point in points])
    assert np.linalg.matrix_rank(matrix) == count
    assert np.linalg.matrix_rank(np.concatenate([curl(basis, point) for point in points])) == curl_count
    if prism:
        nodal = np.concatenate([derivative(nodal_prism, point) for point in points])
        assert np.linalg.matrix_rank(nodal) == 14
        assert np.linalg.matrix_rank(np.column_stack((matrix, nodal))) == count


def test_tangential_traces():
    points = np.random.default_rng(413).uniform(0, 0.5, (24, 2))
    prism, tetrahedron, reduced = [
        np.concatenate([edge_basis((x, y, 0), is_prism, gradients)[:, :2].T
                        for x, y in points])
        for is_prism, gradients in ((True, True), (False, True), (False, False))
    ]
    assert np.linalg.matrix_rank(prism) == np.linalg.matrix_rank(tetrahedron) == 8
    assert np.linalg.matrix_rank(np.column_stack((prism, tetrahedron))) == 8
    assert np.linalg.matrix_rank(reduced) == 5
    quad = np.concatenate([edge_basis((x, 0, z), True)[:, (0, 2)].T for x, z in points])
    assert np.linalg.matrix_rank(quad) == 10


def test_solve_refuses_edge_space(tmp_path):
    from radia_mcp.modelir.solve import SolveModelIR

    stage, field = stage_with_field()
    field.GetAttribute(EDGE).Set(SPACE)
    path = tmp_path / "edge.usda"
    assert stage.GetRootLayer().Export(str(path))
    with pytest.raises(ValueError, match=f"solver does not support.*{EDGE}={SPACE}"):
        SolveModelIR(path)


QUADRATURE = "field:edgeVolumeQuadrature"
RULE = "eleven_and_twenty_four_point"


@pytest.mark.parametrize("case, error", [
    ("frequency", None),
    ("missing_facts", None),
    ("unrelated_study", None),
    ("transient", "frequency studies"),
    ("missing_space", "requires authored field:edgeSpace"),
    ("invalid", RULE),
    ("old_version", None),
])
def test_edge_quadrature_validation(case, error):
    stage, field = stage_with_field("1.1.0" if case == "old_version" else "1.2.0")
    if case != "missing_space":
        field.GetAttribute(EDGE).Set(SPACE)
    field.GetAttribute(QUADRATURE).Set("invalid" if case == "invalid" else RULE)
    if case in {"frequency", "transient", "unrelated_study", "missing_facts"}:
        study = stage.DefinePrim("/Model/Study")
        study.ApplyAPI("StudyAPI")
        if case != "missing_facts":
            study.GetAttribute("study:kind").Set("frequency" if case == "frequency" else "transient")
        if case == "unrelated_study":
            other = stage.DefinePrim("/Model/Other")
            other.ApplyAPI("FieldAPI")
            study.GetRelationship("study:fields").SetTargets([other.GetPath()])
    if case == "old_version":
        assert any(QUADRATURE in message for _, message in scan_names(stage)["rejected"])
    elif error is None:
        assert not scan_names(stage)["rejected"]
        validate_field_geometry(stage)
    else:
        with pytest.raises(ValueError, match=error):
            validate_field_geometry(stage)


def test_solve_refuses_edge_quadrature(tmp_path):
    from radia_mcp.modelir.solve import SolveModelIR

    stage, field = stage_with_field()
    field.GetAttribute(EDGE).Set(SPACE)
    field.GetAttribute(QUADRATURE).Set(RULE)
    path = tmp_path / "quadrature.usda"
    assert stage.GetRootLayer().Export(str(path))
    with pytest.raises(ValueError, match=f"solver does not support.*{QUADRATURE}={RULE}"):
        SolveModelIR(path)


def test_edge_volume_rule_refuses_nonlinear_material():
    stage, field = stage_with_field()
    field.GetAttribute(EDGE).Set(SPACE)
    field.GetAttribute(QUADRATURE).Set(RULE)
    region = stage.DefinePrim("/Model/Region")
    region.ApplyAPI("RegionAPI")
    material = stage.DefinePrim("/Model/Material")
    material.ApplyAPI("MagneticMaterialAPI")
    region.GetRelationship("region:material").SetTargets([material.GetPath()])
    validate_field_geometry(stage)
    curve = stage.DefinePrim("/Model/Curve")
    curve.ApplyAPI("BHCurveAPI")
    material.GetRelationship("magnetic:bhCurve").SetTargets([curve.GetPath()])
    with pytest.raises(ValueError, match="field:edgeVolumeQuadrature.*nonlinear magnetic"):
        validate_field_geometry(stage)
    # A fixed incremental permeability about a bias state leaves the problem linear.
    material.GetRelationship("magnetic:incrementalBHCurve").SetTargets([curve.GetPath()])
    validate_field_geometry(stage)
