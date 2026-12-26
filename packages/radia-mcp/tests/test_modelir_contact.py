"""Guards: discrete contact geometry and authored contact validation."""

import numpy as np
import pytest

pytest.importorskip("pxr")
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.mechanical_contact import flat_pieces, node_piece_gap
from radia_mcp.modelir.names import require_known_names

OPTION = "contact:discretization"
PRIMARY = "contact:primarySupport"
SECONDARY = "contact:secondarySupport"
FRICTION = "contact:frictionCoefficient"
TRIANGLE = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0],
                     [0.5, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0]])


def test_oriented_partition():
    edge = np.array([0, 1, 0.5])
    assert [edge[b] - edge[a] for a, b in flat_pieces("edge3")] == [0.5, 0.5]
    pieces = flat_pieces("tri6")
    assert set(pieces) == {(0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5)}
    for a, b, c in pieces:
        assert np.cross(TRIANGLE[b]-TRIANGLE[a], TRIANGLE[c]-TRIANGLE[a])[2] == 0.25


def test_curved_face_differs_from_flat_pieces():
    vertices = TRIANGLE.copy()
    vertices[3:, 2] = 1
    # At the centroid the three quadratic midside weights are each 4/9.
    point = np.array([1/3, 1/3, 4/3])
    candidates = [node_piece_gap(point, vertices[list(piece)], [0, 0, 1])
                  for piece in flat_pieces("tri6")]
    distance = min(abs(gap) for gap, weights, _ in candidates if min(weights) >= 0)
    assert distance == pytest.approx(1/3)


@pytest.mark.parametrize("piece,outward", [
    ([[0, 0], [2, 1]], [0, 1]),
    ([[0, 0, 0], [2, 0, 1], [0, 1, 0]], [0, 0, 1]),
])
def test_force_moment_virtual_work_and_overlap(piece, outward):
    vertices = np.array(piece, dtype=float)
    point = np.mean(vertices, axis=0)
    gap, weights, normal = node_piece_gap(point, vertices, outward)
    assert gap == pytest.approx(0)
    assert weights == pytest.approx(np.full(len(vertices), 1/len(vertices)))
    assert node_piece_gap(point - 0.25 * normal, vertices, outward)[0] == pytest.approx(-0.25)
    force = 2.3 * normal
    forces = np.vstack([force, -weights[:, None] * force])
    positions = np.vstack([point + 0.5 * normal, vertices])
    assert forces.sum(axis=0) == pytest.approx(np.zeros_like(force))
    if point.size == 2:
        positions = np.column_stack([positions, np.zeros(len(positions))])
        forces_3d = np.column_stack([forces, np.zeros(len(forces))])
    else:
        forces_3d = forces
    assert np.cross(positions, forces_3d).sum(axis=0) == pytest.approx(np.zeros(3))

    motion = np.sin(np.arange(forces.size)).reshape(forces.shape)
    step = 1e-6
    plus, minus = [
        node_piece_gap(point + sign * step * motion[0], vertices + sign * step * motion[1:],
                       outward)[0]
        for sign in (1, -1)
    ]
    assert 2.3 * (plus - minus) / (2 * step) == pytest.approx(np.sum(forces * motion))


@pytest.mark.parametrize("piece", [[[0, 0], [1, 0]], [[0, 0, 0], [1, 0, 0], [0, 1, 0]]])
def test_outward_direction_sets_the_sign_for_either_vertex_order(piece):
    vertices = np.array(piece, dtype=float)
    up = np.eye(vertices.shape[1])[-1]
    point = np.mean(vertices, axis=0) + 0.2 * up
    for ordered in (vertices, vertices[::-1]):
        for sign in (1, -1):
            gap, _, normal = node_piece_gap(point, ordered, sign * up)
            assert gap == pytest.approx(sign * 0.2)
            assert normal == pytest.approx(sign * up)


@pytest.fixture
def contact():
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    model.ApplyAPI("ModelSpaceAPI")
    stage.SetDefaultPrim(model)
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.2.0")
    model.GetAttribute("space:kind").Set("three_dimensional")
    boundary = stage.DefinePrim("/Model/Contact")
    boundary.ApplyAPI("ContactAPI")
    boundary.ApplyAPI("BoundaryConditionAPI")
    boundary.GetAttribute(OPTION).Set("node_to_flat_facet")
    boundary.GetAttribute(FRICTION).Set(0.0)
    boundary.GetAttribute("boundary:kind").Set("interface_contact")
    field = stage.DefinePrim("/Model/Field")
    field.ApplyAPI("FieldAPI")
    field.GetAttribute("field:formulation").Set("elastic")
    boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    for relation, label in ((PRIMARY, "Primary"), (SECONDARY, "Secondary")):
        support = stage.DefinePrim("/Model/" + label)
        support.ApplyAPI("GeometryBindingAPI")
        support.GetAttribute("geometry:elementKind").Set("tri6")
        boundary.GetRelationship(relation).SetTargets([support.GetPath()])
    return stage, boundary


@pytest.mark.parametrize("missing", [False, True])
def test_contact_accepts_valid_and_unknown_facts(contact, missing):
    stage, boundary = contact
    if missing:
        for path, name in [("/Model", "space:kind"), ("/Model/Contact", FRICTION),
                           ("/Model/Contact", "boundary:kind"), ("/Model/Field", "field:formulation"),
                           ("/Model/Secondary", "geometry:elementKind")]:
            stage.GetPrimAtPath(path).GetAttribute(name).Clear()
    require_known_names(stage)
    validate_laws(stage)


def test_planar_contact_uses_edges_of_second_order_triangles(contact):
    stage, _ = contact
    stage.GetPrimAtPath("/Model").GetAttribute("space:kind").Set("planar")
    validate_laws(stage)
    stage.GetPrimAtPath("/Model/Primary").GetAttribute("geometry:elementKind").Set("tri3")
    with pytest.raises(ValueError, match=PRIMARY):
        validate_laws(stage)


@pytest.mark.parametrize("path,name,value,diagnostic", [
    ("Contact", OPTION, "other", OPTION),
    ("Contact", FRICTION, 0.1, FRICTION),
    ("Contact", "boundary:kind", "traction", "boundary:kind"),
    ("Field", "field:formulation", "electrostatic", "elastic field"),
    ("", "space:kind", "axisymmetric", "axisymmetric"),
    ("Primary", "geometry:elementKind", "tri3", PRIMARY),
    ("Secondary", "geometry:elementKind", "quad8", SECONDARY),
])
def test_contact_rejects_incompatible_facts(contact, path, name, value, diagnostic):
    stage, _ = contact
    assert stage.GetPrimAtPath("/Model" + ("/" + path if path else "")).GetAttribute(name).Set(value)
    with pytest.raises(ValueError, match=diagnostic):
        validate_laws(stage)


@pytest.mark.parametrize("relation,targets", [
    (PRIMARY, []), (SECONDARY, ["/Missing"]), (SECONDARY, ["/Model/Primary"]),
])
def test_contact_rejects_bad_supports(contact, relation, targets):
    stage, boundary = contact
    boundary.GetRelationship(relation).SetTargets(targets)
    with pytest.raises(ValueError, match=relation):
        validate_laws(stage)


def test_contact_requires_v12(contact):
    stage, _ = contact
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match=OPTION):
        require_known_names(stage)


@pytest.mark.parametrize("issue,diagnostic", [
    (None, None), ("unknown", None), ("length", "normalStiffnessPerArea.*length"),
    ("negative", "normalStiffnessPerArea.*positive"), ("infinite", "normalStiffnessPerArea.*finite"),
    ("planar", "space"), ("axisymmetric", "space"), ("legacy", "normalStiffnessPerArea"),
    ("no_method", "normalStiffnessPerArea"), ("friction", FRICTION),
    ("tolerance", "penetrationTolerance"), ("kind", SECONDARY),
    ("two_supports", PRIMARY), ("overlap", SECONDARY), ("field", "elastic"),
    ("transient", "study:kind"), ("nonlinear", "geometricNonlinearity"),
])
def test_matched_contact_validation(contact, issue, diagnostic):
    """Guards: matched contact metadata and incompatibilities.

    Assumes: coincident elastic supports described by primary mesh indices.
    """
    from test_modelir_acoustic_laws import api

    stage, boundary = contact
    boundary.GetAttribute(OPTION).Set("node_to_flat_facet" if issue == "legacy" else "matched_face_penalty")
    stiffness = boundary.GetAttribute("contact:normalStiffnessPerArea")
    if issue != "unknown":
        stiffness.Set({"length": [2], "negative": [2, -3], "infinite": [2, float("inf")]}.get(issue, [2, 3]))
        stage.GetPrimAtPath("/Model/Primary").GetAttribute("geometry:elementIndices").Set([4, 7])
    if issue in ("planar", "axisymmetric"):
        stage.GetDefaultPrim().GetAttribute("space:kind").Set(issue)
    if issue == "no_method":
        boundary.GetAttribute(OPTION).Clear()
    if issue == "friction":
        boundary.GetAttribute(FRICTION).Set(0.1)
    if issue == "tolerance":
        boundary.GetAttribute("contact:penetrationTolerance").Set(0.01)
    if issue == "kind":
        stage.GetPrimAtPath("/Model/Secondary").GetAttribute("geometry:elementKind").Set("tri3")
    if issue == "two_supports":
        stage.DefinePrim("/Model/Extra")
        boundary.GetRelationship(PRIMARY).AddTarget("/Model/Extra")
    if issue == "overlap":
        boundary.GetRelationship(SECONDARY).SetTargets(["/Model/Primary"])
    if issue == "field":
        stage.GetPrimAtPath("/Model/Field").GetAttribute("field:formulation").Set("electrostatic")
    if issue in ("transient", "nonlinear"):
        api(stage, "Study", "StudyAPI", [
            ("study:kind", "transient" if issue == "transient" else "stationary"),
            ("study:geometricNonlinearity", issue == "nonlinear"),
        ], [("study:fields", ["/Model/Field"])])
    require_known_names(stage)
    if diagnostic:
        with pytest.raises(ValueError, match=diagnostic):
            validate_laws(stage)
    else:
        validate_laws(stage)


def test_matched_face_uniform_and_tangential_displacements():
    """Guards: zero traction for opening or slip and opposing compressive resultants.

    Assumes: a flat triangle of area one with matched nodes and unit normal.
    """
    from radia_mcp.modelir.mechanical_contact import matched_face_nodal_forces

    vertices = [(0, 0, 0), (2, 0, 0), (0, 1, 0)]
    primary = np.zeros((6, 3))
    for shift, resultant in [((0, 0, -0.2), 3), ((0, 0, 0.2), 0), ((0.3, 0.4, 0), 0)]:
        first, second = matched_face_nodal_forces(
            vertices, primary, primary + shift, (0, 0, 1), 15)
        assert second.sum(axis=0) == pytest.approx((0, 0, resultant))
        assert first == pytest.approx(-second)
        assert second[:, :2] == pytest.approx(np.zeros((6, 2)))


def test_matched_face_force_is_negative_energy_gradient():
    """Guards: the force derivative for partial contact under the seven-point rule.

    Assumes: unit surface Jacobian and a mixed opening and closing displacement.
    """
    from radia_mcp.modelir.mechanical_contact import matched_face_gap, matched_face_nodal_forces

    vertices = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
    primary = np.zeros((6, 3))
    secondary = primary.copy()
    secondary[:, 2] = [-0.3, 0.5, 0.5, 0.1, 0.5, 0.1]
    normal = (0, 0, 1)
    stiffness = 9
    points = [((1 / 3,) * 3, 0.225)]
    for unique, repeated, weight in [(0.059715871789770, 0.470142064105115, 0.132394152788506),
                                     (0.797426985353087, 0.101286507323456, 0.125939180544827)]:
        for i in range(3):
            points.append((tuple(unique if i == j else repeated for j in range(3)), weight))

    assert 0 < sum(matched_face_gap(point, primary, secondary, normal) < 0
                   for point, _ in points) < len(points)

    def energy(displacements):
        return sum(weight * min(matched_face_gap(point, primary, displacements, normal), 0)**2
                   for point, weight in points) * stiffness / 4

    _, force = matched_face_nodal_forces(vertices, primary, secondary, normal, stiffness)
    for i in range(6):
        step = np.zeros((6, 3))
        step[i, 2] = 1e-6
        gradient = (energy(secondary + step) - energy(secondary - step)) / 2e-6
        assert force[i, 2] == pytest.approx(-gradient, abs=1e-9)
