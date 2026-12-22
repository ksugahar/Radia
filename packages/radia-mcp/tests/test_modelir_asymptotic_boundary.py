"""Guards: asymptotic boundary context and multipole return ratios.
Assumes: order two uses the spherical tangential multipole law.
"""
from itertools import product

import pytest

from radia_mcp.modelir.asymptotic_boundary import (
    asymptotic_coefficient, validate_asymptotic_boundary,
)


@pytest.mark.parametrize("bounds", [
    ((-2, 2), (-2, 2), (-2, 2)),
    ((-1, 3), (-2, 2), (-1, 1.5)),
])
def test_point_charge_law_on_all_faces(bounds):
    for axis, side in product(range(3), range(2)):
        normal = tuple(2 * side - 1 if i == axis else 0 for i in range(3))
        samples = [[low, (low + high) / 2, high] for low, high in bounds]
        samples[axis] = [bounds[axis][side]]
        for point in product(*samples):
            radius = sum(x * x for x in point) ** 0.5
            flux = -point[axis] * normal[axis] / radius**3
            term = asymptotic_coefficient(point, normal, (0, 0, 0)) / radius
            assert term == pytest.approx(-flux, rel=1e-14, abs=0)


def test_origin_matters():
    coefficient = asymptotic_coefficient((2, 0, 0), (1, 0, 0), (0.5, 0, 0))
    assert -1 / 4 + coefficient / 2 == pytest.approx(1 / 12)


def test_normal_and_singular_point():
    with pytest.raises(ValueError, match="negative projection"):
        asymptotic_coefficient((2, 0, 0), (-1, 0, 0), (0, 0, 0))
    with pytest.raises(ValueError, match="coincides"):
        asymptotic_coefficient((2, 0, 0), (1, 0, 0), (2, 0, 0))
    assert asymptotic_coefficient((2, 0, 0), (0, 1, 0), (0, 0, 0)) == 0


@pytest.fixture
def record():
    pytest.importorskip("pxr")
    from pxr import Gf, Usd
    from radia_mcp.modelir import usd_io  # Registers typed APIs.

    stage = Usd.Stage.CreateInMemory()

    def prim(path, schema):
        node = stage.DefinePrim(path)
        node.AddAppliedSchema(schema)
        return node

    model = prim("/Model", "ModelSpaceAPI")
    stage.SetDefaultPrim(model)
    model.GetAttribute("space:kind").Set("three_dimensional")
    field = prim("/Model/Field", "FieldAPI")
    field.GetAttribute("field:formulation").Set("electrostatic")
    boundary = prim("/Model/Boundary", "BoundaryConditionAPI")
    boundary.GetAttribute("boundary:kind").Set("asymptotic_open")
    boundary.GetAttribute("boundary:asymptoticOrder").Set(1)
    boundary.GetAttribute("boundary:asymptoticOrigin").Set(Gf.Vec3d(0.5, 0, 0))
    boundary.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    stage.DefinePrim("/Model/Face")
    boundary.GetRelationship("boundary:supports").SetTargets(["/Model/Face"])
    return stage, model, field, boundary


@pytest.mark.parametrize("default", [False, True])
def test_usd_round_trip_and_names(record, tmp_path, default):
    from pxr import Usd
    from radia_mcp.modelir.names import require_known_names

    stage, _, field, boundary = record
    if default:
        boundary.GetRelationship("boundary:supports").ClearTargets(True)
        field.GetRelationship("field:defaultBoundaryCondition").SetTargets([boundary.GetPath()])
    validate_asymptotic_boundary(boundary)
    path = tmp_path / "model.usda"
    assert stage.GetRootLayer().Export(str(path))
    reopened = Usd.Stage.Open(str(path))
    require_known_names(reopened)
    condition = reopened.GetPrimAtPath(boundary.GetPath())
    validate_asymptotic_boundary(condition)
    assert condition.GetAttribute("boundary:asymptoticOrder").Get() == 1
    assert tuple(condition.GetAttribute("boundary:asymptoticOrigin").Get()) == (0.5, 0, 0)


@pytest.mark.parametrize("index,name,value,error", [
    (1, "space:kind", "planar", "space:kind"),
    (1, "space:kind", "axisymmetric", "space:kind"),
    (1, "space:kind", None, "space:kind"),
    (2, "field:formulation", "thermal", "electrostatic"),
    (3, "boundary:asymptoticOrder", 2, "asymptoticOrder"),
    (3, "boundary:asymptoticOrder", None, "asymptoticOrder"),
    (3, "boundary:asymptoticOrigin", None, "asymptoticOrigin"),
    (3, "boundary:kind", "insulation", "require asymptotic_open"),
])
def test_reject_invalid_attributes(record, index, name, value, error):
    attr = record[index].GetAttribute(name)
    attr.Clear() if value is None else attr.Set(value)
    with pytest.raises(ValueError, match=error):
        validate_asymptotic_boundary(record[3])


def test_reject_nonfinite_origin(record):
    from pxr import Gf

    boundary = record[3]
    boundary.GetAttribute("boundary:asymptoticOrigin").Set(Gf.Vec3d(float("inf"), 0, 0))
    with pytest.raises(ValueError, match="finite"):
        validate_asymptotic_boundary(boundary)


@pytest.mark.parametrize("relationship,targets,error", [
    ("boundary:field", [], "exactly one"),
    ("boundary:field", ["/Model/Field", "/Model/Face"], "exactly one"),
    ("boundary:supports", [], "support faces"),
    ("boundary:supports", ["/Missing"], "support faces"),
])
def test_reject_invalid_targets(record, relationship, targets, error):
    boundary = record[3]
    boundary.GetRelationship(relationship).SetTargets(targets)
    with pytest.raises(ValueError, match=error):
        validate_asymptotic_boundary(boundary)


@pytest.mark.parametrize("use_token", [True, False])
def test_named_boundary_accepts_field_default(record, use_token):
    stage, _, field, boundary = record
    if use_token:
        field.GetAttribute("field:defaultBoundary").Set("insulation")
    else:
        other = stage.DefinePrim("/Model/Default")
        other.AddAppliedSchema("BoundaryConditionAPI")
        other.GetAttribute("boundary:kind").Set("insulation")
        other.GetRelationship("boundary:field").SetTargets([field.GetPath()])
        field.GetRelationship("field:defaultBoundaryCondition").SetTargets([other.GetPath()])
    validate_asymptotic_boundary(boundary)


def test_default_target_rejects_default_token(record):
    _, _, field, boundary = record
    boundary.GetRelationship("boundary:supports").ClearTargets(True)
    field.GetRelationship("field:defaultBoundaryCondition").SetTargets([boundary.GetPath()])
    field.GetAttribute("field:defaultBoundary").Set("insulation")
    with pytest.raises(ValueError, match="exclusive"):
        validate_asymptotic_boundary(boundary)


def test_default_rejects_authored_supports(record):
    _, _, field, boundary = record
    field.GetRelationship("field:defaultBoundaryCondition").SetTargets([boundary.GetPath()])
    with pytest.raises(ValueError, match="omit boundary:supports"):
        validate_asymptotic_boundary(boundary)


@pytest.mark.parametrize("schema,relationship,error", [
    ("BoundaryConditionAPI", "boundary:supports", "already claimed"),
    ("OpenBoundaryAPI", "openBoundary:outerBoundary", "same outer boundary"),
])
def test_reject_overlapping_boundary(record, schema, relationship, error):
    stage, _, field, boundary = record
    other = stage.DefinePrim("/Model/Other")
    other.AddAppliedSchema(schema)
    other.GetRelationship(relationship).SetTargets(["/Model/Face"])
    if schema == "BoundaryConditionAPI":
        other.GetRelationship("boundary:field").SetTargets([field.GetPath()])
    with pytest.raises(ValueError, match=error):
        validate_asymptotic_boundary(boundary)


def test_multipole_return():
    from radia_mcp.modelir.asymptotic_boundary import magnetostatic_return_ratio

    for degree, expected in [(1, 0), (2, .25), (3, .4)]:
        assert magnetostatic_return_ratio(degree) == pytest.approx(expected)
    for degree in (0, 1.5, True):
        with pytest.raises(ValueError, match="integer multipole degree"):
            magnetostatic_return_ratio(degree)


@pytest.mark.parametrize("version, order, formulation, space, error", [
    ("1.1.0", 2, "magnetostatic", "three_dimensional", None),
    (None, 2, "magnetostatic_A", "three_dimensional", None),
    ("1.1.0", 2, "electrostatic", "three_dimensional", "magnetostatic"),
    ("1.1.0", 1, "magnetostatic", "three_dimensional", "electrostatic"),
    ("1.1.0", 2, "magnetostatic", "planar", "three_dimensional"),
    ("1.1.0", 3, "magnetostatic", "three_dimensional", "asymptoticOrder"),
    ("1.0.0", 1, "electrostatic", "three_dimensional", None),
    ("1.0.0", 2, "magnetostatic", "three_dimensional", "asymptoticOrder"),
])
def test_order_two_records(record, version, order, formulation, space, error):
    from pxr import Sdf, Usd
    from radia_mcp.modelir.laws import validate_laws
    from radia_mcp.modelir.names import require_known_names

    stage, model, field, boundary = record
    if version:
        model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    model.GetAttribute("space:kind").Set(space)
    field.GetAttribute("field:formulation").Set(formulation)
    boundary.GetAttribute("boundary:asymptoticOrder").Set(order)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_asymptotic_boundary(boundary)
        if version != "1.0.0":
            with pytest.raises(ValueError, match=error):
                validate_laws(stage)
    else:
        layer = Sdf.Layer.CreateAnonymous(".usda")
        assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
        reopened = Usd.Stage.Open(layer)
        require_known_names(reopened)
        validate_asymptotic_boundary(reopened.GetPrimAtPath(boundary.GetPath()))
        validate_laws(reopened)
