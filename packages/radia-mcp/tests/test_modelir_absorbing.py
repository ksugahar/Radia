from cmath import exp

import pytest
from pxr import Gf, Sdf, Usd

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.acoustic_laws import absorbing_coefficients, validate_acoustic_laws


@pytest.mark.parametrize("changes, error", [
    ({}, None),
    ({"law": None}, "absorbingLaw"),
    ({"law": None, "order": None}, "absorbingLaw"),
    ({"order": None, "origin": None}, None),
    ({"kind": "sound_hard"}, "absorbing"),
    ({"field": "electrostatic"}, "acoustic"),
    ({"space": "planar"}, "model space"),
    ({"law": "outgoing_cylindrical"}, "absorbingOrder"),
    ({"law": "outgoing_cylindrical", "order": 1}, "model space"),
    ({"law": "outgoing_cylindrical", "order": 1, "space": "planar"}, None),
    ({"study": "transient"}, "frequency"),
    ({"law": "plane", "order": 1}, "absorbingOrigin"),
    ({"order": 3}, "absorbingOrder"),
    ({"origin": (float("inf"), 0, 0)}, "absorbingOrigin"),
    ({"space": "axisymmetric"}, "model axis"),
    ({"space": "axisymmetric", "origin": (1, 2, 4)}, None),
    ({"version": "1.0.0", "order": 3}, None),
    ({"version": None, "order": 3}, "absorbingOrder"),
])
def test_absorbing_usd(changes, error):
    """Guards: validation of authored absorbing choices and dependencies.

    Assumes: the axis runs through (1, 2, 3) along model z.
    """
    words = dict(version="1.1.0", kind="absorbing", field="acoustic",
                 space="three_dimensional", study="frequency", law="outgoing_spherical",
                 order=2, origin=(0, 0, 0))
    words.update(changes)
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(model)
    model.AddAppliedSchema("ModelSpaceAPI")
    types = Sdf.ValueTypeNames
    for name, kind, value in (
        ("model:irVersion", types.String, words["version"]),
        ("space:kind", types.Token, words["space"]),
        ("space:axisDirection", types.Double3, Gf.Vec3d(0, 0, 1)),
        ("space:axisOrigin", types.Double3, Gf.Vec3d(1, 2, 3)),
    ):
        if value is not None:
            model.CreateAttribute(name, kind).Set(value)
    field = stage.DefinePrim("/Model/Field", "Scope")
    field.AddAppliedSchema("FieldAPI")
    field.GetAttribute("field:formulation").Set(words["field"])
    study = stage.DefinePrim("/Model/Study", "Scope")
    study.AddAppliedSchema("StudyAPI")
    study.GetAttribute("study:kind").Set(words["study"])
    boundary = stage.DefinePrim("/Model/Boundary", "Scope")
    boundary.AddAppliedSchema("BoundaryConditionAPI")
    boundary.GetRelationship("boundary:field").AddTarget(field.GetPath())
    boundary.GetAttribute("boundary:kind").Set(words["kind"])
    for suffix, value in (("Law", words["law"]), ("Order", words["order"]),
                          ("Origin", words["origin"])):
        if value is not None:
            attribute = boundary.GetAttribute(f"boundary:absorbing{suffix}")
            assert attribute.Set(Gf.Vec3d(*value) if suffix == "Origin" else value)
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    stage = Usd.Stage.Open(layer)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_acoustic_laws(stage)
    else:
        validate_acoustic_laws(stage)


def test_off_centre_outgoing_pressure():
    """Guards: spherical spreading and positive radial normal projection.

    Assumes: the point is (3, 4, 0), on a plane with outward normal (1, 0, 0).
    """
    radius, k, projection = 5, 2, 3 / 5
    pressure = exp(-1j * k * radius) / radius
    derivative = projection * exp(-1j * k * radius) * (
        -1j * k / radius - 1 / radius**2
    )
    coefficient, laplacian = absorbing_coefficients(
        "outgoing_spherical", 1, k, radius=radius, normal_projection=projection
    )
    assert coefficient * pressure == pytest.approx(derivative, rel=1e-12, abs=0)
    assert laplacian == 0
    cylinder = absorbing_coefficients(
        "outgoing_cylindrical", 1, k, radius=radius, normal_projection=projection,
        convention="exp(-jwt)",
    )
    assert cylinder == pytest.approx((-0.06 + 1.2j, 0))


def test_second_order_spherical_modes():
    """Guards: the tangential Laplacian coefficient through degree two.

    Assumes: centred spherical harmonics have eigenvalue -l(l+1)/R**2.
    """
    radius = 1.5
    pressure, laplacian = absorbing_coefficients(
        "outgoing_spherical", 2, 2, radius=radius, normal_projection=1
    )
    values = [pressure - laplacian * l * (l + 1) / radius**2 for l in range(3)]
    assert values == pytest.approx([-2 / 3 - 2j, -11 / 15 - 1.8j, -13 / 15 - 1.4j])
    assert values[2] != pytest.approx(-12 / 13 - 18j / 13)
