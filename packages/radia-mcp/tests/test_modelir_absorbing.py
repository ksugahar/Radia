from cmath import exp
from itertools import product

import numpy as np
import pytest
from pxr import Gf, Sdf, Usd

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.acoustic_laws import (
    absorbing_coefficients, absorbing_local_point_coefficients, validate_acoustic_laws,
)
from radia_mcp.modelir.names import require_known_names


@pytest.mark.parametrize("changes, error", [
    ({}, None),
    ({"rule": "sphere"}, None),
    ({"rule": "local_point"}, None),
    ({"rule": "local_point", "order": 1}, "absorbingRadiusRule"),
    ({"rule": "local_point", "order": None}, "absorbingRadiusRule"),
    ({"rule": "sphere", "law": "plane", "order": 1}, "absorbingRadiusRule"),
    ({"rule": "sphere", "law": "outgoing_cylindrical", "order": 1}, "absorbingRadiusRule"),
    ({"rule": "sphere", "law": None, "order": None, "origin": None}, "absorbingLaw"),
    ({"rule": "local_point", "space": "axisymmetric", "origin": (1, 2, 4)}, "absorbingRadiusRule"),
    ({"rule": "sphere", "space": "axisymmetric", "origin": (1, 2, 4)}, None),
    ({"rule": "sphere", "version": "1.1.0"}, "absorbingRadiusRule"),
    ({"rule": "unknown"}, "absorbingRadiusRule"),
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
    words = dict(version="1.2.0" if "rule" in changes else "1.1.0", rule=None, kind="absorbing", field="acoustic",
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
                          ("Origin", words["origin"]), ("RadiusRule", words["rule"])):
        if value is not None:
            attribute = boundary.GetAttribute(f"boundary:absorbing{suffix}")
            assert attribute.Set(Gf.Vec3d(*value) if suffix == "Origin" else value)
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    stage = Usd.Stage.Open(layer)
    def validate():
        if words["rule"] is not None:
            require_known_names(stage)
        validate_acoustic_laws(stage)

    if error:
        with pytest.raises(ValueError, match=error):
            validate()
    else:
        validate()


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


@pytest.mark.parametrize("convention, expected", [
    ("exp(+jwt)", (1 + 2j, (1 - 4j) / 34)),
    ("exp(-jwt)", (1 - 2j, (1 + 4j) / 34)),
])
def test_local_point_coefficients(convention, expected):
    """Guards: distinct spherical and local radii and both phasor signs."""
    corners = [(2, 0, 0), (0, 2, 0), (0, 0, 2)]
    origin = (0, 0, 0)
    assert absorbing_local_point_coefficients(
        2, corners, (1, 0, 0), origin, convention=convention,
    ) == pytest.approx(expected)
    pressure, laplacian = absorbing_coefficients(
        "outgoing_spherical", 2, 2, radius=2, normal_projection=1, convention=convention,
    )
    assert absorbing_local_point_coefficients(
        2, corners, corners[0], origin, convention=convention,
    ) == pytest.approx((-pressure, laplacian))


@pytest.mark.parametrize("changes, error", [
    ({"corner_points": [(1.00001, 0, 0), (0, 1, 0), (0, 0, 1)]}, "one sphere"),
    ({"corner_points": [(1, 0, 0), (0, 1, 0)]}, "three corners"),
    ({"origin": (float("inf"), 0, 0)}, "finite three-dimensional"),
    ({"corner_points": [(0, 0, 0)] * 3}, "positive sphere"),
    ({"point": (0, 0, 0)}, "positive distance"),
    ({"wavenumber": -1}, "nonnegative wavenumber"),
    ({"wavenumber": float("nan")}, "nonnegative wavenumber"),
    ({"convention": "unknown"}, "time convention"),
])
def test_local_point_rejects_invalid_inputs(changes, error):
    """Guards: rejection of invalid geometry, wavenumber and convention."""
    inputs = dict(wavenumber=1, corner_points=[(1, 0, 0), (0, 1, 0), (0, 0, 1)],
                  point=(0.5, 0, 0), origin=(0, 0, 0))
    inputs.update(changes)
    with pytest.raises(ValueError, match=error):
        absorbing_local_point_coefficients(**inputs)


def test_local_point_accepts_small_corner_deviation():
    """Guards: corner radii may differ within the relative tolerance."""
    corners = [(1.00000001, 0, 0), (0, 1, 0), (0, 0, 1)]
    pressure, _ = absorbing_local_point_coefficients(1, corners, (0.5, 0, 0), (0, 0, 0))
    assert pressure == pytest.approx(2 + 1j)


def test_local_point_faceted_sphere():
    """Guards: constant-pressure action and convergence of the two face matrices.

    Assumes: piecewise linear functions and three equal barycentric weights.
    """
    origin = np.array([2., -3., 4.])
    faces = [np.diag(signs) for signs in product((-1, 1), repeat=3)]
    quadrature = (3 * np.eye(3) + 1) / 6
    gradients = np.array([[-1., -1.], [1., 0.], [0., 1.]])
    errors = []
    for level in range(3):
        corners = np.unique(np.concatenate(faces), axis=0) + origin
        difference = np.zeros(2)
        for face in faces:
            edges = face[1:] - face[0]
            area = np.linalg.norm(np.cross(*edges)) / 2
            gram = gradients @ np.linalg.solve(edges @ edges.T, gradients.T)
            points = quadrature @ face
            pressure, tangent = np.asarray([
                absorbing_local_point_coefficients(2, corners, point + origin, origin)
                for point in points
            ]).T
            mass = area / 3 * (quadrature.T @ (pressure[:, None] * quadrature))
            stiffness = area * tangent.mean() * gram
            sphere_mass = area / 3 * (1 + 2j) * (quadrature.T @ quadrature)
            sphere_stiffness = area * (1 - 2j) / 10 * gram
            expected = area / 3 * sum(2j + 1 / np.linalg.norm(point) for point in points)
            assert np.ones(3) @ (mass + stiffness) @ np.ones(3) == pytest.approx(expected)
            difference += [np.linalg.norm(mass - sphere_mass),
                           np.linalg.norm(stiffness - sphere_stiffness) / np.linalg.norm(gram)]
        errors.append(difference)
        if level < 2:
            refined = []
            for a, b, c in faces:
                ab, bc, ca = (a + b, b + c, c + a)
                ab, bc, ca = (point / np.linalg.norm(point) for point in (ab, bc, ca))
                refined.extend(np.array(triangle) for triangle in (
                    (a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca),
                ))
            faces = refined
    assert np.all(np.diff(errors, axis=0) < 0)
