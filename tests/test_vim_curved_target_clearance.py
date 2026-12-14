"""Target-adaptive integration for a curved tetrahedron."""

import numpy as np
import pytest

import radia

ng = pytest.importorskip("ngsolve")


def test_vector_potential_resolves_quadratic_bulge():
    """Guards: a target outside the corner sphere still gets the near rule.
    Assumes: the unit tetrahedron mapped by a quadratic shear has unit Jacobian.
    """
    from netgen.meshing import Element3D, Mesh, MeshPoint, Pnt
    from netgen.occ import Box, OCCGeometry
    from netgen.occ import Pnt as OccPoint

    source = Mesh(dim=3)
    source.SetMaterial(1, "source")
    corners = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
    vertex_ids = [source.Add(MeshPoint(Pnt(*point))) for point in corners]
    source.Add(Element3D(1, vertex_ids))
    source.SecondOrder()
    source.Curve(2)
    for point in source.Points():
        x, _, z = point.p
        point[2] = z - 3 * x * (1 - x)
    mesh = ng.Mesh(source)
    element = next(iter(mesh.Elements()))
    transformation = mesh.GetTrafo(element)
    assert mesh.GetCurveOrder() == 2 and transformation.curved

    magnetization = ng.GridFunction(ng.HDiv(mesh, order=2))
    cell_dofs = magnetization.space.GetDofNrs(ng.NodeId(ng.CELL, element.nr))
    magnetization.vec[cell_dofs[0]] = 1.0
    target = np.array([0.5, 0.1, -0.81])
    target_mesh = ng.Mesh(
        OCCGeometry(Box(OccPoint(-2, -2, -2), OccPoint(2, 2, 2))).GenerateMesh(maxh=3)
    )

    with ng.TaskManager():
        coefficient = radia.FieldCoefficient(
            {"gfM": magnetization, "order": 2, "curve_order": 2},
            "a",
            construction="quadrature",
            integration_order=2,
            maximum_integration_order=60,
            target_points_m=target[None, :],
        )
        actual = np.asarray(coefficient(target_mesh(*target)))

    def reference(order):
        rule = ng.IntegrationRule(ng.ET.TET, order)
        mapped = transformation(rule)
        points = np.asarray(ng.CF((ng.x, ng.y, ng.z))(mapped))
        vectors = np.asarray(magnetization(mapped))
        delta = target - points
        weights = np.fromiter((point.weight for point in rule), float, count=len(rule))
        kernel = np.cross(vectors, delta) / np.linalg.norm(delta, axis=1)[:, None]**3
        return radia.MU0 / (4 * np.pi) * (weights @ kernel)

    expected = reference(100)
    previous = reference(80)
    # Use the accuracy scale of the existing adaptive vector-potential test.
    tolerance = 3.0e-5
    scale = np.linalg.norm(expected)
    refinement_error = np.linalg.norm(previous - expected) / scale
    error = np.linalg.norm(actual - expected) / scale
    assert refinement_error < tolerance / 10, (previous, expected, refinement_error)
    assert error < tolerance, (actual, expected, error, tolerance)