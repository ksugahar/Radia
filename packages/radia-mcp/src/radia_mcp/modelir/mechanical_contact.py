"""Frictionless contact reference calculations and ModelIR validation."""

from math import isfinite, sqrt

import numpy as np

from .exterior import bound_element_kinds
from .laws import _fail, _model_space, _prim, _targets, _token, _value
from .materials import FORMULATIONS_BY_PHYSICS

_DISCRETIZATION = "contact:discretization"
_PRIMARY = "contact:primarySupport"
_SECONDARY = "contact:secondarySupport"
_FRICTION = "contact:frictionCoefficient"
_STIFFNESS = "contact:normalStiffnessPerArea"
_MATCHED = "matched_face_penalty"


def flat_pieces(kind):
    """Return oriented vertex tuples for an edge3 or tri6 face."""
    if kind == "edge3":
        return ((0, 2), (2, 1))
    if kind == "tri6":
        return ((0, 3, 5), (3, 1, 4), (5, 4, 2), (3, 4, 5))
    raise ValueError(f"Unsupported contact face kind {kind!r}")


def node_piece_gap(point, piece_points, outward):
    """Return signed gap, linear weights and unit normal at the perpendicular foot.

    Use the affine extension of the piece to compute the foot. Negative weights
    indicate that the foot is outside. The outward vector selects the normal
    direction and, for a segment embedded in 3-D, supplies the in-plane direction.
    """
    point = np.asarray(point, dtype=float)
    vertices = np.asarray(piece_points, dtype=float)
    outward = np.asarray(outward, dtype=float)
    if vertices.shape not in ((2, 2), (2, 3), (3, 3)):
        raise ValueError("Expected a segment or a three-dimensional triangle")
    if point.shape != vertices.shape[1:] or outward.shape != point.shape:
        raise ValueError("Point, vertices and outward direction must share a dimension")
    if not all(np.isfinite(value).all() for value in (point, vertices, outward)):
        raise ValueError("Contact geometry requires finite inputs")

    edges = (vertices[1:] - vertices[0]).T
    offset = point - vertices[0]
    coordinates, _, rank, _ = np.linalg.lstsq(edges, offset, rcond=None)
    if rank != edges.shape[1]:
        raise ValueError("Degenerate contact piece")
    if len(vertices) == 3:
        normal = np.cross(edges[:, 0], edges[:, 1])
    elif point.size == 2:
        dx, dy = edges[:, 0]
        normal = np.array([-dy, dx])
    else:
        tangent = edges[:, 0] / np.linalg.norm(edges[:, 0])
        normal = outward - (outward @ tangent) * tangent
    alignment = normal @ outward
    if alignment == 0:
        raise ValueError("Outward direction must select a piece normal")
    normal *= np.sign(alignment) / np.linalg.norm(normal)
    weights = np.r_[1 - coordinates.sum(), coordinates]
    return float(normal @ offset), weights, normal


def _triangle_seven_point():
    root = sqrt(15)
    yield (1 / 3,) * 3, 9 / 40
    for coordinate, weight in (((6 + root) / 21, (155 + root) / 1200),
                               ((6 - root) / 21, (155 - root) / 1200)):
        for i in range(3):
            yield tuple(1 - 2 * coordinate if i == j else coordinate for j in range(3)), weight


def _tri6_weights(point):
    a, b, c = point
    return np.array([a * (2 * a - 1), b * (2 * b - 1), c * (2 * c - 1),
                     4 * a * b, 4 * b * c, 4 * c * a])


def matched_face_gap(point, primary_displacements, secondary_displacements, normal):
    """Return the normal gap at barycentric coordinates on a matched tri6 pair."""
    return float(_tri6_weights(point) @ (
        (np.asarray(secondary_displacements) - np.asarray(primary_displacements)) @ normal))


def matched_face_nodal_forces(vertices, primary_displacements, secondary_displacements, normal, stiffness):
    """Return primary and secondary forces for aligned tri6 nodes and a unit normal."""
    vertices = np.asarray(vertices, dtype=float)
    if not isfinite(stiffness) or stiffness <= 0:
        raise ValueError("requires positive finite normal stiffness per area")
    area = np.linalg.norm(np.cross(vertices[1] - vertices[0], vertices[2] - vertices[0])) / 2
    secondary = np.zeros((6, 3))
    for point, weight in _triangle_seven_point():
        gap = matched_face_gap(point, primary_displacements, secondary_displacements, normal)
        pressure = stiffness * max(-gap, 0)
        secondary += area * weight * pressure * np.outer(_tri6_weights(point), normal)
    return -secondary, secondary


def _validate_matched_contact(stage, prim, prims, primary, fields):
    if _value(prim, "contact:penetrationTolerance") is not None:
        _fail(prim, "contact:penetrationTolerance", "has no meaning with matched_face_penalty")
    stiffness = _value(prim, _STIFFNESS)
    if stiffness is not None:
        if not len(stiffness) or any(not isfinite(k) or k <= 0 for k in stiffness):
            _fail(prim, _STIFFNESS, "requires positive finite values")
        support = _prim(stage, next(iter(primary), None)) if primary else None
        indices = _value(support, "geometry:elementIndices")
        if indices is not None and len(stiffness) != len(indices):
            _fail(prim, _STIFFNESS, "length must match primary geometry:elementIndices")
    hosts = {field.GetPath() for field in fields if field}
    if prim.HasAPI("FieldAPI"):
        hosts.add(prim.GetPath())
    for study in prims:
        if not study.HasAPI("StudyAPI") or not hosts.intersection(_targets(study, "study:fields")):
            continue
        if _value(study, "study:kind") not in (None, "stationary"):
            _fail(study, "study:kind", "matched_face_penalty requires a stationary study")
        if _value(study, "study:geometricNonlinearity") is True:
            _fail(study, "study:geometricNonlinearity", "matched_face_penalty uses the undeformed normal")


def validate_mechanical_contact(stage):
    """Validate authored facts for the selected discretization."""
    prims = tuple(stage.Traverse())
    for prim in prims:
        method = _value(prim, _DISCRETIZATION)
        if method != _MATCHED and _value(prim, _STIFFNESS) is not None:
            _fail(prim, _STIFFNESS, "requires contact:discretization matched_face_penalty")
        if method is None:
            continue
        _token(prim, _DISCRETIZATION, ("node_to_flat_facet", _MATCHED))
        friction = _value(prim, _FRICTION)
        if friction not in (None, 0):
            _fail(prim, _FRICTION, "requires zero friction")
        primary = set(_targets(prim, _PRIMARY))
        secondary = set(_targets(prim, _SECONDARY))
        for name, paths in ((_PRIMARY, primary), (_SECONDARY, secondary)):
            if method == _MATCHED and len(paths) > 1:
                _fail(prim, name, "matched_face_penalty requires one support")
            if method == _MATCHED and not paths and not prim.GetRelationship(name).HasAuthoredTargets():
                continue
            if not paths or any(not _prim(stage, path) for path in paths):
                _fail(prim, name, "requires existing support targets")
        if primary & secondary:
            _fail(prim, _SECONDARY, "must be disjoint from primary support")

        fields = []
        if prim.HasAPI("BoundaryConditionAPI"):
            if _value(prim, "boundary:kind") not in (None, "interface_contact"):
                _fail(prim, _DISCRETIZATION, "requires boundary:kind interface_contact")
            fields = [_prim(stage, path) for path in _targets(prim, "boundary:field")]
        for field in [prim, *fields]:
            if _value(field, "field:formulation") not in (None, *FORMULATIONS_BY_PHYSICS["elasticity"]):
                _fail(prim, _DISCRETIZATION, "requires an elastic field")
        spaces = {_value(_model_space(host), "space:kind") for host in [prim, *fields]}
        if "axisymmetric" in spaces:
            _fail(prim, _DISCRETIZATION, "does not support axisymmetric space")
        if method == _MATCHED:
            if "planar" in spaces:
                _fail(prim, _DISCRETIZATION, "does not support planar space")
            _validate_matched_contact(stage, prim, prims, primary, fields)
        # In planar models tri6 names the cell beside a three-node edge.
        for name, paths in ((_PRIMARY, primary), (_SECONDARY, secondary)):
            kinds = bound_element_kinds(prims, paths, surface=True)
            if kinds - {"tri6"}:
                _fail(prim, name, f"incompatible contact element kinds {sorted(kinds)}")
