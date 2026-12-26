"""Node-to-flat-facet geometry and ModelIR contact validation."""

import numpy as np

from .exterior import bound_element_kinds
from .laws import _fail, _model_space, _prim, _targets, _token, _value
from .materials import FORMULATIONS_BY_PHYSICS

_DISCRETIZATION = "contact:discretization"
_PRIMARY = "contact:primarySupport"
_SECONDARY = "contact:secondarySupport"
_FRICTION = "contact:frictionCoefficient"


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


def validate_mechanical_contact(stage):
    """Validate authored node-to-flat-facet contact facts."""
    prims = tuple(stage.Traverse())
    for prim in prims:
        if _value(prim, _DISCRETIZATION) is None:
            continue
        _token(prim, _DISCRETIZATION, ("node_to_flat_facet",))
        friction = _value(prim, _FRICTION)
        if friction not in (None, 0):
            _fail(prim, _FRICTION, "requires zero friction")
        primary = set(_targets(prim, _PRIMARY))
        secondary = set(_targets(prim, _SECONDARY))
        for name, paths in ((_PRIMARY, primary), (_SECONDARY, secondary)):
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
        # In planar models tri6 names the cell beside a three-node edge.
        for name, paths in ((_PRIMARY, primary), (_SECONDARY, secondary)):
            kinds = bound_element_kinds(prims, paths, surface=True)
            if kinds - {"tri6"}:
                _fail(prim, name, f"incompatible contact element kinds {sorted(kinds)}")
