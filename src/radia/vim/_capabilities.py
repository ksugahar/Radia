"""Single source of truth for production HDiv-VIM element/geometry pairs.

NGSolve's ``order`` names the finite-element space; ``mesh.GetCurveOrder()``
names the independent geometry map.  Their useful pairings differ between
2D and 3D because the Piola map is dimension dependent, so callers must not
derive one order from the other with an ad-hoc arithmetic rule.
"""
from __future__ import annotations

import radia
from dataclasses import dataclass


@dataclass(frozen=True)
class HDivCapability:
    dimension: int
    topology: str
    hdiv_order: int
    geometry_orders: tuple[int, ...]
    recommended_geometry_order: int
    # False for spaces that build a charge operator but are not a radia.Solve
    # order (broken RT0, the material-topology space).
    production_solve: bool = True


_CAPABILITIES = (
    HDivCapability(2, "tri", 1, (1, 2), 2),
    HDivCapability(2, "tri", 2, (1, 2, 3), 3),
    HDivCapability(2, "quad", 1, (1, 2), 2),
    HDivCapability(2, "quad", 2, (1, 2, 3), 3),
    HDivCapability(2, "tri-quad", 1, (1, 2), 2),
    HDivCapability(2, "tri-quad", 2, (1, 2, 3), 3),
    # Broken RT0 is the material-topology space: constant cell divergence and
    # constant normal jump per facet, on straight affine TETs or HEXes.  It is
    # the operator space of radia.topology_optimization (DemagOperator on
    # HDiv(order=0, discontinuous=True)) and NOT a production solve order:
    # radia.Solve refuses order 0.  The body-fitted solve is BDM1/BDM2.
    HDivCapability(3, "tet", 0, (1,), 1, production_solve=False),
    HDivCapability(3, "tet", 1, (1, 2), 2),
    HDivCapability(3, "tet", 2, (1, 2), 2),
    HDivCapability(3, "hex", 0, (1,), 1, production_solve=False),
    HDivCapability(3, "hex", 1, (1, 2), 2),
    HDivCapability(3, "hex", 2, (1, 2), 2),
    HDivCapability(3, "wedge", 1, (1, 2), 2),
    HDivCapability(3, "wedge", 2, (1, 2), 2),
    # Straight tet, pyramid and hex hosts of one mesh, or pure pyramids.
    HDivCapability(3, "mixed", 1, (1,), 1),
    HDivCapability(3, "mixed", 2, (1,), 1),
)
_BY_KEY = {(c.dimension, c.topology, c.hdiv_order): c for c in _CAPABILITIES}


def classify_hdiv_topology(dimension: int, vertex_counts) -> str:
    """Return the production topology name from element vertex counts."""
    counts = frozenset(int(v) for v in vertex_counts)
    if int(dimension) == 2:
        if counts == {3}:
            return "tri"
        if counts == {4}:
            return "quad"
        if counts == {3, 4}:
            return "tri-quad"
    elif int(dimension) == 3:
        if counts == {4}:
            return "tet"
        if counts == {6}:
            return "wedge"
        if counts == {8}:
            return "hex"
        if counts <= {4, 5, 8}:
            return "mixed"
    raise ValueError(
        "HDiv-VIM supports 2D TRI/QUAD mixtures, one pure 3D topology (TET, HEX, "
        "WEDGE) or a TET, PYRAMID and HEX mixture; got dimension=%r, vertex_counts=%s."
        % (dimension, sorted(counts)))


def validate_hdiv_configuration(dimension: int, vertex_counts, hdiv_order: int,
                                geometry_order: int) -> HDivCapability:
    """Validate and return the production capability for one mesh/space pair."""
    topology = classify_hdiv_topology(dimension, vertex_counts)
    key = (int(dimension), topology, int(hdiv_order))
    capability = _BY_KEY.get(key)
    if capability is None:
        raise ValueError(
            "HDiv-VIM supports TET/HEX order in {0,1,2} and other supported "
            "topologies in {1,2}; got dimension=%d, topology=%s, order=%r."
            % (int(dimension), topology, hdiv_order))
    geometry_order = max(1, int(geometry_order))
    if geometry_order not in capability.geometry_orders:
        raise ValueError(
            "HDiv-VIM does not support geometry order %d for %dD %s BDM%d; supported geometry orders are %s. "
            "Geometry and field orders are independent Piola-FEM choices, not an automatic p+1 rule."
            % (geometry_order, capability.dimension, capability.topology,
               capability.hdiv_order, capability.geometry_orders))
    return capability


def hdiv_capabilities() -> tuple[HDivCapability, ...]:
    """Return the immutable production capability table for docs/lint/tests."""
    return _CAPABILITIES


__all__ = [
    "HDivCapability", "classify_hdiv_topology", "validate_hdiv_configuration",
    "hdiv_capabilities",
]
