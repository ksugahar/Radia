"""Geometry IR emitters: exact field lines and flux surfaces as B-spline geometry, written to STEP and OpenUSD.

The IR (intermediate representation) is a JSON document that holds the geometry once, in metres:

    {"ir": "radia-scene-ir", "version": "0.1", "units": {"length": "m"}, "objects": [...]}

Object kinds read here:

- ``solid``: ``recipe`` = {"op": "box" | "cylinder" | "cut", ...} (rebuilt as an exact B-rep for STEP).
- ``field_line`` / ``trajectory``: ``curve`` = non-rational B-spline (``degree``, full ``knots``,
  ``control_points_m``); optional ``breakpoints_m`` and ``B_at_breakpoints_T`` for colouring.
- ``flux_surface``: ``surface`` = non-rational tensor-product B-spline (``degree_u/v``, full ``knots_u/v``,
  ``control_points_m`` of shape (nu, nv, 3)); ``form_u/v`` "open" | "closed" | "periodic".  In the periodic form the
  knot vector is uniform-period-compatible and the last ``degree`` poles repeat the first ones (scipy convention).
- any kind with ``mirror_of`` + ``linear_map`` (3 x 3, about the origin): a copy of another object.
- straight-field-line coordinates: a base ``flux_surface``, periodic with period 1 in u and v, may carry
  ``coordinates`` = {"type": "straight_field_line", "rotational_transform_per_turn": iota}; a line on it carries
  ``on_surface`` = {"id", "theta0"} and is u = theta0 + iota v (:mod:`.coordinates`).  Mirrors inherit both; a
  mirrored line lies on the mirror of its base line's surface that uses the same ``linear_map``.

Emitters: :func:`write_step` (build123d / OCCT, mm; geometry only) and :func:`write_usd` (text .usda, metres,
exact double copies of the control points next to the float32 ``points``, coordinates as ``radia:`` attributes).  Checks read the files back and compare with the
IR: :func:`check_step` (OCCT) and :func:`check_usd` (``pxr``; available in Blender's Python);
:func:`check_on_surface` compares stored lines with their surface's coordinates.
"""

from .coordinates import check_on_surface, line_points
from .ir import IRError, expand_mirrors, load, validate
from .step import check_step, write_step
from .usd import check_usd, write_usd

__all__ = ["IRError", "load", "validate", "expand_mirrors", "write_step", "check_step", "write_usd", "check_usd",
           "line_points", "check_on_surface"]
