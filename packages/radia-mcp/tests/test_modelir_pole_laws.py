"""Guards: alternating signs, circular arcs, discontinuities and pole metadata.
Assumes: synthetic six-pole magnet in the xy plane.
"""
from math import cos, radians, sin

import pytest

from radia_mcp.modelir.laws import validate_interpolation_and_magnets
from radia_mcp.modelir.pole_laws import alternating_remanence_direction, polar_arc_direction
from test_modelir_acoustic_laws import api, record, round_trip

AXIS = (0, 0, 1)
ORIGIN = (0, 0, 0)
REFERENCE = (1, 0, 0)


@pytest.mark.parametrize("angle,sign", [(30, 1), (90, -1), (330, -1), (-30, -1)])
def test_alternating_direction(angle, sign):
    point = (cos(radians(angle)), sin(radians(angle)), 0)
    assert alternating_remanence_direction(point, ORIGIN, AXIS, REFERENCE, 6, REFERENCE, 0, 1
                                           ) == pytest.approx(tuple(sign * x for x in point))


@pytest.mark.parametrize("radius,angle,expected", [
    (.9, 0, (0, 1)), (1.1, 0, (0, -1)), (.9, 15, (.969057228, .246836157)),
    (.9, 60, (0, -1)), (.9, 75, (-.969057228, -.246836157)),
])
def test_arc_direction(radius, angle, expected):
    c, s = cos(radians(angle)), sin(radians(angle))
    x, y, z = polar_arc_direction((radius*c, radius*s, 2), ORIGIN, AXIS, 6, REFERENCE, 0, 1, 1)
    assert (x*c+y*s, -x*s+y*c, z) == pytest.approx((*expected, 0), abs=1e-8)


def test_undefined_directions():
    with pytest.raises(ValueError, match="pole boundary"):
        alternating_remanence_direction((1, 1e-13, 0), ORIGIN, AXIS, REFERENCE, 6, REFERENCE, 0, 1)
    with pytest.raises(ValueError, match="arc centre"):
        polar_arc_direction(REFERENCE, ORIGIN, AXIS, 6, REFERENCE, 0, 1, 1)
    with pytest.raises(ValueError, match="pole middle"):
        polar_arc_direction((cos(radians(30)), .5, 0), ORIGIN, AXIS, 6, REFERENCE, 0, 1, 1)


@pytest.mark.parametrize("updates,error", [
    ({}, None),
    ({"magnet:poleCount": 3}, "poleCount"),
    ({"magnet:poleCount": 0}, "poleCount"),
    ({"magnet:firstPoleSign": 0}, "firstPoleSign"),
    ({"magnet:firstPoleStartAngle": None}, "firstPoleStartAngle"),
    ({"magnet:poleReferenceDirection": (0, 0, 1)}, "poleReferenceDirection"),
    ({"magnet:poleArcRadius": 1.}, "poleArcRadius"),
    ({"magnet:directionLaw": "uniform"}, "poleCount"),
    ({"magnet:directionLaw": "polar_arc"}, "poleArcRadius"),
    ({"magnet:directionLaw": "polar_arc", "magnet:poleArcRadius": 1.}, "directionCoefficients"),
    ({"magnet:directionLaw": "polar_arc", "magnet:poleArcRadius": 0.,
      "magnet:directionCoefficients": None}, "poleArcRadius"),
    ({"magnet:directionLaw": "polar_arc", "magnet:poleArcRadius": 1.,
      "magnet:directionCoefficients": None}, None),
])
def test_record(updates, error):
    stage = record()
    defaults = {
        "magnet:directionLaw": "cylindrical_components", "magnet:directionAxis": AXIS,
        "magnet:directionAxisOrigin": ORIGIN, "magnet:directionCoefficients": REFERENCE,
        "magnet:remanentFluxDensityNorm": 1.2, "magnet:poleCount": 6,
        "magnet:poleReferenceDirection": REFERENCE, "magnet:firstPoleStartAngle": 0.,
        "magnet:firstPoleSign": 1,
    }
    magnet = api(stage, "Magnet", "PermanentMagnetAPI",
                 [(name, value) for name, value in (defaults | updates).items() if value is not None])
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_interpolation_and_magnets(stage)
    magnet = stage.GetPrimAtPath(magnet.GetPath())
    for name in ("magnet:poleCount", "magnet:poleArcRadius", "magnet:poleReferenceDirection",
                 "magnet:firstPoleSign", "magnet:firstPoleStartAngle"):
        magnet.GetAttribute(name).Clear()
    for name in ("magnet:directionLaw", "magnet:directionCoefficients"):
        magnet.GetAttribute(name).Set(defaults[name])
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_interpolation_and_magnets(stage)
