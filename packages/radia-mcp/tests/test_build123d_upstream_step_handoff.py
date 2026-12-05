"""Guards: STEP written by upstream build123d-mcp enters our CAE checks unchanged.

Question: does a STEP from the upstream ``export`` tool keep its labels, units,
solid order and sizes when our print, motion and defeature checks read it?

The fixtures were written by upstream build123d-mcp 0.3.91 (build123d 0.13.0)
with ``fixtures/upstream_build123d_step/generate.py``; nothing from radia_mcp
wrote them. Base: 30 x 20 x 6 mm with a 1 mm hole and a 4 mm hole. Pin:
3 mm diameter, 10 mm long, standing in the 4 mm hole (0.5 mm radial clearance).

Criteria, fixed before the first run:
1. Both files declare millimetres and are measured in mm.
2. assembly.step reads back as two solids labelled base, pin in that order.
3. Volumes match the analytic values to 1e-6 relative.
4. print_check on base.step reports only the 1 mm hole (diameter 1.0 mm).
5. defeature on base.step finds exactly that hole, diameter 1.0 mm, axis +Z.
6. motion_check on the pin: +5 mm along Z is free; +1 mm along X touches
   within one step (1/24 mm) of the 0.5 mm clearance.

Known limits: the Cubit hex route takes a build123d script, not a STEP file,
and needs a Cubit licence, so it is not covered. Regenerate the fixtures and
update provenance.json when upstream changes how it writes STEP.
"""

import hashlib
import json
import math
from pathlib import Path

import pytest

pytest.importorskip("build123d")

from radia_mcp.build123d import server  # noqa: E402
from radia_mcp.build123d.step_units import load_step_mm  # noqa: E402

FIXTURES = Path(__file__).with_name("fixtures") / "upstream_build123d_step"
BASE = FIXTURES / "base.step"
ASSEMBLY = FIXTURES / "assembly.step"
BASE_VOLUME = 30 * 20 * 6 - math.pi * (0.5 ** 2 + 2.0 ** 2) * 6
PIN_VOLUME = math.pi * 1.5 ** 2 * 10
MM = {"declared_length_units": ["millimetre"], "measurement_length_unit": "mm"}


def test_fixtures_are_the_recorded_upstream_files():
    record = json.loads((FIXTURES / "provenance.json").read_text(encoding="utf-8"))
    assert record["writer"].startswith("build123d-mcp export_file")
    for name, digest in record["sha256"].items():
        assert hashlib.sha256((FIXTURES / name).read_bytes()).hexdigest() == digest, name


def test_units_labels_order_and_volumes_survive():
    base, units = load_step_mm(BASE)
    assert units == MM
    assert len(base.solids()) == 1
    assert base.volume == pytest.approx(BASE_VOLUME, rel=1e-6)

    assembly, units = load_step_mm(ASSEMBLY)
    assert units == MM
    children = list(assembly.children)
    assert [child.label for child in children] == ["base", "pin"]
    assert [child.volume for child in children] == [
        pytest.approx(BASE_VOLUME, rel=1e-6), pytest.approx(PIN_VOLUME, rel=1e-6)]


def test_print_check_reports_only_the_small_hole():
    reply = json.loads(server._print_check_step(str(BASE)))
    assert reply["status"] == "ok"
    assert {k: reply[k] for k in MM} == MM
    assert reply["printable"] is False
    assert set(reply["problems"]) == {"hole"}
    (hole,) = reply["problems"]["hole"]
    assert hole["diameter_mm"] == pytest.approx(1.0, abs=1e-6)
    assert hole["axis_point"][:2] == pytest.approx([8.0, 10.0], abs=1e-6)


def test_defeature_finds_the_same_hole():
    reply = json.loads(server._defeature_step(str(BASE), hole_diameter=2.0))
    assert reply["status"] == "ok"
    (feature,) = reply["features"]
    assert feature["kind"] == "hole"
    assert feature["diameter_mm"] == pytest.approx(1.0, abs=1e-6)
    assert feature["axis_direction"] == pytest.approx([0.0, 0.0, 1.0], abs=1e-9)
    assert feature["axis_point_mm"][:2] == pytest.approx([8.0, 10.0], abs=1e-6)


def test_motion_check_sees_the_pin_clearance():
    steps = 24
    reply = json.loads(server._motion_check_step(
        str(ASSEMBLY), [1], [{"translate": [0, 0, 5]}, {"translate": [1, 0, 0]}], steps))
    assert reply["status"] == "ok"
    assert reply["solids"] == 2
    assert reply["start_clearance_mm"] == pytest.approx(0.5, abs=1e-4)
    lift, side = reply["moves"]
    assert lift["free"] is True
    assert side["free"] is False
    assert side["touches_at"] == pytest.approx(0.5, abs=1.0 / steps)
