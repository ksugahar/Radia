"""Guards: STEP declaration and millimetre measurement across CAD workflows."""

import json
import re
from pathlib import Path

import pytest

pytest.importorskip("build123d")

from radia_mcp.build123d import server  # noqa: E402


@pytest.fixture
def published_steps(tmp_path):
    from build123d import Box, Compound, Pos, export_step
    from nanocct.Interface import Interface_Static
    from nanocct.STEPControl import STEPControl_Controller

    a = Box(25.4, 12.7, 6.35)
    b = Pos(38.1, 0, 0) * Box(25.4, 12.7, 6.35)
    a.label, b.label = "fixed_block", "spaced_block"
    model = Compound(children=[a, b])
    STEPControl_Controller.Init_s()
    key = "write.step.unit"
    previous = Interface_Static.CVal_s(key)
    files = {}
    try:
        for unit in ("MM", "INCH"):
            assert Interface_Static.SetCVal_s(key, unit)
            files[unit] = tmp_path / f"two_blocks_{unit}.step"
            assert export_step(model, files[unit])
    finally:
        Interface_Static.SetCVal_s(key, previous)
    return files["MM"], files["INCH"]






def test_shape_context_without_declared_length_is_rejected(published_steps, tmp_path):
    _, inch = published_steps
    data, replacements = re.subn(
        rb"(GLOBAL_UNIT_ASSIGNED_CONTEXT\s*\(\()#\d+,", rb"\1", inch.read_bytes(), count=1
    )
    assert replacements == 1
    missing = tmp_path / "missing_unit.step"
    missing.write_bytes(data)
    result = json.loads(server._inspect_step_readback(str(missing)))
    assert result["status"] == "error", result
    assert "declared length unit" in result["error"]
