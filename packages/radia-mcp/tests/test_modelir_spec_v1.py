"""Keep the published ModelIR schema and v1 field set synchronized."""

from pathlib import Path
import runpy

import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import ModelIR
from radia_mcp.modelir.usd_io import read_model, write_model


PACKAGE = Path(__file__).resolve().parents[1]
GENERATOR = runpy.run_path(str(PACKAGE / "tools/generate_modelir_spec.py"))


def test_spec_and_field_set_match_schema():
    layer, prims = GENERATOR["schema_prims"]()
    assert layer
    docs = PACKAGE / "docs/modelir"
    assert (docs / "spec-v1.md").read_text(encoding="utf-8") == GENERATOR["render"]()
    assert (docs / "fields-v1.txt").read_text(encoding="utf-8") == GENERATOR["schema_fields"](prims)


@pytest.mark.parametrize("version", ["1.0.0", "1.2.3", "0.8", "2.0.0", "1.bad"])
def test_read_version(tmp_path, version):
    path = tmp_path / "model.usda"
    write_model(path, ModelIR("version check"))
    content = path.read_text(encoding="utf-8")
    assert 'model:irVersion = "1.0.0"' in content
    path.write_text(content.replace('model:irVersion = "1.0.0"', f'model:irVersion = "{version}"'),
                    encoding="utf-8")
    if version in {"2.0.0", "1.bad"}:
        with pytest.raises(ValueError, match="Unsupported ModelIR version"):
            read_model(path)
    else:
        assert read_model(path).name == "version check"

@pytest.mark.parametrize("case", ["circular_loop", "finite_solenoid"])
def test_analytic_conformance(case):
    import json
    import math

    radia = pytest.importorskip("radia")
    from radia_mcp.modelir.solve import SolveModelIR, _arc_supports_exact_geometry
    if not _arc_supports_exact_geometry(getattr(radia, "ArcCurrent", None)):
        pytest.skip("radia:environment:unavailable (ArcCurrent lacks Perturb)")

    root = PACKAGE / "docs/modelir/conformance"
    expected = json.loads((root / f"{case}.json").read_text(encoding="utf-8"))
    result = SolveModelIR(root / f"{case}.usda")
    assert result["schema"] == "radia-mcp.modelir-result.v1"
    actual, = result["fields"]
    assert actual["name"] == expected["name"]
    assert actual["points"] == expected["points"]
    for quantity in ("B", "H"):
        for value, reference in zip(actual[quantity], expected[quantity], strict=True):
            assert math.dist(value, reference) <= expected["relative_l2_tolerance"] * math.hypot(*reference)
