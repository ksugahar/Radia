"""A / Omega coenergy bracket: aggregator logic and the recorded golden.

No solver runs here (one level takes minutes to hours); run_energy_bracket.py produces the per-level results and
analyze_energy_bracket.py the summary.  This test checks the ordering logic on synthetic records and re-derives the
recorded golden (results/energy_bracket_golden.json) from its own per-level values, so the golden cannot claim a
bracket its numbers do not show.

python -m pytest validation_test/c_type_three_engine/test_energy_bracket.py
"""
import importlib.util
import json
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
GOLDEN = HERE / "results" / "energy_bracket_golden.json"


def _load(name):
    spec = importlib.util.spec_from_file_location(f"_{name}_under_test", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


analyze = _load("analyze_energy_bracket")


def _record(level, n, wa, wo, ba, bo):
    engine = lambda w, b: {"coenergy_J": w, "energy_J": w, "gap_centre_B_T": [0., 0., b], "converged": True}
    return {"mesh_level": level, "kelvin_elements": n, "mode": "linear", "fem_order": 2,
            "engines": {"reduced_a": engine(wa, ba), "mixed_total_reduced_omega": engine(wo, bo)}}


def test_summary_accepts_a_shrinking_bracket():
    s = analyze.summarize([_record("c", 10, 1.0, 1.2, .20, .21), _record("m", 20, 1.05, 1.15, .205, .208)])
    assert all(s["checks"].values())
    assert s["observations"]["Bz_A_below_Omega_every_level"]


def test_summary_flags_inverted_or_growing_bracket():
    s = analyze.summarize([_record("c", 10, 1.0, 1.1, .21, .20), _record("m", 20, 0.99, 1.2, .21, .20)])
    c = s["checks"]
    assert c["coenergy_bracketed_every_level"]          # still W'_A <= W'_Omega
    assert not c["coenergy_A_nondecreasing"] and not c["coenergy_Omega_nonincreasing"]
    assert not c["coenergy_interval_shrinks"]
    assert not s["observations"]["Bz_A_below_Omega_every_level"]   # recorded, not a failure
    s = analyze.summarize([_record("c", 10, 1.2, 1.0, .2, .2)])
    assert not s["checks"]["coenergy_bracketed_every_level"]


@pytest.mark.skipif(not GOLDEN.is_file(), reason="no recorded golden")
def test_golden_is_consistent_with_its_own_levels():
    golden = json.loads(GOLDEN.read_text(encoding="utf-8"))
    assert golden["schema"] == "radia.validation.c-type-energy-bracket-golden.v1"
    for series in golden["series"]:
        records = series["records"]
        assert [r["mesh_level"] for r in records] == series["levels"]
        assert analyze.summarize(records) == series["summary"]
        for r in records:
            for name, e in r["engines"].items():
                assert e["runtime_s"] > 0 and e["energy_evaluation_s"] >= 0, name
