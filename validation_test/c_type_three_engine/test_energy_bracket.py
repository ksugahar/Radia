"""Coenergy bracket: the judgement on synthetic records and the recorded golden.

No C-type solve runs here (minutes to hours per level). The golden's summary is re-derived from its own records.

python -m pytest validation_test/c_type_three_engine/test_energy_bracket.py
"""
import importlib.util
import json
from pathlib import Path

import pytest

HERE = Path(__file__).resolve().parent
GOLDENS = {"nonlinear": "energy_bracket_golden.json", "linear": "energy_bracket_linear_golden.json"}


def _load(name):
    spec = importlib.util.spec_from_file_location(f"_{name}_under_test", HERE / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


analyze = _load("analyze_energy_bracket")


def _record(level, reaction, width, source=1.0, defect=0.0, **over):
    engine = {"gap_centre_B_T": [0., 0., .2], "converged": True}
    return {"mesh_level": level, "kelvin_elements": 10, "mode": "nonlinear", "fem_order": 2, "energy_quadrature_order": 6,
            "mu_r": None, "bh_table_sha256": "x",
            "bracket": {"source_energy_J": source, "lower_minus_source_J": reaction, "width_J": width,
                        "orthogonality_defect_J": defect},
            "engines": {"reduced_a": dict(engine), "mixed_total_reduced_omega": dict(engine)}, **over}


def test_summary_accepts_two_shrinking_series_and_shares_one_source_energy():
    s = analyze.summarize([_record("c", 1.0, .04, source=1.5), _record("f", 1.01, .02)], [_record("e", 1.02, .001)])
    assert all(s["checks"].values()) and s["series"] == {"scale": ["c", "f"], "edge": ["f", "e"]}
    assert s["levels"][0]["coenergy_lower_J"] == 2.0     # U of the finest scale level, not its own 1.5


@pytest.mark.parametrize("scale, edge, failed", [
    ([(1.0, .02), (1.0, .04)], [(1.0, .001)], "width_shrinks_scale"),
    ([(1.0, .04), (1.0, .02)], [(1.0, .001), (1.0, .0015)], "width_shrinks_edge"),
    ([(1.0, .04), (1.0, .02)], [(1.0, .003)], "final_width_within_limit"),
])
def test_summary_rejects(scale, edge, failed):
    checks = analyze.summarize([_record("s", *x) for x in scale], [_record("e", *x) for x in edge])["checks"]
    assert [k for k, ok in checks.items() if not ok] == [failed]


def test_summary_rejects_a_direct_upper_bound_that_disagrees_and_mixed_settings():
    good = [_record("c", 1.0, .04), _record("f", 1.0, .02)]
    assert not analyze.summarize(good, [_record("e", 1.0, .001, defect=.0002)])["checks"]["direct_upper_agrees"]
    with pytest.raises(ValueError):
        analyze.summarize(good, [_record("e", 1.0, .001, fem_order=3)])


@pytest.mark.parametrize("mode", GOLDENS)
def test_golden_is_consistent_with_its_own_records(mode):
    golden = json.loads((HERE / "results" / GOLDENS[mode]).read_text(encoding="utf-8"))
    assert {r["mode"] for r in golden["scale"] + golden["edge"]} == {mode}
    assert golden["schema"] == "radia.validation.c-type-energy-bracket-golden.v2"
    assert analyze.summarize(golden["scale"], golden["edge"]) == golden["summary"]
    assert all(golden["summary"]["checks"].values())
    for record in golden["scale"] + golden["edge"]:     # the upper value is a bound only for one global potential
        equilibration = record["bracket"]["equilibration"]
        assert abs(equilibration["reaction_orthogonality_J"]) <= 1e-9 and equilibration["discontinuity_rel"] <= 1e-8
