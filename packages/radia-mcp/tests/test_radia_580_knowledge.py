"""Guards: solver examples and method guidance match the interfaces of Radia 5.8.0."""
import re
import tomllib
from pathlib import Path

from radia_mcp.induction_heating.ih_knowledge import get_induction_heating_documentation

PACKAGE = Path(__file__).resolve().parents[1]


def test_every_cocr_example_passes_the_free_dofs():
    calls = []
    for path in (PACKAGE / "src/radia_mcp").rglob("*.py"):
        text = path.read_text(encoding="utf-8")
        for match in re.finditer(r"= (?:ssn\.)?COCRSolver\(", text):
            depth, end = 1, match.end()
            while depth:
                depth += {"(": 1, ")": -1}.get(text[end], 0)
                end += 1
            calls.append((path.name, text[match.start():end]))
    assert calls, "no COCRSolver example found"
    missing = [call for call in calls if "freedofs=" not in call[1]]
    assert not missing, missing


def test_gpu_extra_uses_the_radia_distribution():
    project = tomllib.loads((PACKAGE / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert project["optional-dependencies"]["gpu"] == ["radia[gpu]>=5.8.0"]


def test_workpiece_methods_name_their_entries_and_limits():
    text = " ".join(get_induction_heating_documentation("workpiece_methods").split())
    for expected in ("SolveIHESIMHeat(case, route=\"fem-bem\")", "VolumeFEMBEMSource",
                     "They refuse `esim_table` and `esim_cells`", "refuses an open coil path",
                     "Pass `order=1` for a general mesh",
                     "does not act back on the coil current"):
        assert expected in text, expected
