"""The radia.hddm guidance is reachable from its symptoms and shows a safe call.

Guards: the topic, the pointers to it, and the TaskManager and gradient-domain rules of its sample.
Assumes: the first Python block of the topic is the recommended sample.
"""
import ast
import re

from radia_mcp.matrix_solvers.hddm_knowledge import HDDM, HDDM_POINTER
from radia_mcp.matrix_solvers.server import (
    matrix_solvers_direct,
    matrix_solvers_overview,
    matrix_solvers_preconditioners,
    pick_a_solver,
)


def test_solver_symptoms_lead_to_the_hddm_topic():
    from radia_mcp.induction_heating.server import induction_heating

    pages = {
        "decision tree": matrix_solvers_overview("decision_tree"),
        "direct solver": matrix_solvers_direct("overview"),
        "memory": matrix_solvers_direct("memory"),
        "eddy current": pick_a_solver("eddy_current_mqs"),
        "induction heating memory": induction_heating("memory"),
    }
    for name, page in pages.items():
        assert page.count(HDDM_POINTER) == 1, (name, page.count(HDDM_POINTER))
    call = re.search(r"matrix_solvers_preconditioners\('(\w+)'\)", HDDM_POINTER)
    assert matrix_solvers_preconditioners(call.group(1)) == HDDM
    assert "hddm" in matrix_solvers_preconditioners("no such topic")


def test_sample_constructs_the_solver_inside_taskmanager_with_listed_gradient_domains():
    sample = ast.parse(re.findall(r"```python\n(.*?)```", HDDM, flags=re.S)[0])
    regions = [n for n in ast.walk(sample) if isinstance(n, ast.With)
               and "TaskManager" in ast.dump(n.items[0])]
    calls = [n for n in ast.walk(sample) if isinstance(n, ast.Call)
             and isinstance(n.func, ast.Name) and n.func.id == "HDDM"]
    assert len(calls) == 1 and any(calls[0] in list(ast.walk(r)) for r in regions)
    conducting = next(n.value for n in ast.walk(sample) if isinstance(n, ast.Assign)
                      and n.targets[0].id == "conducting")
    assert isinstance(conducting, ast.ListComp), ast.dump(conducting)
