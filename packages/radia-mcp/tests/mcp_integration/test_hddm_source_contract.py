"""The radia.hddm sample names the interface that the Radia source declares.

Guards: constructor defaults, member names and the example path in the topic.
Assumes: src/radia/hddm.pyi in this repository describes the public interface.
"""
import ast
from pathlib import Path
import re

from radia_mcp.matrix_solvers.hddm_knowledge import HDDM

REPO = Path(__file__).resolve().parents[4]


def test_sample_uses_the_declared_interface():
    stub = ast.parse((REPO / "src/radia/hddm.pyi").read_text(encoding="utf-8"))
    cls = next(n for n in stub.body if isinstance(n, ast.ClassDef) and n.name == "HDDM")
    methods = {n.name: n for n in cls.body if isinstance(n, ast.FunctionDef)}
    init = methods["__init__"].args
    defaults = dict(zip([a.arg for a in init.args][-len(init.defaults):],
                        [ast.literal_eval(d) for d in init.defaults]))
    stated = re.search(r"Tolerance=(\S+), EdgesPerSubdomain=(\d+)", HDDM)
    assert defaults == {"Tolerance": float(stated.group(1)),
                        "EdgesPerSubdomain": int(stated.group(2))}, defaults
    sample = ast.parse(re.findall(r"```python\n(.*?)```", HDDM, flags=re.S)[0])
    used = {n.attr for n in ast.walk(sample) if isinstance(n, ast.Attribute)
            and isinstance(n.value, ast.Name) and n.value.id == "solver"}
    used |= set(re.findall(r"solver\.(\w+)", HDDM))
    assert {"Solve", "Report", "TrueResidual"} <= used <= set(methods), used
    assert (REPO / "docs/ih_ring.py").is_file()
