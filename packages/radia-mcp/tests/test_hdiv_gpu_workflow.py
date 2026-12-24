"""Guards: thin HDiv MCP dispatch/lifetime/evidence; Assumes: Radia owns solver math."""
from pathlib import Path
import importlib.util
import json,sys,types
import numpy as np
import pytest
ROOT=Path(__file__).resolve().parents[1]
MCP="src/radia_mcp/radia_ngsolve/hdiv_gpu.py"
def load(relative):
    spec=importlib.util.spec_from_file_location("mcp_hdiv_workflow_test",ROOT/relative)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module

@pytest.mark.parametrize("fail", [False, True])
@pytest.mark.parametrize("table_form", [False, True])
@pytest.mark.parametrize("serialization_failure", [False, True])
def test_mcp_reuse_failure_evidence_and_release(tmp_path, monkeypatch, fail, table_form, serialization_failure):
    module = load(MCP)
    events = []

    class Region:
        def __enter__(self): events.append("region_enter")
        def __exit__(self, *_): events.append("region_exit")

    class Prepared:
        family = "curved-tet"
        def __init__(self, *args, **kwargs):
            events.append("prepare")
            assert kwargs["curve_order"] == 2 and kwargs["mesh_check_receipt"] == "receipt.json", kwargs
        @classmethod
        def FromBHTable(cls, *args, **kwargs):
            events.append("table")
            return cls(*args, **kwargs)
        def __enter__(self): return self
        def __exit__(self, *_): events.append("close")
        def GetStatistics(self): return dict(closed=True)
        def Solve(self, field, **kwargs):
            events.append("solve")
            if fail and events.count("solve") == 2:
                raise RuntimeError("native convergence failure")
            if serialization_failure and events.count("solve") == 2:
                return dict(x=np.array(field), unsupported=object())
            return dict(x=np.array(field), relative_residual=np.float64(0.), nested={"iterations": np.int64(3)})

    monkeypatch.setitem(sys.modules, "ngsolve", types.SimpleNamespace(TaskManager=Region))
    def load_backend(component):
        assert component == "hdiv_gpu"
        return types.SimpleNamespace(PreparedHDivNonlinear=Prepared)

    monkeypatch.setitem(sys.modules, "radia.backends", types.SimpleNamespace(LoadGPUBackend=load_backend))
    law = tmp_path / "law.json"
    law.write_text(json.dumps(dict(schema="radia.bh-table.v1", table=[[0., 0.], [1., .1]])) if table_form else "{}")
    result = tmp_path / "result.json"
    args = ("mesh.vol", "labels.json", str(law), [[1., 2., 3.], [3., 2., 1.]], str(result), "gpu")
    if fail or serialization_failure:
        with pytest.raises((RuntimeError, AttributeError)):
            module.hdiv_nonlinear_gpu_run(*args, mesh_check_receipt="receipt.json", mesh_check_receipt_sha256="a"*64, mesh_check_provenance={}, curve_order=2)
    else:
        assert module.hdiv_nonlinear_gpu_run(*args, mesh_check_receipt="receipt.json", mesh_check_receipt_sha256="a"*64, mesh_check_provenance={}, curve_order=2)["closed"]
    saved = json.loads(result.read_text())
    assert saved["accepted"] is (not (fail or serialization_failure))
    assert saved["independent_cpu_certified"] is False
    assert len(saved["cases"]) == (1 if fail or serialization_failure else 2)
    assert events == ["region_enter"] + (["table"] if table_form else []) + ["prepare", "solve", "solve", "close", "region_exit"]
    assert saved["preconditioner"] == "reference-diagonal" and saved["curve_order"] == 2
    assert saved["family"] == "curved-tet"
    assert len(saved["material_sha256"]) == 64
    with pytest.raises(FileExistsError):
        module.hdiv_nonlinear_gpu_run(*args, mesh_check_receipt="receipt.json", mesh_check_receipt_sha256="a"*64, mesh_check_provenance={})


def test_server_forwards_every_workflow_option_by_keyword():
    import ast
    tree = ast.parse((ROOT/"src/radia_mcp/radia_ngsolve/server.py").read_text(encoding="utf-8"))
    tool = next(node for node in ast.walk(tree) if isinstance(node, ast.FunctionDef) and node.name == "hdiv_nonlinear_gpu_run")
    call = next(node for node in ast.walk(tool) if isinstance(node, ast.Call) and getattr(node.func, "id", None) == "run")
    workflow = load(MCP).hdiv_nonlinear_gpu_run.__code__
    parameters = list(workflow.co_varnames[:workflow.co_argcount])
    assert [a.id for a in call.args] == parameters[:len(call.args)] == [a.arg for a in tool.args.args][:len(call.args)]
    assert {k.arg for k in call.keywords} == set(parameters[len(call.args):]) == {a.arg for a in tool.args.args[len(call.args):]}
    assert all(isinstance(k.value, ast.Name) and k.value.id == k.arg for k in call.keywords)
