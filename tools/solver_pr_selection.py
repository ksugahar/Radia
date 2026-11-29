"""Defer specifically measured slow solver cases from the verified PR tier."""
import json
from pathlib import Path


def pytest_collection_modifyitems(config, items):
    path = Path(__file__).resolve().parents[1] / "tests/solver_numerics_pr_deferrals.json"
    manifest = json.loads(path.read_text(encoding="utf-8"))
    nodeids = manifest["deferred_nodeids"]
    if manifest["schema"] != 1 or len(set(nodeids)) != len(nodeids):
        raise ValueError("Invalid solver-numerics PR deferral manifest")
    deferred = set(nodeids)
    removed = [item for item in items if item.nodeid in deferred]
    items[:] = [item for item in items if item.nodeid not in deferred]
    if removed:
        config.hook.pytest_deselected(items=removed)
