"""Contract of the printed skin-layer meshing example, replayed on a recording Cubit stand-in.

Guards: the example compiles, stops on a Cubit error that `cmd` reports as success,
and gives every CAD shell a block of its own (the exporter leaves faces inside one block flat).
Assumes: nothing about Cubit's mesher; the real mesh is made on a licensed machine.
"""
import re
import sys
import types

import pytest

from radia_mcp.cubit.knowledge.netgen_workflow import get_netgen_documentation

SOURCE = re.search(r"```python\n(.*?)```", get_netgen_documentation("skin_layers"), re.S).group(1)


def _run(monkeypatch, tmp_path, failing=None):
    """One box volume per shell stands for the sectors that the real cuts make."""
    log, state = [], {"errors": 0, "last": 0}
    shells = [(20 - d, 40 - d) for d in (0, .1, .3, .7, 1.5, 3.1)]

    def cmd(text):
        log.append(text)
        if text.startswith("create"):
            state["last"] += 1
        if failing and text.startswith(failing):
            state["errors"] += 1
        return True

    def box(kind, entity):
        r, h = shells[entity - 1] if kind == "volume" else (0, 0)
        return (-r, r, 2 * r, -r, r, 2 * r, -h, h, 2 * h, 0)

    cubit = types.ModuleType("cubit")
    cubit.init = lambda argv: None
    cubit.cmd, cubit.get_bounding_box = cmd, box
    cubit.get_error_count = lambda: state["errors"]
    cubit.get_last_id = lambda kind: state["last"]
    cubit.get_entities = lambda kind: tuple(range(1, 7)) if kind == "volume" else ()
    cubit.parse_cubit_list = lambda kind, text: tuple(range(6))
    cubit.is_meshed = lambda kind, entity: True
    cubit.get_hex_count = lambda: 1
    monkeypatch.setitem(sys.modules, "cubit", cubit)
    monkeypatch.setattr(sys, "argv", ["skin_shells.py", str(tmp_path), "bar.cub5"])
    monkeypatch.setattr(sys, "path", list(sys.path))
    monkeypatch.setattr("os.add_dll_directory", lambda path: None, raising=False)
    exec(compile(SOURCE, "skin_shells.py", "exec"), {"__name__": "__main__"})
    return log


def test_each_shell_has_its_own_block(monkeypatch, tmp_path):
    log = _run(monkeypatch, tmp_path)
    blocks = [line for line in log if re.match(r"block \d+ add volume", line)]
    assert blocks == [f"block {i} add volume {i}" for i in range(1, 7)], blocks
    assert log[-1].startswith("save as"), log[-1]


def test_reported_success_with_an_error_stops_the_example(monkeypatch, tmp_path):
    with pytest.raises(RuntimeError, match="imprint volume all"):
        _run(monkeypatch, tmp_path, failing="imprint")
