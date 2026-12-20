"""Fast contracts for the canonical laminated-steel material helper."""

from __future__ import annotations

import ast
import cmath
import importlib.util
import math
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[3]
MODULE_PATH = ROOT / "src" / "radia" / "lamination.py"
SPEC = importlib.util.spec_from_file_location("radia_lamination_contract", MODULE_PATH)
assert SPEC is not None and SPEC.loader is not None
LAMINATION = importlib.util.module_from_spec(SPEC)
CONSTANTS_PATH = MODULE_PATH.with_name("_constants.py")
CONSTANTS_SPEC = importlib.util.spec_from_file_location("radia_constants_contract", CONSTANTS_PATH)
assert CONSTANTS_SPEC is not None and CONSTANTS_SPEC.loader is not None
CONSTANTS = importlib.util.module_from_spec(CONSTANTS_SPEC)
CONSTANTS_SPEC.loader.exec_module(CONSTANTS)
MU0 = CONSTANTS.MU0
LAMINATION._MU0 = MU0
tree = ast.parse(MODULE_PATH.read_text(encoding="utf-8"))
tree.body = [node for node in tree.body if not (
    isinstance(node, ast.ImportFrom) and node.module == "radia"
    and any(alias.name == "MU0" for alias in node.names))]
exec(compile(tree, str(MODULE_PATH), "exec"), LAMINATION.__dict__)
LaminatedEffectivePermeability = LAMINATION.LaminatedEffectivePermeability


def test_laminated_mu_eff_static_limit():
    value = LaminatedEffectivePermeability(1000.0, 2.0e6, 0.0, 0.5e-3, fill=0.95)

    assert value == pytest.approx(MU0 * (0.95 * 1000.0 + 0.05))


def test_laminated_mu_eff_matches_closed_form():
    mu_r = 800.0
    sigma = 2.1e6
    omega = 2.0 * math.pi * 1000.0
    thickness = 0.35e-3
    fill = 0.96
    b = 0.5 * thickness * cmath.sqrt(1j * omega * MU0 * mu_r * sigma)
    expected = MU0 * (fill * mu_r * cmath.tanh(b) / b + 1.0 - fill)

    assert LaminatedEffectivePermeability(mu_r, sigma, omega, thickness, fill) == pytest.approx(
        expected
    )
    assert expected.imag < 0.0


def test_mcp_laminated_mu_eff_is_a_thin_adapter():
    pytest.importorskip("ngsolve")
    from radia_mcp.radia_ngsolve.solve import laminated_mu_eff as mcp_adapter

    arguments = (500.0, 1.8e6, 2.0 * math.pi * 400.0, 0.5e-3, 0.94)
    assert mcp_adapter(*arguments) == LaminatedEffectivePermeability(*arguments)
