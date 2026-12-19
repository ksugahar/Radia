"""Exercise the consumer examples and the registered USD contract."""
import doctest
from pathlib import Path

import pytest

pytest.importorskip("pxr")

from radia_mcp.modelir import usd_io
from pxr import Usd


def test_signed_boundary_examples():
    text = (Path(__file__).parents[1] / "docs/modelir.md").read_text(encoding="utf8")
    section = text.split("### Mechanical pressure\n", 1)[1].split("`sound_hard` means", 1)[0]
    test = doctest.DocTestParser().get_doctest(section, {}, "boundary", "modelir.md", 0)
    result = doctest.DocTestRunner().run(test)
    assert result.attempted >= 5 and result.failed == 0


def test_registered_boundary_conventions():
    stage = Usd.Stage.CreateInMemory()
    prim = stage.DefinePrim("/Boundary")
    assert prim.ApplyAPI("BoundaryConditionAPI")
    pressure = prim.GetAttribute("boundary:pressure")
    assert "traction -p*n" in pressure.GetDocumentation()
    assert "spatialValueTable" in pressure.GetDocumentation()
    kind = prim.GetAttribute("boundary:kind")
    assert "uniform_displacement" in kind.GetMetadata("allowedTokens")
    assert "one common unknown translation (UX, UY, UZ) per boundary" in kind.GetDocumentation()
    assert "no applied load" in kind.GetDocumentation()
