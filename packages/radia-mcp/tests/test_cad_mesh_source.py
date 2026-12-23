"""Check coil and mesh transfers to ModelIR."""
import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("scipy")

from radia_mcp import cad_mesh
from radia_mcp.modelir import Source
from test_cad_mesh_coils import track
from test_cad_mesh_core import element


@pytest.mark.parametrize("turns, current", [(10, 200), (10 * (1 + 1e-13), 200 * (1 - 1e-13)),
                                            (0, 0), (None, None)])
def test_source_transfer_fills_or_agrees(turns, current):
    coil = cad_mesh.Coil("c", track(region="winding"))
    existing = Source("c", "coil", "winding", n_turns=turns, current=current, phase_rad=0.5)
    assert coil.to_source(existing) == Source("c", "coil", "winding", n_turns=10, current=200, phase_rad=0.5)
    assert (existing.n_turns, existing.current) == (turns, current)
    assert coil.to_source() == Source("c", "coil", "winding", n_turns=10, current=200)


@pytest.mark.parametrize("turns, current", [(10 * (1 + 1e-9), 200), (10, 200 * (1 - 1e-9))])
def test_source_transfer_rejects_conflicting_values(turns, current):
    coil = cad_mesh.Coil("c", track(region="winding"))
    with pytest.raises(cad_mesh.ModelError, match="in ModelIR"):
        coil.to_source(Source("c", "coil", "winding", n_turns=turns, current=current))


def test_mesh_transfer_rejects_second_order_and_interfaces():
    points = element("tet10")
    quadratic = cad_mesh.Mesh({"points": points, "tet10": np.arange(10)[None, :],
                               "tet10_region": np.array([1])}, "mm")
    with pytest.raises(cad_mesh.ModelError, match="first-order"):
        cad_mesh.to_modelir({}, quadratic)

    points = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]] * 2)
    mesh = cad_mesh.Mesh({"points": points, "interface6": np.array([[0, 1, 2, 3, 4, 5]])}, "mm")
    with pytest.raises(cad_mesh.ModelError, match="no interface"):
        cad_mesh.to_modelir({}, mesh)
