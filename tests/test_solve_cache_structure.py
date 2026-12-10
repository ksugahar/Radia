"""Regressions for the native Solve interaction cache."""
import pytest
import radia as rad


@pytest.fixture(autouse=True)
def clean_registry():
    rad.UtiDelAll()
    yield
    rad.UtiDelAll()


@pytest.mark.parametrize("mutation", ["membership", "transform", "material"])
def test_solve_rebuilds_interaction_after_structure_change(mutation):
    """Guards: solving after a nested edit uses the final model's interaction."""
    target = rad.ObjThckPgn(0, 1, [[0, 0], [1, 0], [0, 1]], "z", [0, 0, 0])
    rad.MatApl(target, rad.MatLin(1.5))
    source = rad.ObjRecMag([2, 0, 0], [1, 1, 1], [0, 0, 2e5])
    members = [target] if mutation == "membership" else [target, source]
    inner = rad.ObjCnt(members)
    model = rad.ObjCnt([inner])
    rad.Solve(model, 1e-9, 200)

    if mutation == "membership":
        rad.ObjAddToCnt(inner, [source])
    elif mutation == "transform":
        rad.TrfOrnt(source, rad.TrfTrsl([3, 0, 0]))
    else:
        rad.MatApl(source, rad.MatLin(1.7))
        with pytest.raises(RuntimeError, match="Mesh-less soft iron"):
            rad.Solve(model, 1e-9, 200)
        fresh = rad.ObjCnt([inner])
        with pytest.raises(RuntimeError, match="Mesh-less soft iron"):
            rad.Solve(fresh, 1e-9, 200)
        return

    rad.Solve(model, 1e-9, 200)
    actual = rad.ObjM(target)["magnetization"][2]
    fresh = rad.ObjCnt([inner])
    rad.Solve(fresh, 1e-9, 200)
    expected = rad.ObjM(target)["magnetization"][2]
    assert actual == pytest.approx(expected, rel=1e-7, abs=1e-8)


def test_solve_reuses_interaction_after_fixed_source_magnetization_change():
    """Guards: updating a fixed source refreshes its field and keeps the matrix."""
    target = rad.ObjThckPgn(0, 1, [[0, 0], [1, 0], [0, 1]], "z", [0, 0, 0])
    rad.MatApl(target, rad.MatLin(1.5))
    source = rad.ObjRecMag([2, 0, 0], [1, 1, 1], [0, 0, 2e5])
    model = rad.ObjCnt([target, source])
    rad.Solve(model, 1e-9, 200)
    original = rad.ObjM(target)["magnetization"][2]

    rad.ObjSetM(source, [0, 0, 4e5])
    rad.Solve(model, 1e-9, 200)
    assert rad.GetSolveStats()["t_matrix_build"] == 0
    assert rad.ObjM(target)["magnetization"][2] != pytest.approx(original)
