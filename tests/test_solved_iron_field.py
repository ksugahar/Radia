"""Field of solved soft iron in Compounds, after changes, and through every entry that takes an object.

Guards: radia.Field and radia.FieldCoefficient use the HDiv solution of each solved iron wherever it sits,
    and an iron that no longer matches its solution raises instead of returning an old or coarser field.
Assumes: the direct field of one solved iron is correct; validation_test/feec covers its accuracy.
"""
import ngsolve as ng
import numpy as np
import pytest
from ngsolve.meshes import MakeStructured3DMesh

import radia

POINTS = np.array([[.01, .012, .035], [.04, .01, .03], [.008, .009, .011]])
SIZE = .02


def coil(x=0.):
    return radia.RacetrackCoil([x + .01, .01, .01], [.03, .04], [.04, .05], .02, 4, "man", "z", 1e7)


def body(x=0., mu_r=100.):
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=lambda u, v, w: (
        x + SIZE * u, SIZE * v, SIZE * w))
    return radia.SoftIron(mesh, mu_r=mu_r)


def solved(x=0.):
    iron = body(x)
    source = coil(x)
    top = radia.Compound([iron.container, source])
    with ng.TaskManager():
        radia.Solve(top)
    return iron.container, source, top


def field(owner, kind="b", points=POINTS):
    with ng.TaskManager():
        return np.asarray(radia.Field(owner, kind, points))


def same(actual, expected):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-13 * np.max(np.abs(expected)))


@pytest.mark.parametrize("kind", ["b", "h", "m", "bz", "hx", "mz"])
def test_compound_of_separate_solutions_adds_their_fields(kind):
    """Guards: nesting depth and order do not change the sum of solved irons, coils and magnets."""
    iron1, coil1, top1 = solved()
    iron2, coil2, top2 = solved(.04)
    magnet = radia.MagnetBox([.01, .01, -.05], [.01] * 3, [0., 0., 1e5])
    expected = sum(field(part, kind) for part in (iron1, coil1, iron2, coil2, magnet))
    for owner in (radia.Compound([top1, top2, magnet]), radia.Compound([magnet, top2, top1]),
                  radia.Compound([radia.Compound([radia.Compound([top1]), magnet]), top2])):
        same(field(owner, kind), expected)
    single = field(radia.Compound([top1, top2, magnet]), kind, POINTS[0])
    same(single, expected[0])


def test_solution_differs_from_the_constant_element_field():
    """Guards: the test problem separates the HDiv field from the element magnetization field."""
    _, _, top = solved()
    difference = np.linalg.norm(field(top) - np.asarray(radia._cpp_Field(top, "b", POINTS)))
    assert difference > 1e-3 * np.linalg.norm(field(top)), difference


def test_repeated_object_counts_like_native_objects():
    """Guards: a direct repeat counts once and a repeat in a nested Compound counts again."""
    iron, source, top = solved()
    same(field(radia.Compound([top, top])), field(top))
    same(field(radia.Compound([radia.Compound([top]), top])), 2 * field(top))
    same(field(radia.Compound([radia.Compound([iron]), iron])), 2 * field(iron))
    twice = radia.Compound([radia.Compound([source, iron]), radia.Compound([source])])
    same(field(twice), field(iron) + 2 * field(source))


def test_only_the_included_iron_of_a_joint_solution_counts():
    """Guards: a Compound with one iron of a coupled solve does not add the other iron."""
    irons = [body(x).container for x in (0., .04)]
    source = coil()
    top = radia.Compound([*irons, source])
    with ng.TaskManager():
        radia.Solve(top)
    parts = [field(iron) for iron in irons]
    same(field(radia.Compound([radia.Compound([irons[1]]), source])), parts[1] + field(source))
    same(field(top), parts[0] + parts[1] + field(source))


def test_image_symmetry_counts_each_image_once():
    """Guards: nesting an iron solved with a mirror plane neither drops nor repeats its image."""
    half = body().container
    source = radia.BackgroundField(lambda p: [0., 0., .1])
    with ng.TaskManager():
        radia.Solve(radia.Compound([half, source]), image="+x")
    expected = field(half)
    mirrored = field(half, points=POINTS * [-1., 1., 1.])
    np.testing.assert_allclose(mirrored[:2], expected[:2] * [-1., 1., 1.], rtol=1e-9, atol=1e-12)
    same(field(radia.Compound([radia.Compound([half])])), expected)
    same(field(radia.Compound([radia.Compound([half]), source])), expected + field(source))


def test_added_member_of_an_iron_raises():
    """Guards: an object added to the iron itself is not ignored."""
    iron, _, top = solved()
    iron.Add(radia.MagnetBox([.1, 0., 0.], [.01] * 3, [0., 0., 1e5]))
    with pytest.raises(ValueError, match="gained members"):
        field(top)


def test_sources_changed_after_the_solve_are_counted():
    """Guards: a coil added or rescaled after the solve enters the field and the iron stays as solved."""
    iron, source, top = solved()
    fixed = field(iron)
    added = coil(.1)
    top.Add(added)
    same(field(top), fixed + field(source) + field(added))
    source.ScaleCurrent(2.)
    same(field(top), fixed + field(source) + field(added))
    source.Move([0., 0., .05])
    same(field(top), fixed + field(source) + field(added))


MOVES = {
    "Move": lambda owner: owner.Move([0., 0., .01]),
    "Rotate": lambda owner: owner.Rotate([.01, .01, .01], [0., 0., 1.], .3),
    "Mirror": lambda owner: owner.Mirror([0., 0., .03]),
    "Transform": lambda owner: owner.Transform(radia.Translation([0., .01, 0.])),
}


@pytest.mark.parametrize("operation", MOVES)
@pytest.mark.parametrize("target", ["iron", "element", "solved Compound", "outer Compound"])
def test_moved_iron_raises(operation, target):
    """Guards: neither radia.Field nor a new radia.Solve uses the old position of a moved iron."""
    iron, _, top = solved()
    outer = radia.Compound([top])
    owner = {"iron": iron, "element": iron.members[0], "solved Compound": top, "outer Compound": outer}[target]
    MOVES[operation](owner)
    with pytest.raises(ValueError, match="moved"):
        field(outer)
    if target != "outer Compound":
        with pytest.raises(ValueError, match="moved"), ng.TaskManager():
            radia.Solve(top)


def test_operations_that_cancel_keep_the_solution():
    """Guards: rounding of cancelling operations does not invalidate a solution."""
    iron, source, _ = solved()
    expected = field(iron)
    for _ in range(300):
        iron.Rotate([.3, .1, .2], [1., 2., 3.], .1)
        iron.Move([.1, .2, .3])
        iron.Move([-.1, -.2, -.3])
        iron.Rotate([.3, .1, .2], [1., 2., 3.], -.1)
    same(field(iron), expected)


def test_changed_material_raises():
    """Guards: assigning another element material does not leave the old solution or solve with the old material."""
    iron, _, top = solved()
    iron.members[0].mat = radia.LinearMaterial(5.)
    with pytest.raises(ValueError, match="material"):
        field(top)
    with pytest.raises(ValueError, match="material"), ng.TaskManager():
        radia.Solve(top)


def test_changed_magnetization_raises_until_solved_again():
    """Guards: assigning an element magnetization invalidates the solution and a new solve restores it."""
    iron, _, top = solved()
    expected = field(top)
    iron.members[0].magnetization = [0., 0., 1.]
    with pytest.raises(ValueError, match="magnetization"):
        field(top)
    with ng.TaskManager():
        radia.Solve(top)
    same(field(top), expected)


@pytest.mark.parametrize("target", ["iron", "Compound"])
def test_copy_needs_its_own_solve(target):
    """Guards: a copy of a solved iron raises until solved, and the original keeps its solution."""
    iron, source, top = solved()
    expected = field(top)
    if target == "iron":
        copied = radia.Compound([iron.Copy(), source])
    else:
        copied = top.Copy()
    with pytest.raises(ValueError, match="copy"):
        field(copied)
    with ng.TaskManager():
        radia.Solve(copied)
    same(field(copied), expected)
    same(field(top), expected)


def test_copies_of_other_objects_are_unchanged():
    """Guards: magnets and irons that were never solved stay usable after Copy."""
    solved()
    magnet = radia.MagnetBox([0., 0., 0.], [.01] * 3, [0., 0., 1e5])
    magnet.Move([0., 0., .01])
    group = radia.Compound([magnet])
    same(field(group.Copy()), field(magnet))
    source = coil()
    copied = radia.Compound([body().container.Copy(), source])
    same(field(copied), field(source))
    with ng.TaskManager():
        radia.Solve(copied)
    assert np.linalg.norm(field(copied) - field(source)) > 1e-3 * np.linalg.norm(field(source))


def test_values_that_are_not_finite_do_not_pass_the_checks():
    """Guards: a NaN magnetization or placement is not accepted as unchanged."""
    iron, _, top = solved()
    iron.members[0].magnetization = [float("nan"), 0., 0.]
    with pytest.raises(ValueError, match="magnetization"):
        field(top)


def test_cancelling_moves_that_lose_the_native_geometry_raise():
    """Guards: a far round trip is rejected when its rounding exceeds the allowance."""
    _, _, top = solved()
    top.Move([1e16, 0., 0.])
    top.Move([-1e16, 0., 0.])
    with pytest.raises(ValueError, match="moved"):
        field(top)


def test_keyword_calls_match_positional_calls():
    """Guards: argument names of the native entries reach the HDiv route."""
    iron, source, top = solved()
    expected = field(top)
    with ng.TaskManager():
        radia.Solve(obj=top, prec=1e-6, max_iter=100)
        same(np.asarray(radia.Field(top, field_type="b", points=POINTS)), expected)
        same(np.asarray(radia.Field(obj=top, field_type="b", points=POINTS)), expected)
        radia.FieldCoefficient(top, "h", units="m")
        with pytest.raises(NotImplementedError, match="metres"):
            radia.FieldCoefficient(top, "h", units="mm")
        with pytest.raises(NotImplementedError, match="reflection_normal"):
            radia.FieldCoefficient(top, "h", reflection_normal=[0., 0., 1.])


def test_objects_without_a_hash_are_tracked():
    """Guards: a Compound subclass that defines equality moves and gives its field like any other."""
    class Named(radia.Compound):
        def __eq__(self, other):
            return self is other
    iron, source, top = solved()
    plain = Named([coil()])
    expected = np.asarray(radia.Field(plain.members[0], "b", POINTS))
    same(np.asarray(radia.Field(plain, "b", POINTS)), expected)
    plain.Move([.01, 0., 0.])
    outer = Named([top])
    same(field(outer), field(top))
    outer.Move([.01, 0., 0.])
    with pytest.raises(ValueError, match="moved"):
        field(outer)


def test_kelvin_coefficients_stay_classes():
    """Guards: the guarded Kelvin coefficients work as NGSolve coefficients of ordinary sources."""
    source = coil()
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=lambda u, v, w: (
        1. + .1 * u, .1 * v, .1 * w))
    for name in ("KelvinRadiaVectorPotential", "KelvinRadiaFluxDensity", "KelvinRadiaFieldStrength",
                 "KelvinRadiaScalarPotential"):
        kind = getattr(radia, name)
        if name == "KelvinRadiaScalarPotential":
            source = radia.MagnetBox([0., 0., 0.], [.02]*3, [0., 0., 1e5])
        coefficient = kind(source, [1., 0., 0.], .5, [0., 0., 0.])
        assert issubclass(kind, ng.CoefficientFunction) and isinstance(coefficient, kind)
        scaled = 2. * coefficient
        del coefficient
        assert np.all(np.isfinite(scaled(mesh(1.05, .05, .05)))), name


def test_failed_solve_leaves_no_solution(monkeypatch):
    """Guards: an interrupted solve does not leave the field of the previous one."""
    _, _, top = solved()
    from radia.vim import _solve

    def fail(*args, **kwargs):
        raise RuntimeError("stopped")
    monkeypatch.setattr(_solve, "hdiv_demag_solve", fail)
    with pytest.raises(RuntimeError, match="stopped"), ng.TaskManager():
        radia.Solve(top)
    with pytest.raises(ValueError, match="did not finish"):
        field(top)


def test_solve_rejects_iron_in_a_nested_compound():
    """Guards: an iron below the first level is not left out of the solve."""
    top = radia.Compound([radia.Compound([body().container]), coil()])
    with pytest.raises(ValueError, match="nested"), ng.TaskManager():
        radia.Solve(top)


def test_soft_iron_object_and_coefficient_use_the_solution():
    """Guards: radia.Field accepts a 3D SoftIron, and coefficients add the same parts as radia.Field."""
    iron = body()
    source = coil()
    with ng.TaskManager():
        iron.Solve(source)
    top = radia.Compound([iron.container, source])
    same(field(iron), field(top))
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1, mapping=lambda u, v, w: (
        SIZE * u, SIZE * v, .03 + SIZE * w))
    with ng.TaskManager():
        for owner in (iron, top, radia.Compound([top])):
            vector = radia.FieldCoefficient(owner, "h")(mesh(*POINTS[0]))
            same(np.array(vector), field(top, "h", POINTS[0]))
            same(radia.FieldCoefficient(owner, "hz")(mesh(*POINTS[0])), field(top, "hz", POINTS[0]))


def test_routes_without_the_solution_raise():
    """Guards: no entry falls back silently to the constant element magnetization."""
    iron, _, top = solved()
    center = ([1., 0., 0.], .5, [0., 0., 0.])
    for owner in (iron, top, radia.Compound([top])):
        for call in (lambda: radia.Field(owner, "a", POINTS), lambda: radia.Field(owner, "phi", POINTS),
                     lambda: radia.FieldCoefficient(owner, "b"), lambda: radia.FieldCoefficient(owner, "a"),
                     lambda: radia.ExportFieldSources(owner), lambda: radia.ExportFieldSources(obj=owner),
                     lambda: radia.KelvinRadiaVectorPotential(owner, *center),
                     lambda: radia.KelvinRadiaFluxDensity(owner, *center),
                     lambda: radia.KelvinRadiaFieldStrength(owner, *center),
                     lambda: radia.KelvinRadiaScalarPotential(owner, *center)):
            with pytest.raises(NotImplementedError, match="solved soft iron"):
                call()


def test_classic_sources_reject_solved_wrappers_and_wrong_types():
    iron = body()
    top = radia.Compound([iron.container, coil()])
    ng.SetNumThreads(2)
    with ng.TaskManager():
        result = radia.Solve(iron, sources=coil())
    operations = [(radia.ExportFieldSources, "obj", ())]
    for name in ("KelvinRadiaVectorPotential", "KelvinRadiaFluxDensity",
                 "KelvinRadiaFieldStrength", "KelvinRadiaScalarPotential"):
        operations.append((getattr(radia, name), "radia_obj", ([1., 0., 0.], .5)))
    for entry, keyword, args in operations:
        with pytest.raises(NotImplementedError, match="solved soft iron") as compound:
            entry(top, *args)
        for owner in (iron, result):
            with pytest.raises(NotImplementedError) as wrapped:
                entry(owner, *args)
            assert str(wrapped.value) == str(compound.value)
        with pytest.raises(TypeError, match=r"radia\.Object"):
            entry(object(), *args)
        if keyword == "obj":
            kwargs = {}
        else:
            kwargs = {"kelvin_center": args[0], "radius": args[1]}
        with pytest.raises(TypeError, match=r"radia\.Object"):
            entry(**{keyword: {}, **kwargs})


@pytest.mark.parametrize("shape", [(6,), (3, 2), (1, 2, 3)])
def test_points_of_another_shape_raise(shape):
    """Guards: a wrongly shaped batch raises instead of returning the field of part of it."""
    container, source, top = solved()
    points = np.arange(6.0).reshape(shape) * 0.01
    for owner in (top, container, source):
        with pytest.raises(ValueError, match="shape"):
            radia.Field(owner, "b", points)


def test_points_of_another_shape_raise_for_a_result():
    """Guards: the result dictionary checks the shape of the points like the object."""
    mesh = MakeStructured3DMesh(hexes=True, nx=1, ny=1, nz=1)
    with ng.TaskManager():
        result = radia.Solve(mesh, H_ext=ng.CF((0, 0, 1e4)), mu_r=100., order=1)
    with pytest.raises(ValueError, match="shape"):
        radia.Field(result, "h", np.zeros((3, 2)))
