"""Guards: solid-condition semantics and USD law validation.
Assumes: undeformed geometry and global displacement components.
"""

import numpy as np
import pytest

from test_modelir_laws import stage
from pxr import Gf
from radia_mcp.modelir.laws import validate_laws
from radia_mcp.modelir.names import require_known_names


@pytest.fixture
def solid(stage):
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    boundary = stage.DefinePrim("/Model/SolidBoundary", "Scope")
    assert boundary.AddAppliedSchema("BoundaryConditionAPI")
    for name, paths in (
        ("field", ["/Model/Elastic"]),
        ("supports", ["/Model/Support"]),
        ("pairedSupport", ["/Model/Other"]),
    ):
        assert boundary.GetRelationship("boundary:" + name).SetTargets(paths)
    return stage, boundary


@pytest.fixture
def spring(solid):
    stage, boundary = solid
    for name, value in (
        ("kind", "paired_spring"), ("pairedSpringLaw", "distributed_point_pairs"),
        ("pairedSpringDirection", "longitudinal"), ("pairedSpringStiffness", Gf.Vec3d(8, 0, 0)),
    ):
        assert boundary.GetAttribute("boundary:" + name).Set(value)
    return stage, boundary


def test_spring_law(spring):
    stage, _ = spring
    require_known_names(stage)
    validate_laws(stage)
    stiffness = 8
    direction = np.array([3, 4, 0]) / 5
    weights_a, weights_b = np.array([1, 3]) / 4, np.array([2, 3]) / 5

    def energy(a, b):
        elongation = (b[None, :, :] - a[:, None, :]) @ direction
        return stiffness / 2 * (weights_a @ elongation**2 @ weights_b)

    translation = np.array([2, -1, 3])
    a = np.zeros((2, 3))
    b = np.tile(translation, (2, 1))
    step = 1e-4
    pull = (energy(a, b + step * direction) - energy(a, b - step * direction)) / (2 * step)
    assert pull == pytest.approx(stiffness * (translation @ direction))
    assert energy(b, b) == 0
    varying = np.outer([-3, 1], direction)
    assert energy(varying, a) > 0


@pytest.mark.parametrize("name,value", [
    ("kind", "fixed_displacement"), ("pairedSpringLaw", "other"),
    ("pairedSpringDirection", "global_xyz"), ("pairedSpringDirection", None),
    ("pairedSpringStiffness", Gf.Vec3d(8, 1, 0)), ("pairedSpringStiffness", Gf.Vec3d(0)),
    ("pairedSpringStiffness", Gf.Vec3d(float("inf"), 0, 0)), ("pairedSpringStiffness", None),
])
def test_spring_attribute_refusals(spring, name, value):
    stage, boundary = spring
    attr = boundary.GetAttribute("boundary:" + name)
    assert attr.Clear() if value is None else attr.Set(value)
    with pytest.raises(ValueError, match="boundary:"):
        validate_laws(stage)


@pytest.mark.parametrize("name,paths", [
    ("supports", []), ("pairedSupport", []), ("pairedSupport", ["/Model/Support"]),
    ("pairedSupport", ["/Model/Missing"]), ("field", []),
])
def test_spring_target_refusals(spring, name, paths):
    stage, boundary = spring
    assert boundary.GetRelationship("boundary:" + name).SetTargets(paths)
    with pytest.raises(ValueError, match="boundary:"):
        validate_laws(stage)


def test_spring_version_and_unspecified_law(spring):
    stage, boundary = spring
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match="boundary:pairedSpringLaw"):
        require_known_names(stage)
    assert boundary.RemoveProperty("boundary:pairedSpringLaw")
    require_known_names(stage)
    validate_laws(stage)



@pytest.fixture
def rigid(solid):
    stage, boundary = solid
    assert boundary.GetAttribute("boundary:kind").Set("rigid_coupling")
    assert boundary.GetAttribute("boundary:remotePoint").Set(Gf.Vec3d(1, 2, 3))
    return stage, boundary


def test_rigid_coupling_virtual_work(rigid):
    stage, _ = rigid
    validate_laws(stage)
    p = np.array([1, 2, 3])
    x = np.array([[2, 2, 3], [1, 3, 3], [1, 2, 4]])
    reactions = np.array([[0, 2, 3], [2, 0, 5], [3, 5, 0]])
    remote_force = np.array([-5, -7, -8])
    t, r = np.eye(6).reshape(6, 2, 3).transpose(1, 0, 2)
    work = np.einsum("ij,kij->k", reactions, t[:, None, :] + np.cross(r[:, None, :], x - p))
    assert work[:3] == pytest.approx(-remote_force)
    assert work[3:] == pytest.approx(np.zeros(3))


@pytest.mark.parametrize("case", ["missing_point", "nonfinite_point", "nonlinear", "planar"])
def test_rigid_refusals(rigid, case):
    stage, boundary = rigid
    if case == "missing_point":
        boundary.GetAttribute("boundary:remotePoint").Clear()
    elif case == "nonfinite_point":
        boundary.GetAttribute("boundary:remotePoint").Set(Gf.Vec3d(float("nan"), 0, 0))
    elif case == "nonlinear":
        stage.GetPrimAtPath("/Model/Static").GetAttribute("study:geometricNonlinearity").Set(True)
    else:
        root = stage.GetDefaultPrim()
        assert root.AddAppliedSchema("ModelSpaceAPI")
        assert root.GetAttribute("space:kind").Set("planar")
    with pytest.raises(ValueError, match="boundary:remotePoint|rigid_coupling"):
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    validate_laws(stage)


def assert_solve_refusal(monkeypatch, tmp_path, stage, feature):
    from types import SimpleNamespace
    from radia_mcp.modelir import solve

    path = tmp_path / "input.usda"
    assert stage.GetRootLayer().Export(str(path))
    model = SimpleNamespace(sources=(), boundary_conditions=())
    monkeypatch.setattr(solve, "_read_model_with_stage", lambda _: (model, stage))
    with pytest.raises(ValueError, match=feature):
        solve.SolveModelIR(path)


def test_solve_refuses_rigid_coupling(rigid, monkeypatch, tmp_path):
    stage, _ = rigid
    assert_solve_refusal(monkeypatch, tmp_path, stage, "rigid_coupling")



@pytest.fixture
def equal(solid):
    stage, boundary = solid
    assert stage.GetPrimAtPath("/Model/Static").GetAttribute("study:inertiaRelief").Clear()
    assert boundary.GetAttribute("boundary:kind").Set("fixed_displacement")
    assert boundary.GetAttribute("boundary:equalDisplacement").Set(True)
    assert boundary.GetAttribute("boundary:displacementComponentMask").Set([True, False, True])
    return stage, boundary


def test_shared_displacement_reactions(equal):
    stage, _ = equal
    validate_laws(stage)
    stiffness = np.diag([2, 6])
    load = np.array([1, 3]) + np.array([2, -2])
    shared = np.ones(2)
    displacement = (shared @ load) / (shared @ stiffness @ shared)
    reactions = stiffness @ (shared * displacement) - load
    assert displacement == pytest.approx(0.5)
    assert reactions == pytest.approx([-2, 2])


@pytest.mark.parametrize("case", ["wrong_kind", "missing", "short", "all_prescribed"])
def test_equal_displacement_refusals(equal, case):
    stage, boundary = equal
    mask = boundary.GetAttribute("boundary:displacementComponentMask")
    if case == "wrong_kind":
        assert boundary.GetAttribute("boundary:kind").Set("uniform_displacement")
    elif case == "missing":
        assert mask.Clear()
    else:
        assert mask.Set([True] if case == "short" else [True, True, True])
    with pytest.raises(ValueError, match="boundary:equalDisplacement"):
        validate_laws(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    validate_laws(stage)


@pytest.mark.parametrize("enabled", [None, False])
def test_equal_displacement_disabled(equal, enabled):
    stage, boundary = equal
    assert boundary.GetAttribute("boundary:displacementComponentMask").Clear()
    attr = boundary.GetAttribute("boundary:equalDisplacement")
    assert attr.Clear() if enabled is None else attr.Set(enabled)
    validate_laws(stage)


def test_solve_refuses_equal_displacement(equal, monkeypatch, tmp_path):
    stage, _ = equal
    assert_solve_refusal(monkeypatch, tmp_path, stage, "boundary:equalDisplacement=true")



@pytest.fixture
def buckling(solid):
    stage, _ = solid
    study = stage.GetPrimAtPath("/Model/Static")
    assert study.GetAttribute("study:inertiaRelief").Clear()
    assert study.GetAttribute("study:kind").Set("linearized_buckling")
    return stage, study


@pytest.mark.parametrize("form", ["initial_stress", "initial_stress_and_displacement"])
def test_buckling_tangent(buckling, form):
    stage, study = buckling
    assert study.GetAttribute("study:bucklingLinearization").Set(form)
    require_known_names(stage)
    validate_laws(stage)
    base = np.array([[0.2, -0.1, 0.3], [0.4, 0.1, 0.2], [-0.1, 0.3, 0.1]])
    trial = np.array([[1, 2, 0], [0, 1, -1], [2, 0, 3]])
    test = np.array([[0, 1, 3], [-1, 1, 0], [2, -2, 1]])

    def sym(matrix):
        return (matrix + matrix.T) / 2

    def stress(strain):
        return 2 * np.trace(strain) * np.eye(3) + 6 * strain

    def energy(scale, x, y, include_displacement):
        gradient = scale * base + x * trial + y * test
        strain = sym(gradient) + gradient.T @ gradient / 2
        if not include_displacement:
            perturbation = x * trial + y * test
            strain = (sym(gradient) + perturbation.T @ perturbation / 2
                      + scale**2 * base.T @ base / 2)
        return (strain * stress(strain)).sum() / 2

    def mixed_hessian(scale, include_displacement):
        step = 0.125
        return sum(x * y * energy(scale, x * step, y * step, include_displacement)
                   for x in (-1, 1) for y in (-1, 1)) / (4 * step**2)

    initial = (stress(sym(base)) * (trial.T @ test)).sum()
    displacement = ((sym(base.T @ test) * stress(sym(trial))).sum()
                    + (sym(test) * stress(sym(base.T @ trial))).sum())
    assert displacement != pytest.approx(0)
    include = form == "initial_stress_and_displacement"
    step = 0.125
    coefficient = (mixed_hessian(step, include) - mixed_hessian(-step, include)) / (2 * step)
    assert coefficient == pytest.approx(initial + (displacement if include else 0))


@pytest.mark.parametrize("case", ["unknown", "wrong_kind", "nonlinear", "old_version"])
def test_buckling_refusals(buckling, case):
    stage, study = buckling
    assert study.GetAttribute("study:bucklingLinearization").Set(
        "other" if case == "unknown" else "initial_stress"
    )
    if case == "wrong_kind":
        assert study.GetAttribute("study:kind").Set("stationary")
    elif case == "nonlinear":
        assert study.GetAttribute("study:geometricNonlinearity").Set(True)
    elif case == "old_version":
        assert stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match="study:bucklingLinearization"):
        if case == "old_version":
            require_known_names(stage)
        else:
            validate_laws(stage)


def test_buckling_unspecified(buckling):
    stage, _ = buckling
    require_known_names(stage)
    validate_laws(stage)


@pytest.fixture
def mean_support(rigid):
    stage, boundary = rigid
    assert stage.GetPrimAtPath("/Model/Static").GetAttribute("study:inertiaRelief").Clear()
    assert boundary.GetAttribute("boundary:kind").Set("remote_displacement")
    assert boundary.GetAttribute("boundary:remoteMeanQuadrature").Set("edge_midpoints")
    binding = stage.DefinePrim("/Model/FaceBinding", "Scope")
    assert binding.AddAppliedSchema("GeometryBindingAPI")
    assert binding.GetRelationship("geometry:body").SetTargets(["/Model/Support"])
    assert binding.GetAttribute("geometry:elementKind").Set("tri6")
    return stage, boundary, binding


def test_mean_support_and_missing_facts(mean_support):
    stage, boundary, binding = mean_support
    for mask in ("remoteTranslationMask", "remoteRotationMask"):
        assert boundary.GetAttribute("boundary:" + mask).Set([True, False, True])
    assert boundary.GetAttribute("boundary:remoteDisplacement").Set(Gf.Vec3d(1, 0, 2))
    require_known_names(stage)
    validate_laws(stage)
    assert boundary.GetAttribute("boundary:remoteDisplacement").Clear()
    validate_laws(stage)
    assert boundary.GetAttribute("boundary:remoteRotationMask").Clear()
    assert boundary.GetAttribute("boundary:remoteTranslationMask").Clear()
    assert binding.GetAttribute("geometry:elementKind").Clear()
    validate_laws(stage)


@pytest.mark.parametrize("name,value", [
    ("remoteMeanQuadrature", "other"),
    ("kind", "fixed_displacement"),
    ("remoteTranslationMask", [True]),
    ("remoteRotationMask", [True] * 4),
    ("remotePoint", None),
    ("remotePoint", Gf.Vec3d(float("inf"), 0, 0)),
    ("remoteDisplacement", Gf.Vec3d(0, float("nan"), 0)),
])
def test_mean_support_attribute_refusals(mean_support, name, value):
    stage, boundary, _ = mean_support
    attr = boundary.GetAttribute("boundary:" + name)
    assert attr.Clear() if value is None else attr.Set(value)
    expected = "remoteMeanQuadrature" if name == "kind" else name
    with pytest.raises(ValueError, match="boundary:" + expected):
        validate_laws(stage)
    if name in ("remoteTranslationMask", "remoteRotationMask", "remotePoint", "remoteDisplacement"):
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
        assert boundary.RemoveProperty("boundary:remoteMeanQuadrature")
        if value is None:
            validate_laws(stage)
        else:
            with pytest.raises(ValueError, match="boundary:" + expected):
                validate_laws(stage)


@pytest.mark.parametrize("case,match", [
    ("planar", "three_dimensional"), ("axisymmetric", "three_dimensional"),
    ("nonlinear", "geometricNonlinearity"), ("field", "boundary:field"),
    ("shape", "expected tri6"),
])
def test_mean_support_context_refusals(mean_support, case, match):
    stage, boundary, binding = mean_support
    root = stage.GetDefaultPrim()
    if case in ("planar", "axisymmetric"):
        assert root.AddAppliedSchema("ModelSpaceAPI")
        assert root.GetAttribute("space:kind").Set(case)
    elif case == "nonlinear":
        assert stage.GetPrimAtPath("/Model/Static").GetAttribute("study:geometricNonlinearity").Set(True)
    elif case == "field":
        assert boundary.GetRelationship("boundary:field").SetTargets(["/Model/Acoustic"])
    else:
        assert binding.GetAttribute("geometry:elementKind").Set("tri3")
    with pytest.raises(ValueError, match=match):
        validate_laws(stage)
    assert root.GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match="boundary:remoteMeanQuadrature"):
        require_known_names(stage)
    assert boundary.RemoveProperty("boundary:remoteMeanQuadrature")
    require_known_names(stage)
    validate_laws(stage)


def test_solve_refuses_mean_support_rule(mean_support, monkeypatch, tmp_path):
    stage, _, _ = mean_support
    assert_solve_refusal(monkeypatch, tmp_path, stage, "boundary:remoteMeanQuadrature=edge_midpoints")


@pytest.fixture
def quadrature_samples():
    # Edge midpoints of triangles with areas 1/2 and 2.
    points = np.array([[.5, 0, 0], [.5, .5, 0], [0, .5, 0],
                       [3, 0, 0], [3, 1, 0], [2, 1, 0]])
    return points, np.repeat([1/6, 2/3], 3)


def test_mean_motion_recovers_rigid_motion(quadrature_samples):
    from radia_mcp.modelir.solid_laws import mean_motion

    points, weights = quadrature_samples
    translation, rotation = np.array([2., -1., 3.]), np.array([.3, .2, -.4])
    u = translation + np.cross(rotation, points)
    for point in ([0, 0, 0], [4, 2, -3]):
        t, r = mean_motion(points, weights, point, u)
        assert r == pytest.approx(rotation)
        assert t == pytest.approx(translation + np.cross(rotation, point))
        assert t + np.cross(r, points - point) == pytest.approx(u)
    with pytest.raises(ValueError, match="noncollinear"):
        mean_motion(np.outer(np.arange(6), [1, 2, 3]), weights, [0, 0, 0], u)


def test_mean_motion_virtual_work_and_resultant(quadrature_samples):
    from radia_mcp.modelir.solid_laws import mean_motion, mean_motion_forces

    points, weights = quadrature_samples
    point = np.array([1., -2., 3.])
    u = points**2
    traction, slope = np.array([1., 2., 4.]), np.array([3., -1., 2.])
    t, r = mean_motion(points, weights, point, u)
    forces = mean_motion_forces(points, weights, point, traction, slope)
    a = sum(forces)
    b = sum(np.cross(points - point, forces))
    assert a @ t + b @ r == pytest.approx(np.sum(forces * u))
    first_moment = sum(w * (x - point) for x, w in zip(points, weights))
    assert a == pytest.approx(traction * sum(weights) + np.cross(slope, first_moment))
    equal_t, _ = mean_motion(points, np.ones(len(points)), point, u)
    assert t != pytest.approx(equal_t)
