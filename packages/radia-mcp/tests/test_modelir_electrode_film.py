"""Uniform electrolyte potential checks through the USD law validator."""

import pytest

from test_modelir_laws import stage
from radia_mcp.modelir.laws import electrode_current_density, validate_laws
from radia_mcp.modelir.names import require_known_names

SURFACE = "boundary:electrodeSurfacePotential"


@pytest.fixture
def uniform(stage):
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    boundary = stage.GetPrimAtPath("/Model/Electrode")
    assert boundary.GetAttribute(SURFACE).Set("uniform_electrolyte")
    return stage, boundary


def set_linear(boundary, sign):
    boundary.GetAttribute("boundary:electrodeKineticsLaw").Set(
        "linear_anodic" if sign > 0 else "linear_cathodic"
    )
    boundary.GetAttribute("boundary:current").Set(sign * 6)
    boundary.GetAttribute("boundary:electrodeTafelSlope").Clear()
    boundary.GetAttribute("boundary:electrodeExchangeCurrentDensity").Clear()
    boundary.GetAttribute("boundary:electrodeOverpotentialOffset").Set(0.1)
    boundary.GetAttribute("boundary:electrodeArealResistance").Set(0.002)


@pytest.mark.parametrize("sign", [1, -1])
def test_uniform_electrolyte_linear_law(uniform, sign):
    stage, boundary = uniform
    set_linear(boundary, sign)
    require_known_names(stage)
    validate_laws(stage)

    area, electrolyte, equilibrium = 0.03, 0.8, 0.2
    metal = electrolyte + equilibrium + sign * (0.1 + 0.002 * 6 / area)
    law = boundary.GetAttribute("boundary:electrodeKineticsLaw").Get()
    density = electrode_current_density(
        law, overpotential=metal - electrolyte - equilibrium,
        offset=0.1, resistance=0.002,
    )
    assert area * density == pytest.approx(sign * 6)


@pytest.mark.parametrize("case", ["tafel", "missing_current", "potential", "wrong_kind", "bad_token"])
def test_uniform_electrolyte_refusals(uniform, case):
    stage, boundary = uniform
    if case != "tafel":
        set_linear(boundary, 1)
    if case == "missing_current":
        boundary.GetAttribute("boundary:current").Clear()
    if case == "potential":
        boundary.GetAttribute("boundary:electricPotential").Set(1)
    if case == "wrong_kind":
        boundary.GetAttribute("boundary:kind").Clear()
    if case == "bad_token":
        boundary.GetAttribute(SURFACE).Set("other")
    with pytest.raises(ValueError, match=SURFACE):
        validate_laws(stage)


def test_uniform_electrolyte_requires_v12(uniform):
    stage, boundary = uniform
    set_linear(boundary, 1)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match=SURFACE):
        require_known_names(stage)

MODEL = "boundary:electrodeFilmModel"
THICKNESS = "boundary:electrodeFilmThickness"
REVERSED = "boundary:electrodeFilmReversedFaces"


@pytest.fixture
def film(stage):
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    boundary = stage.GetPrimAtPath("/Model/Electrode")
    boundary.GetAttribute("boundary:current").Clear()
    assert boundary.GetAttribute("boundary:electricPotential").Set(-2)
    assert boundary.GetAttribute(MODEL).Set("extruded_flat_facet")
    assert boundary.GetAttribute(THICKNESS).Set(0.02)
    return stage, boundary


@pytest.mark.parametrize("targets", ["absent", "empty", "mesh"])
def test_film_accepts_unspecified_space(film, targets):
    stage, boundary = film
    if targets == "empty":
        boundary.GetRelationship(REVERSED).SetTargets([])
    if targets == "mesh":
        mesh = reversed_mesh(stage)
        boundary.GetRelationship(REVERSED).SetTargets([mesh.GetPath()])
    require_known_names(stage)
    validate_laws(stage)


def reversed_mesh(stage):
    mesh = stage.DefinePrim("/Model/Triangles", "Scope")
    assert mesh.AddAppliedSchema("GeometryBindingAPI")
    for name, value in dict(meshAsset="mesh.msh", meshSha256="a" * 64,
                            meshFormat="msh", elementKind="tri6", elementIndices=[0, 1]).items():
        assert mesh.GetAttribute("geometry:" + name).Set(value)
    return mesh


@pytest.mark.parametrize("name,value,diagnostic", [
    (MODEL, None, MODEL), (MODEL, "other", MODEL),
    (THICKNESS, None, THICKNESS), (THICKNESS, 0, THICKNESS),
    (THICKNESS, float("inf"), THICKNESS),
    ("boundary:kind", None, MODEL),
    ("boundary:current", -6, "boundary:current"),
])
def test_film_attribute_refusals(film, name, value, diagnostic):
    stage, boundary = film
    if name == "boundary:current":
        boundary.GetAttribute("boundary:electricPotential").Clear()
    attr = boundary.GetAttribute(name)
    attr.Clear() if value is None else attr.Set(value)
    with pytest.raises(ValueError, match=diagnostic):
        validate_laws(stage)


def test_film_refuses_non_3d_space(film):
    stage, _ = film
    field = stage.GetPrimAtPath("/Model/Conduction")
    assert field.AddAppliedSchema("ModelSpaceAPI")
    assert field.GetAttribute("space:kind").Set("planar")
    with pytest.raises(ValueError, match="three_dimensional"):
        validate_laws(stage)


@pytest.mark.parametrize("target", ["/Missing", "/Model/Support"])
def test_film_refuses_invalid_target(film, target):
    stage, boundary = film
    boundary.GetRelationship(REVERSED).SetTargets([target])
    with pytest.raises(ValueError, match=REVERSED):
        validate_laws(stage)


@pytest.mark.parametrize("name,value", [
    ("meshAsset", None), ("meshSha256", None), ("meshFormat", None),
    ("elementKind", "tri3"), ("elementIndices", []), ("elementIndices", [1, 1]),
])
def test_film_refuses_incomplete_mesh(film, name, value):
    stage, boundary = film
    mesh = reversed_mesh(stage)
    attr = mesh.GetAttribute("geometry:" + name)
    attr.Clear() if value is None else attr.Set(value)
    boundary.GetRelationship(REVERSED).SetTargets([mesh.GetPath()])
    with pytest.raises(ValueError, match=REVERSED):
        validate_laws(stage)


def test_authored_empty_reversal_requires_film(film):
    stage, boundary = film
    boundary.GetAttribute(MODEL).Clear()
    boundary.GetAttribute(THICKNESS).Clear()
    assert boundary.GetRelationship(REVERSED).SetTargets([])
    with pytest.raises(ValueError, match=MODEL):
        validate_laws(stage)


@pytest.mark.parametrize("name", [MODEL, THICKNESS, REVERSED])
def test_film_names_require_v12(film, name):
    stage, boundary = film
    for other in {MODEL, THICKNESS} - {name}:
        boundary.GetAttribute(other).Clear()
    if name == REVERSED:
        boundary.GetRelationship(REVERSED).SetTargets([])
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    with pytest.raises(ValueError, match=name):
        require_known_names(stage)


def film_gradients(n, m, gradient, test_gradient, delta, test_value, thickness):
    c = n @ m
    q = gradient / 2 + n * (delta / thickness - gradient @ m / 2) / c
    q0 = test_gradient / 2 - n * (test_value / thickness + test_gradient @ m / 2) / c
    return q, q0


@pytest.mark.parametrize("sign", [1, -1])
def test_film_weak_integrand(sign):
    import numpy as np

    n = np.array([0., 0., 1.])
    m = np.array([0.6, 0., 0.8])
    gradient = np.array([2., 1., 0.])
    test_gradient = np.array([1., -1., 0.])
    zero = np.zeros(3)
    delta, v, h = sign * 2, 0.4, 0.1
    law = "tafel_anodic" if sign > 0 else "tafel_cathodic"
    j = electrode_current_density(law, 3, 0.5, delta)
    s = j * h / delta
    assert s > 0
    q, _ = film_gradients(n, m, gradient, test_gradient, delta, v, h)
    assert q @ m == pytest.approx(delta / h)
    np.testing.assert_allclose(q - n * (q @ n), gradient / 2)

    def integrand(n, m, gradient):
        q, q0 = film_gradients(n, m, gradient, test_gradient, delta, v, h)
        return s * h * (n @ m) * (q @ q0)

    assert integrand(n, n, zero) == pytest.approx(-j * v)
    assert integrand(n, m, zero) == pytest.approx(-j * (v + h * (test_gradient @ m) / 2) / (n @ m))
    assert integrand(n, m, zero) != pytest.approx(integrand(-n, -m, zero))
    flat = integrand(n, n, gradient)
    assert flat == pytest.approx(-j * v + s * h * (gradient @ test_gradient) / 4)
    assert flat == pytest.approx(integrand(-n, -n, gradient))


@pytest.mark.parametrize("warp", [0., 0.35])
def test_film_gradient_from_differentiated_layer_map(warp):
    import numpy as np

    def face(r, t):
        return np.array([r + 0.2 * r * (1 - r - t), t, warp * r * t])

    def difference(function, point):
        step = 1e-5
        return np.stack([
            (function(*(point + step * axis)) - function(*(point - step * axis))) / (2 * step)
            for axis in np.eye(len(point))
        ], axis=-1)

    r, t, h, metal = 0.3, 0.2, 0.15, 2.
    base = difference(face, np.array([r, t]))
    n = np.cross(base[:, 0], base[:, 1])
    n /= np.linalg.norm(n)
    m = np.array([0., 0., 1.])
    u, v = r + 2 * t, 3 * r - t
    surface_gradient = np.linalg.pinv(base).T
    values = []
    for side in (1, -1):
        jacobian = difference(
            lambda a, b, z: face(a, b) + z * h * side * m,
            np.array([r, t, 0.5]),
        )
        du = difference(lambda a, b, z: (1 - z) * (a + 2*b) + z * metal,
                        np.array([r, t, 0.5]))
        dv = difference(lambda a, b, z: (1 - z) * (3*a - b),
                        np.array([r, t, 0.5]))
        q, q0 = film_gradients(side * n, side * m, surface_gradient @ [1, 2],
                               surface_gradient @ [3, -1], metal - u, v, h)
        np.testing.assert_allclose(q, np.linalg.solve(jacobian.T, du), atol=1e-9)
        np.testing.assert_allclose(q0, np.linalg.solve(jacobian.T, dv), atol=1e-9)
        values.append(q @ q0)
    if warp == 0.:
        np.testing.assert_allclose(n, m)
        assert values[0] == pytest.approx(values[1])
    else:
        assert values[0] != pytest.approx(values[1])


def test_film_refuses_authored_nonquadratic_support(film):
    stage, boundary = film
    support = boundary.GetRelationship("boundary:supports").GetTargets()[0]
    binding = stage.DefinePrim("/Model/FaceBinding")
    binding.ApplyAPI("GeometryBindingAPI")
    binding.GetRelationship("geometry:body").SetTargets([support])
    validate_laws(stage)
    binding.GetAttribute("geometry:elementKind").Set("tri3")
    with pytest.raises(ValueError, match=f"{MODEL}.*tri3"):
        validate_laws(stage)



def test_solve_refuses_film_selector(film, tmp_path, monkeypatch):
    from types import SimpleNamespace

    from radia_mcp.modelir import solve

    stage, boundary = film
    mesh = reversed_mesh(stage)
    boundary.GetRelationship(REVERSED).SetTargets([mesh.GetPath()])
    require_known_names(stage)
    validate_laws(stage)
    path = tmp_path / "film.usda"
    assert stage.GetRootLayer().Export(str(path))
    monkeypatch.setattr(solve, "_read_model_with_stage", lambda _: (
        SimpleNamespace(boundary_conditions=[], sources=[]), stage,
    ))
    with pytest.raises(ValueError, match=f"solver does not support ModelIR features:.*{REVERSED}"):
        solve.SolveModelIR(path)
