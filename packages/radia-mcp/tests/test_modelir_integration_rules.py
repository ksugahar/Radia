"""Guards: Optional ModelIR integration rules are versioned and reject invalid contexts."""

from itertools import combinations, combinations_with_replacement, permutations
from math import factorial, prod
from pathlib import Path
import re

import pytest

pytest.importorskip("pxr")

import radia_mcp.modelir.usd_io
from radia_mcp.modelir.field_geometry import validate_field_geometry
from radia_mcp.modelir.incremental_magnetics import validate_incremental_magnetics
from radia_mcp.modelir.names import scan_names
from pxr import Sdf, Usd


@pytest.mark.parametrize("word,token,context,invalid,diagnostic", [
    ("field:stiffnessQuadrature", "four_point", ("electric_currents", None, "stationary"),
     ("electric_currents", None, "transient"), "transient.*expected stationary"),
    ("field:stiffnessQuadrature", "four_point", ("electric_currents", None, None),
     ("electric_currents", "planar", None), "planar.*expected three_dimensional"),
    ("field:stiffnessQuadrature", "four_point", ("elastic", None, None),
     ("fluid", None, None), "fluid.*expected.*elastic"),
    ("field:stiffnessQuadrature", "four_point", ("thermal", None, None),
     ("fluid", None, None), "fluid.*expected.*thermal"),
    ("field:stiffnessQuadrature", "four_point", ("heat_transfer", None, None),
     ("fluid", None, None), "fluid.*expected.*heat_transfer"),
    ("field:massQuadrature", "four_point", ("elastic", None, "transient"),
     ("acoustic", "three_dimensional", "frequency"), "acoustic.*expected.*elastic"),
    ("field:massQuadrature", "eleven_point", ("piezoelectric", None, "transient"),
     ("acoustic", "three_dimensional", "frequency"), "acoustic.*expected.*elastic"),
    ("field:massQuadrature", "five_point", ("acoustic", "three_dimensional", "frequency"),
     ("acoustic", "three_dimensional", "transient"), "requires frequency"),
    ("field:massQuadrature", "five_point", ("acoustic", "three_dimensional", "frequency"),
     ("acoustic", "three_dimensional", "eigenfrequency"), "requires frequency"),
    ("field:massQuadrature", "five_point", ("acoustic", "three_dimensional", "frequency"),
     ("piezoelectric", "three_dimensional", "frequency"), "piezoelectric.*expected acoustic"),
    ("field:massQuadrature", "five_point", ("acoustic", "three_dimensional", "frequency"),
     ("acoustic", "planar", "frequency"), "planar.*expected three_dimensional"),
    ("field:stiffnessQuadrature", "four_point", ("acoustic", "three_dimensional", "frequency"),
     ("acoustic", "axisymmetric", "frequency"), "axisymmetric.*expected three_dimensional"),
    ("field:massQuadrature", "eleven_point", ("piezoelectric", None, "eigenfrequency"),
     ("piezoelectric", None, "stationary"), "stationary.*expected a frequency or eigenfrequency"),
    ("field:massQuadrature", "seven_point", ('acoustic', 'planar', 'frequency'),
     ('acoustic', 'three_dimensional', 'frequency'), "three_dimensional.*expected planar"),
    ("field:massQuadrature", "seven_point", ('acoustic', 'axisymmetric', 'frequency'),
     ('acoustic', 'axisymmetric', 'transient'), "requires frequency"),
    ("field:massQuadrature", "seven_point", ('acoustic', None, None),
     ('acoustic', 'planar', 'eigenfrequency'), "requires frequency"),
    ("field:massQuadrature", "seven_point", ('elastic', 'planar', 'transient'),
     ('elastic', 'axisymmetric', 'transient'), "axisymmetric.*expected planar"),
    ("field:massQuadrature", "seven_point", ('elastic', 'planar', 'frequency'),
     ('piezoelectric', 'planar', 'frequency'), "expected acoustic or elastic"),
    ("field:massQuadrature", "seven_point", ('elastic', None, 'eigenfrequency'),
     ('elastic', 'planar', 'stationary'), "requires a frequency"),
    ("field:stiffnessQuadrature", "edge_midpoints", ('acoustic', 'planar', 'frequency'),
     ('acoustic', 'axisymmetric', 'frequency'), "axisymmetric.*expected planar"),
    ("field:stiffnessQuadrature", "edge_midpoints", ('acoustic', None, None),
     ('acoustic', 'three_dimensional', 'frequency'), "three_dimensional.*expected planar"),
    ("field:stiffnessQuadrature", "edge_midpoints", ('acoustic', 'planar', 'eigenfrequency'),
     ('piezoelectric', 'planar', 'frequency'), "expected acoustic or elastic"),
    ("field:stiffnessQuadrature", "edge_midpoints", ("elastic", "planar", "stationary"),
     ("elastic", "axisymmetric", "stationary"), "axisymmetric.*expected planar"),
    ("field:stiffnessQuadrature", "fourteen_point", ("elastic", "three_dimensional", "stationary"),
     ("elastic", "planar", "stationary"), "planar.*expected three_dimensional"),
    ("field:stiffnessQuadrature", "fourteen_point", ("elastic", None, "transient"),
     ("piezoelectric", "three_dimensional", "transient"), "piezoelectric.*expected elastic"),
    ("field:bodyForceQuadrature", "four_point", ("elastic", None, None),
     ("elastic", None, None), "invalid.*expected.*four_point"),
    ("field:boundaryMatrixQuadrature", "edge_midpoints", ("magnetostatic", None, None),
     ("magnetostatic", None, None), "invalid.*expected.*edge_midpoints"),
    ("field:magneticQuadrature", "vertices_and_face_centers", ("magnetostatic", "three_dimensional", "stationary"),
     ("magnetostatic", "planar", "stationary"), "planar.*expected three_dimensional"),
    ("coil:divergenceTreatment", "edge_incidence_projection", ("stationary_conduction", None, None),
     (None, None, None), "edge_incidence_projection.*expected authored coil:currentDistribution"),
    ("coil:divergencePotentialCondition", "free", ("stationary_conduction", "volume_weighted_projection", None),
     ("stationary_conduction", None, None), "free.*expected authored coil:divergenceTreatment"),
])
def test_integration_conformance(word, token, context, invalid, diagnostic):
    def record(values, authored_token):
        stage = Usd.Stage.CreateInMemory()
        model = stage.DefinePrim("/Model")
        stage.SetDefaultPrim(model)
        version = model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String)
        version.Set("1.2.0")
        subject = stage.DefinePrim("/Model/Subject")
        if word.startswith("field:"):
            subject.ApplyAPI("FieldAPI")
            formulation, space, study_kind = values
            subject.GetAttribute("field:formulation").Set(formulation)
            if space:
                model.ApplyAPI("ModelSpaceAPI")
                model.GetAttribute("space:kind").Set(space)
            if study_kind:
                study = stage.DefinePrim("/Model/Study")
                study.ApplyAPI("StudyAPI")
                study.GetAttribute("study:kind").Set(study_kind)
            validator = validate_field_geometry
        else:
            subject.ApplyAPI("CoilAPI")
            distribution, treatment, _ = values
            if distribution:
                subject.GetAttribute("coil:currentDistribution").Set(distribution)
            if treatment:
                subject.GetAttribute("coil:divergenceTreatment").Set(treatment)
            validator = validate_incremental_magnetics
        assert subject.GetAttribute(word).Set(authored_token)
        return stage, version, validator

    stage, version, validator = record(context, token)
    if token == "edge_midpoints" and context[0] == "elastic":
        plane = stage.GetDefaultPrim().GetAttribute("space:planeFormulation")
        plane.Set("plane_stress")
        validator(stage)
        plane.Set("plane_strain")
        with pytest.raises(ValueError, match="stiffnessQuadrature.*expected plane_stress"):
            validator(stage)
        plane.Clear()
    assert not scan_names(stage)["rejected"]
    validator(stage)
    if word.startswith("field:"):
        subject = stage.GetPrimAtPath("/Model/Subject")
        subject.GetAttribute("field:formulation").Clear()
        validator(stage)  # A missing formulation is unknown and stays readable.
    subject = stage.GetPrimAtPath("/Model/Subject")
    subject.GetAttribute(word).Clear()
    validator(stage)
    subject.GetAttribute(word).Set(token)
    version.Set("1.1.0")
    assert any(word in name and "requires ModelIR 1.2.0" in name
               for _, name in scan_names(stage)["rejected"])
    version.Set("1.0.9")
    assert ("/Model/Subject", word) in scan_names(stage)["legacy_findings"]
    stage, _, validator = record(invalid, "invalid" if diagnostic.startswith("invalid") else token)
    with pytest.raises(ValueError, match=re.escape(word) + ".*" + diagnostic):
        validator(stage)


def _spec_rule(rule):
    sympy = pytest.importorskip("sympy")
    spec = Path(__file__).resolve().parents[1] / "docs/modelir/spec-v1-intro.md"
    source = spec.read_text(encoding="utf-8")
    constants = {}
    definitions = re.search(r"^Here (a = .*?)[.]$", source, re.M | re.S)[1]
    for assignment in definitions.split(","):
        name, expression = assignment.strip().split(" = ")
        constants[name] = sympy.sympify(expression, locals=constants)
    points = {}
    for point, weight in re.findall(rf"^\| {rule} \| (.*?) \| (.*?) \|$", source, re.M):
        orbit = set(permutations(sympy.sympify(point, locals=constants)))
        points.update(dict.fromkeys(orbit, sympy.sympify(weight, locals=constants)))
    return sympy, points


@pytest.mark.parametrize("rule,degree", [
    ("seven_point", 5), ("five_point", 3), ("four_point", 2), ("eleven_point", 4),
    ("vertices_and_face_centers", 3), ("edge_midpoints", 2), ("edge_gauss_3", 5),
])
def test_quadrature_precision_from_specification(rule, degree):
    sympy, points = _spec_rule(rule)
    dimension = len(next(iter(points))) - 1

    def error(powers):
        integral = sympy.Rational(factorial(dimension) * prod(map(factorial, powers)),
                                  factorial(dimension + sum(powers)))
        return sympy.simplify(sum(weight * prod(x ** power for x, power in zip(point, powers))
                                 for point, weight in points.items()) - integral)

    for order in range(degree + 1):
        for powers in combinations_with_replacement(range(order + 1), dimension + 1):
            if sum(powers) == order:
                assert error(powers) == 0, powers
    if rule in ("edge_midpoints", "edge_gauss_3"):
        def trace(point):
            return sympy.Matrix([x * (2*x - 1) for x in point]
                                + [4*x*y for x, y in combinations(point, 2)])

        normal = sympy.Matrix([sympy.Rational(3, 5), sympy.Rational(4, 5)])
        nodes = len(trace(next(iter(points))))
        pressure_to_solid = sum(
            (weight * sympy.kronecker_product(trace(point), -normal) * trace(point).T
             for point, weight in points.items()), sympy.zeros(2*nodes, nodes)
        )
        solid_to_fluid = sum(
            (weight * trace(point) * sympy.kronecker_product(trace(point), normal).T
             for point, weight in points.items()), sympy.zeros(*pressure_to_solid.T.shape)
        )
        assert (pressure_to_solid + solid_to_fluid.T).applyfunc(sympy.simplify).is_zero_matrix
    if rule == "seven_point":
        assert all(weight.is_positive for weight in points.values())
    if rule == "five_point":
        samples = sympy.Matrix([
            [x * (2*x - 1) for x in point]
            + [4*x*y for x, y in combinations(point, 2)]
            for point in points
        ])
        mass = samples.T * sympy.diag(*points.values()) * samples
        assert sum(count for value, count in mass.eigenvals().items() if value.is_negative) == 1
        assert list(mass * sympy.ones(10, 1)) == [sympy.Rational(-1, 20)] * 4 + [sympy.Rational(1, 5)] * 6
    assert any(error(powers) != 0 for powers in combinations_with_replacement(
        range(degree + 2), dimension + 1) if sum(powers) == degree + 1)


def test_coil_projection_on_two_tetrahedra():
    """Guards: Incidence and volume projections cancel the free-node divergence."""
    import numpy as np

    vertices = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -2]])
    cells = [(0, 1, 2, 3), (0, 1, 2, 4)]
    edges = sorted({edge for cell in cells for edge in combinations(cell, 2)})
    incidence = np.zeros((len(edges), len(vertices)))
    for row, (a, b) in enumerate(edges):
        incidence[row, [a, b]] = [-1, 1]
    gradient = incidence[:, 1:]
    stiffness = np.zeros((5, 5))
    load = np.zeros(len(edges))
    correction = np.zeros((len(edges), 5))
    for cell in cells:
        coords = vertices[list(cell)]
        affine = np.column_stack([np.ones(4), coords])
        grads = np.linalg.inv(affine)[1:].T
        volume = abs(np.linalg.det(affine)) / 6
        stiffness[np.ix_(cell, cell)] += volume * grads @ grads.T
        for a, b in combinations(range(4), 2):
            row = edges.index((cell[a], cell[b]))
            correction[row, list(cell)] += volume * ((grads[b] - grads[a]) / 4) @ grads.T
            # Integral of the product of two affine functions on a tetrahedron.
            current = coords * [1, 2, 3] + [0, 1, 0]
            moments = volume * (current.sum(axis=0) + current) / 20
            load[row] += moments[a] @ grads[b] - moments[b] @ grads[a]
    volume_map = correction[:, 1:] @ np.linalg.inv(stiffness[1:, 1:])

    def edge_projection(values, matrix):
        return values - matrix @ np.linalg.lstsq(matrix, values, rcond=None)[0]

    projected = edge_projection(load, gradient)
    weighted = load - volume_map @ (gradient.T @ load)
    assert np.allclose(gradient.T @ projected, 0)
    assert np.allclose(gradient.T @ weighted, 0)
    assert not np.allclose(projected, weighted)
    assert np.allclose(edge_projection(projected, gradient), projected)
    assert np.allclose(projected - volume_map @ (gradient.T @ projected), projected)
    scale = np.arange(1, len(edges) + 1)
    rescaled = edge_projection(load * scale, gradient / scale[:, None]) / scale
    assert not np.allclose(rescaled, projected)


def test_edge_and_face_gradient_identities():
    """Guards: The canonical functions have the stated edge traces and gradients."""
    from fractions import Fraction

    edges = list(combinations(range(4), 2))
    grads = [(-1, -1, -1), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for u, v in edges:
        tangent = [int(v == axis) - int(u == axis) for axis in range(1, 4)]
        for t in (Fraction(0), Fraction(1, 2), Fraction(1)):
            bary = [(1-t if i == u else t if i == v else 0) for i in range(4)]
            vectors = {(a, b): [bary[a]*g_b - bary[b]*g_a for g_a, g_b in zip(grads[a], grads[b])]
                       for a, b in edges}
            traces = {edge: sum(g * component for g, component in zip(vector, tangent))
                      for edge, vector in vectors.items()}
            assert all(trace == int(edge == (u, v)) for edge, trace in traces.items())
            for a, b, c in combinations(range(4), 3):
                assert bary[c] * traces[a, b] == bary[a] * traces[b, c] == 0
            for i in range(4):
                assert tuple(sum((int(b == i) - int(a == i)) * vectors[a, b][j]
                                 for a, b in edges) for j in range(3)) == grads[i]


def test_quadratic_triangle_mass_and_stiffness():
    import numpy as np

    sympy, mass_rule = _spec_rule("seven_point")
    _, stiffness_rule = _spec_rule("edge_midpoints")
    x, y = sympy.symbols("x y")
    barycentric = (1-x-y, x, y)
    shape = sympy.Matrix([b * (2*b - 1) for b in barycentric]
                        + [4*a*b for a, b in combinations(barycentric, 2)])
    gradients = shape.jacobian([x, y])
    values = sympy.lambdify((x, y), shape, "numpy")
    derivatives = sympy.lambdify((x, y), gradients, "numpy")
    nodes = np.array([[0., 0.], [1., 0.], [0., 1.], [.5, 0.], [0., .5], [.5, .5]])
    bent = nodes.copy()
    bent[3, 1] = -.15

    def mass(x, y):
        trace = values(x, y)
        return trace @ trace.T

    def stiffness(x, y, coordinates, elastic):
        gradient = derivatives(x, y)
        jacobian = coordinates.T @ gradient
        physical = gradient @ np.linalg.inv(jacobian)
        if not elastic:
            return np.linalg.det(jacobian) * (physical @ physical.T)
        dx, dy = physical.T
        strain = np.zeros((3, 12))
        strain[0, ::2], strain[1, 1::2] = dx, dy
        strain[2, ::2], strain[2, 1::2] = dy, dx
        poisson = .3
        material = np.array([[1, poisson, 0], [poisson, 1, 0],
                             [0, 0, (1-poisson)/2]]) / (1-poisson**2)
        return np.linalg.det(jacobian) * (strain.T @ material @ strain)

    def rule_integral(integrand, rule):
        return sum(float(weight) * integrand(float(point[1]), float(point[2])) / 2
                   for point, weight in rule.items())

    def reference(integrand):
        points, weights = np.polynomial.legendre.leggauss(24)
        points, weights = (1 + points) / 2, weights / 2
        return sum(wx * wy * (1-u) * integrand(u, (1-u)*v)
                   for u, wx in zip(points, weights) for v, wy in zip(points, weights))

    assert np.allclose(rule_integral(mass, mass_rule), reference(mass))
    for coordinates, exact in ((nodes, True), (bent, False)):
        for elastic in (False, True):
            def integrand(x, y):
                return stiffness(x, y, coordinates, elastic)

            assert np.allclose(rule_integral(integrand, stiffness_rule), reference(integrand)) == exact


def test_four_point_thermal_strain_and_volume_joule_loads():
    import sympy as sp

    x = sp.Symbol("x")
    basis = x * (2*x - 1)
    temperature = 1 + x
    potential = x**2
    a = (5 + 3*sp.sqrt(5)) / 20
    b = (5 - sp.sqrt(5)) / 20

    def exact(integrand):
        return sp.integrate(integrand * (1 - x)**2 / 2, (x, 0, 1))

    def quadrature(integrand):
        return sp.simplify((integrand.subs(x, a) + 3*integrand.subs(x, b)) / 24)

    # Unit elastic modulus and expansion coefficient, x-directed virtual strain.
    thermal_strain_load = temperature * basis.diff(x)
    assert quadrature(thermal_strain_load) == exact(thermal_strain_load)
    joule_load = potential.diff(x)**2 * basis
    assert sp.Poly(joule_load, x).degree() == 4
    assert quadrature(joule_load) != exact(joule_load)


def _simplex_orbits(orbits):
    import numpy as np

    weighted_points = [(point, weight) for pattern, weight in orbits
                       for point in sorted(set(permutations(pattern)))]
    points, weights = zip(*weighted_points)
    return np.array(points), np.array(weights)


def _prism_volume_rule():
    import numpy as np

    signs = np.array([1, -1])
    a, b = (8 - np.sqrt(10) + signs * np.sqrt(38 - 44 * np.sqrt(2 / 5))) / 18
    wa, wb = (620 + signs * np.sqrt(213125 - 53320 * np.sqrt(10))) / 3720
    triangle = _simplex_orbits([((1 - 2*a, a, a), wa), ((1 - 2*b, b, b), wb)])
    roots = np.sqrt(3 / 7 - signs * (2 / 7) * np.sqrt(6 / 5))
    axis = np.concatenate(((1 - roots) / 2, (1 + roots) / 2))
    weights = np.tile((18 + signs * np.sqrt(30)) / 72, 2)
    return triangle, (axis, weights)


@pytest.mark.parametrize("dimension", [2, 3])
def test_edge_volume_simplex_moments(dimension):
    import numpy as np

    if dimension == 2:
        (points, weights), _ = _prism_volume_rule()
    else:
        a = (1 + np.sqrt(5 / 14)) / 4
        b = 0.5 - a
        points, weights = _simplex_orbits([
            ((0.25,) * 4, -444 / 5625),
            ((11 / 14, 1 / 14, 1 / 14, 1 / 14), 2058 / 45000),
            ((a, a, b, b), 336 / 2250),
        ])
    assert len(points) == (6 if dimension == 2 else 11)

    def error(powers):
        exact = factorial(dimension) * prod(map(factorial, powers)) / factorial(dimension + sum(powers))
        return weights @ np.prod(points ** powers, axis=1) - exact

    for order in range(5):
        for powers in combinations_with_replacement(range(order + 1), dimension + 1):
            if sum(powers) == order:
                assert abs(error(powers)) < 1e-14
    assert abs(error((0,) * dimension + (5,))) > 1e-8


def test_edge_volume_prism_axial_moments():
    _, (axis, weights) = _prism_volume_rule()
    for order in range(8):
        assert weights @ axis**order == pytest.approx(1 / (order + 1), abs=1e-14)
    assert abs(weights @ axis**8 - 1 / 9) > 1e-8


def test_edge_volume_tapered_prism():
    import numpy as np

    def integrand(x, y, z):
        # Map (x, y, z) to ((1+z)x, y, z) and map the Whitney function
        # (-y, x, 0) by the inverse transpose Jacobian. Set sigma = 1.
        scale = 1 + z
        return scale * ((y / scale)**2 + x**2 + (x*y / scale)**2)

    (triangle, tw), (axis, zw) = _prism_volume_rule()
    value = 0.5 * np.sum(tw[:, None] * zw * integrand(
        triangle[:, 1, None], triangle[:, 2, None], axis
    ))
    nodes, weights = np.polynomial.legendre.leggauss(20)
    r, s, z = np.meshgrid((nodes + 1) / 2, (nodes + 1) / 2, (nodes + 1) / 2, indexing="ij")
    fine = np.sum(np.einsum("i,j,k->ijk", weights, weights, weights) / 8
                  * (1 - r) * integrand(r, (1 - r) * s, z))
    assert abs(value - fine) > 1e-9


def test_fourteen_point_brick_stiffness():
    """Guards: Cube rule moments, stiffness accuracy, and rigid-mode count."""
    from itertools import product
    from math import sqrt

    import numpy as np

    sympy = pytest.importorskip("sympy")
    axis = sqrt(19/30) * np.eye(3)
    corners = np.array(list(product((-1, 1), repeat=3)))
    points = np.concatenate((axis, -axis, sqrt(19/33) * corners))
    weights = np.repeat([320/361, 121/361], [6, 8])
    for degree in range(6):
        for powers in product(range(degree + 1), repeat=3):
            if sum(powers) == degree:
                exact = prod(0 if p % 2 else 2/(p+1) for p in powers)
                assert weights @ np.prod(points**powers, axis=1) == pytest.approx(exact, abs=1e-12)
    assert weights @ points[:, 0]**6 != pytest.approx(8/7)

    xyz = sympy.symbols("x y z")
    # Serendipity basis on corners and on the midpoint of each edge.
    shape = [prod(1 + s*t for s, t in zip(sign, xyz))
             * (sum(s*t for s, t in zip(sign, xyz)) - 2) / 8
             for sign in corners]
    for axis_index in range(3):
        fixed = [t for i, t in enumerate(xyz) if i != axis_index]
        shape.extend((1 - xyz[axis_index]**2) * (1+a*fixed[0]) * (1+b*fixed[1]) / 4
                     for a, b in product((-1, 1), repeat=2))
    gradient = sympy.lambdify(xyz, sympy.Matrix(shape).jacobian(xyz), "numpy")
    half_lengths = np.array([1., 1.5, 2.])
    # Isotropic law with Lamé parameters lambda = mu = 1 and engineering shear.
    material = np.diag([2., 2., 2., 1., 1., 1.])
    material[:3, :3] += 1

    def integrand(point):
        physical = gradient(*point) / half_lengths
        strain = np.zeros((6, 60))
        for i in range(3):
            strain[i, i::3] = physical[:, i]
        for row, (i, j) in enumerate(combinations(range(3), 2), start=3):
            strain[row, i::3] = physical[:, j]
            strain[row, j::3] = physical[:, i]
        return prod(half_lengths) * (strain.T @ material @ strain)

    stiffness = sum(weight * integrand(point) for point, weight in zip(points, weights))
    gauss = list(zip(*np.polynomial.legendre.leggauss(4)))
    reference = sum(prod(weight) * integrand(point)
                    for point, weight in (zip(*samples) for samples in product(gauss, repeat=3)))
    assert not np.allclose(stiffness, reference)
    np.testing.assert_allclose(stiffness, stiffness.T, atol=1e-12)
    eigenvalues = np.linalg.eigvalsh(stiffness)
    np.testing.assert_allclose(eigenvalues[:6], 0, atol=1e-10)
    assert eigenvalues[6] > 1e-10, eigenvalues


@pytest.mark.parametrize("rule", ["edge_midpoints", "fourteen_point"])
@pytest.mark.parametrize("fact", ["material", "binding"])
def test_stiffness_rule_refuses_authored_contradiction(rule, fact):
    from test_modelir_acoustic_laws import api, record

    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    field = api(stage, "Solid", "FieldAPI", [
        ("field:formulation", "elastic"), ("field:stiffnessQuadrature", rule),
    ])
    validate_field_geometry(stage)
    if fact == "material":
        api(stage, "SolidRegion", "RegionAPI", targets=[("region:material", ["/Model/Mat"])])
        api(stage, "Mat", "ElasticMaterialAPI", [("elastic:stiffnessTensor", [1.] * 36)])
        diagnostic = "isotropic elasticity"
    else:
        body = stage.DefinePrim("/Model/Body")
        field.GetRelationship("field:bodies").SetTargets([body.GetPath()])
        api(stage, "Binding", "GeometryBindingAPI", [("geometry:elementKind", "tet10")],
            targets=[("geometry:body", [body.GetPath()])])
        binding = stage.GetPrimAtPath("/Model/Binding")
        kind, other = ("tri3", "tet10") if rule == "edge_midpoints" else ("tet10", "tri6")
        # A binding of another dimension, such as the skin of a brick body, is no contradiction.
        binding.GetAttribute("geometry:elementKind").Set(other)
        validate_field_geometry(stage)
        binding.GetAttribute("geometry:elementKind").Set(kind)
        diagnostic = kind
    with pytest.raises(ValueError, match=f"field:stiffnessQuadrature.*{diagnostic}"):
        validate_field_geometry(stage)


@pytest.mark.parametrize("attribute", ["field:stiffnessQuadrature", "field:massQuadrature"])
@pytest.mark.parametrize("formulation,space,cell,study_kind,error", [
    ("elastic", "planar", "quad8", "transient", None),
    ("piezoelectric", "planar", "quad8", "eigenfrequency", None),
    ("elastic", "planar", "tri6", "transient", "expected quad8"),
    ("elastic", "axisymmetric", "quad8", "transient", "expected planar"),
    ("elastic", "three_dimensional", "quad8", "transient", "expected planar"),
    ("thermal", "planar", "quad8", "transient", "expected one of elastic"),
    ("elastic", "planar", "quad8", "stationary", None),
    ("electrostatic", "planar", "quad8", "transient", None),
])
def test_gauss_3x3_context(attribute, formulation, space, cell, study_kind, error):
    from test_modelir_acoustic_laws import api, record, round_trip

    stage = record()
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.2.0")
    model = stage.GetDefaultPrim()
    model.ApplyAPI("ModelSpaceAPI")
    model.GetAttribute("space:kind").Set(space)
    field = api(stage, "Solid", "FieldAPI", [
        ("field:formulation", formulation), (attribute, "gauss_3x3"),
    ], [("field:bodies", ["/Model/Mesh"])])
    api(stage, "Mesh", "GeometryBindingAPI", [("geometry:elementKind", cell)])
    api(stage, "Study", "StudyAPI", [("study:kind", study_kind)])
    stage = round_trip(stage)
    assert not scan_names(stage)["rejected"]
    if study_kind == "stationary" and attribute == "field:massQuadrature":
        error = "requires a frequency"
    if formulation == "electrostatic" and attribute == "field:massQuadrature":
        error = "expected one of elastic"
    if error:
        with pytest.raises(ValueError, match=error):
            validate_field_geometry(stage)
    else:
        validate_field_geometry(stage)
    if formulation == "elastic" and space == "planar" and cell == "quad8":
        stage.GetPrimAtPath(field.GetPath()).GetAttribute("field:finiteStrainLaw").Set("green_lagrange_linear")
        if attribute == "field:stiffnessQuadrature":
            with pytest.raises(ValueError, match="incompatible with field:finiteStrainLaw"):
                validate_field_geometry(stage)
        elif not error:
            validate_field_geometry(stage)
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    assert any(attribute in finding and "requires ModelIR 1.2.0" in finding
               for _, finding in scan_names(stage)["rejected"])


def test_gauss_3x3_reference_moments():
    from math import sqrt

    offset = sqrt(3 / 5)
    rule = [(0, 8 / 9), (-offset, 5 / 9), (offset, 5 / 9)]
    for i in range(6):
        for j in range(6):
            moment = sum(wx * wy * x**i * y**j for x, wx in rule for y, wy in rule)
            exact = 0 if i % 2 or j % 2 else 4 / ((i + 1) * (j + 1))
            assert moment == pytest.approx(exact)
    assert sum(wx * wy * x**6 for x, wx in rule for _, wy in rule) != pytest.approx(4 / 7)


@pytest.mark.parametrize("attribute", ["field:stiffnessQuadrature", "field:massQuadrature"])
def test_gauss_3x3_token_version_gate(attribute, monkeypatch):
    from radia_mcp.modelir.names import _INTRODUCED_IN
    from test_modelir_acoustic_laws import api, record

    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.1.0")
    api(stage, "Solid", "FieldAPI", [(attribute, "gauss_3x3")])
    # Isolate the token gate from the independently tested attribute gate.
    monkeypatch.delitem(_INTRODUCED_IN, attribute)
    assert ("/Model/Solid", f"{attribute}=gauss_3x3 (requires ModelIR 1.2.0)") in (
        scan_names(stage)["rejected"]
    )
