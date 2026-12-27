"""Verify identities and independent manufactured solutions for each standard law."""

from copy import deepcopy
from pathlib import Path
import random
import subprocess
import sys

import pytest

from radia_mcp.modelir import forms


sp = pytest.importorskip("sympy")
CATALOGUE = forms.standard_forms()["forms"]
PACKAGE = Path(__file__).resolve().parents[1]
X = sp.symbols("x0:3", real=True)
t = sp.Symbol("t", real=True)
I3 = sp.eye(3)
R = sp.Rational
pi = sp.pi
M = sp.MatrixBase
x, y, z = X


def vec(*components):
    return sp.Matrix(components)


def grad(field):
    if isinstance(field, M):
        return field.jacobian(X)
    return vec(*(sp.diff(field, coordinate) for coordinate in X))


def div(field):
    if field.shape == (3, 1):
        return sum(sp.diff(component, coordinate) for component, coordinate in zip(field, X))
    return vec(*(sum(sp.diff(field[i, j], X[j]) for j in range(3)) for i in range(3)))


def curl(field):
    return vec(*(sp.diff(field[k], X[j]) - sp.diff(field[j], X[k])
                 for j, k in ((1, 2), (2, 0), (0, 1))))


def inner(left, right):
    if left.shape != right.shape:
        raise ValueError("incompatible contraction")
    return sum(a * b for a, b in zip(left, right))


def times(left, right):
    if isinstance(left, M) and isinstance(right, M):
        raise ValueError("use an explicit tensor product or contraction")
    return left * right


FUNCTIONS = dict(
    grad=grad, div=div, curl=curl, dot=inner, inner=inner, cross=lambda a, b: a.cross(b),
    outer=lambda a, b: a * b.T, matmul=lambda a, b: a * b, transpose=lambda a: a.T,
    trace=lambda a: a.trace(), det=lambda a: a.det(), inv=lambda a: a.inv(),
    sym=lambda a: (a + a.T) / 2, identity=sp.eye, sqrt=sp.sqrt, exp=sp.exp,
    log=sp.log, sin=sp.sin, cos=sp.cos, abs=sp.Abs, dt=lambda a: a.diff(t),
)


def evaluator(entry, values):
    """Bind an expression to exact symbolic fields and ordered definitions."""
    environment = dict(values)

    def evaluate(expression):
        return forms.value(expression, environment, FUNCTIONS, times, R)

    for symbol, expression in entry["definitions"]:
        environment[symbol] = evaluate(expression)
    return evaluate


def zero_at(expression, point):
    components = expression if isinstance(expression, M) else [expression]
    return all(sp.simplify(sp.sympify(component).subs(point)) == 0 for component in components)


def identity_fields(entry):
    randomizer = random.Random(7)

    def coefficient():
        return randomizer.randint(-5, 5) or 3

    def polynomial(quadratic, time_dependent):
        result = coefficient() + sum(coefficient() * coord for coord in X)
        if quadratic:
            result += sum(coefficient() * a * b for a in X for b in X)
        if time_dependent:
            result *= 1 + coefficient() * t + coefficient() * t**2
        return result

    def field(rank, quadratic=False, time_dependent=False):
        if rank == 0:
            return polynomial(quadratic, time_dependent)
        columns = 3 if rank == 2 else 1
        return sp.Matrix(3, columns, lambda *_: polynomial(quadratic, time_dependent))

    values = {name: field(coefficient["rank"])
              for name, coefficient in entry["coefficients"].items()}
    if "sigma" in values:
        values["sigma"] += values["sigma"].T
    values.update({
        entry["unknown"]: field(entry["rank"], True, True),
        entry["test"]: field(entry["rank"], True),
        "n": vec(R(2, 3), R(-1, 3), R(2, 3)),
        "x": vec(*X),
    })
    return values


def points():
    randomizer = random.Random(31)
    return [
        {**{coord: R(3, 7) if index == 0 and coord == x
            else R(randomizer.randint(-23, 23), 31) for coord in X}, t: R(index + 1, 11)}
        for index in range(3)
    ]


def identity_errors(entry, term, evaluate, values, addition=0):
    test = values[entry["test"]]
    product = inner if entry["rank"] else times
    residual = evaluate(term["weak"]) + addition - product(evaluate(term["strong"]), test)
    equations = {"integrand": residual}
    if term["flux"]:
        flux = evaluate(term["flux"])
        equations["integrand"] -= div(flux)
        equations["conormal"] = inner(flux, values["n"]) - product(evaluate(term["conormal"]), test)
    return [(label, point) for label, residual in equations.items()
            for point in points() if not zero_at(residual, point)]


@pytest.mark.parametrize("law", CATALOGUE)
def test_strong_weak_identity(law):
    entry = CATALOGUE[law]
    values = identity_fields(entry)
    evaluate = evaluator(entry, values)
    volume_fluxes = {term["name"] for term in entry["terms"] if term["flux"]}
    for term in entry["terms"]:
        assert set(term["closes"]) <= volume_fluxes, (law, term["name"])
        if term["quadrature"]:
            parts = sum(evaluate(part["integrand"]) for part in term["quadrature"])
            assert sp.expand(parts - evaluate(term["weak"])) == 0, (law, term["name"], "quadrature")
        errors = identity_errors(entry, term, evaluate, values)
        assert not errors, (law, term["name"], errors)
        test = entry["test"] if not entry["rank"] else f"{entry['test']}[1]"
        for addition in ("1/1000", "(x[0]-3/7)"):
            mutant = dict(term, weak=f"{term['weak']} + {addition}*{test}")
            errors = identity_errors(entry, mutant, evaluate, values)
            assert errors, (law, term["name"], addition)
            if addition.startswith("("):
                assert ("integrand", points()[0]) not in errors, (law, term["name"], addition)


r2 = x*x + y*y + z*z
ex, ez = vec(1, 0, 0), vec(0, 0, 1)


def references(form):
    """list of (values, terms in the volume, [(face term, normal, point)], volume point)"""
    P = {x: R(1, 3), y: R(1, 5), z: R(2, 7), t: R(1, 4)}
    if form == 'heat':
        k, c, L, Q, h, Ta, q, s, U = (R(3), R(5), R(2), R(7), R(11), R(13), R(17), R(19), R(23))
        base = dict(k=k * I3, c=c)
        end = {**P, x: L}
        # decaying mode of a slab
        yield (
            dict(base, T=sp.sin(pi * x / L) * sp.exp(-k * (pi / L) ** 2 / c * t)),
            ['heat_capacity', 'conduction'],
            [],
            P,
        )
        # slab, insulated at 0, all heat leaves at L
        yield (
            dict(base, Q=Q, h=h, Ta=Ta, T=Ta + Q * L / h + Q * (L ** 2 - x ** 2) / (2 * k)),
            ['conduction', 'volume_heat'],
            [('convection', ex, end)],
            P,
        )
        # outward flux q at L
        yield (
            dict(base, q=q, T=-q * x / k),
            ['conduction'],
            [('heat_flux', ex, end)],
            P,
        )
        # wire between cooled ends, peak U^2 sigma/(8k)
        yield (
            dict(base, sigma=s * I3, V=U * x / L, T=s * U ** 2 / L ** 2 * x * (L - x) / (2 * k)),
            ['conduction', 'joule_heat_steady'],
            [],
            P,
        )
        w, A, B = (R(3), R(2), R(5))
        v = (A * sp.cos(w * t) - B * sp.sin(w * t)) * x / L
        mean = sp.integrate(sp.expand(s * sp.diff(v, x) ** 2), (t, 0, 2 * pi / w)) * w / (2 * pi)
        # time average taken from the instantaneous power
        yield (
            dict(base, sigma=s * I3, Vr=A * x / L, Vi=B * x / L, T=mean * x * (L - x) / (2 * k)),
            ['conduction', 'joule_heat_peak_phasor'],
            [],
            P,
        )
    if form == 'electrostatic':
        eps, rho, a, s = (R(3), R(5), R(2), R(7))
        base = dict(eps=eps * I3, e=eps)
        # inside a charged ball
        yield (
            dict(base, rho=rho, phi=rho * (3 * a ** 2 - r2) / (6 * eps)),
            ['permittivity', 'volume_charge'],
            [],
            P,
        )
        # charged plate at 0, field s/eps away from it
        yield (
            dict(base, s=s, phi=-s * x / eps),
            ['permittivity'],
            [('surface_charge', -ex, {**P, x: 0})],
            P,
        )
        o = vec(R(1, 5), R(-1, 7), R(1, 3))
        d = vec(x, y, z) - o
        n = vec(R(2, 3), R(-1, 3), R(2, 3))
        p = 2 * n
        # point charge off the origin
        yield (
            dict(base, o=o, phi=s / (4 * pi * eps * sp.sqrt(inner(d, d)))),
            ['permittivity'],
            [('asymptotic_open_1', n, dict(zip(X, p)))],
            P,
        )
    if form == 'steady_current':
        s, j = (R(3), R(7))
        # bar, current enters at the high potential
        yield (
            dict(sigma=s * I3, j=j, V=j * x / s),
            ['conduction'],
            [('current_in', ex, {**P, x: 2})],
            P,
        )
    if form == 'electric_currents_frequency':
        yield dict(y=(2 + sp.I) * I3, V=x), ['conduction'], [], P
    if form == 'electromagnetic_waves_frequency':
        # Transverse field propagated in +x with exp(+jwt) and an outgoing face.
        k, inv = 2 - sp.I, R(2, 5)
        wave = vec(0, sp.exp(-sp.I * k * x), 0)
        values = dict(E=wave, inverse_permeability=inv, wave_mass=inv * k**2)
        yield dict(values, absorbing=sp.I*k*inv), ['curl_curl', 'mass'], [
            ('plane_absorbing', ex, P),
        ], P
        yield dict(values, wall=sp.I*k*inv), ['curl_curl', 'mass'], [
            ('good_conductor_wall', ex, P),
        ], P
    if form == 'acoustic_frequency':
        rho, K, w, L, a = (R(2), R(8), R(3), R(1, 2), R(5))
        c = sp.sqrt(K / rho)
        # piston in a closed tube
        yield (
            dict(
                rho=rho,
                K=K,
                w=w,
                a=a,
                p=-rho * a * c / w * sp.cos(w * (L - x) / c) / sp.sin(w * L / c),
            ),
            ['stiffness', 'mass'],
            [('normal_acceleration', -ex, {**P, x: 0})],
            P,
        )
        # standing wave, speed sqrt(K/rho)
        yield (
            dict(rho=rho, K=K, w=w, p=sp.cos(w * x / c)),
            ['stiffness', 'mass'],
            [],
            P,
        )
    if form in ('elastic_small', 'elastic_green_lagrange_linear'):
        E, nu = (R(7), R(1, 4))
        lame = dict(la=E * nu / (1 + nu) / (1 - 2 * nu), mu=E / 2 / (1 + nu))
    if form == 'elastic_small':
        rho, g, s, L = (R(3), R(5), R(2), R(4))
        # bar in tension
        yield (
            dict(lame, t=s * ex, u=vec(s * x / E, -nu * s * y / E, -nu * s * z / E)),
            ['stiffness'],
            [('traction', ex, {**P, x: L})],
            P,
        )
        # bar hanging under its weight
        yield (
            dict(
                lame,
                f=-rho * g * ez,
                u=rho * g / E * vec(-nu * x * z, -nu * y * z, (z ** 2 - L ** 2 + nu * (x ** 2 + y ** 2)) / 2),
            ),
            ['stiffness', 'body_force'],
            [],
            P,
        )
        cp = sp.sqrt((lame['la'] + 2 * lame['mu']) / rho)
        # pressure wave
        yield (
            dict(lame, rho=rho, u=sp.sin(2 * (x - cp * t)) * ex),
            ['mass', 'stiffness'],
            [],
            P,
        )
    if form == 'elastic_green_lagrange_linear':
        # A rigid translation accelerates without deforming the material.
        acceleration, density = R(5), R(3)
        yield (
            dict(lame, rho=density, f=density * acceleration * ex,
                 u=acceleration * t**2 * ex / 2),
            ["mass", "body_force"],
            [],
            P,
        )
        l = R(3, 2)
        e = (l ** 2 - 1) / 2
        b = sp.sqrt(1 - 2 * nu * e)
        # bar stretched by l: S = E e, force per undeformed area l S
        yield (
            dict(lame, t=l * E * e * ex, u=vec((l - 1) * x, (b - 1) * y, (b - 1) * z)),
            ['stiffness'],
            [('traction', ex, {**P, x: 2})],
            P,
        )
        a = R(1, 3)
        H_ = lame['la'] + 2 * lame['mu']
        F = 1 + 2 * a * x
        # confined column
        yield (
            dict(lame, f=-H_ * a * (3 * F ** 2 - 1) * ex, u=a * x ** 2 * ex),
            ['stiffness', 'body_force'],
            [],
            P,
        )
    if form == 'magnetostatic_A':
        mu, J, B, K = (R(3), R(5), R(7), R(2))
        a = R(2)
        swirl = vec(-y, x, 0)
        n = vec(R(3, 5), R(4, 5), 0)
        f = {x: a * n[0], y: a * n[1], z: R(1, 7)}
        phi = vec(-n[1], n[0], 0)
        # inside a round wire
        yield (
            dict(nu=I3 / mu, J=J * ez, A=-mu * J * (x ** 2 + y ** 2) / 4 * ez),
            ['curl_curl', 'source_current'],
            [],
            P,
        )
        # long solenoid, field K inside
        yield (
            dict(nu=I3 / mu, Br=sp.zeros(3, 1), K=K * phi, A=mu * K * swirl / 2),
            ['curl_curl'],
            [('surface_current', n, f)],
            P,
        )
        # long magnet: B = Br, H = 0
        yield (
            dict(nu=I3 / mu, Br=B * ez, K=0 * phi, A=B * swirl / 2),
            ['curl_curl', 'remanence'],
            [('surface_current', n, f)],
            P,
        )


def reference_errors(entry, cases):
    """Evaluate residuals using only the active terms in each physical solution."""
    terms = {term["name"]: term for term in entry["terms"]}
    additive_zero = vec(0, 0, 0) if entry["rank"] else 0
    errors = []
    for values, volume_terms, faces, point in cases:
        env = dict(values, x=vec(*X))
        evaluate = evaluator(entry, env)
        volume = sum((evaluate(terms[name]["strong"]) for name in volume_terms), additive_zero)
        if not zero_at(volume, point):
            errors.append((volume_terms, point))
        for name, normal, face_point in faces:
            evaluate_face = evaluator(entry, dict(env, n=normal))
            term = terms[name]
            residual = evaluate_face(term["strong"]) + sum(
                (evaluate_face(terms[closed]["conormal"])
                 for closed in term["closes"] if closed in volume_terms),
                additive_zero,
            )
            if not zero_at(residual, face_point):
                errors.append((name, face_point))
    return errors


@pytest.mark.parametrize("law", CATALOGUE)
def test_reference_solutions_and_scaled_terms(law):
    entry = CATALOGUE[law]
    cases = tuple(references(law))
    names = {term["name"] for term in entry["terms"]}
    covered = {name for _, inside, faces, _ in cases
               for name in [*inside, *(face[0] for face in faces)]}
    assert covered == names, (law, names - covered, covered - names)
    errors = reference_errors(entry, cases)
    assert not errors, (law, errors)
    if law == "electric_currents_frequency":
        # A homogeneous single-term equation is invariant under scaling.
        evaluate = evaluator(entry, dict(y=(2 + sp.I) * I3, V=X[0], x=vec(*X), n=ex))
        assert evaluate(entry["terms"][0]["conormal"]) == 2 + sp.I
        return
    for index, term in enumerate(entry["terms"]):
        for scale in (2, -1):
            mutant = deepcopy(entry)
            for key in ("strong", "weak", "flux", "conormal"):
                if term[key]:
                    mutant["terms"][index][key] = f"{scale}*({term[key]})"
            assert reference_errors(mutant, cases), (law, term["name"], scale)


@pytest.mark.parametrize("law", CATALOGUE)
def test_schema_links_and_expression_names(law):
    Sdf = pytest.importorskip("pxr.Sdf")
    layer = Sdf.Layer.FindOrOpen(str(PACKAGE / "src/radia_mcp/modelir/schema.usda"))
    properties = {prop.name: prop for prim in layer.rootPrims for prop in prim.properties}
    entry = CATALOGUE[law]
    declarations = list(entry["coefficients"])
    for name, coefficient in entry["coefficients"].items():
        assert set(coefficient["attributes"]) <= properties.keys(), (law, name, coefficient)
    selectors = [
        {"field:formulation": entry["formulations"], "study:kind": entry["study_kinds"]},
        entry.get("selectors", {}),
        *(term["words"] for term in entry["terms"]),
        *(item["words"] for item in entry["constraints"]),
    ]
    rules = {part["attribute"] for term in entry["terms"] for part in term["quadrature"]}
    assert rules <= properties.keys(), (law, rules)
    for item in entry["constraints"]:
        assert item["value"] == 0 or item["value"] in properties, (law, item)
    for term in entry["terms"]:
        assert set(term["words"].get("study:kind", ())) <= set(entry["study_kinds"]), (law, term["name"])
    for words in selectors:
        for attribute, tokens in words.items():
            assert set(tokens) <= set(properties[attribute].GetInfo("allowedTokens")), (
                law, attribute, tokens,
            )
    available = {entry["unknown"], entry["test"], "x", "n", *declarations}
    used = set()
    for symbol, expression in entry["definitions"]:
        dependencies = forms.names(expression)
        assert dependencies <= available, (law, symbol, dependencies - available)
        used.update(dependencies)
        available.add(symbol)
    for term in entry["terms"]:
        for key in ("strong", "weak", "flux", "conormal"):
            if term[key]:
                dependencies = forms.names(term[key])
                assert dependencies <= available, (law, term["name"], key, dependencies - available)
                used.update(dependencies)
    assert set(declarations) <= used, (law, set(declarations) - used)


def test_constants_match_the_package():
    from radia_mcp.modelir import laws, machine_laws

    constants = forms.standard_forms()["constants"]
    actual = {name: forms.value(item["value"], {"pi": float(pi)}, {}, lambda a, b: a * b)
              for name, item in constants.items()}
    expected = {"eps0": laws._EPSILON_0, "mu0": machine_laws._MU0}
    assert actual == pytest.approx(expected, rel=1e-14, abs=0)


def test_integral_constraints():
    """Uniform total through a bar end and flux out of a charged ball fix the signs."""
    bar, ball = (CATALOGUE[law]["constraints"][0] for law in ("steady_current", "electrostatic"))
    sigma, eps, area, total, radius = R(3), R(5), R(2), R(7), R(4)
    bar_value = evaluator(CATALOGUE["steady_current"], dict(
        sigma=sigma * I3, V=total * x / (sigma * area), n=ex))(bar["total"])
    assert sp.simplify(bar_value * area) == total  # the current enters at the higher potential
    normal = vec(-1, 0, 0)  # outward from the field region, into the conductor
    potential = total / (4 * pi * eps * sp.sqrt(r2))
    charge = evaluator(CATALOGUE["electrostatic"], dict(
        eps=eps * I3, phi=potential, n=normal))(ball["total"]).subs({x: radius, y: 0, z: 0})
    assert sp.simplify(charge * 4 * pi * radius**2) == total  # positive charge on the conductor


REFUSED = [
    "__import__('os')", "u.real", "open(1)", "[1,2]", "u if v else 1",
    "lambda:1", "grad", "grad(u,v)", "u/0", "((u**8)**8)**2",
    "u[3]", "u[-1]", "u**v", "u**9", "u**99", "identity(4)", "1e99", "'a'",
    "True", "u<v", "+".join(["u"] * 400), "-" * 200 + "u",
    "(" * 150 + "u" + ")" * 150, "", None,
]


@pytest.mark.parametrize("expression", REFUSED)
def test_refused_expressions(expression):
    with pytest.raises(ValueError):
        forms.parse(expression)


def test_refusals_under_optimized_python():
    code = """
import sys
from radia_mcp.modelir.forms import parse
for expression in EXPRESSIONS:
    try:
        parse(expression)
    except ValueError:
        continue
    sys.exit(f"accepted invalid expression: {expression!r}")
"""
    subprocess.run(
        [sys.executable, "-O", "-B", "-c", code.replace("EXPRESSIONS", repr(REFUSED))],
        cwd=PACKAGE, check=True, timeout=30,
    )


def test_generated_chapter():
    pytest.importorskip("pxr")
    from runpy import run_path

    generator = run_path(str(PACKAGE / "tools/generate_modelir_spec.py"))
    text = (PACKAGE / "docs/modelir/spec-v1.md").read_text(encoding="utf-8")
    assert text == generator["render"]()
    chapter = text.split("## Strong and weak forms of the standard laws", 1)[1]
    chapter = chapter.split("## Typed USD schema", 1)[0]
    for name, entry in CATALOGUE.items():
        section = chapter.split(f"### {name}\n", 1)[1].split("\n### ", 1)[0]
        for term in entry["terms"]:
            assert f"| `{term['name']}` |" in section, (name, term["name"])
