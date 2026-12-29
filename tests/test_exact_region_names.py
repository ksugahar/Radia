"""Guards: literal mesh labels select the same regions as plain labels."""

import ngsolve as ng
import numpy as np
import pytest
from ngsolve.meshes import MakeStructured2DMesh
from netgen.occ import Box, Glue, OCCGeometry, Pnt, Sphere


def _mesh(materials, boundaries):
    left = Box(Pnt(-1, 0, 0), Pnt(0, 1, 1)).mat(materials[0])
    right = Box(Pnt(0, 0, 0), Pnt(1, 1, 1)).mat(materials[1])
    left.faces.name, right.faces.name = boundaries
    return ng.Mesh(OCCGeometry(Glue([right, left])).GenerateMesh(maxh=.8))


@pytest.mark.parametrize("family", ["kelvin_mu", "kelvin_nu", "scalar", "vector", "vim"])
def test_material_label_collision(family):
    from radia.kelvin_material import (
        MakeKelvinMuCoefficientFunction, MakeKelvinReluctivityCoefficientFunction,
    )
    from radia.scalar_potential_solver import ScalarPotentialSolver
    from radia.vector_potential_solver import VectorPotentialSolver
    from radia.vim._solve import _build_invchi_mass

    def measure(a, b):
        mesh = _mesh((a, b), ("left", "right"))
        props = {b: 3.0, a: 7.0}
        if family == "vim":
            fes = ng.HDiv(mesh, order=0)
            matrix = _build_invchi_mass(mesh, fes, props, 0)
            return np.array(matrix.COO()[2])
        if family == "kelvin_mu":
            cf = MakeKelvinMuCoefficientFunction(
                mesh, 1, (0, 0, 0), mu_0=1, kelvin_mats=(), mu_r_by_material={a: 7.0})
        elif family == "kelvin_nu":
            cf = MakeKelvinReluctivityCoefficientFunction(
                mesh, 1, (0, 0, 0), nu_0=1, kelvin_mats=(), mu_r_by_material={a: 7.0})
        elif family == "scalar":
            cf = ScalarPotentialSolver(mesh, mu_r_dict=props)._build_mu_cf()
        else:
            cf = VectorPotentialSolver(mesh, mu_r_dict=props)._build_nu_cf()
        return np.array([cf(mesh(-.5, .5, .5)), cf(mesh(.5, .5, .5))])

    ng.SetNumThreads(2)
    with ng.TaskManager():
        actual = measure("m.1", "mX1")
        expected = measure("mat1", "mat2")
    np.testing.assert_array_equal(actual, expected)


def test_interface_projection_uses_literal_label():
    from radia import exact_pattern
    from radia.kelvin_solver import ProjectSourceInterfacePotential

    def measure(a, b):
        mesh = _mesh(("left", "right"), (a, b))
        source = ng.CF((ng.y, ng.x, 0))
        return ProjectSourceInterfacePotential(mesh, source, exact_pattern((a,)))["potential"].space.ndof

    ng.SetNumThreads(2)
    with ng.TaskManager():
        assert measure("sibc.1", "sibcX1") == measure("leftbnd", "rightbnd")


def test_grounding_wrapper_preserves_curved_volume():
    from radia.kelvin_geometry import GroundKelvinScalarMesh

    ng.SetNumThreads(2)
    with ng.TaskManager():
        sphere = Sphere(Pnt(0, 0, 0), 1).mat("m.1")
        mesh = ng.Mesh(OCCGeometry(sphere).GenerateMesh(maxh=.8))
        mesh.Curve(3)
        one = ng.CF(1)
        expected = ng.Integrate(one, mesh, order=8)
        grounded = GroundKelvinScalarMesh(mesh, (0, 0, 0), kelvin_material="m.1")
        assert grounded.GetCurveOrder() == 3
        assert ng.Integrate(one, grounded, order=8) == expected


@pytest.mark.parametrize("family", ["scalar", "vector"])
def test_potential_solver_material_patterns(family):
    from radia.scalar_potential_solver import ScalarPotentialSolver
    from radia.vector_potential_solver import VectorPotentialSolver

    solver_class = ScalarPotentialSolver if family == "scalar" else VectorPotentialSolver
    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = _mesh(("first", "second"), ("left", "right"))
        for solver in (
            solver_class(mesh, iron_domains="first|second", mu_r=7),
            solver_class(mesh, mu_r_dict={"first|second": 7}),
        ):
            indicator = solver._build_domain_indicator()
            assert [indicator(mesh(x, .5, .5)) for x in (-.5, .5)] == [1, 1]


@pytest.mark.parametrize("family", ["mixed", "matching", "newton"])
def test_mixed_omega_material_partition_uses_exact_labels(family):
    from netgen.occ import X
    from radia import exact_pattern

    from radia.kelvin_geometry import GroundKelvinScalarMesh
    from radia.kelvin_solver import (
        ProjectSourceInterfacePotential,
        SolveMagnetostaticMatchingTraceTotalReducedOmega,
        SolveMagnetostaticMixedTotalReducedOmegaKelvin,
    )
    from radia.mixed_omega_newton import SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin

    def solve(a, b):
        left = Box(Pnt(-1, 0, 0), Pnt(0, 1, 1)).mat(a)
        right = Box(Pnt(0, 0, 0), Pnt(1, 1, 1)).mat(b)
        left.faces.Max(X).name = right.faces.Min(X).name = "interface"
        mesh = ng.Mesh(OCCGeometry(Glue([right, left])).GenerateMesh(maxh=.8))
        mesh = GroundKelvinScalarMesh(mesh, (1, 0, 0), kelvin_material=b)
        source = ng.CF((0, ng.y, -ng.z))
        trace = ProjectSourceInterfacePotential(mesh, source, "interface", order=1)
        args = dict(
            reduced_materials=(exact_pattern((a,)),), total_materials=(exact_pattern((b,)),), order=1,
            interface_boundary="interface", dirichlet_bbbnd="GND",
            mu_r_by_material={a: 1, b: 4},
        )
        if family == "matching":
            result = SolveMagnetostaticMatchingTraceTotalReducedOmega(
                mesh, source, trace["potential"], **args)
        elif family == "newton":
            from radia.kelvin_material import MU_0

            args["mu_r_by_material"] = {a: 1}
            result = SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin(
                mesh, source, trace["potential"], 1, (3, 0, 0),
                bh_table=np.array([[0, 0], [1, 4 * MU_0], [2, 8 * MU_0]]),
                nonlinear_materials=(exact_pattern((b,)),), kelvin_mats=(), **args)
        else:
            result = SolveMagnetostaticMixedTotalReducedOmegaKelvin(
                mesh, source, trace["potential"], 1, (3, 0, 0),
                kelvin_mats=(), **args)
        return [result["B_cf"](mesh(x, .5, .5)) for x in (-.5, .5)]

    ng.SetNumThreads(2)
    with ng.TaskManager():
        np.testing.assert_allclose(
            solve("m.1", "mX1"), solve("mat1", "mat2"), rtol=1e-12, atol=1e-15)


def test_axisymmetric_coil_label_selects_its_own_current_density():
    from netgen.occ import MoveTo, X
    from radia.ih_axisym_coupled import AxisymEddyCurrent

    def measure(a, b):
        workpiece = MoveTo(0, 0).Rectangle(1, 1).Face()
        coil_a = MoveTo(1, 0).Rectangle(1, 1).Face()
        coil_b = MoveTo(2, 0).Rectangle(1, 1).Face()
        workpiece.faces.name = "workpiece"
        workpiece.edges.Min(X).name = "axis"
        coil_a.faces.name = a
        coil_b.faces.name = b
        mesh = ng.Mesh(OCCGeometry(Glue([workpiece, coil_b, coil_a]), dim=2)
                       .GenerateMesh(maxh=.8))
        em = AxisymEddyCurrent(mesh, frequency=100, workpiece="workpiece",
                               coils={b: 3, a: 7}, dirichlet="axis")
        return [em.J(mesh(x, .5)) for x in (1.5, 2.5)]

    ng.SetNumThreads(2)
    with ng.TaskManager():
        np.testing.assert_array_equal(measure("m.1", "mX1"), measure("mat1", "mat2"))

@pytest.mark.parametrize("label", ["wall.1", "a.b", "a|b", "(a)", "日本語"])
def test_kelvin_boundary_patterns(label):
    from radia import exact_pattern
    from radia.kelvin_solver import ProjectSourceInterfacePotential

    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = _mesh(("left", "right"), (label, "wallX1"))
        source = ng.CF((ng.y, ng.x, 0))

        def dofs(pattern):
            return ProjectSourceInterfacePotential(mesh, source, pattern)["potential"].space.ndof

        assert dofs(exact_pattern((label,))) < dofs(exact_pattern((label, "wallX1")))
        if label == "wall.1":
            assert dofs("wall.1") == dofs("wall.*")
        with pytest.raises(ValueError, match="mesh labels"):
            dofs("missing")


@pytest.mark.parametrize("label", ["kelvin_exterior", "a.b", "a|b", "(a)", "日本語"])
def test_reduced_kelvin_metric_and_source_use_same_regions(label, monkeypatch):
    from radia import exact_pattern
    from radia.kelvin_solver import SolveReducedVectorPotentialKelvin

    def assembled_rhs(matrix, load, space, **kwargs):
        load.Assemble()
        return load.vec.FV().NumPy().copy()

    monkeypatch.setattr("radia.kelvin_solver._assemble_and_solve", assembled_rhs)
    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = _mesh((label, "air"), ("left", "right"))
        source = ng.GridFunction(ng.HCurl(mesh, order=1))
        source.Set(ng.CF((-ng.y, ng.x, 0)))
        options = dict(R_K=2, offset=(0, 0, 0), nu_0=1, dirichlet_bbnd="")
        literal = SolveReducedVectorPotentialKelvin(
            mesh, source, kelvin_mats=(exact_pattern((label,)),), **options)
        assert literal["nu_cf"](mesh(-.5, .5, .5)) == pytest.approx(.1875)
        assert literal["nu_cf"](mesh(.5, .5, .5)) == 1
        assert np.linalg.norm(literal["gfu_r"]) > 0
        if label == "kelvin_exterior":
            default = SolveReducedVectorPotentialKelvin(mesh, source, **options)
            np.testing.assert_array_equal(default["gfu_r"], literal["gfu_r"])
            with pytest.raises(ValueError, match="kelvin_exterior"):
                SolveReducedVectorPotentialKelvin(
                    mesh, source, kelvin_mats=("kelvin",), **options)


def test_mixed_kelvin_dirichlet_pattern_admission():
    from radia.kelvin_solver import SolveMagnetostaticMixedTotalReducedOmegaKelvin

    ng.SetNumThreads(2)
    with ng.TaskManager():
        core = Box(Pnt(-.3, -.3, -.3), Pnt(.3, .3, .3)).mat("iron")
        core.faces.name = "interface"
        outer = Box(Pnt(-1, -1, -1), Pnt(1, 1, 1))
        outer.faces.name = "wallX1"
        outer.faces[0].name = "wall.1"
        air = (outer - core).mat("air")
        mesh = ng.Mesh(OCCGeometry(Glue([core, air])).GenerateMesh(maxh=.8))
        source = ng.CF((0, 0, 1))

        def solve(pattern):
            return SolveMagnetostaticMixedTotalReducedOmegaKelvin(
                mesh, source, -ng.z, 1., (0, 0, 0), kelvin_mats=(),
                reduced_materials=("air",), total_materials=("iron",),
                interface_boundary="interface", dirichlet_bbbnd=None,
                reduced_dirichlet_boundary=pattern)

        np.testing.assert_array_equal(
            list(solve("wall.*")["fes"].FreeDofs()),
            list(solve("wall.1")["fes"].FreeDofs()),
        )


@pytest.mark.parametrize("pattern,count", [("kelvin.*", 2), (r"kelvin\.1", 1)])
def test_reduced_a_source_builder_matches_metric(pattern, count, monkeypatch):
    import radia
    from radia.kelvin_material import (
        BuildKelvinMappedRadiaVectorPotentialCoefficientFunction,
        MakeKelvinReluctivityCoefficientFunction,
    )

    monkeypatch.setattr(radia, "FieldCoefficient", lambda *args: ng.CF((1, 0, 0)))
    monkeypatch.setattr(radia, "KelvinRadiaVectorPotential", lambda *args: ng.CF((3, 0, 0)))
    ng.SetNumThreads(2)
    with ng.TaskManager():
        mesh = _mesh(("kelvin.1", "kelvinX1"), ("left", "right"))
        options = dict(R_K=2, offset=(0, 0, 0), kelvin_mats=(pattern,))
        source = BuildKelvinMappedRadiaVectorPotentialCoefficientFunction(mesh, None, **options)
        metric = MakeKelvinReluctivityCoefficientFunction(mesh, nu_0=1, **options)
        assert ng.Integrate(source[0], mesh) == pytest.approx(2 + 2*count)
        assert source(mesh(-.5, .5, .5))[0] == 3
        assert metric(mesh(-.5, .5, .5)) == pytest.approx(.1875)
        assert source(mesh(.5, .5, .5))[0] == (3 if count == 2 else 1)
        assert metric(mesh(.5, .5, .5)) == pytest.approx(.1875 if count == 2 else 1)

# Entries are (relative file, expression) so line movement cannot hide a violation.
_ALLOWED_REGION_CLASSIFICATION = {
    ("cubit_locator.py", r"re.findall('\\d+', name)"),  # Product version in a directory name.
}


def _region_classification_violations(source, path):
    import ast

    tree = ast.parse(source, filename=path)
    label_aliases = set()
    mesh_label_items = set()
    collections = set()

    def mesh_labels(node):
        return (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
                and node.func.attr in {"GetMaterials", "GetBoundaries", "GetBBoundaries",
                                       "GetBBBoundaries"})

    def collection_expression(node):
        if isinstance(node, ast.Name):
            return node.id in collections
        return mesh_labels(node) or (
            isinstance(node, ast.Call) and isinstance(node.func, ast.Name)
            and node.func.id in {"list", "tuple", "set", "sorted", "frozenset"}
            and any(collection_expression(arg) for arg in node.args)
        )

    def string_literal(node):
        return isinstance(node, ast.Constant) and isinstance(node.value, str)

    def label_expression(node):
        if isinstance(node, ast.Name):
            return (node.id in label_aliases or node.id in {"m", "b", "n", "name", "label", "mat", "bc", "region", "boundary"}
                    or node.id.endswith(("_name", "_label", "_mat", "_boundary", "_region")))
        if isinstance(node, ast.Attribute):
            return node.attr in {"mat", "name", "label", "boundary", "region"}
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Attribute):
                return (node.func.attr in {"lower", "upper", "casefold", "strip"}
                        and label_expression(node.func.value))
            return isinstance(node.func, ast.Name) and node.func.id == "str" and any(
                label_expression(arg) for arg in node.args)
        if isinstance(node, ast.Subscript):
            return label_expression(node.value) or collection_expression(node.value)
        return False

    while True:
        count = len(label_aliases) + len(collections)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign):
                for target in node.targets:
                    if isinstance(target, ast.Name) and collection_expression(node.value):
                        collections.add(target.id)
                    elif isinstance(target, ast.Name) and label_expression(node.value):
                        label_aliases.add(target.id)
            elif isinstance(node, (ast.For, ast.comprehension)):
                if isinstance(node.target, ast.Name) and collection_expression(node.iter):
                    label_aliases.add(node.target.id)
                    mesh_label_items.add(node.target.id)
        if count == len(label_aliases) + len(collections):
            break

    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            method = node.func.attr
            violation = (
                method in {"split", "rsplit", "partition", "rpartition"}
                and any(isinstance(arg, ast.Constant) and arg.value == "|"
                        for arg in [*node.args, *(kw.value for kw in node.keywords)])
            ) or (
                method in {"find", "rfind", "index", "rindex", "__contains__"}
                and label_expression(node.func.value)
                and any(string_literal(arg) for arg in node.args)
            ) or (
                method in {"search", "findall", "finditer"}
                and any(label_expression(arg) for arg in node.args)
            )
        elif isinstance(node, ast.Compare):
            operands = [node.left, *node.comparators]
            violation = any(
                isinstance(op, (ast.In, ast.NotIn))
                and ((string_literal(left) and left.value != "/" and label_expression(right))
                     or isinstance(right, ast.Name) and right.id in mesh_label_items
                     and not isinstance(left, ast.Constant))
                for left, op, right in zip(operands, node.ops, operands[1:])
            )
        else:
            continue
        if violation:
            expression = ast.unparse(node)
            if (path, expression) not in _ALLOWED_REGION_CLASSIFICATION:
                yield f"{path}:{node.lineno}: {expression}"


def test_region_classification_contract():
    from pathlib import Path

    root = Path(__file__).resolve().parents[1] / "src" / "radia"
    violations = [
        violation
        for path in sorted(root.rglob("*.py"))
        for violation in _region_classification_violations(
            path.read_text(encoding="utf-8-sig"), path.relative_to(root).as_posix())
    ]
    assert not violations, "\n".join(violations)


@pytest.mark.parametrize("method", ["fem-bem", "esim-t"])
def test_meridian_heat_flux_patterns(method, monkeypatch):
    from netgen.geom2d import SplineGeometry
    from radia import ih_axisym_esim as esim, ih_thermal, ih_workflow
    from radia.panels import calc_heat, calc_heat_axisym

    ng.SetNumThreads(2)
    with ng.TaskManager():
        geometry = SplineGeometry()
        geometry.AddRectangle((1, 0), (4, 7), bcs=("wall.1", "wallX1", "wall|2", "(wall)"))
        mesh = ng.Mesh(geometry.GenerateMesh(maxh=2))
        selector = r"wall.*|\(wall\)"
        expected = {"wall.1", "wallX1", "wall|2", "(wall)"}
        resolved_pattern, labels = calc_heat._resolve_boundary_role(
            mesh, selector, "--heat-flux-boundaries", required=True)
        assert set(labels) == expected
        assert ng.Integrate(ng.CF(1), mesh, definedon=mesh.Boundaries(resolved_pattern)) == pytest.approx(20)

        seen = []
        from radia import _region_names as resolve

        def resolve_once(mesh, pattern, argument):
            seen.append(pattern)
            return original(mesh, pattern, argument)

        original = resolve._resolve_boundary_patterns
        monkeypatch.setattr(resolve, "_resolve_boundary_patterns", resolve_once)

        def source(mesh, labels, *args, **kwargs):
            assert set(labels) == expected
            assert esim._ordered_boundary(mesh, set(labels))[1]
            return object()

        def heat(*args, _heat_flux_labels, **kwargs):
            assert set(_heat_flux_labels) == expected
            region = mesh.Boundaries(resolve.exact_pattern(_heat_flux_labels))
            assert ng.Integrate(ng.CF(1), mesh, definedon=region) == pytest.approx(20)
            literal = mesh.Boundaries(resolve.exact_pattern(("wall.1",)))
            assert ng.Integrate(ng.CF(1), mesh, definedon=literal) == pytest.approx(3)
            return {}

        monkeypatch.setattr(esim, "MeridianESIMSource", source)
        monkeypatch.setattr(esim, "MeridianFEMBEMSource", source)
        monkeypatch.setattr(calc_heat_axisym, "SolveHeatAxisymmetric", heat)
        esim.SolvePEECAxisymmetricESIMHeat(
            "unused.vol", source_vol="unused.vol", workpiece_contract={}, source_contract={},
            heat_flux_boundaries=selector, material=object(), method=method,
            _workpiece_mesh=mesh, _meridian_drive=object())
        assert seen == [selector]

        class Profile:
            def __init__(self, *args, **kwargs):
                pass

            def Evaluate(self, *args, **kwargs):
                pass

        monkeypatch.setattr(ih_thermal, "AxisymmetricSurfaceProfile", Profile)
        monkeypatch.setattr(esim, "_checked_mesh", lambda *args: mesh)
        monkeypatch.setattr(ih_workflow, "_prepared_surface", lambda case: (None, None, [], []))
        monkeypatch.setattr(ih_workflow, "_write_incident", lambda *args: (object(), {}))
        seen.clear()
        ih_workflow._run_meridian({
            "workpiece_vol": "unused.vol", "workpiece_contract": {},
            "source_vol": "unused.vol", "source_contract": {},
            "esim": {}, "thermal": {"heat_flux_boundaries": selector},
        }, object(), method=method)
        assert seen == [selector]

def test_accelerator_symmetry_label_convention():
    from radia.panels.calc_accel_hdiv import BuildMirrorSymmetryFromMeshLabels

    assert BuildMirrorSymmetryFromMeshLabels(["sym_bn=0_z", "sym_ht=0_x", "wall"]) == "-x+z"
    assert BuildMirrorSymmetryFromMeshLabels(["wall_sym_bn=0_x"]) == ""
    with pytest.raises(ValueError, match="sym_bn=0_invalid"):
        BuildMirrorSymmetryFromMeshLabels(["sym_bn=0_invalid"])

@pytest.mark.parametrize("label", ["stator_iron_backup", "coilish"])
def test_motor_panels_reject_unexpected_material_labels(tmp_path, label):
    from netgen.geom2d import SplineGeometry
    from radia.panels.calc_motor_lamination import _solve_global_fe_with_em
    from radia.panels.calc_motor_transient import _solve_motor_transient

    ng.SetNumThreads(2)
    with ng.TaskManager():
        geometry = SplineGeometry()
        geometry.AddRectangle((0, 0), (1, 1), bcs=("outer",) * 4)
        geometry.SetMaterial(1, label)
        path = str(tmp_path / "motor.vol")
        geometry.GenerateMesh(maxh=.5).Save(path)

        with pytest.raises(ValueError, match=label):
            _solve_global_fe_with_em(path, [], 1., 1.)
        with pytest.raises(ValueError, match=label):
            _solve_motor_transient(vol_file=path)


def _selector_uses(source, path):
    """Yield unproven selector arguments, keyed by scope and expression."""
    import ast

    selector_calls = {"Materials", "Boundaries", "BBoundaries", "BBBoundaries", "ds", "dx",
                      "BoundaryCF", "MaterialCF"}
    region_factories = {"Materials", "Boundaries", "BBoundaries", "BBBoundaries", "Region",
                        "exact_pattern", "exact_keys", "escape", "BitArray", "_dirichlet_labels"}
    native_keywords = {"definedon", "definedonelements", "gradientdomains", "gradientboundaries"}
    tree = ast.parse(source, filename=path)

    def name(node):
        return getattr(node, "id", getattr(node, "attr", ""))

    def check_scope(scope, nodes):
        bindings = {}
        pairs = []
        for node in nodes:
            if isinstance(node, ast.Assign):
                pairs.extend((target, node.value) for target in node.targets)
            elif isinstance(node, ast.AnnAssign) and node.value is not None:
                pairs.append((node.target, node.value))
        for target, value in pairs:
            bindings.setdefault(ast.unparse(target), []).append(value)

        def safe(value, seen=frozenset()):
            if isinstance(value, ast.Constant):
                return True
            if isinstance(value, ast.Dict):
                return all(key is not None and safe(key, seen) for key in value.keys)
            if isinstance(value, (ast.List, ast.Tuple)):
                return all(safe(element, seen) for element in value.elts)
            if isinstance(value, ast.IfExp):
                return safe(value.body, seen) and safe(value.orelse, seen)
            if isinstance(value, ast.Call):
                return name(value.func) in region_factories
            key = ast.unparse(value)
            return key in bindings and key not in seen and all(
                safe(v, seen | {key}) for v in bindings[key])

        for node in nodes:
            if not isinstance(node, ast.Call):
                continue
            function = name(node.func)
            sinks = [(function, node.args[0])] if function in selector_calls and node.args else []
            sinks.extend((kw.arg, kw.value) for kw in node.keywords if kw.arg and (
                kw.arg in native_keywords or kw.arg.startswith("dirichlet")))
            sinks.extend((function, kw.value) for kw in node.keywords
                         if function in selector_calls and kw.arg in
                         {"pattern", "regions", "region", "values", "mapping"})
            for sink, value in sinks:
                if not safe(value):
                    yield (path, scope, sink, ast.unparse(value)), value.lineno

    def visit(scope, node):
        nodes = []
        children = []

        def collect(parent):
            for child in ast.iter_child_nodes(parent):
                if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
                    children.append(child)
                else:
                    nodes.append(child)
                    collect(child)

        collect(node)
        yield from check_scope(scope, nodes)
        for child in children:
            yield from visit(f"{scope}.{child.name}".strip("."), child)

    yield from visit("", tree)

# Source-provenance table for expressions that need interprocedural context.
# Each row is scoped to one caller and sink. Selector parameters and their
# forwarding aliases retain the existing NGSolve pattern interface. The
# definedon and gradient rows also cover native Region objects and masks.
_SELECTOR_INPUT_CONTRACTS = {
    ('_region_names.py', 'material_values_by_label', 'Materials', 'key'),
    ('acoustics/fsi.py', 'FluidStructureInteractionDirichletToNeumannSolve', 'ds', 'boundary'),
    ('axisym_measure.py', '_axi_meridian_line_integral', 'definedon', 'definedon'),
    ('axisym_measure.py', '_axi_section_integral', 'definedon', 'definedon'),
    ('axisym_measure.py', '_axi_volume_beyond', 'definedon', 'definedon'),
    ('axisym_measure.py', '_axi_volume_integral', 'definedon', 'definedon'),
    ('bem/nonlocal_sibc.py', 'SolveSweptSurface', 'ds', 'label'),
    ('clebsch_potential.py', 'AxisymStreamFunctionSolver.__init__', 'dirichlet', 'dirichlet_str'),
    ('clebsch_potential.py', 'ClebschSolver.__init__', 'dirichlet', 'dirichlet_bnd'),
    ('cohomology_cut.py', 'CohomologyCutSolver.Solve', 'dirichlet', 'dirichlet'),
    ('cohomology_cut.py', 'CohomologyCutSolver.SolveNonlinear', 'dirichlet', 'dirichlet'),
    ('dual_fem_delta.py', 'EvaluateDelta', 'definedon', 'iron'),
    ('dual_fem_delta.py', 'EvaluateDelta', 'definedon', 'kelvin'),
    ('dual_fem_delta.py', 'EvaluateDelta', 'definedon', 'region'),
    ('eddy_aphi.py', 'ComputeTerminalCurrent', 'definedon', 'region'),
    ('eddy_aphi.py', 'OhmicLoss', 'Materials', 'result.conductor'),
    ('eddy_aphi.py', 'SolveEddyVectorPotentialScalarPotential', 'Boundaries', 'name'),
    ('eddy_aphi.py', 'SolveEddyVectorPotentialScalarPotential', 'Boundaries', 'source'),
    ('eddy_aphi.py', 'SolveEddyVectorPotentialScalarPotential', 'MaterialCF', '{conductor: float(sigma)}'),
    ('eddy_aphi.py', 'SolveEddyVectorPotentialScalarPotential', 'Materials', 'conductor'),
    ('eddy_aphi.py', 'SolveEddyVectorPotentialScalarPotential', 'dirichlet', 'a_dirichlet'),
    ('eddy_aphi.py', 'SolveEddyVectorPotentialScalarPotential', 'dirichlet', "f'{source}|{sink}'"),
    ('eddy_axisym_ring.py', 'AxisymRingResult.LossBeyond', 'Materials', 'self.conductor'),
    ('eddy_axisym_ring.py', 'AxisymRingResult.TotalLoss', 'Materials', 'self.conductor'),
    ('eddy_axisym_ring.py', 'SolveAxisymmetricRing', 'MaterialCF', '{conductor: float(sigma)}'),
    ('eddy_axisym_ring.py', 'SolveAxisymmetricRing', 'Materials', 'conductor'),
    ('equivalence_source.py', 'NearFieldSource.ExtractFromNGSolve', 'Boundaries', 'surface_label'),
    ('equivalence_source.py', 'NearFieldSource.ExtractFromNGSolve', 'BoundaryCF', '{surface_label: 1.0}'),
    ('force_ngsolve.py', 'MaxwellSurfaceForce', 'definedon', 'boundary'),
    ('force_ngsolve.py', 'TimeAverageMaxwellSurfaceForce', 'definedon', 'boundary'),
    ('force_ngsolve.py', '_arkkio_torque', 'definedon', 'region'),
    ('force_ngsolve.py', '_line_torque', 'definedon', 'boundary'),
    ('hcurl_topology_optimization.py', 'AssembleNGSolveHCurlResistanceShapeTangents', 'definedon', 'definedon'),
    ('hcurl_topology_optimization.py', 'LinearizeHCurlJouleLossFromNGSolve', 'definedon', 'materials'),
    ('hcurl_topology_optimization.py', 'LinearizeHCurlMultifrequencyActivationJouleLossFromNGSolve', 'definedon', 'materials'),
    ('hcurl_topology_optimization.py', 'LinearizeHCurlMultifrequencyJouleLossFromNGSolve', 'definedon', 'materials'),
    ('ih_axisym_coupled.py', 'AxisymEddyCurrent.__init__', 'dirichlet', 'str(dirichlet)'),
    ('ih_axisym_coupled.py', 'RunCoupled', 'dirichlet', 'dirichlet'),
    ('ih_fembem.py', '_drive_vector.load.assemble', 'definedon', 'region'),
    ('ih_heat_transient.py', 'NonlinearHeatStepper.Energy', 'Materials', 'self.region'),
    ('ih_heat_transient.py', 'NonlinearHeatStepper._flows', 'Boundaries', 'b.convection'),
    ('ih_heat_transient.py', 'NonlinearHeatStepper._flows', 'Boundaries', 'b.heat_flux'),
    ('ih_heat_transient.py', 'NonlinearHeatStepper._flows', 'Boundaries', 'b.radiation'),
    ('ih_heat_transient.py', 'NonlinearHeatStepper._flows', 'Materials', 'self.region'),
    ('ih_heat_transient.py', 'NonlinearHeatStepper._measures', 'Materials', 'self.region'),
    ('ih_heat_transient.py', 'NonlinearHeatStepper._measures', 'ds', 'region'),
    ('ih_thermal.py', 'LumpedSurfaceP1', 'definedon', 'region'),
    ('ih_thermal.py', 'Main', 'definedon', 'a.definedon'),
    ('ih_thermal.py', '_h1', 'definedon', 'definedon'),
    ('ih_thermal_operators.py', '_assemble_p2_thermal', 'ds', 'convection_region'),
    ('infinite_element.py', 'AddExteriorInfiniteElement', 'definedon', 'definedon'),
    ('kelvin_solver.py', 'InterpolateSourceField', 'definedon', 'region'),
    ('kelvin_solver.py', 'SolveFullVectorPotentialKelvin', 'dirichlet_bbnd', 'dirichlet_bbnd'),
    ('kelvin_solver.py', 'SolveMagnetostaticMixedTotalReducedOmegaKelvin', 'BBBoundaries', 'dirichlet_bbbnd'),
    ('kelvin_solver.py', 'SolveMagnetostaticMixedTotalReducedOmegaKelvin', 'dirichlet_bbbnd', "'' if has_surface else dirichlet_bbbnd or ''"),
    ('kelvin_solver.py', 'SolveMagnetostaticReducedVectorPotentialKelvin', 'dirichlet_bbnd', 'dirichlet_bbnd'),
    ('kelvin_solver.py', 'SolveReducedVectorPotentialKelvin', 'dirichlet_bbnd', 'dirichlet_bbnd'),
    ('kelvin_solver.py', '_audit_mixed_omega_constitutive_field.integral', 'definedon', 'region'),
    ('kelvin_solver.py', '_constrains_point_gauge', 'definedon', 'selector'),
    ('kelvin_solver.py', '_constrains_point_gauge', 'dirichlet_bbbnd', 'dirichlet_bbbnd'),
    ('kelvin_solver.py', '_scalar_lift_operator_action', 'definedon', 'region'),
    ('kelvin_validate.py', '_L_radia_reference_energy', 'Materials', 'coil_material'),
    ('maglev/ecb/lorentz.py', 'ComputeLorentzForceViaDirectScalar', 'dirichlet', 'dirichlet_label'),
    ('maglev/ecb/lorentz.py', 'ComputeLorentzForceViaFoster', 'dirichlet', 'dirichlet_label'),
    ('maglev/ecb/lorentz.py', 'ComputeLorentzForceViaFosterVerified', 'dirichlet_label', 'dirichlet_label'),
    ('maglev/mixed_galerkin/alpha.py', 'BulkFosterViaEigen', 'dirichlet_label', 'dirichlet_label'),
    ('maglev/mixed_galerkin/alpha.py', '_dirichlet_eigenmodes', 'dirichlet', 'dirichlet_label'),
    ('maglev/mixed_galerkin/vector_bulk.py', 'BulkFosterVectorViaEigen', 'Boundaries', 'conductor_bnd'),
    ('maglev/mixed_galerkin/vector_bulk.py', 'BulkFosterVectorViaEigen', 'dirichlet', 'conductor_bnd'),
    ('meshed_current.py', 'CorrectCoilCurrent', 'Materials', "'|'.join((re.escape(name) for name in names))"),
    ('meshed_current.py', 'SolveClosedCoilCurrent', 'Materials', "'|'.join((re.escape(name) for name in names))"),
    ('meshed_current.py', 'SolveClosedCoilCurrentPhi', 'Materials', "'|'.join((re.escape(name) for name in names))"),
    ('meshed_current.py', 'SolveClosedCoilCurrentPhi.build_phi', 'definedon', 'region'),
    ('mixed_omega_newton.py', 'SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin', 'dirichlet_bbbnd', "linear_options.get('dirichlet_bbbnd', 'GND')"),
    ('mixed_omega_newton.py', 'SolveMagnetostaticMixedTotalReducedOmegaNewtonKelvin.measure_field_change', 'definedon', 'selector'),
    ('ngsbem_eddy.py', '_bem_measure_pair', 'ds', 'label'),
    ('ngsbem_peec.py', '_bem_measure_pair', 'ds', 'label'),
    ('open_boundary/kelvin_dtn.py', 'KelvinDirichletToNeumannMatrix', 'Boundaries', 'gamma'),
    ('open_boundary/kelvin_dtn.py', 'KelvinDirichletToNeumannMatrix', 'dirichlet', 'dirichlet'),
    ('open_boundary/kelvin_dtn.py', 'KelvinDirichletToNeumannMatrix', 'ds', 'gamma'),
    ('p1_linear.py', 'SolveP1Linear', 'Materials', "'|'.join(map(re.escape, names))"),
    ('p1_linear.py', 'SolveP1Linear', 'dirichlet', 'dirichlet'),
    ('p1_newton.py', 'SolveP1Newton', 'Materials', "'|'.join(map(re.escape, iron_names))"),
    ('p1_newton.py', 'SolveP1Newton', 'Materials', "'|'.join(map(re.escape, names))"),
    ('p1_newton.py', 'SolveP1Newton', 'dirichlet', 'dirichlet'),
    ('panels/calc_accel_magnet.py', 'SolveAcceleratorMagnet', 'dirichlet', 'dirichlet_bnd'),
    ('panels/calc_common.py', 'ResolveImpedanceBoundary', 'Boundaries', 'label'),
    ('panels/calc_common.py', 'SurfaceImpedanceHCurl', 'gradientboundaries', '[int(selected) for selected in region.Mask()]'),
    ('panels/calc_common.py', 'SurfaceImpedanceHCurl', 'gradientdomains', '[0] * len(mesh.GetMaterials())'),
    ('panels/calc_fem_coilmesh.py', 'SolveFiniteElementCoilMesh', 'definedon', 'wp_region'),
    ('panels/calc_fem_coilmesh.py', 'SolveFiniteElementCoilMesh._assemble_a_bf', 'definedon', 'wp_region'),
    ('panels/calc_fem_kelvin.py', 'SolveFiniteElement', 'definedon', 'wp_region'),
    ('panels/calc_fem_kelvin.py', 'SolveFiniteElement.add_gauge_mass', 'dx', 'mat'),
    ('panels/calc_heat.py', 'SolveHeat', 'Boundaries', 'heat_flux_selector'),
    ('panels/calc_heat.py', 'SolveHeat', 'ds', 'heat_flux_selector'),
    ('panels/calc_heat.py', 'SolveHeat', 'ds', 'radiation_selector'),
    ('panels/calc_heat.py', 'SolveHeat', 'ds', "term['selector']"),
    ('panels/calc_heat_axisym.py', 'SolveHeatAxisymmetric', 'ds', 'radiation_selector'),
    ('panels/calc_heat_axisym.py', 'SolveHeatAxisymmetric', 'ds', "term['selector']"),
    ('panels/calc_heat_with_em_table.py', 'SolveHeatElectromagneticTable', 'Boundaries', 'heat_flux_selector'),
    ('panels/calc_heat_with_em_table.py', 'SolveHeatElectromagneticTable', 'ds', 'heat_flux_selector'),
    ('panels/calc_heat_with_em_table.py', 'SolveHeatElectromagneticTable', 'ds', 'radiation_selector'),
    ('panels/calc_heat_with_em_table.py', 'SolveHeatElectromagneticTable', 'ds', "term['selector']"),
    ('panels/calc_ih_axisym_coupled.py', '_solve_ih_axisym_coupled', 'definedon', 'workpiece'),
    ('panels/calc_ih_axisym_coupled.py', '_solve_ih_axisym_coupled', 'dirichlet', 'em_dirichlet'),
    ('panels/calc_kelvin_benchmark.py', 'SolveKelvinBenchmark', 'dirichlet', 'dirichlet'),
    ('planar_eddy.py', '_eddy_operator', 'dirichlet', 'dirichlet'),
    ('planar_eddy.py', '_eddy_operator', 'dx', 'conductor'),
    ('planar_eddy.py', '_eddy_reaction', 'dx', 'conductor'),
    ('scalar_potential_solver.py', 'ScalarPotentialSolver.SolveHysteresis', 'dirichlet', 'dirichlet'),
    ('scalar_potential_solver.py', 'ScalarPotentialSolver.SolveNonlinear', 'dirichlet', 'dirichlet'),
    ('scalar_potential_solver.py', 'ScalarPotentialSolver._build_source_potential', 'Materials', 'phys_region'),
    ('scalar_potential_solver.py', 'ScalarPotentialSolver._make_h1_space', 'dirichlet', 'boundary'),
    ('scalar_potential_solver.py', 'ScalarPotentialSolver._solve_two_potential', 'dirichlet', 'dirichlet'),
    ('sheet_metal_optimization.py', 'ElasticNormalDeformationModes', 'Boundaries', 'movable'),
    ('sheet_metal_optimization.py', 'ElasticNormalDeformationModes', 'dirichlet', 'dirichlet'),
    ('vector_potential_solver.py', 'VectorPotentialSolver.SolveHysteresis', 'dirichlet', 'dirichlet'),
    ('vector_potential_solver.py', 'VectorPotentialSolver._make_hcurl_space', 'dirichlet', 'boundary'),
    ('vector_potential_solver.py', 'VectorPotentialSolver._solve_nonlinear_newton_p1', 'dirichlet', "'.*' if dirichlet == 'default' else dirichlet"),
    ('vim/_eddy_hybrid.py', 'NgsolveHCurlVectorPotentialPort', 'Materials', 'materials'),
    ('vim/_eddy_hybrid.py', '_bdm_hdiv_response_reduction', 'Materials', 'region'),
    ('vim/_eddy_hybrid.py', '_bdm_hdiv_response_reduction', 'definedon', 'region'),
    ('vim/_nonlinear.py', '_rule_integrator', 'definedon', 'definedon'),
    ('vim/_vim.py', 'H1HodgeDemagOperator.DemagFactor', 'definedon', 'self.definedon'),
    ('vim/_vim.py', 'H1HodgeDemagOperator.Potential', 'definedon', 'self.definedon'),
    ('vol_check.py', '_grouped_measures', 'definedon', 'region'),
}

def test_selector_input_contract():
    from pathlib import Path

    root = Path(__file__).resolve().parents[1] / "src" / "radia"
    uses = {
        entry for path in sorted(root.rglob("*.py"))
        for entry, _ in _selector_uses(
            path.read_text(encoding="utf-8-sig"), path.relative_to(root).as_posix())
    }
    assert not uses - _SELECTOR_INPUT_CONTRACTS, sorted(uses - _SELECTOR_INPUT_CONTRACTS)
    assert not _SELECTOR_INPUT_CONTRACTS - uses, sorted(_SELECTOR_INPUT_CONTRACTS - uses)

    source = "def solve(mesh, label): return mesh.Boundaries(label)"
    assert list(_selector_uses(source, "new_route.py"))
    source = "def solve(mesh, label): return mesh.Boundaries(exact_pattern((label,)))"
    assert not list(_selector_uses(source, "new_route.py"))
    source = "def solve(mesh, needle): return [x for x in mesh.GetMaterials() if needle in x]"
    assert list(_region_classification_violations(source, "new_route.py"))
    assert not list(_region_classification_violations(
        "def validate(name): return '/' in name", "new_route.py"))

@pytest.mark.parametrize("route", ["sibc", "fembem"])
def test_bem_surface_label_is_literal(route, monkeypatch):
    from netgen.occ import X, Y
    from radia.ngsbem_eddy import EddyCurrentBEMSIBC, EddyCurrentFEMBEM

    class Captured(Exception):
        pass

    def capture(*args, definedon, **kwargs):
        assert ng.Integrate(ng.CF(1), mesh, definedon=definedon) == pytest.approx(15)
        raise Captured

    ng.SetNumThreads(2)
    with ng.TaskManager():
        box = Box(Pnt(0, 0, 0), Pnt(2, 3, 5))
        box.faces.name = "other"
        box.faces.Max(X).name = "wall.1"
        box.faces.Max(Y).name = "wallX1"
        mesh = ng.Mesh(OCCGeometry(box).GenerateMesh(maxh=2))
        monkeypatch.setattr(ng, "SurfaceL2", capture)
        if route == "sibc":
            solver = EddyCurrentBEMSIBC.__new__(EddyCurrentBEMSIBC)
            solver.mesh, solver.surface_label, solver.order = mesh, "wall.1", 1
            assemble = solver.Assemble
        else:
            solver = EddyCurrentFEMBEM.__new__(EddyCurrentFEMBEM)
            solver.mesh, solver.surface_label, solver.order = mesh, "wall.1", 1
            solver.mu, solver.sigma = 1., 1.
            assemble = lambda: solver.AssembleFiniteElementBEM(1.)
        with pytest.raises(Captured):
            assemble()


def test_selector_contract_checks_keyword_arguments():
    source = """
mesh.Boundaries(pattern=label)
H1(mesh, definedon=label, dirichlet=label)
"""
    assert {entry[0][2] for entry in _selector_uses(source, "example.py")} == {
        "Boundaries", "definedon", "dirichlet",
    }


def test_boundary_pattern_keeps_surrounding_spaces():
    """Guards: labels that differ only by a leading space stay distinct."""
    from radia._region_names import _resolve_boundary_patterns

    raw = MakeStructured2DMesh(quads=True, nx=1, ny=1).ngmesh
    for index, name in enumerate((" edge", "side", "edge", "top")):
        raw.SetBCName(index, name)
    mesh = ng.Mesh(raw)
    for label in (" edge", "edge"):
        assert _resolve_boundary_patterns(mesh, label, "boundaries") == (label,)
    with pytest.raises(ValueError, match="selects no regions"):
        _resolve_boundary_patterns(mesh, "  ", "boundaries")


def test_required_and_optional_boundary_selectors():
    """Guards: a missing interface raises and an empty Dirichlet selector stays optional."""
    from radia.kelvin_solver import _boundary_labels

    mesh = MakeStructured2DMesh(quads=True, nx=1, ny=1)
    with pytest.raises(ValueError, match="interface_boundary is required"):
        _boundary_labels(mesh, None, "interface_boundary", required=True)
    for value in (None, ""):
        assert _boundary_labels(mesh, value, "dirichlet_boundary", optional=True) == ()
    with pytest.raises(ValueError, match="selects no regions"):
        _boundary_labels(mesh, "", "interface_boundary", required=True)
