"""Guards: incident-wave sign, study and geometry requirements, complex table pairing.
Assumes: synthetic pressure and material data in SI units.
"""

from pathlib import Path
import re

import pytest
from pxr import Sdf, Usd

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.acoustic_laws import (
    absorbing_coefficients, acoustic_wavenumber, incident_plane_pressure, validate_acoustic_laws,
)
from radia_mcp.modelir.materials import material_completeness
from radia_mcp.modelir.names import require_known_names


def record():
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set("1.1.0")
    return stage


def api(stage, path, name, values=(), targets=()):
    prim = stage.DefinePrim("/Model/" + path)
    prim.AddAppliedSchema(name)
    for attr, value in values:
        assert prim.GetAttribute(attr).Set(value), attr
    for rel, paths in targets:
        assert prim.GetRelationship(rel).SetTargets(paths), rel
    return prim


def round_trip(stage, *, check_names=True):
    layer = Sdf.Layer.CreateAnonymous(".usda")
    assert layer.ImportFromString(stage.GetRootLayer().ExportToString())
    reopened = Usd.Stage.Open(layer)
    if check_names:
        require_known_names(reopened)
    return reopened


def test_plane_pressure_reference():
    args = 2, .3, (1, 0, 0), (.1, 0, 0), (.2, 0, 0), 1000, 343
    expected = .0779080 - 1.9984820j
    assert incident_plane_pressure(*args) == pytest.approx(expected)
    assert incident_plane_pressure(*args, convention="exp(-jwt)") == pytest.approx(expected.conjugate())
    assert acoustic_wavenumber(1, 1 + 1j) == pytest.approx(3.141592653589793 * (1 - 1j))


@pytest.mark.parametrize("attr,value,error", [
    (None, None, None),
    ("incidentWave:kind", "spherical", "kind"),
    ("incidentWave:pressureAmplitude", 0, "pressureAmplitude"),
    ("incidentWave:phase", None, "phase"),
    ("incidentWave:phaseOrigin", None, "phaseOrigin"),
    ("incidentWave:direction", (2, 0, 0), "unit vector"),
    ("incidentWave:direction", (0, 0, 1), "model plane"),
    ("axis", None, "model axis"),
    ("study", None, "frequency studies"),
    ("amplitude", None, "phasorAmplitude"),
    ("field", None, "requires field targets"),
    ("count", None, "exactly one"),
])
def test_plane_record(attr, value, error):
    stage = record()
    model = stage.GetDefaultPrim()
    model.AddAppliedSchema("ModelSpaceAPI")
    model.GetAttribute("space:kind").Set("planar")
    field = api(stage, "Field", "FieldAPI", [("field:formulation", "acoustic")])
    study = api(stage, "Study", "StudyAPI", [("study:kind", "frequency"), ("study:phasorAmplitude", "peak")])
    wave = api(stage, "Wave", "IncidentWaveAPI", [
        ("incidentWave:kind", "plane"), ("incidentWave:pressureAmplitude", 2),
        ("incidentWave:phase", .3), ("incidentWave:phaseOrigin", (.1, 0, 0)),
        ("incidentWave:direction", (1, 0, 0)),
    ], [("incidentWave:field", [field.GetPath()])])
    if attr == "axis":
        model.GetAttribute("space:kind").Set("axisymmetric")
        model.GetAttribute("space:axisDirection").Set((0, 0, 1))
    elif attr == "study":
        study.GetAttribute("study:kind").Set("stationary")
    elif attr == "amplitude":
        study.GetAttribute("study:phasorAmplitude").Clear()
    elif attr == "field":
        wave.GetRelationship("incidentWave:field").ClearTargets(True)
    elif attr == "count":
        other = api(stage, "Other", "FieldAPI", [("field:formulation", "acoustic")])
        wave.GetRelationship("incidentWave:field").AddTarget(other.GetPath())
    elif attr:
        attribute = wave.GetAttribute(attr)
        if value is None:
            attribute.Clear()
        else:
            attribute.Set(value)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_acoustic_laws(stage)
        model.GetAttribute("model:irVersion").Set("1.0.0")
    validate_acoustic_laws(round_trip(stage))


@pytest.mark.parametrize("quantity,unit", [("density", "kg/m^3"), ("soundSpeed", "m/s")])
@pytest.mark.parametrize("problem,error", [
    (None, None), ("single row", None), ("scalar", "mutually exclusive"), ("missing", "distinct"),
    ("grid", "identical"), ("phasor", "phasorTimeConvention"),
    ("wrong target", "PropertyTableAPI"), ("unit", "dependentUnit"),
    ("frequency", "increasing"), ("values", "one finite value"),
])
def test_complex_material(quantity, unit, problem, error):
    stage = record()
    api(stage, "Fields/Acoustic", "FieldAPI", [("field:formulation", "acoustic")])
    study = api(stage, "Study", "StudyAPI", [("study:kind", "frequency"),
                                            ("study:phasorTimeConvention", "exp(+jwt)")])
    material = api(stage, "Material", "MaterialAPI")
    api(stage, "Regions/Fluid", "RegionAPI", targets=[
        ("region:material", [material.GetPath()]),
    ])
    name = "material:" + quantity
    for part in ("Real", "Imaginary"):
        table = api(stage, "Material/" + part, "PropertyTableAPI", [
            ("table:independentQuantity", "frequency"), ("table:independentUnit", "Hz"),
            ("table:dependentUnit", unit), ("table:inputs", [100, 200]),
            ("table:values", [1, 2]),
        ])
        if problem == "single row":
            table.GetAttribute("table:inputs").Set([100])
            table.GetAttribute("table:values").Set([1])
        if part == "Imaginary":
            if problem == "grid":
                table.GetAttribute("table:inputs").Set([100, 300])
            elif problem == "wrong target":
                table.RemoveAppliedSchema("PropertyTableAPI")
                for attr in table.GetAuthoredAttributes():
                    table.RemoveProperty(attr.GetName())
            elif problem == "unit":
                table.GetAttribute("table:dependentUnit").Set("K")
            elif problem == "frequency":
                table.GetAttribute("table:inputs").Set([200, 100])
            elif problem == "values":
                table.GetAttribute("table:values").Set([1])
        if part != "Imaginary" or problem != "missing":
            material.GetRelationship(name + part + "Table").SetTargets([table.GetPath()])
    if problem == "scalar":
        material.GetAttribute(name).Set(1)
    if problem == "phasor":
        study.GetAttribute("study:phasorTimeConvention").Clear()
    stage = round_trip(stage)
    if error:
        with pytest.raises(ValueError, match=error):
            validate_acoustic_laws(stage)
    else:
        validate_acoustic_laws(stage)
        report = str(material_completeness(stage))
        assert quantity not in report
        assert ("soundSpeed" if quantity == "density" else "density") in report


@pytest.mark.parametrize("formulation", ["elastic", "piezoelectric"])
@pytest.mark.parametrize("version", ["1.0.0", "1.1.0"])
def test_solid_acoustic_impedance(formulation, version):
    from radia_mcp.modelir.laws import acoustic_impedance_response, validate_laws

    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(version)
    field = api(stage, "Field", "FieldAPI", [("field:formulation", formulation)])
    api(stage, "Impedance", "BoundaryConditionAPI", [
        ("boundary:kind", "acoustic_impedance"),
        ("boundary:specificAcousticImpedance", 1.5e6),
        ("boundary:specificAcousticImpedanceImaginary", 2e5),
    ], [("boundary:field", [field.GetPath()])])
    validate_laws(round_trip(stage))
    assert acoustic_impedance_response(1.5e6, 2e5, .01) == (15000 + 2000j, 75)


def test_order_two_spherical_helper_checks_radial_projection():
    """Guards: Order two coefficients require an outward radial normal."""
    with pytest.raises(ValueError, match="radial"):
        absorbing_coefficients("outgoing_spherical", 2, 2, radius=4, normal_projection=0.5)
    assert absorbing_coefficients("outgoing_spherical", 2, 2, radius=4, normal_projection=0.9995)


@pytest.mark.parametrize("sign", [1, -1])
def test_boundary_derivatives_from_specification(sign):
    sympy = pytest.importorskip("sympy")
    source = (Path(__file__).resolve().parents[1] / "docs/modelir/spec-v1-intro.md").read_text(encoding="utf-8")
    x, w, rho, c, vn, reflection = sympy.symbols("x w rho c vn reflection")
    j, k = sympy.I, w/c
    incident = -rho*c*vn * sympy.exp(sign*j*k*x)
    reflected = -rho*c*vn * reflection * sympy.exp(-sign*j*k*x)
    total = incident + reflected
    convention = re.escape("exp(+jwt)" if sign == 1 else "exp(-jwt)")

    def formula(mode):
        expression = re.search(rf"^\| {mode} \| {convention} \| `(.*?)` \|$", source, re.M)[1]
        return sympy.sympify(expression, locals={"j": j, "k": k, "w": w, "rho": rho,
                                                 "vn": vn, "p": total.subs(x, 0)})

    assert sympy.simplify(formula("incident_wave") - total.diff(x).subs(x, 0)) == 0
    time = sympy.Symbol("time")
    acceleration = (vn * sympy.exp(sign*j*w*time)).diff(time).subs(time, 0)
    assert sympy.simplify(formula("prescribed_motion") + rho*acceleration) == 0


@pytest.mark.parametrize("mode,kind,study,velocity,error", [
    ("incident_wave", "normal_particle_velocity", "frequency", -2, None),
    ("incident_wave", "normal_particle_velocity", "transient", -2, "frequency studies"),
    ("incident_wave", "normal_particle_velocity", "frequency", float("nan"), "normalParticleVelocity"),
    # Missing facts stay unknown: the reader refuses them, not the validator.
    ("incident_wave", "normal_particle_velocity", "frequency", None, None),
    ("incident_wave", None, "frequency", -2, None),
    ("incident_wave", "normal_particle_velocity", None, -2, None),
    ("incident_wave", "absorbing", "frequency", -2, "requires normal_particle_velocity"),
    ("prescribed_motion", "normal_particle_velocity", "transient", 2, None),
    (None, "normal_particle_velocity", "frequency", None, None),
])
def test_boundary_excitation(mode, kind, study, velocity, error):
    stage = record()
    version = stage.GetDefaultPrim().GetAttribute("model:irVersion")
    version.Set("1.2.0")
    field = api(stage, "Field", "FieldAPI", [("field:formulation", "acoustic")])
    if study:
        api(stage, "Study", "StudyAPI", [("study:kind", study)])
    options = [("boundary:kind", kind)] if kind else []
    if mode:
        options.append(("boundary:excitationForm", mode))
    if velocity is not None:
        options.append(("boundary:normalParticleVelocity", velocity))
    else:
        options.append(("boundary:normalParticleVelocityMagnitude", 2))
    api(stage, "Boundary", "BoundaryConditionAPI", options,
        [("boundary:field", [field.GetPath()])])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_acoustic_laws(round_trip(stage))
    else:
        validate_acoustic_laws(round_trip(stage))
    version.Set("1.1.0")
    validate_acoustic_laws(round_trip(stage))


@pytest.mark.parametrize("fixed", [None, True, False])
def test_fixed_radius_rotation(fixed):
    sympy = pytest.importorskip("sympy")
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.2.0")
    options = [("boundary:kind", "prescribed_rotation")]
    if fixed is not None:
        options.append(("boundary:rotationRadiusFixed", fixed))
    api(stage, "Rotation", "BoundaryConditionAPI", options)
    reopened = round_trip(stage)
    validate_acoustic_laws(reopened)
    assert reopened.GetPrimAtPath("/Model/Rotation").GetAttribute("boundary:rotationRadiusFixed").Get() is fixed
    if fixed:
        x, y, angle = sympy.symbols("x y angle", real=True)
        rotated_x = x*sympy.cos(angle) - y*sympy.sin(angle)
        rotated_y = x*sympy.sin(angle) + y*sympy.cos(angle)
        assert sympy.trigsimp(rotated_x**2 + rotated_y**2 - x**2 - y**2) == 0


@pytest.mark.parametrize("fixed,diagnostic", [
    (True, "rotationRadiusFixed=true"), (False, "rotationRadiusFixed=false has no defined meaning"),
])
def test_fixed_radius_solver_refusal(tmp_path, fixed, diagnostic):
    from radia_mcp.modelir import ModelIR
    from radia_mcp.modelir.solve import SolveModelIR

    path = tmp_path / "rotation.usda"
    usd_io.write_model(path, ModelIR("rotation"))
    stage = Usd.Stage.Open(str(path))
    api(stage, "Rotation", "BoundaryConditionAPI", [
        ("boundary:kind", "prescribed_rotation"), ("boundary:rotationRadiusFixed", fixed),
    ])
    stage.GetRootLayer().Save()
    with pytest.raises(ValueError, match=diagnostic):
        SolveModelIR(path)


@pytest.mark.parametrize("space,formulation,kind,version,mode,error", [
    ("planar", "acoustic", "frequency", "1.2.0", "nodal_interpolation", None),
    (None, "acoustic", None, "1.2.0", "nodal_interpolation", None),
    ("planar", "acoustic", False, "1.2.0", "nodal_interpolation", None),
    ("axisymmetric", "acoustic", "frequency", "1.2.0", "nodal_interpolation", "expected planar"),
    ("three_dimensional", "acoustic", "frequency", "1.2.0", "nodal_interpolation", "expected planar"),
    ("planar", "elastic", "frequency", "1.2.0", "nodal_interpolation", "formulation acoustic"),
    ("planar", "acoustic", "transient", "1.2.0", "nodal_interpolation", "requires frequency"),
    ("planar", "acoustic", "frequency", "1.1.0", "nodal_interpolation", "requires ModelIR 1.2.0"),
    ("planar", "acoustic", "frequency", "1.2.0", "unknown", "expected one of nodal_interpolation"),
])
def test_incident_wave_evaluation(space, formulation, kind, version, mode, error):
    stage = record()
    model = stage.GetDefaultPrim()
    model.GetAttribute("model:irVersion").Set(version)
    if space:
        model.AddAppliedSchema("ModelSpaceAPI")
        model.GetAttribute("space:kind").Set(space)
    field = api(stage, "Field", "FieldAPI", [("field:formulation", formulation)])
    if kind is not False:
        api(stage, "Study", "StudyAPI",
            [("study:kind", kind), ("study:phasorAmplitude", "peak")] if kind else [])
    api(stage, "Wave", "IncidentWaveAPI", [
        ("incidentWave:kind", "plane"), ("incidentWave:pressureAmplitude", 1),
        ("incidentWave:phase", 0), ("incidentWave:phaseOrigin", (0, 0, 0)),
        ("incidentWave:direction", (1, 0, 0)), ("incidentWave:evaluation", mode),
    ], [("incidentWave:field", [field.GetPath()])])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_acoustic_laws(round_trip(stage))
    else:
        validate_acoustic_laws(round_trip(stage))


def test_quadratic_incident_pressure_interpolation():
    from cmath import exp

    nodes = (0, .5, 1)

    def exact(t):
        return exp(-2j*t)

    def interpolated(t):
        return ((1-t)*(1-2*t)*exact(0) + 4*t*(1-t)*exact(.5)
                + t*(2*t-1)*exact(1))

    for t in nodes:
        assert interpolated(t) == pytest.approx(exact(t))
    assert interpolated(.25) != pytest.approx(exact(.25))
