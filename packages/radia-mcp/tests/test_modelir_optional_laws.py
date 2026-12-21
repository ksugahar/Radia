"""Guards: optional ModelIR descriptions, version gates and reference laws.
Assumes: model-axis vectors and hand-computed SI reference values.
"""

import pytest

pytest.importorskip("pxr")
from pxr import Gf, Sdf, Usd

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.laws import evaluate_bh_extrapolation, point_load_per_vertex, validate_laws
from radia_mcp.modelir.names import require_known_names


def _stage(version="1.1.0"):
    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    model.CreateAttribute("model:irVersion", Sdf.ValueTypeNames.String).Set(version)
    return stage


def _node(stage, name, api, **values):
    prim = stage.DefinePrim("/Model/" + name)
    assert prim.ApplyAPI(api + "API")
    for name, value in values.items():
        _set(prim, name.replace("_", ":", 1), value)
    return prim


def _set(prim, name, value):
    attr = prim.GetAttribute(name)
    assert attr and (attr.Clear() if value is None else attr.Set(value))


def _link(prim, name, *targets):
    assert prim.GetRelationship(name).SetTargets([target.GetPath() for target in targets])


def _round_trip(stage):
    reopened = Usd.Stage.CreateInMemory()
    assert reopened.GetRootLayer().ImportFromString(stage.GetRootLayer().ExportToString())
    require_known_names(reopened, require_version=True)
    validate_laws(reopened)


@pytest.mark.parametrize("model", ["standard_k_epsilon", "sst_k_omega"])
def test_turbulence(model):
    stage = _stage()
    field = _node(stage, "Fluid", "Field", field_formulation="fluid",
                  field_flowRegime="turbulent", field_turbulenceModel=model)
    _round_trip(stage)
    _set(field, "field:flowRegime", "laminar")
    with pytest.raises(ValueError, match="field:turbulenceModel"):
        validate_laws(stage)
    _set(field, "field:flowRegime", "turbulent")
    _set(field, "field:formulation", "elastic")
    with pytest.raises(ValueError, match="field:turbulenceModel"):
        validate_laws(stage)


def test_bh_reference():
    H, B = [0, 1000, 3000], [0, 1.5, 1.7]
    assert evaluate_bh_extrapolation(H, B, 5000, "vacuum_permeability") == pytest.approx(
        1.702513274, abs=1e-9, rel=0)
    assert evaluate_bh_extrapolation(H, B, 5000, "linear_last_two_rows") == pytest.approx(1.9)
    assert evaluate_bh_extrapolation(H, B, -500) == pytest.approx(-0.75)
    assert evaluate_bh_extrapolation(H, B, -5000, "linear_last_two_rows") == pytest.approx(-1.9)
    for rule in (None, "reject", "other"):
        with pytest.raises(ValueError, match="above the last row"):
            evaluate_bh_extrapolation(H, B, 5000, rule)
    with pytest.raises(ValueError, match="below the first row"):
        evaluate_bh_extrapolation(H[1:], B[1:], 500)


@pytest.mark.parametrize("version", ["0.8", "1.0.0", "1.1.0"])
def test_bh_rule_versions(version):
    stage = _stage(version)
    curve = _node(stage, "BH", "BHCurve", bh_fieldStrengths=[0, 1000, 3000],
                  bh_fluxDensities=[0, 1.5, 1.7], bh_extrapolation="vacuum_permeability")
    _round_trip(stage)
    _set(curve, "bh:extrapolation", "other")
    if version == "1.1.0":
        with pytest.raises(ValueError, match="bh:extrapolation"):
            validate_laws(stage)
    else:
        _round_trip(stage)


def test_point_load_reference():
    force = (0, 0, -12)
    assert point_load_per_vertex(force, "total", 4) == (0, 0, -3)
    assert point_load_per_vertex(force, "per_point", 4) == force


@pytest.mark.parametrize("change,value,error", [
    ("boundary:pointLoad", None, "pointLoad"),
    ("boundary:pointLoadBasis", None, "pointLoadBasis"),
    ("boundary:pointLoadBasis", "other", "pointLoadBasis"),
    ("boundary:kind", "free", "pointLoad"),
    ("support:kind", "edge", "supports"),
    ("support:centroid", None, "supports"),
    ("field:formulation", "fluid", "boundary:field"),
    ("space:kind", "axisymmetric", "space:kind"),
    ("space:thickness", None, "space:thickness"),
    ("space:thickness", 0.0, "space:thickness"),
    ("field:defaultBoundaryCondition", True, "default boundary"),
])
def test_point_load_record(change, value, error):
    stage = _stage()
    space = stage.GetDefaultPrim()
    assert space.ApplyAPI("ModelSpaceAPI")
    _set(space, "space:kind", "planar")
    _set(space, "space:thickness", 0.2)
    field = _node(stage, "Elastic", "Field", field_formulation="elastic")
    support = _node(stage, "Vertex", "SupportDescriptor",
                    support_kind="vertex", support_centroid=Gf.Vec3d(0))
    boundary = _node(stage, "Load", "BoundaryCondition", boundary_kind="point_load",
                     boundary_pointLoad=Gf.Vec3d(0, 0, -12), boundary_pointLoadBasis="total")
    _link(boundary, "boundary:field", field)
    _link(boundary, "boundary:supports", support)
    _round_trip(stage)
    if change == "field:defaultBoundaryCondition":
        _link(field, change, boundary)
    else:
        _set({"boundary": boundary, "support": support, "field": field,
              "space": space}[change.split(":")[0]], change, value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)
