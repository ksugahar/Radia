"""Guards: optional charge, applied field and transport records and reference laws.
Assumes: hand-computed vacuum and transport solutions in model axes.
"""

from math import pi

import pytest

pytest.importorskip("pxr")
from pxr import Gf, Usd

from radia_mcp.modelir import usd_io
from radia_mcp.modelir.laws import charged_sphere_potential, point_charge_potential, validate_laws
from radia_mcp.modelir.names import require_known_names


@pytest.fixture
def record():
    stage = Usd.Stage.CreateInMemory()
    root = stage.DefinePrim("/Model", "Scope")
    stage.SetDefaultPrim(root)
    root.AddAppliedSchema("ModelSpaceAPI")
    root.GetAttribute("space:kind").Set("three_dimensional")

    def make(name, apis, **values):
        prim = stage.DefinePrim("/Model/" + name, "Scope")
        for api in apis.split():
            assert prim.AddAppliedSchema(api + "API")
        for key, value in values.items():
            attr = key.replace("_", ":", 1)
            if isinstance(value, Usd.Prim):
                assert prim.GetRelationship(attr).SetTargets([value.GetPath()])
            else:
                assert prim.GetAttribute(attr).Set(value)
        return prim

    return stage, make


def round_trip(stage, tmp_path):
    path = tmp_path / "record.usda"
    assert stage.GetRootLayer().Export(str(path))
    restored = Usd.Stage.Open(str(path))
    require_known_names(restored)
    validate_laws(restored)


def test_charged_sphere_and_point_potentials():
    eps0 = 8.8541878128e-12
    assert charged_sphere_potential(3, 2, 0) == pytest.approx(6 / eps0)
    assert charged_sphere_potential(3, 2, 2) == pytest.approx(4 / eps0)
    assert point_charge_potential(32 * pi, 4) == pytest.approx(2 / eps0)
    assert charged_sphere_potential(3, 2, 4) == pytest.approx(2 / eps0)
    with pytest.raises(ValueError):
        point_charge_potential(1, 0)


@pytest.fixture
def electromagnetic(record):
    stage, make = record
    electric = make("Electric", "Field", field_formulation="electrostatic")
    source = make("Charge", "Source DistributedSource", source_field=electric,
                  distributedSource_volumeChargeDensity=0)
    vertex = make("Vertex", "SupportDescriptor", support_kind="vertex",
                  support_dimension=0, support_centroid=Gf.Vec3d(1, 2, 3))
    point = make("Point", "BoundaryCondition", boundary_kind="point_charge",
                 boundary_pointCharge=0, boundary_field=electric, boundary_supports=vertex)
    time = make("Time", "TimeFunction")
    magnetic = make("Magnetic", "Field", field_formulation="magnetostatic_A",
                    field_appliedFieldQuantity="magnetic_flux_density",
                    field_appliedFieldValue=Gf.Vec3d(1), field_appliedFieldTimeFunction=time)
    study = make("Study", "Study", study_kind="frequency", study_phasorAmplitude="peak")
    return stage, dict(electric=electric, source=source, vertex=vertex, point=point,
                       magnetic=magnetic, study=study, root=stage.GetDefaultPrim())


def test_electromagnetic_round_trip(electromagnetic, tmp_path):
    round_trip(electromagnetic[0], tmp_path)


@pytest.mark.parametrize("node,attr,value,error", [
    ("source", "distributedSource:volumeChargeDensity", float("inf"), "volumeChargeDensity"),
    ("electric", "field:formulation", "elastic", "source:field"),
    ("vertex", "support:kind", "face", "boundary:supports"),
    ("vertex", "support:dimension", 1, "boundary:supports"),
    ("vertex", "support:centroid", None, "boundary:supports"),
    ("point", "boundary:pointCharge", None, "pointCharge"),
    ("root", "space:kind", "planar", "space:kind"),
    ("root", "space:kind", "axisymmetric", "space:kind"),
    ("magnetic", "field:appliedFieldValue", None, "appliedFieldValue"),
    ("magnetic", "field:appliedFieldQuantity", None, "appliedFieldQuantity"),
    ("magnetic", "field:formulation", "electrostatic", "appliedFieldQuantity"),
    ("study", "study:phasorAmplitude", None, "phasorAmplitude"),
])
def test_electromagnetic_invalid(electromagnetic, node, attr, value, error):
    stage, nodes = electromagnetic
    attribute = nodes[node].GetAttribute(attr)
    attribute.Clear() if value is None else attribute.Set(value)
    with pytest.raises(ValueError, match=error):
        validate_laws(stage)


def test_point_charge_default_and_applied_field_target(electromagnetic):
    stage, nodes = electromagnetic
    default = nodes["electric"].GetRelationship("field:defaultBoundaryCondition")
    default.SetTargets([nodes["point"].GetPath()])
    with pytest.raises(ValueError, match="default boundary"):
        validate_laws(stage)
    default.ClearTargets(True)
    relation = nodes["magnetic"].GetRelationship("field:appliedFieldTimeFunction")
    relation.SetTargets([nodes["point"].GetPath()])
    with pytest.raises(ValueError, match="TimeFunctionAPI"):
        validate_laws(stage)
