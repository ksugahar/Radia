"""Guards: applied magnetic walls, current electrodes and loss records stay valid.
Assumes: synthetic magnetic and electric fields and material constants.
"""

import pytest

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.laws import validate_laws
from test_modelir_acoustic_laws import api, record, round_trip


@pytest.mark.parametrize("version", ["1.0.0", "1.1.0"])
def test_magnetic_wall_with_applied_field(version):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(version)
    field = api(stage, "Magnetic", "FieldAPI", [
        ("field:formulation", "magnetostatic"),
        ("field:appliedFieldQuantity", "magnetic_flux_density"),
        ("field:appliedFieldValue", (0, 0, .01)),
    ])
    api(stage, "Wall", "BoundaryConditionAPI", [
        ("boundary:kind", "perfect_magnetic_conductor"),
    ], [("boundary:field", [field.GetPath()])])
    validate_laws(round_trip(stage))


@pytest.mark.parametrize("version", ["1.0.0", "1.1.0"])
def test_current_electrode_and_material_losses(version):
    stage = record()
    stage.GetDefaultPrim().GetAttribute("model:irVersion").Set(version)
    field = api(stage, "Electric", "FieldAPI", [("field:formulation", "electric_currents")])
    api(stage, "Electrode", "BoundaryConditionAPI", [
        ("boundary:kind", "prescribed_current"), ("boundary:current", .1),
    ], [("boundary:field", [field.GetPath()])])
    api(stage, "Reference", "BoundaryConditionAPI", [
        ("boundary:kind", "prescribed_electric_potential"), ("boundary:electricPotential", 0),
    ], [("boundary:field", [field.GetPath()])])
    api(stage, "Elastic", "ElasticMaterialAPI", [("elastic:lossFactor", .01)])
    api(stage, "Dielectric", "DielectricAPI", [("dielectric:lossTangent", .02)])
    validate_laws(round_trip(stage))
