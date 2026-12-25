"""Guards: expansion meaning, reference temperature and matrix row shape.
Assumes: synthetic piecewise linear temperature rows.
"""
import pytest

from radia_mcp.modelir import usd_io  # Register the USD schemas before authoring records.
from radia_mcp.modelir.expansion_laws import linear_expansion_strain, validate_expansion_tables
from test_modelir_acoustic_laws import api, record, round_trip


@pytest.mark.parametrize("meaning,reference,initial,expected", [
    ("tangent", None, 300, 0.0015),
    ("secant", 300, 300, 0.002),
    ("secant", 300, 350, 0.00125),
])
def test_expansion_strain(meaning, reference, initial, expected):
    assert linear_expansion_strain(
        [300, 400], [1e-5, 2e-5], initial, 400, meaning, reference
    ) == pytest.approx(expected)


@pytest.mark.parametrize("meaning,reference,quantity,error", [
    ("tangent", None, "temperature", None),
    (None, None, "temperature", None),
    ("secant", 300, "temperature", None),
    ("secant", None, "temperature", "expansionReferenceTemperature"),
    ("secant", 0, "temperature", "expansionReferenceTemperature"),
    ("tangent", 300, "temperature", "expansionReferenceTemperature"),
    ("other", None, "temperature", "expansionMeaning"),
    ("tangent", None, "time", "expansion table"),
])
def test_expansion_record(meaning, reference, quantity, error):
    stage = record()
    api(stage, "Material", "MaterialAPI")
    attrs = [
        ("table:independentQuantity", quantity), ("table:inputs", [300., 400.]),
        ("table:values", [1e-5, 2e-5]),
    ]
    if meaning is not None:
        attrs.append(("table:expansionMeaning", meaning))
    if reference is not None:
        attrs.append(("table:expansionReferenceTemperature", reference))
    api(stage, "Table", "PropertyTableAPI", attrs, [
        ("table:dependentProperty", ["/Model/Material.material:thermalExpansionCoefficient"]),
    ])
    if error:
        with pytest.raises(ValueError, match=error):
            validate_expansion_tables(stage)
        stage.GetDefaultPrim().GetAttribute("model:irVersion").Set("1.0.0")
    validate_expansion_tables(round_trip(stage))


@pytest.mark.parametrize("mixed", [False, True])
def test_tensor_rows(mixed):
    from pxr import Gf, Vt

    stage = record()
    api(stage, "Material", "MaterialAPI")
    attrs = [
        ("table:independentQuantity", "temperature"),
        ("table:expansionMeaning", "tangent"),
        ("table:inputs", [300., 400.]),
        ("table:expansionTensorValues", Vt.Matrix3dArray([Gf.Matrix3d(1e-5), Gf.Matrix3d(2e-5)])),
    ]
    if mixed:
        attrs.append(("table:values", [1e-5, 2e-5]))
    api(stage, "Table", "PropertyTableAPI", attrs, [
        ("table:dependentProperty", ["/Model/Material.material:thermalExpansionCoefficientTensor"]),
    ])
    stage = round_trip(stage)
    if mixed:
        with pytest.raises(ValueError, match="in place of scalar values"):
            validate_expansion_tables(stage)
    else:
        validate_expansion_tables(stage)
