"""Guards: complex conductivity and frequency-current material completeness.
Assumes: synthetic slab properties in SI units.
"""

from math import tau

import numpy as np
import pytest

from radia_mcp.modelir.electric_laws import complex_conductivity
from radia_mcp.modelir import usd_io
from radia_mcp.modelir.materials import material_completeness


def test_two_slabs_in_series():
    frequency = 2e6
    slabs = [(0.7, 0.0, 3.0), (1.2, 0.002, 7.0)]
    solutions = []
    for sign, convention in [(1, "exp(+jwt)"), (-1, "exp(-jwt)")]:
        matrix = np.zeros((3, 3), dtype=complex)
        impedances = []
        for index, (length, conductivity, permittivity) in enumerate(slabs):
            admittance = complex_conductivity(frequency, conductivity, permittivity, convention)
            matrix[index:index+2, index:index+2] += admittance / length * np.array([[1, -1], [-1, 1]])
            conductance = conductivity / length
            capacitance = 8.8541878128e-12 * permittivity / length
            impedances.append(1 / (conductance + sign * 1j * tau * frequency * capacitance))
        potential = np.array([1, -matrix[1, 0] / matrix[1, 1], 0])
        current = 1 / sum(impedances)
        assert potential[1] == pytest.approx(current * impedances[1])
        assert (matrix @ potential)[0] == pytest.approx(current)
        solutions.append(potential)
    np.testing.assert_allclose(solutions[0], solutions[1].conjugate())


@pytest.mark.parametrize(("supplied", "missing"), [
    ("electricConductivity", "relativePermittivity"),
    ("relativePermittivity", "electricConductivity"),
])
def test_frequency_current_completeness(supplied, missing):
    from pxr import Usd, Sdf

    stage = Usd.Stage.CreateInMemory()
    model = stage.DefinePrim("/Model")
    stage.SetDefaultPrim(model)
    study = stage.DefinePrim("/Model/Study")
    study.ApplyAPI("StudyAPI")
    study.CreateAttribute("study:kind", Sdf.ValueTypeNames.Token).Set("frequency")
    field = stage.DefinePrim("/Model/Fields/Electric")
    field.ApplyAPI("FieldAPI")
    field.CreateAttribute("field:formulation", Sdf.ValueTypeNames.Token).Set("electric_currents")
    region = stage.DefinePrim("/Model/Regions/Slab")
    region.ApplyAPI("RegionAPI")
    material = stage.DefinePrim("/Model/Material")
    material.ApplyAPI("MaterialAPI")
    region.CreateRelationship("region:material").SetTargets([material.GetPath()])
    material.CreateAttribute("material:" + supplied, Sdf.ValueTypeNames.Double).Set(2.0)
    findings = material_completeness(stage)
    assert len(findings) == 1
    assert missing in str(findings[0])
    assert supplied not in str(findings[0])
