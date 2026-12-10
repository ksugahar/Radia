"""Constant thermal operators may be reused only at the same step size."""

import os

import numpy as np
import pytest

if os.environ.get("RADIA_SOURCE_ONLY_CONTRACTS") == "1":
    pytest.skip("native thermal regression", allow_module_level=True)
ng = pytest.importorskip("ngsolve")

from radia.ih_heat_transient import HeatBoundaryTerms, NonlinearHeatStepper
from radia.ih_thermal_material import ThermalMaterial


def test_reuses_only_constant_thermal_factor_for_equal_step_sizes():
    from ngsolve.meshes import MakeStructured2DMesh

    with ng.TaskManager():
        mesh = MakeStructured2DMesh(nx=3, ny=3)
        fes = ng.H1(mesh, order=2)
        material = ThermalMaterial.constant(7800, 500, 40)

        def solve(reuse):
            temperature = ng.GridFunction(fes)
            temperature.Set(20)
            stepper = NonlinearHeatStepper(
                temperature, material, HeatBoundaryTerms(),
                volume_source=ng.CF(2500) * (1 + ng.x),
                reuse_constant_matrix=reuse)
            for dt in (.2, .2, .1, .1):
                stepper.advance(dt)
            return temperature.vec.FV().NumPy().copy(), stepper.audit

        reference, reference_audit = solve(False)
        result, audit = solve(True)
        assert audit.matrix_assemblies == 2
        assert reference_audit.matrix_assemblies > audit.matrix_assemblies
        np.testing.assert_allclose(result, reference, atol=1e-10, rtol=0)
