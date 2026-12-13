"""Guards: the eliminated magnetic/current equations and BDF1 history."""

import ngsolve as ng
import numpy as np
from netgen.occ import OCCGeometry, WorkPlane

from radia import MU0
from radia.vim._planar_transient_eddy import PreparePlanarTransientEddy


def test_planar_transient_current_retains_step_history():
    mesh = ng.Mesh(OCCGeometry(WorkPlane().Circle(0, 0, 1.).Face(), dim=2).GenerateMesh(maxh=0.85))
    table = [[h, 3. * MU0 * h] for h in (0., 10., 100.)]
    field = ng.CoefficientFunction((1., 0.))
    az = MU0 * ng.y
    with ng.TaskManager():
        transient = PreparePlanarTransientEddy(mesh, table, Conductivity=1e6, TimeStep=0.5)
        first = transient.Advance(field, az, InputJump=True)
        second = transient.Advance(field, az)
    assert first["joule_power_per_length"] > second["joule_power_per_length"] > 0.
    for step in (first, second):
        assert step["residual"] <= 1e-6
        assert np.max(np.abs(step["net_current"])) <= (
            64 * np.finfo(float).eps * np.linalg.norm(step["Jz"].vec.FV().NumPy()))
