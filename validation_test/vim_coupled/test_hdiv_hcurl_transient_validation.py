"""Full-order transient energy audit under a public uniform field pulse."""

import ngsolve as ng
import numpy as np
from netgen.occ import OCCGeometry, Pnt, Sphere

from radia import MU0
from radia.vim import PrepareHDivTransientEddy


def test_transient_pulse_work_and_decay():
    radius = .1
    sphere = Sphere(Pnt(0, 0, 0), radius)
    sphere.mat("sphere")
    with ng.TaskManager():
        mesh = ng.Mesh(OCCGeometry(sphere).GenerateMesh(maxh=.12))
        law = {"sphere": {"magnetic": 2., "conductivity": 1e6}}
        solver = PrepareHDivTransientEddy(mesh, law, TimeStep=.005, Backend="cpu")
        history = []
        for drive in (1., 1., 0., 0., 0., 0.):
            history.append(solver.Advance((0., 0., drive),
                           (-.5*MU0*drive*ng.y, .5*MU0*drive*ng.x, 0.)))
    final = history[-1]["magnetic_energy_j"] + history[-1]["inductive_energy_j"]
    powers = np.array([step["source_power_w"]-step["joule_loss_w"]-step["bdf_dissipation_w"]
                       for step in history])
    np.testing.assert_allclose(final, solver.TimeStep * powers.sum(), atol=1e-12)
    energy = [step["magnetic_energy_j"] + step["inductive_energy_j"] for step in history[2:]]
    assert all(left > right for left, right in zip(energy, energy[1:]))
    assert all(step["current"]["true_relative_residual"] < 1e-6 for step in history)
