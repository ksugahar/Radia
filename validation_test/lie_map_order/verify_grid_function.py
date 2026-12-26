"""Independent Cartesian reference for a curved, longitudinally varying field."""
import os

import ngsolve as ng
import numpy as np
from netgen.csg import OrthoBrick, Pnt, CSGeometry
from scipy.integrate import solve_ivp

from radia.accelerator_lie_topopt import (
    CompareTrackedLieMapToRungeKutta,
    FourthOrderLieMapFromTrackedOrbit,
    PlanarDesignOrbit,
)

ng.SetNumThreads(2)
geometry = CSGeometry()
geometry.Add(OrthoBrick(Pnt(-.4, -.3, -.1), Pnt(.4, .3, .7)))
mesh = ng.Mesh(geometry.GenerateMesh(maxh=.25))
potential = ng.GridFunction(ng.HCurl(mesh, order=3))
bend, gradient = .6, .7
length = .5

def rhs(_, state):
    _, y, z, *tangent = state
    return np.r_[tangent, np.cross(tangent, [0, bend + gradient*z, gradient*y])]

if os.environ.get("RADIA_TEST_DROP_BS") == "1":
    from radia import beam
    original_fit = beam.PropagateHCurlGridFunctionMultipoleMap

    def without_longitudinal_field(*args, **kwargs):
        report = original_fit(*args, **kwargs)
        report["field_taylor_t_per_m_power"][:, 2] = 0.0
        return report

    beam.PropagateHCurlGridFunctionMultipoleMap = without_longitudinal_field

states = np.array([.10, .09, .10, -.075, 0., .075]) * np.array([1., .5, .25])[:, None]
errors_by_segments = []
with ng.TaskManager():
    potential.Set(ng.CF((-gradient*ng.y**2/2, 0, -ng.x*(bend+gradient*ng.z))))
    for segments in (16, 128, 1024):
        stations = np.linspace(0, length, segments + 1)
        reference = solve_ivp(rhs, (0, length), [0, 0, 0, 0, 0, 1],
                              t_eval=stations, rtol=2e-13, atol=2e-15).y.T
        orbit = PlanarDesignOrbit(
            positions=np.ascontiguousarray(reference[:, :3]),
            tangents=np.ascontiguousarray(reference[:, 3:]),
            magnetic_rigidity=1., bend_axis=np.array([0., 1., 0.]),
        )
        model = FourthOrderLieMapFromTrackedOrbit(
            potential, orbit, sample_radius_m=.025, maximum_step_m=.003,
        )
        reference = CompareTrackedLieMapToRungeKutta(
            potential, model, states, maximum_step_m=.002,
        )
        errors = np.array([np.max(np.abs((case.polynomial_state-case.field_rk_state)[list(reference.comparison_indices)])) for case in reference.cases])
        canonical = np.array([
            np.max(np.abs(case.polynomial_state-case.canonical_rk_state))
            for case in reference.cases
        ])
        print(segments, errors, np.log2(errors[:-1] / errors[1:]),
              "canonical", canonical, np.log2(canonical[:-1] / canonical[1:]), flush=True)

        errors_by_segments.append(errors)

coarse, middle, fine = errors_by_segments
assert coarse[2] > middle[2] > fine[2]
assert 4.5 < np.log2(fine[0] / fine[1]) < 5.5
assert fine[2] < 4e-8
