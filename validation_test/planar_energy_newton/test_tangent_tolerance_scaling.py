"""Check that the adaptive/full Newton field difference scales with tolerance."""

import ngsolve as ng
import numpy as np
import pytest
from netgen.occ import OCCGeometry, Pnt, Sphere

from radia.vim._solve import hdiv_demag_solve


def test_tangent_reuse_field_difference_scales_with_tolerance():
    mesh = ng.Mesh(OCCGeometry(Sphere(Pnt(0, 0, 0), 1.)).GenerateMesh(maxh=0.8))
    table = [[0, 0], [50, 0.3], [100, 0.6], [200, 1.], [500, 1.45],
             [1000, 1.7], [2000, 1.9], [5000, 2.], [10000, 2.05], [30000, 2.10],
             [100000, 2.15], [300000, 2.25], [1000000, 2.5]]
    differences = []
    cache = None
    with ng.TaskManager(), pytest.warns(RuntimeWarning, match="magnetization M=B/mu0-H falls"):
        for tolerance in (1e-6, 1e-9):
            fields = []
            for reuse in (False, True):
                result = hdiv_demag_solve(
                    mesh, bh_table=table, H_ext=ng.CoefficientFunction((0., 0., 5000.)),
                    newton_tangent_reuse=reuse, newton_continuation=2, nl_tol=tolerance,
                    _operator_cache=cache)
                cache = result._operator_cache
                stats = result["nonlinear_solve_stats"]
                assert stats["nonlinear_final_relative_residual"] <= tolerance, stats
                fields.append(result["gfM"])
            delta = fields[0] - fields[1]
            differences.append(np.sqrt(ng.Integrate(delta * delta, mesh) /
                                       ng.Integrate(fields[0] * fields[0], mesh)))
    assert differences[1] < differences[0], differences
