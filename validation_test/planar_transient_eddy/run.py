"""Record spatial convergence of the first transverse cylinder BDF1 step."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time

import ngsolve as ng
import numpy as np
from netgen.occ import Glue, OCCGeometry, WorkPlane
from scipy.interpolate import PchipInterpolator, PPoly
from scipy.special import iv, ivp

from radia import MU0
from radia import _radia_pybind
from radia.vim._planar_transient_eddy import PreparePlanarTransientEddy


def linear_bdf1_current(x, y, radius, relative_permeability, conductivity, time_step, drive):
    """First BDF1 step from rest, matched to a decaying exterior dipole."""
    r = np.hypot(x, y)
    k = np.sqrt(MU0 * relative_permeability * conductivity / time_step)
    ka = k * radius
    boundary = ka * ivp(1, ka) + relative_permeability * iv(1, ka)
    amplitude = 2 * relative_permeability * MU0 * drive * radius / boundary
    return -conductivity * amplitude / time_step * iv(1, k * r) * np.divide(
        y, r, out=np.zeros_like(r), where=r > 0)


def independent_first_step(points, *, radius, outer_radius, maxh, order,
                           table, conductivity, time_step, drive):
    """Independent A_z finite element solve in conductor and exterior air."""
    iron = WorkPlane().Circle(0, 0, radius).Face()
    iron.faces.name = "conductor"
    iron.faces.maxh = maxh
    exterior = WorkPlane().Circle(0, 0, outer_radius).Face()
    exterior.edges.name = "outer"
    air = exterior - iron
    air.faces.name = "air"
    mesh = ng.Mesh(OCCGeometry(Glue([air, iron]), dim=2).GenerateMesh(maxh=3 * maxh))
    mesh.Curve(2)
    space = ng.H1(mesh, order=order, dirichlet="outer")
    solution = ng.GridFunction(space)
    solution.Set(MU0 * drive * ng.y, definedon=mesh.Boundaries("outer"))
    trial, test = space.TnT()
    grad_a = ng.grad(solution)
    grad_trial, grad_test = ng.grad(trial), ng.grad(test)

    field_knots, flux_knots = np.asarray(table).T
    mag = PchipInterpolator(field_knots, flux_knots / MU0 - field_knots)
    coefs = MU0 * mag.c
    coefs[-2] += MU0
    coefs[-1] += MU0 * field_knots[:-1]
    forward_b = PPoly(coefs, field_knots)
    derivative = forward_b.derivative()
    hmax = field_knots[-1]
    bmax = flux_knots[-1]

    rule = ng.comp.IntegrationRuleSpace(mesh, order=2 * order + 4)
    measure = ng.dx(intrules=rule.GetIntegrationRules())
    sample = ng.GridFunction(ng.VectorValued(rule, dim=2))
    indicator = ng.GridFunction(rule)
    indicator.Interpolate(mesh.MaterialCF({"conductor": 1., "air": 0.}))
    inside = indicator.vec.FV().NumPy() > 0.5
    secant = ng.GridFunction(rule)
    correction = ng.GridFunction(rule)
    sigma = mesh.MaterialCF({"conductor": conductivity, "air": 0.})

    def update_material():
        sample.Interpolate(grad_a)
        norm_b = np.linalg.norm(sample.vec.FV().NumPy().reshape(2, -1).T[inside], axis=1)
        lower, upper = np.zeros_like(norm_b), np.full_like(norm_b, hmax)
        for _ in range(50):
            middle = 0.5 * (upper + lower)
            low = forward_b(middle) < norm_b
            lower = np.where(low, middle, lower)
            upper = np.where(low, upper, middle)
        field = 0.5 * (upper + lower)
        saturated = norm_b >= bmax
        field = np.where(saturated, hmax + (norm_b - bmax) / MU0, field)
        differential = np.where(saturated, 1. / MU0, 1. / derivative(np.minimum(field, hmax)))
        sec = np.divide(field, norm_b, out=np.full_like(field, 1. / derivative(0.)), where=norm_b > 0.)
        secant.vec.FV().NumPy()[:] = 1. / MU0
        secant.vec.FV().NumPy()[inside] = sec
        correction.vec.FV().NumPy()[:] = 0.
        correction.vec.FV().NumPy()[inside] = np.divide(
            differential - sec, norm_b**2, out=np.zeros_like(sec), where=norm_b > 0.)
        return dict(iron_secant_min=float(sec.min()), iron_secant_max=float(sec.max()),
                    iron_max_H=float(field.max()), saturated_fraction=float(np.mean(saturated)))

    residual = ng.LinearForm(space)
    residual += (secant * grad_a * grad_test + sigma * solution * test / time_step) * measure
    tangent = ng.BilinearForm(space, symmetric=True)
    expression = (secant * grad_trial * grad_test + correction
                  * (grad_a * grad_trial) * (grad_a * grad_test)
                  + sigma * trial * test / time_step)
    integrator = ng.SymbolicBFI(expression, simd_evaluate=False)
    for element_type, integration_rule in rule.GetIntegrationRules().items():
        integrator.SetIntegrationRule(element_type, integration_rule)
    tangent += integrator
    free = np.array(tuple(space.FreeDofs()))
    material_info = update_material()
    residual.Assemble()
    scale = np.linalg.norm(residual.vec.FV().NumPy()[free])
    direction = solution.vec.CreateVector()
    for iteration in range(60):
        norm = np.linalg.norm(residual.vec.FV().NumPy()[free])
        if norm <= 1e-10 * scale:
            break
        tangent.Assemble()
        direction.data = tangent.mat.Inverse(space.FreeDofs(), inverse="sparsecholesky") * residual.vec
        previous = solution.vec.FV().NumPy().copy()
        values = solution.vec.FV().NumPy()
        for step in 0.5**np.arange(25):
            values[:] = previous - step * direction.FV().NumPy()
            material_info = update_material()
            residual.Assemble()
            if np.linalg.norm(residual.vec.FV().NumPy()[free]) < norm:
                break
        else:
            raise RuntimeError("Independent A_z Newton line search failed")
    else:
        raise RuntimeError("Independent A_z Newton did not converge")
    current = np.array([-conductivity / time_step * solution(mesh(float(x), float(y))) for x, y in points])
    return current, {"iterations": iteration, "relative_residual": norm / scale,
                     "ndof": space.ndof, **material_info}


def run(output, threads):
    ng.SetNumThreads(threads)
    grid = np.linspace(-0.8, 0.8, 13)
    points = np.array([(x, y) for x in grid for y in grid if x*x + y*y <= 0.8**2])
    params = {
        "radius": 1., "conductivity": 1e6, "time_step": 0.5,
        "maxh_levels": [0.85, 0.4, 0.28], "threads": threads, "stencil": points.tolist(),
        "fields": {"linear": 1., "nonlinear": 3.},
        "magnetization_tables": {
            "linear": [[0., 0.], [50., 100.], [100., 200.]],
            "nonlinear": [[0., 0.], [0.5, 1.], [1.5, 1.7], [4., 2.5], [8., 3.]],
        },
        "reference_levels": [[0.24, 8.], [0.16, 10.]],
    }
    root = Path(__file__).resolve().parents[2]
    record = {
        "source_sha": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip(),
        "native_sha256": hashlib.sha256(Path(_radia_pybind.__file__).read_bytes()).hexdigest(),
        "input_sha256": hashlib.sha256(json.dumps(params, sort_keys=True).encode()).hexdigest(),
        "parameters": params, "cases": {},
    }
    radius, conductivity, dt = (params[key] for key in ("radius", "conductivity", "time_step"))
    with ng.TaskManager():
        for name, drive in params["fields"].items():
            table = [[h, MU0 * (h + m)] for h, m in params["magnetization_tables"][name]]
            rows = []
            if name == "linear":
                reference = linear_bdf1_current(*points.T, radius, 3., conductivity, dt, drive)
                reference_info = {"kind": "modified Bessel solution"}
            else:
                references, levels = [], []
                for ref_h, outer_radius in params["reference_levels"]:
                    values, info = independent_first_step(
                        points, radius=radius, outer_radius=outer_radius, maxh=ref_h, order=3,
                        table=table, conductivity=conductivity, time_step=dt, drive=drive)
                    references.append(values)
                    levels.append({"maxh": ref_h, "outer_radius": outer_radius, **info})
                reference = references[-1]
                reference_info = {
                    "kind": "independent A_z finite element solve", "levels": levels,
                    "relative_change": float(np.linalg.norm(references[0] - reference)
                                             / np.linalg.norm(reference)),
                }
            for maxh in params["maxh_levels"]:
                geometry = OCCGeometry(WorkPlane().Circle(0, 0, radius).Face(), dim=2)
                mesh = ng.Mesh(geometry.GenerateMesh(maxh=maxh))
                started = time.perf_counter()
                transient = PreparePlanarTransientEddy(mesh, table, Conductivity=conductivity, TimeStep=dt)
                setup_time = time.perf_counter() - started
                started = time.perf_counter()
                step = transient.Advance(ng.CoefficientFunction((drive, 0.)), MU0 * drive * ng.y,
                                         InputJump=True)
                solve_time = time.perf_counter() - started
                current = np.array([step["Jz"](mesh(float(x), float(y))) for x, y in points])
                rows.append({
                    "maxh": maxh, "elements": mesh.ne, "setup_seconds": setup_time, "step_seconds": solve_time,
                    "relative_current_rms": float(np.linalg.norm(current - reference) / np.linalg.norm(reference)),
                    "net_current": step["net_current"].tolist(), "residual": step["residual"],
                    "joule_power_per_length": step["joule_power_per_length"],
                })
            for coarse, fine in zip(rows, rows[1:]):
                fine["observed_rate"] = float(np.log(coarse["relative_current_rms"] / fine["relative_current_rms"])
                                              / np.log(coarse["maxh"] / fine["maxh"]))
            record["cases"][name] = {"reference": reference_info, "levels": rows}
    output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=1)
    options = parser.parse_args()
    run(options.output, options.threads)
