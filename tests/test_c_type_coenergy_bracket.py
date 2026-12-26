"""Regression for the coenergy bracket on a small current-excited magnet.

Guards: Kelvin exterior sign and integration weight, total iron flux in the lower bound, and one global
potential of the equilibrated upper field, which makes it a bound.
Assumes: A translated periodic Kelvin sphere and a closed source in the reduced air region.
Use sparse direct Omega because CG intermittently failed its residual check on the
original surrogate mesh. Both routes retain their production formulations.
"""

from pathlib import Path

import ngsolve as ng
import numpy as np
import pytest
from netgen.csg import CSGeometry, Pnt, Sphere
from netgen.meshing import Element0D, Element2D, Element3D, FaceDescriptor, MeshPoint

from radia import Compound
from radia.coil_builder import CoilBuilder
from radia.kelvin_identify_ngsolve import EnsureKelvinIdentification
from tests.thread_limit import LimitThreads


RADIUS = 0.235
CENTER = (1.5, 0.0, 0.0)


def _mesh(maxh=0.13, curvature=1.0):
    iron = Sphere(Pnt(0, 0, 0), 0.115).bc("iron_air_interface")
    physical = Sphere(Pnt(0, 0, 0), RADIUS).bc("kelvin_int")
    geometry = CSGeometry()
    geometry.Add(iron.mat("iron"))
    geometry.Add((physical - iron).mat("air"))
    raw = geometry.GenerateMesh(maxh=maxh, curvaturesafety=curvature)
    # Translate the existing trace so both sides have identical seam triangles.
    physical_mesh = ng.Mesh(raw)
    outer = physical_mesh.GetBoundaries().index("kelvin_int") + 1
    surface = [e for e in raw.Elements2D() if e.index == outer]
    volume = list(raw.Elements3D())
    points = [np.asarray(tuple(p.p)) for p in raw.Points()]
    translated = {
        i: raw.Add(MeshPoint(Pnt(*(point + CENTER))))
        for i, point in enumerate(points, 1)
    }
    raw.SetMaterial(3, "kelvin")
    for element in volume:
        raw.Add(Element3D(3, [translated[v.nr] for v in element.vertices]))
    face = raw.Add(FaceDescriptor(surfnr=-1, domin=3, domout=0, bc=3))
    raw.SetBCName(2, "kelvin_ext")
    for element in surface:
        raw.Add(Element2D(face, [translated[v.nr] for v in element.vertices]))
    nearest = min(translated, key=lambda i: np.linalg.norm(points[i - 1]))
    raw.Add(Element0D(translated[nearest], index=1))
    raw.SetCD3Name(1, "GND")
    mesh = ng.Mesh(raw)
    EnsureKelvinIdentification(mesh)
    mesh = ng.Mesh(raw)
    assert len(mesh.GetPeriodicNodePairs(ng.VERTEX)) == len(raw.GetIdentifications()) > 0
    displacement = ng.GridFunction(ng.VectorH1(mesh, order=3))
    position = ng.CF((ng.x, ng.y, ng.z))
    shift = ng.IfPos(ng.x - CENTER[0] / 2, 1, 0) * ng.CF(CENTER)
    radial = position - shift
    with ng.TaskManager():
        displacement.Set(
            (RADIUS / ng.Norm(radial) - 1) * radial,
            definedon=mesh.Boundaries("kelvin_int|kelvin_ext"),
        )
    mesh.SetDeformation(displacement)
    return mesh


def _coil():
    builder = CoilBuilder(6000).SetStart([0.13, 0, 0.115]).SetCrossSection(0.035, 0.035)
    for _ in range(4):
        builder.AddArc(0.13, 90)
    assert builder.is_closed
    return Compound(builder.ToRadia(arc_max_segment_length=0.07))


@pytest.mark.parametrize(
    ("material", "expected_width"),
    [
        pytest.param([[0, 0], [500, 0.015], [1000, 0.024], [4000, 0.035]],
                     0.098688533, id="nonlinear"),
        pytest.param(30.0, 0.202544652, id="linear"),
    ],
)
def test_coenergy_bracket(monkeypatch, material, expected_width):
    LimitThreads(4)  # the default takes every host CPU and stalls inside a pinned job
    runner = Path(__file__).resolve().parents[1] / "validation_test" / "c_type_three_engine"
    monkeypatch.syspath_prepend(str(runner))
    from magnetic_energy import CoenergyBracket, MU0
    from run_three_engine import solve_omega, solve_reduced_a

    nonlinear = not np.isscalar(material)
    mesh = _mesh()
    coil = _coil()
    observer = CoenergyBracket(mesh, material, 8, kelvin_center=CENTER, kelvin_radius=RADIUS)
    common = dict(
        nonlinear=nonlinear, order=2, nonlinear_maximum_iterations=40,
        nonlinear_verbose=False, kelvin_center=CENTER, kelvin_radius=RADIUS,
        points=np.zeros((1, 3)), energy_observer=observer,
    )
    _, a = solve_reduced_a(
        mesh, coil, material, linear_solver="bddc_ams", relax=0.1,
        nonlinear_method="newton", nonlinear_tolerance=1e-8, **common,
    )
    _, omega = solve_omega(
        mesh, coil, material, source_trace_tolerance=0.05, source_projection_order=4,
        linear_solver="direct", bonus_intorder=8,
        nonlinear_tolerance=2e-5, **common,
    )
    if nonlinear:
        for route, diag in (("reduced A", a), ("mixed Omega", omega)):
            assert diag["nonlinear_stats"]["converged"], route
    lower = observer.source_energy(coil) + a["energy_observables"]["lower_minus_source_J"]
    gap = omega["energy_observables"]
    width = gap["width_J"]
    direct = observer.direct_upper(coil)
    iron_b = np.linalg.norm(observer.b["iron"], axis=1)
    print(f"{mesh.ne=} {lower=:.14g} {width=:.14g} {direct=:.14g} "
          f"regions={gap['regions_J']} iron_B_T=[{iron_b.min():.8g}, {iron_b.max():.8g}]")
    if nonlinear:
        assert iron_b.min() < material[2][1] < iron_b.max(), iron_b
    for name, value in gap["regions_J"].items():
        assert value >= 0, (name, value)
    # Measured widths 0.098688533 J and 0.202544652 J.
    # Flipping the exterior sign adds 0.0738451 J to the nonlinear width.
    assert width == pytest.approx(expected_width, abs=0.005)
    assert lower <= direct, (lower, direct)
    # Measured absolute orthogonality defect was 1.34% (nonlinear) and 1.06% (linear) of the width.
    assert abs(lower + width - direct) <= 0.05 * width, (lower, width, direct)
    # Zero to rounding only if the upper field is one global gradient (iron, air and exterior terms are 0.1 J to 10 J).
    equilibration = gap["equilibration"]
    assert abs(equilibration["reaction_orthogonality_J"]) <= 1e-9, equilibration
    assert equilibration["discontinuity_rel"] <= 1e-8, equilibration
    weights = observer.regions["kelvin"]["w"]
    b, h = observer.b["kelvin"], MU0 * observer.h["kelvin"]
    correlation = np.sum(weights[:, None] * b * h) / np.sqrt(
        (weights @ np.sum(b**2, axis=1)) * (weights @ np.sum(h**2, axis=1))
    )
    # Measured weighted exterior correlation 0.9823 (nonlinear) and 0.9815 (linear).
    assert correlation > 0.9, correlation
