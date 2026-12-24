"""Manufactured finite-tube solution for the coupled linear FEM-BEM problem.

Prescribe a modified Bessel solution in the steel and a filament field in
the exterior. Supply their difference as incident boundary data, using
continuity of normal B and tangential H at the interface. The incident data
are manufactured and need no external coil model. The Joule loss reference
integrates the exact steel solution over the finite tube.
"""

import argparse
import json

import ngsolve as ng
import numpy as np
from scipy.integrate import quad
from scipy.special import iv, ivp, kv, kvp

from radia.ih_fembem import RevolveLayeredMesh, VolumeFEMBEMSource

MU0 = 4e-7 * np.pi
SIGMA, MU_R, FREQUENCY = 5e6, 20., 7000.
INNER, OUTER, HALF_LENGTH = .012, .030, .020


class LinearMaterial:
    def Conductivity(self, temperature):
        return np.full_like(temperature, SIGMA)

    def Reluctivity(self, temperature, amplitude):
        value = np.full_like(amplitude, 1 / (MU0 * MU_R))
        return value, value


def _ring_coefficient(radius, height):
    angle = 2 * np.pi * np.arange(720) / 720
    vertices = np.column_stack((radius * np.cos(angle), radius * np.sin(angle),
                                np.full_like(angle, height)))
    position = ng.CF((ng.x, ng.y, ng.z))
    h = a = ng.CF((0., 0., 0.))
    for start, end in zip(vertices, np.roll(vertices, -1, axis=0)):
        u, v = position - ng.CF(tuple(start)), position - ng.CF(tuple(end))
        nu, nv = ng.sqrt(u * u), ng.sqrt(v * v)
        length = float(np.linalg.norm(end - start))
        h += ng.Cross(u, v) * ((nu + nv) / (4 * np.pi * nu * nv * (nu * nv + u * v)))
        a += ng.CF(tuple((end - start) / length)) * (
            MU0 / (4 * np.pi) * ng.log((nu + nv + length) / (nu + nv - length)))
    return h.Compile(), a.Compile()


def _radial_coefficient(function, radius):
    nodes = np.cos(np.pi * (np.arange(24) + .5) / 24)
    pieces = np.linspace(INNER, OUTER, 7)
    result = None
    for low, high in reversed(list(zip(pieces, pieces[1:]))):
        radii = low + .5 * (nodes + 1) * (high - low)
        coefficients = np.polynomial.Polynomial.fit(nodes, function(radii), 18).convert().coef
        local = (2 * radius - low - high) / (high - low)
        polynomial = complex(coefficients[-1])
        for coefficient in coefficients[-2::-1]:
            polynomial = complex(coefficient) + local * polynomial
        result = polynomial if result is None else ng.IfPos(high - radius, polynomial, result)
    return result


def Run(mode, order, *, moved=False):
    omega = 2 * np.pi * FREQUENCY
    axial_wave = np.pi / (2 * HALF_LENGTH) if mode == 0 else 0.
    radial_wave = np.sqrt(axial_wave**2 + 1j * omega * MU0 * MU_R * SIGMA)
    normalization = 1e-3 / iv(1, radial_wave * OUTER)
    reflection = 0.5 * iv(1, radial_wave * INNER) / kv(1, radial_wave * INNER)

    def radial(r):
        return normalization * (iv(1, radial_wave * r) + reflection * kv(1, radial_wave * r))

    def derivative(r):
        return normalization * radial_wave * (
            ivp(1, radial_wave * r) + reflection * kvp(1, radial_wave * r))

    # Both modes integrate to 2*pi*HALF_LENGTH over angle and height.
    exact = SIGMA * omega**2 * np.pi * HALF_LENGTH * quad(
        lambda r: abs(radial(r))**2 * r, INNER, OUTER, epsabs=0, epsrel=1e-11)[0]
    corners = np.array([(INNER, -HALF_LENGTH), (OUTER, -HALF_LENGTH),
                        (OUTER, HALF_LENGTH), (INNER, HALF_LENGTH)])
    spacing = .005 if mode == 1 else .008
    layers = [.00015, .00025, .00045, .00075, .0012] if mode == 1 else [.0003, .0006, .0012]
    meridian = np.vstack([
        np.linspace(a, b, max(1, round(np.linalg.norm(b-a) / spacing)), endpoint=False)
        for a, b in zip(corners, np.roll(corners, -1, axis=0))
    ])
    mesh = RevolveLayeredMesh(meridian, layers, 1.3 * spacing, 8, curve_order=5)
    region = mesh.Boundaries("rotation_section|surface")
    rule = ng.comp.IntegrationRuleSpaceSurface(mesh, order=2*order + 2, definedon=region)
    vectors = ng.VectorValued(rule, dim=3)

    def sample(cf):
        gf = ng.GridFunction(vectors)
        gf.Interpolate(cf, definedon=region)
        return gf.vec.FV().NumPy().reshape(3, -1).T.copy()

    points = sample(ng.CF((ng.x, ng.y, ng.z)))
    x, y, z = points.T
    r = np.hypot(x, y)
    c, s = x/r, y/r
    zero = np.zeros_like(r)
    if mode == 0:
        br = axial_wave * radial(r) * np.sin(axial_wave*z)
        bz = (radial(r)/r + derivative(r)) * np.cos(axial_wave*z)
        b = np.column_stack((c*br, s*br, bz))
    else:
        br, bp = -radial(r)*s/r, -derivative(r)*c
        b = np.column_stack((c*br-s*bp, s*br+c*bp, zero))

    nz = sample(ng.specialcf.normal(3))[:, 2]
    normal = np.where((abs(nz) > .5)[:, None],
                      np.column_stack((zero, zero, np.sign(nz))),
                      np.column_stack((c, s, zero)) * np.where(r > .021, 1., -1.)[:, None])
    h = b / (MU0 * MU_R)
    h += (MU_R - 1) * np.sum(h * normal, axis=1)[:, None] * normal
    radius = ng.sqrt(ng.x**2 + ng.y**2)
    cosine, sine = ng.x / radius, ng.y / radius
    profile = _radial_coefficient(radial, radius)
    slope = _radial_coefficient(derivative, radius)
    if mode == 0:
        axial = ng.cos(axial_wave * ng.z)
        ar = profile * axial
        br = axial_wave * profile * ng.sin(axial_wave * ng.z)
        bz = (profile / radius + slope) * axial
        field_a = ng.CF((-sine * ar, cosine * ar, 0.))
        field_b = ng.CF((cosine * br, sine * br, bz))
    else:
        br, bp = -profile * sine / radius, -slope * cosine
        field_a = ng.CF((0., 0., profile * cosine))
        field_b = ng.CF((cosine * br - sine * bp, sine * br + cosine * bp, 0.))
    normal_cf = ng.specialcf.normal(3)
    field_h = (field_b + (MU_R - 1) * (field_b * normal_cf) * normal_cf) / (MU0 * MU_R)
    reaction_h, reaction_a = _ring_coefficient(.021, .004)
    current = (.03 + .02j) * abs(h).max()
    loop_h, loop_a = _ring_coefficient(.022 if moved else .020, .003 if moved else 0.)
    source = VolumeFEMBEMSource(
        mesh, LinearMaterial(), FREQUENCY, field_h - current * reaction_h,
        field_a - current * reaction_a, loop_h=loop_h,
        loop_a=loop_a, planes=8, order=order)
    source.Update(20.)
    return dict(mode=mode, order=order, moved=moved, expected_W=exact, power_W=source.power,
                relative_error=source.power / exact - 1, dofs=source.boundary.volume.ndof,
                **source.update_work)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", type=int, choices=(0, 1))
    parser.add_argument("order", type=int, choices=(1, 2, 3))
    parser.add_argument("--moved", action="store_true")
    args = parser.parse_args()
    ng.SetNumThreads(2)
    with ng.TaskManager():
        result = Run(args.mode, args.order, moved=args.moved)
    print(json.dumps(result))
    if args.order == 3 and abs(result["relative_error"]) > .001:
        raise SystemExit("Manufactured loss exceeds the 0.1% analytical criterion")
