"""radia.planar_charges -- shared 2D planar exterior field + Maxwell torque.

Method-agnostic postprocessing for planar (per-unit-length) magnetostatics: given ANY 2D mesh and a
per-element magnetization ``M_elem`` (nEl, 2), evaluate the exterior field and the Maxwell-stress
torque.  Used by the HDiv-VIM planar layer and dense planar helpers; they produce a per-element M, so
the exterior field is the field of that
magnetization = its M.n equivalent bound charge on the element edges (log kernel -ln(r)/(2 pi)).

The hot loops (charge-cloud field, circle torque integral) are C++
(radia._radia_pybind._planar_charge_field / _planar_maxwell_torque); this module builds the M.n
cloud and calls them.

For planar sources, use radia.MagnetizationSource, radia.Field, radia.Force and radia.Torque.
"""
from __future__ import annotations

import numpy as np
import ngsolve as ng

import radia._radia_pybind as _rp

from radia import MU0 as _MU0


class Circle:
    """An integration contour in the xy plane."""

    def __init__(self, center, radius):
        center = tuple(float(value) for value in center)
        radius = float(radius)
        if len(center) != 2 or not all(np.isfinite(center)):
            raise ValueError("Circle center requires two finite coordinates")
        if not np.isfinite(radius) or radius <= 0.0:
            raise ValueError("Circle radius must be finite and positive")
        self.center = center
        self.radius = radius


def _circle_stress(integrate, source, surface, *, time_average=False):
    import radia
    from radia.soft_iron import SoftIron
    if not isinstance(surface, Circle):
        raise NotImplementedError("Planar stress integration requires a Circle")
    if isinstance(source, SoftIron) and source._dimension == 2:
        if source.result is None:
            raise ValueError("Solve SoftIron before integrating Maxwell stress")
        if source.result.get("body") is None and not source._planar_sources and not time_average:
            return integrate(source._mesh, source.result["M"], surface.radius,
                             H_ext=source._planar_applied_field, center=surface.center)
    elif not isinstance(source, radia.MagnetizationSource) or source.mesh.dim != 2:
        raise NotImplementedError("Circle stress requires a solved planar body or planar magnetization")

    angles = np.linspace(0.0, 2.0 * np.pi, 1440, endpoint=False)
    normals = np.column_stack((np.cos(angles), np.sin(angles)))
    offsets = surface.radius * normals
    H = radia.Field(source, "h", offsets + surface.center)
    if np.iscomplexobj(H) and not time_average:
        raise ValueError("Phasor stress requires time_average=True")
    conjugate = H.conj()
    normal_field = np.einsum("ij,ij->i", conjugate, normals)
    intensity = np.einsum("ij,ij->i", H, conjugate)
    traction = (H * normal_field[:, None] - 0.5 * intensity[:, None] * normals).real
    weight = radia.MU0 * 2.0 * np.pi * surface.radius / len(angles)
    if time_average:
        weight *= 0.5
    if integrate is _maxwell_force:
        return weight * traction.sum(axis=0)
    return float(weight * np.sum(offsets[:, 0] * traction[:, 1] - offsets[:, 1] * traction[:, 0]))


def _gauss01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w          # nodes on [0,1], weights sum to 1


def _mn_edge_cloud(mesh, M_elem, ngauss=4):
    """Build the M.n equivalent bound-charge cloud of a per-element magnetization.

    For each element (CCW), each edge carries a uniform line charge density lambda = M_elem . n_out;
    sampled at ``ngauss`` Gauss points -> point charges Q_a = lambda * L * w_a at X_a.  Internal
    edges get contributions from both adjacent elements (M_k - M_k').n, handled by superposition.

    Returns (Xq (nq,2), Q (nq,)).
    """
    if mesh.dim != 2:
        raise ValueError("planar_charges: mesh.dim must be 2 (got %d)" % mesh.dim)
    M_elem = np.asarray(M_elem)                    # keep dtype (real, or complex phasor for eddy)
    pts = np.array([list(mesh[v].point)[:2] for v in mesh.vertices])
    tg, wg = _gauss01(ngauss)
    Xs, Qs = [], []
    for el in mesh.Elements(ng.VOL):
        k = el.nr
        V = pts[[v.nr for v in el.vertices]]
        x, y = V[:, 0], V[:, 1]
        A2 = np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
        if A2 < 0:
            V = V[::-1]
        c = V.mean(axis=0)                    # vertex centroid is enough for the outward-normal test
        Mk = M_elem[k]
        nv = len(V)
        for i in range(nv):
            P0 = V[i]; P1 = V[(i + 1) % nv]
            t = P1 - P0; L = np.hypot(t[0], t[1]); th = t / L
            nout = np.array([th[1], -th[0]])
            mid = 0.5 * (P0 + P1)
            if nout @ (mid - c) < 0:
                nout = -nout
            lam = Mk @ nout                   # uniform line-charge density (real, or complex phasor)
            X = P0[None, :] + tg[:, None] * (P1 - P0)[None, :]     # (ngauss, 2)
            Xs.append(X)
            Qs.append(lam * L * wg)
    return np.vstack(Xs), np.concatenate(Qs)


def _charge_field(Xq, Q, P):
    """H at points P (n,2) from a point-charge cloud (Xq (nq,2), Q (nq,)).  C++ hot loop."""
    P = np.ascontiguousarray(np.asarray(P, float).reshape(-1, 2))
    return _rp._planar_charge_field(np.ascontiguousarray(Xq, float),
                                 np.ascontiguousarray(Q, float), P)


def _charge_field_coefficient(Xq, Q):
    """The 2D charge-cloud H field as an NGSolve CoefficientFunction (the CF twin of _charge_field):
        H(x,y) = (1/2 pi) sum_q Q_q (r - r_q) / |r - r_q|^2.
    For the HDiv-VIM, whose applied field is projected onto H(div) from a CF.  A big sum over charges
    -- keep the cloud modest."""
    Xq = np.ascontiguousarray(np.asarray(Xq, float).reshape(-1, 2))
    Q = np.asarray(Q, float).ravel()
    Hx = ng.CF(0.0)
    Hy = ng.CF(0.0)
    inv2pi = 1.0 / (2.0 * np.pi)
    for i in range(len(Q)):
        dx = ng.x - float(Xq[i, 0])
        dy = ng.y - float(Xq[i, 1])
        c = float(Q[i]) * inv2pi / (dx * dx + dy * dy)
        Hx = Hx + c * dx
        Hy = Hy + c * dy
    return ng.CF((Hx, Hy))


def _charge_az_coefficient(positions, charges):
    """Represent the planar charge cloud's A_z with the atan2 branch convention."""
    complex_field = np.iscomplexobj(charges)
    potential = ng.CF(0j if complex_field else 0.0)
    scale = _MU0 / (2.0 * np.pi)
    scalar = complex if complex_field else float
    for (xq, yq), charge in zip(positions, charges, strict=True):
        potential = potential + scalar(charge) * scale * ng.atan2(ng.y - float(yq), ng.x - float(xq))
    return potential


def _magnet_field_coefficient(magnets, ngauss=4):
    """Combined H CoefficientFunction of PERMANENT-MAGNET bodies [(mesh, M_fixed), ...] -- the CF
    the HDiv-VIM adds to its applied field."""
    Xs, Qs = [], []
    for mesh, M in magnets:
        X, Q = _mn_edge_cloud(mesh, M, ngauss)
        Xs.append(X); Qs.append(Q)
    return _charge_field_coefficient(np.vstack(Xs), np.concatenate(Qs))


def _maxwell_torque(mesh, M_elem, Rc, H_ext=(0.0, 0.0), center=(0.0, 0.0), n=1440, ngauss=4):
    """Maxwell-stress torque per unit length about ``center`` on a circle of radius Rc in air, for
    the magnetization M_elem on ``mesh`` in a UNIFORM applied field H_ext.  The reluctance/alignment
    torque = mu0 A (M x H0); Rc must enclose the body and lie in air."""
    Xq, Q = _mn_edge_cloud(mesh, M_elem, ngauss)
    return _rp._planar_maxwell_torque(
        np.ascontiguousarray(Xq, float), np.ascontiguousarray(Q, float),
        float(Rc), float(center[0]), float(center[1]), int(n),
        float(H_ext[0]), float(H_ext[1]),
    )


# ---- Maxwell-stress FORCE (maglev levitation / actuator) -----------------------------------------

def _maxwell_force_cloud(Xq, Q, Rc, H_ext=(0.0, 0.0), center=(0.0, 0.0), n=1440):
    """Force per unit length (Fx,Fy) on a circle Rc in air from a cloud + uniform applied H_ext.
    A uniform field gives ~0 net force; CONCATENATE several bodies' clouds (with the circle
    enclosing ONE) for the inter-body force."""
    return np.asarray(_rp._planar_maxwell_force(
        np.ascontiguousarray(Xq, float), np.ascontiguousarray(Q, float),
        float(Rc), float(center[0]), float(center[1]), int(n),
        float(H_ext[0]), float(H_ext[1])), float)


def _maxwell_force(mesh, M_elem, Rc, H_ext=(0.0, 0.0), center=(0.0, 0.0), n=1440, ngauss=4):
    """Maxwell-stress force per unit length (Fx,Fy) on a circle Rc (air, enclosing the body) for the
    magnetization M_elem in a UNIFORM applied field.  NOTE a uniform field exerts ZERO net force
    (only torque)."""
    Xq, Q = _mn_edge_cloud(mesh, M_elem, ngauss)
    return _maxwell_force_cloud(Xq, Q, Rc, H_ext=H_ext, center=center, n=n)


# ---- out-of-plane vector potential A_z (for the reduced-FEM eddy / maglev coupling) --------------

def _charge_az(Xq, Q, P):
    """A_z at points P (n,2) from a point-charge cloud: A_z = mu0/(2pi) sum Q atan2(dy,dx).  C++."""
    P = np.ascontiguousarray(np.asarray(P, float).reshape(-1, 2))
    return _rp._planar_charge_az(np.ascontiguousarray(Xq, float), np.ascontiguousarray(Q, float), P)
