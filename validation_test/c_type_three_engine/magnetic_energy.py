"""Common physical-volume energy quadrature for current-excited comparisons.

This is a diagnostic, not a solver objective. An explicit Kelvin map includes
the exterior; without it the result is a finite-domain partial integral.
Permanent magnets, hysteresis and anisotropy need different energy contracts.
"""
from __future__ import annotations

from radia._region_names import exact_keys

import radia
import hashlib
import json
import numpy as np

MU0 = 4e-7 * np.pi


def _table_energies(law, b, h):
    """W(B) and W'(H) of one [H, B] table for whole arrays; same law and same results as the scalar production functions."""
    from radia.bh_law import MonotoneBHPiecewiseCubicHermiteInterpolator
    curve = MonotoneBHPiecewiseCubicHermiteInterpolator(law[:, 0], law[:, 1], extrapolate=False)
    slope, primitive = curve.derivative(), curve.antiderivative()
    h_max, b_max = law[-1]
    base, top = float(primitive(0.)), float(primitive(h_max) - primitive(0.))

    def coenergy(x):
        over = np.maximum(x - h_max, 0.)
        return np.where(x <= h_max, primitive(np.minimum(x, h_max)) - base, top + b_max * over + MU0 * over**2 / 2)

    # H(B): Newton on the monotone cubic, kept inside the knot interval by bisection.
    inside = b <= b_max
    target = np.minimum(b, b_max)
    k = np.clip(np.searchsorted(law[:, 1], target, side="right") - 1, 0, len(law) - 2)
    low, high = law[k, 0].copy(), law[k + 1, 0].copy()
    x = low + (high - low) * (target - law[k, 1]) / (law[k + 1, 1] - law[k, 1])
    for _ in range(80):
        r = curve(x) - target
        high, low = np.where(r > 0, x, high), np.where(r > 0, low, x)
        step = x - r / np.maximum(slope(x), MU0 * 1e-6)
        new = np.where((step > low) & (step < high), step, (low + high) / 2)
        done = np.abs(new - x) <= 1e-13 * h_max + 1e-14 * x
        x = np.where(np.abs(r) <= 1e-15 * b_max, x, new)
        if np.all(done | (np.abs(r) <= 1e-15 * b_max)):
            break
    if np.abs(curve(x) - target).max(initial=0.) > 1e-12 * b_max:
        raise RuntimeError("inverse of the B(H) table did not converge")
    hb = np.where(inside, x, h_max + (b - b_max) / MU0)
    return hb * b - coenergy(hb), coenergy(h)


def integrate_energy(B, H, weights, regions, laws):
    """Integrate independent W(B) and W'(H) with the same material law.

    ``laws`` maps material labels to relative permeability or [H,B] tables.
    A nonzero Fenchel gap measures constitutive inconsistency; we never force
    W+W'=H.B by constructing one observable from the other returned field.
    """
    B, H = np.asarray(B), np.asarray(H)
    w = np.asarray(weights, dtype=float)
    labels = np.asarray(regions)
    if (np.iscomplexobj(B) or np.iscomplexobj(H) or B.shape != H.shape
            or B.shape != (len(w), 3) or labels.shape != w.shape
            or not len(w) or not np.isfinite(B).all() or not np.isfinite(H).all()
            or not np.isfinite(w).all() or np.any(w <= 0)):
        raise ValueError("finite real B/H vectors and positive physical volume weights required")
    if set(labels) - set(laws):
        raise ValueError("missing material energy law")
    b, h = np.linalg.norm(B, axis=1), np.linalg.norm(H, axis=1)
    rows = {}
    for label in sorted(set(labels)):
        take = labels == label
        law = np.asarray(laws[label], dtype=float)
        if law.ndim == 0:
            if not np.isfinite(law) or law <= 0:
                raise ValueError("relative permeability must be positive")
            mu = MU0 * float(law)
            energy, coenergy = b[take]**2 / (2 * mu), mu * h[take]**2 / 2
        else:
            if (law.ndim != 2 or law.shape[1] != 2 or len(law) < 2
                    or not np.isfinite(law).all() or np.any(law[0] != 0)
                    or np.any(np.diff(law, axis=0) <= 0)):
                raise ValueError("single-valued strictly increasing [H,B] table from (0,0) required")
            energy, coenergy = _table_energies(law, b[take], h[take])
        hb_density = np.einsum("ij,ij->i", H[take], B[take])
        rows[str(label)] = {
            "volume_m3": float(w[take].sum()),
            "energy_J": float(w[take] @ energy),
            "coenergy_J": float(w[take] @ coenergy),
            "H_dot_B_J": float(w[take] @ hb_density),
            "fenchel_gap_J": float(w[take] @ (energy + coenergy - hb_density)),
        }
    return {"regions": rows, **{
        key: sum(row[key] for row in rows.values())
        for key in ("volume_m3", "energy_J", "coenergy_J", "H_dot_B_J", "fenchel_gap_J")
    }}


def integrate_energy_density(B, H, regions, laws):
    """w(B) + w*(H) - B.H at every point (J/m3), for the location of the bracket width."""
    b, h = np.linalg.norm(B, axis=1), np.linalg.norm(H, axis=1)
    out = -np.einsum("ij,ij->i", H, B)
    for label in set(regions):
        take, law = regions == label, np.asarray(laws[label], dtype=float)
        if law.ndim == 0:
            out[take] += b[take]**2 / (2 * MU0 * float(law)) + MU0 * float(law) * h[take]**2 / 2
        else:
            out[take] += sum(_table_energies(law, b[take], h[take]))
    return out


def compare_energy(records):
    """Report scalar ordering without asserting a variational bound."""
    names = ("hdiv_mmm", "reduced_a", "mixed_total_reduced_omega")
    if set(records) != set(names):
        raise ValueError("three converged energy records required")
    contracts = [records[n]["contract"] for n in names]
    if any(c != contracts[0] for c in contracts[1:]):
        raise ValueError("energy quadrature/material/domain contracts differ")
    out = {"contract": contracts[0], "ordering_is_bound": False}
    for key in ("energy_J", "coenergy_J"):
        values = np.array([records[n][key] for n in names], dtype=float)
        if not np.isfinite(values).all():
            raise ValueError("non-finite energy")
        scale = max(float(np.max(np.abs(values))), np.finfo(float).tiny)
        out[key] = {"values": dict(zip(names, values.tolist())),
                    "relative_spread": float(np.ptp(values) / scale),
                    "hdiv_between": bool(min(values[1:]) <= values[0] <= max(values[1:]))}
    return out


class PhysicalVolumeEnergy:
    """Common FEM quadrature with an optional physical exterior pullback."""
    def __init__(self, mesh, bh_table, order, *, iron="iron", exterior="kelvin",
                 kelvin_center=None, kelvin_radius=None, physical_center=(0., 0., 0.)):
        import ngsolve as ng
        from ngsolve.comp import IntegrationRuleSpace
        if type(order) is not int or order < 1:
            raise ValueError("positive integration order required")
        names = tuple(mesh.GetMaterials())
        if set(names) - {iron, exterior, "air"}:
            raise ValueError("energy observer supports only iron/air/Kelvin current-excited meshes")
        with ng.TaskManager():
            space = IntegrationRuleSpace(mesh, order=order)
            rule = ng.dx(intrules=space.GetIntegrationRules())
            weight = ng.LinearForm(space)
            weight += space.TestFunction() * rule
            weight.Assemble()
            coords = ng.GridFunction(ng.VectorValued(space, dim=3))
            coords.Interpolate(ng.CF((ng.x, ng.y, ng.z)))
            ids = ng.GridFunction(space)
            ids.Interpolate(mesh.MaterialCF(exact_keys({name: i for i, name in enumerate(names)})))
        labels = np.array(names)[np.rint(ids.vec.FV().NumPy()).astype(int)]
        include_exterior = kelvin_center is not None and kelvin_radius is not None
        if (kelvin_center is None) != (kelvin_radius is None):
            raise ValueError("Kelvin centre and radius must be supplied together")
        if include_exterior and exterior not in names:
            raise ValueError("explicit exterior map requires a Kelvin mesh region")
        keep = np.ones(len(labels), dtype=bool) if include_exterior else labels != exterior
        self.computational_points = coords.vec.FV().NumPy().reshape(3, space.ndof).T[keep].copy()
        self.points = self.computational_points.copy()
        self.weights = weight.vec.FV().NumPy()[keep].copy()
        self.regions = labels[keep]
        self.exterior = self.regions == exterior
        self.kelvin_center = kelvin_center
        self.kelvin_radius = kelvin_radius
        self.physical_center = physical_center
        if include_exterior:
            from radia.kelvin_source import KelvinComputationalToPhysical
            if not np.isfinite(kelvin_radius) or kelvin_radius <= 0:
                raise ValueError("positive Kelvin radius required")
            delta = self.points[self.exterior] - np.asarray(kelvin_center)
            rho = np.linalg.norm(delta, axis=1)
            if np.any(rho <= 0) or np.any(rho > kelvin_radius*(1+1e-10)):
                raise ValueError(f"Kelvin quadrature radii [{rho.min()}, {rho.max()}] outside (0, {kelvin_radius}]")
            self.points[self.exterior] = KelvinComputationalToPhysical(
                self.points[self.exterior], kelvin_center, physical_center, kelvin_radius)
            self.weights[self.exterior] *= (kelvin_radius / rho)**6
        self.iron = iron
        self.laws = {iron: np.asarray(bh_table).tolist(), "air": 1.0, exterior: 1.0}
        digest = hashlib.sha256()
        for array in (self.points, self.weights):
            digest.update(np.asarray(array, dtype="<f8").tobytes())
        digest.update(json.dumps(self.regions.tolist()).encode())
        self.contract = {
            "schema": "radia.validation.physical-volume-energy.v1",
            "scope": ("physical_and_kelvin_exterior" if np.any(labels != exterior) else "kelvin_exterior_only")
                     if include_exterior else "physical_mesh_volume_only",
            "all_space_energy": bool(include_exterior and np.any(labels != exterior)),
            "quadrature_convergence_verified": False,
            "excluded": ([] if np.any(labels != exterior) else ["physical_interior"])
                        if include_exterior else [exterior, "exterior_tail"],
            "kelvin_center_m": list(kelvin_center) if include_exterior else None,
            "physical_center_m": list(physical_center), "kelvin_radius_m": kelvin_radius,
            "quadrature_order": order,
            "quadrature_sha256": digest.hexdigest(), "points": len(self.points),
            "laws": self.laws, "law_interpolation": "pchip_with_vacuum_slope_tail",
        }

    def _record(self, B, H):
        return {"contract": self.contract, **integrate_energy(
            B, H, self.weights, self.regions, self.laws)}

    def coil_b(self, coil):
        """Coil B at every quadrature point, computed once per coil and shared by all routes.

        Inside: at the computational points (the physical region is not
        mapped).  Kelvin exterior: at the physical points.  The Biot-Savart
        kernel costs ~65 us per point (C-type: 8e6 points), so it runs once,
        in a batch, under the NGSolve TaskManager.
        """
        import ngsolve as ng
        import radia
        cache = self.__dict__.setdefault("_coil_b", {})
        if coil not in cache:
            b = np.empty((len(self.points), 3))
            inside = ~self.exterior
            with ng.TaskManager():
                b[inside] = np.asarray(radia.Field(coil, "b", self.computational_points[inside]))
                if np.any(self.exterior):
                    b[self.exterior] = np.asarray(radia.Field(coil, "b", self.points[self.exterior]))
            cache[coil] = b
        return cache[coil]

    def fem(self, mesh, B, H):
        if np.any(self.exterior):
            raise ValueError("choose the formulation-specific exterior field adapter")
        mapped = mesh(*self.points.T)
        return self._record(np.asarray(B(mapped)), np.asarray(H(mapped)))

    def _exterior_form(self, values, form):
        from radia.kelvin_source import KelvinSolutionToPhysical
        return KelvinSolutionToPhysical(
            values, self.points[self.exterior], kelvin_center=self.kelvin_center,
            physical_center=self.physical_center, radius=self.kelvin_radius, form=form)

    def omega(self, mesh, B, H, *, reduced=None):
        """``reduced=(material, coil, reaction_H)`` splits the reduced region.

        There ``H = H_coil + reaction_H`` and ``B = mu0 H``, with the coil field
        from coil_b (shared with the other routes); evaluating ``H``/``B``
        there runs the Biot-Savart coefficient point by point, twice (C-type
        coarse level: hours).  A sample of the split field is checked against
        ``H`` itself, so a wrong split cannot pass silently.
        """
        import ngsolve as ng
        with ng.TaskManager():  # the observer runs outside the solver's TaskManager
            if reduced is None:
                mapped = mesh(*self.computational_points.T)
                b, h = np.asarray(B(mapped)).copy(), np.asarray(H(mapped)).copy()
            else:
                material, coil, reaction = reduced[:3]      # the potentials serve the coenergy bracket only
                split = self.regions == material
                if np.any(split & self.exterior):
                    raise ValueError("the reduced region must not be the Kelvin exterior")
                b = np.empty((len(self.points), 3))
                h = np.empty((len(self.points), 3))
                rest = ~split
                if np.any(rest):
                    mapped = mesh(*self.computational_points[rest].T)
                    b[rest], h[rest] = np.asarray(B(mapped)), np.asarray(H(mapped))
                points = self.computational_points[split]
                mapped = mesh(*points.T)
                h[split] = self.coil_b(coil)[split] / MU0 + np.asarray(reaction(mapped))
                b[split] = MU0 * h[split]
                sample = np.flatnonzero(split)[:: max(1, int(split.sum()) // 200)]
                direct = np.asarray(H(mesh(*self.computational_points[sample].T)))
                error = np.abs(direct - h[sample]).max() / max(np.abs(direct).max(), 1e-30)
                if not error <= 1e-8:
                    raise RuntimeError(f"reduced-region split H differs from H by {error:.3e}")
            if np.any(self.exterior):
                b[self.exterior] = self._exterior_form(b[self.exterior], "flux_density")
                h[self.exterior] = self._exterior_form(h[self.exterior], "field_strength")
            return self._record(b, h)

    def reduced_a(self, solver, coil):
        """B = B_coil + curl A_r; H from the solver's own constitutive law.

        Evaluating the solver's B/H coefficient functions runs the coil
        Biot-Savart coefficient point by point (C-type coarse level: 82 min).
        Outside iron and the Kelvin exterior H = B/mu0, so B there is split
        into the coil_b term plus the reaction curl; iron
        points keep the solver's B and H.  A sample of the split B is checked
        against the solver's B, so a wrong split cannot pass silently.
        """
        import ngsolve as ng
        with ng.TaskManager():  # the observer runs outside the solver's TaskManager
            curl_a = ng.curl(solver.GetVectorPotential())
            b = np.empty((len(self.points), 3))
            h = np.empty((len(self.points), 3))
            iron = self.regions == self.iron
            if np.any(iron):
                mapped = solver.mesh(*self.computational_points[iron].T)
                b[iron] = np.asarray(solver.GetFluxDensity()(mapped))
                h[iron] = np.asarray(solver.GetFieldStrength()(mapped))
            air = ~iron & ~self.exterior
            if np.any(air):
                points = self.computational_points[air]
                b[air] = self.coil_b(coil)[air] + np.asarray(curl_a(solver.mesh(*points.T)))
                h[air] = b[air] / MU0
                sample = np.flatnonzero(air)[:: max(1, int(air.sum()) // 200)]
                direct = np.asarray(solver.GetFluxDensity()(solver.mesh(*self.computational_points[sample].T)))
                error = np.abs(direct - b[sample]).max() / max(np.abs(direct).max(), 1e-30)
                if not error <= 1e-8:
                    raise RuntimeError(f"split B differs from the solver B by {error:.3e}")
            if np.any(self.exterior):
                # Only the reaction curl is in the Kelvin frame. Add the actual
                # source at physical exterior points after transforming it.
                reaction = np.asarray(curl_a(solver.mesh(*self.computational_points[self.exterior].T)))
                b[self.exterior] = self._exterior_form(reaction, "flux_density")
                b[self.exterior] += self.coil_b(coil)[self.exterior]
                h[self.exterior] = b[self.exterior] / MU0
            return self._record(b, h)

    def hdiv(self, result, coil):
        import ngsolve as ng
        import radia
        from radia import vim
        if result.get("image") is not None:
            raise ValueError("energy observation of image-reduced iron needs explicit material mapping")
        with ng.TaskManager():
            H = np.asarray(radia.Field(result, "h", self.points, algorithm="direct"))
        H += np.asarray(radia.Field(coil, "h", self.points))
        B = MU0 * H
        selected = self.regions == self.iron
        gf = result["gfM"]
        B[selected] += MU0 * np.asarray(gf(gf.space.mesh(*self.points[selected].T)))
        return self._record(B, H)


class CoenergyBracket:
    """Lower and upper bound of the coenergy from a reduced-A and a mixed-Omega solution on one Kelvin mesh.

    With H_s the coil field in vacuum, U = int mu0 H_s^2 / 2 over all space (``source_energy``), b = curl A_r and
    h = -grad phi the reaction parts:

    lower = int H_s.B_A - W(B_A)           (source work minus stored energy; int H_s.B_A = int J.A)
          = U - int_air,exterior b^2 / (2 mu0) + int_iron [H_s.B_A - w(B_A) - mu0 H_s^2 / 2]
    width = int w(B_A) + w*(H_Omega) - B_A.H_Omega,   in air and exterior int (b - mu0 h)^2 / (2 mu0)
    upper = lower + width

    The upper value is a bound only if H_Omega - H_s is one global gradient. The solved -grad phi_t meets the tangential
    H_s of the air at the iron faces only up to the source projection, so ``omega`` first equilibrates the field: the iron
    potential becomes phi_t - Phi_p (Phi_p: projection of the coil field in the iron, grad Phi_p ~ -H_s, of order
    ``source_order``), and the harmonic lift zeta carries the remaining jump into the air, where high permeability does
    not amplify it. The bound holds for every order; the order only sets its tightness. The solved fields do not change.
    ``width_unequilibrated_J`` keeps the width of the solved H_Omega for comparison; it is not a bound.

    The coil field cancels from both outside the iron, so only the iron needs it and U is one number per coil, shared by
    every mesh. The width is never negative by construction. ``direct_upper`` integrates w*(H_Omega) with the coil field
    everywhere; upper - direct_upper is the orthogonality defect int B_A.(H_s - H_Omega), which contains the seam of the
    curved Kelvin sphere and the quadrature error.

    The Omega route must use the exact exterior source, so that phi in the exterior is the reaction potential.
    Pass the object as ``energy_observer`` to solve_reduced_a, then solve_omega.
    """

    def __init__(self, mesh, law, order, *, kelvin_center, kelvin_radius, iron="iron", exterior="kelvin", source_order=3):
        import ngsolve as ng
        if type(source_order) is not int or source_order < 1 or order < 2 * source_order - 2:
            raise ValueError("source_order must be a positive integer with 2 * source_order - 2 <= quadrature order")
        self.source_order = source_order
        from radia.kelvin_source import KelvinComputationalToPhysical
        if set(mesh.GetMaterials()) != {iron, "air", exterior}:
            raise ValueError("the bracket supports iron, air and one Kelvin exterior")
        self.law, self.iron, self.exterior = law, iron, exterior
        self.center, self.radius, self.regions = tuple(kelvin_center), float(kelvin_radius), {}
        materials = np.array([e.mat for e in mesh.Elements(ng.VOL)])
        rule = ng.IntegrationRule(ng.TET, order)
        with ng.TaskManager():
            for name in (iron, "air", exterior):
                mapped = mesh.MapToAllElements({ng.TET: rule}, mesh.Materials(name))
                x = np.array(ng.CF((ng.x, ng.y, ng.z))(mapped))
                jacobian = np.asarray(ng.specialcf.JacobianMatrix(3)(mapped)).reshape(-1, 3, 3)
                elements = np.flatnonzero(materials == name)
                w = np.tile(np.asarray(rule.weights), len(elements)) * np.abs(np.linalg.det(jacobian))
                if name == exterior:
                    rho = np.linalg.norm(x - np.asarray(self.center), axis=1)
                    x = KelvinComputationalToPhysical(x, self.center, (0., 0., 0.), self.radius)
                    w = w * (self.radius / rho)**6
                self.regions[name] = {"points": mapped, "x": x, "w": w, "elements": elements}
        self.contract = {"schema": "radia.validation.coenergy-bracket.v1", "quadrature_order": order,
                         "points": {k: len(r["w"]) for k, r in self.regions.items()},
                         "kelvin_center_m": list(self.center), "kelvin_radius_m": self.radius}

    def _values(self, field, name, form=None):
        import ngsolve as ng
        from radia.kelvin_source import KelvinSolutionToPhysical
        region = self.regions[name]
        with ng.TaskManager():
            values = np.array(field(region["points"]))
        return values if form is None else KelvinSolutionToPhysical(
            values, region["x"], kelvin_center=self.center, physical_center=(0., 0., 0.), radius=self.radius, form=form)

    def coil_b(self, coil, name):
        import ngsolve as ng
        import radia
        region = self.regions[name]
        if "coil_b" not in region:
            with ng.TaskManager():
                region["coil_b"] = np.asarray(radia.Field(coil, "b", region["x"])).reshape(-1, 3)
        return region["coil_b"]

    def source_energy(self, coil):
        return float(sum(r["w"] @ (self.coil_b(coil, k)**2).sum(1) for k, r in self.regions.items()) / (2 * MU0))

    def reduced_a(self, solver, coil):
        import ngsolve as ng
        curl_a = ng.curl(solver.GetVectorPotential())
        self.b = {k: self._values(curl_a, k, "flux_density" if k == self.exterior else None) for k in self.regions}
        b_iron = self.b[self.iron] + self.coil_b(coil, self.iron)
        sample = slice(None, None, max(1, len(b_iron) // 200))
        x = self.regions[self.iron]["x"][sample]
        with ng.TaskManager():
            direct = np.asarray(solver.GetFluxDensity()(solver.mesh(*x.T)))
        error = np.abs(direct - b_iron[sample]).max() / np.abs(direct).max()
        if not error <= 1e-8:
            raise RuntimeError(f"coil plus reaction B differs from the solver B by {error:.3e}")
        self.b[self.iron] = b_iron
        h_s, w = self.coil_b(coil, self.iron) / MU0, self.regions[self.iron]["w"]
        magnitude = np.linalg.norm(b_iron, axis=1)
        stored = _table_energies(np.asarray(self.law, dtype=float), magnitude, np.zeros_like(magnitude))[0] \
            if np.ndim(self.law) else magnitude**2 / (2 * MU0 * float(self.law))
        reaction = {k: -float(self.regions[k]["w"] @ (self.b[k]**2).sum(1)) / (2 * MU0) for k in ("air", self.exterior)}
        reaction[self.iron] = float(w @ ((h_s * b_iron).sum(1) - stored - MU0 * (h_s**2).sum(1) / 2))
        return {"contract": self.contract, "lower_minus_source_J": sum(reaction.values()), "regions_J": reaction}

    def _equilibrate(self, mesh, coil, phi_t, phi_r, interface="iron_air_interface", seam="kelvin_int"):
        """Phi_p in the iron and zeta in the air, with phi_t - Phi_p - const = phi_r + zeta on the iron faces, zeta = 0 on the seam."""
        import ngsolve as ng
        import ngsolve.krylovspace
        import radia

        def solve(form, rhs, tolerance):
            pre = ng.Preconditioner(form, "bddc")
            form.Assemble()
            inverse = ng.krylovspace.CGSolver(form.mat, pre.mat, tol=tolerance, maxiter=400)
            solution = (inverse * rhs(form)).Evaluate()
            if inverse.iterations >= 400:
                raise RuntimeError("the equilibration solve did not converge")
            return solution

        p, faces = self.source_order, mesh.Boundaries(interface)
        with ng.TaskManager():
            iron = mesh.Materials(self.iron)
            space = ng.H1(mesh, order=p, definedon=iron)
            u, v = space.TnT()
            dx = ng.dx(definedon=iron, intrules={ng.TET: ng.IntegrationRule(ng.TET, 2 * p + 2)})
            load = ng.LinearForm(-(radia.FieldCoefficient(coil, "h") * ng.grad(v)) * dx).Assemble()
            source = ng.GridFunction(space)
            source.vec.data = solve(ng.BilinearForm(ng.grad(u) * ng.grad(v) * dx + 1e-6 * u * v * dx), lambda a: load.vec, 1e-8)
            jump = phi_t - source - phi_r
            jump = jump - ng.Integrate(jump * ng.ds(definedon=faces), mesh) / ng.Integrate(ng.CF(1) * ng.ds(definedon=faces), mesh)
            space = ng.H1(mesh, order=max(p, phi_t.space.globalorder, phi_r.space.globalorder), definedon=mesh.Materials("air"),
                          dirichlet=f"{interface}|{seam}")
            lift = ng.GridFunction(space)
            lift.Set(jump, definedon=faces)
            u, v = space.TnT()
            lift.vec.data += solve(ng.BilinearForm(ng.grad(u) * ng.grad(v) * ng.dx(definedon=mesh.Materials("air"))),
                                   lambda a: -(a.mat * lift.vec).Evaluate(), 1e-6)
            rule = {ng.TRIG: ng.IntegrationRule(ng.TRIG, 2 * space.globalorder)}
            on_faces, on_seam = (mesh.MapToAllElements(rule, mesh.Boundaries(name)) for name in (interface, seam))
            scale = np.abs(np.array((phi_t - phi_r)(on_faces))).max()
            error = max(np.abs(np.array((jump - lift)(on_faces))).max(), np.abs(np.array(lift(on_seam))).max()) / scale
        if not error <= 1e-8:
            raise RuntimeError(f"the equilibrated potential is not continuous: relative jump {error:.3e}")
        return ng.grad(source), ng.grad(lift), float(error)

    def omega(self, mesh, B, H, *, reduced):
        material, coil, reaction_h, (phi_t, phi_r) = reduced
        if material != "air":
            raise ValueError("the reduced region must be the air")
        grad_source, grad_lift, discontinuity = self._equilibrate(mesh, coil, phi_t, phi_r)
        h_iron, h_air = self._values(H, self.iron), self._values(reaction_h, "air")
        h_s = self.coil_b(coil, self.iron) / MU0
        defect = h_s + self._values(grad_source, self.iron)
        # The stored exterior unknown is -Omega of the computational frame (twisted 0-form), so H is +grad phi there.
        self.h = {"air": h_air - self._values(grad_lift, "air"), self.iron: h_iron + defect,
                  self.exterior: -self._values(reaction_h, self.exterior, "field_strength")}
        gaps, self.element_gap = {}, np.zeros(sum(len(r["elements"]) for r in self.regions.values()))
        for name, region in self.regions.items():
            if name == self.iron:
                labels = np.full(len(region["w"]), name)
                density = integrate_energy_density(self.b[name], self.h[name], labels, {name: self.law})
            else:
                density = ((self.b[name] - MU0 * self.h[name])**2).sum(1) / (2 * MU0)
            gaps[name] = float(region["w"] @ density)
            self.element_gap[region["elements"]] = (region["w"] * density).reshape(len(region["elements"]), -1).sum(1)
        iron, air = self.regions[self.iron], self.regions["air"]
        solved = (gaps[self.exterior] + float(air["w"] @ ((self.b["air"] - MU0 * h_air)**2).sum(1)) / (2 * MU0)
                  + float(iron["w"] @ integrate_energy_density(
                      self.b[self.iron], h_iron, np.full(len(iron["w"]), self.iron), {self.iron: self.law})))
        norm = lambda values: float(np.sqrt(iron["w"] @ (values**2).sum(1)))
        # int curl A_r . (H_Omega - H_s) over all space vanishes for a divergence-free b and one global potential
        conformity = sum(float(r["w"] @ ((self.b[k] - (self.coil_b(coil, k) if k == self.iron else 0.))
                                         * (self.h[k] - (h_s if k == self.iron else 0.))).sum(1)) for k, r in self.regions.items())
        return {"contract": self.contract, "width_J": sum(gaps.values()), "regions_J": gaps, "width_unequilibrated_J": solved,
                "equilibration": {"source_order": self.source_order, "source_projection_error_rel": norm(defect) / norm(h_s),
                                  "discontinuity_rel": discontinuity, "reaction_orthogonality_J": conformity}}

    def direct_upper(self, coil):
        """int w*(H_Omega) with the coil field at every point, independent of the A route and of U."""
        total = 0.
        for name, region in self.regions.items():
            if name == self.iron:
                size = np.linalg.norm(self.h[name], axis=1)
                density = _table_energies(np.asarray(self.law, dtype=float), np.zeros_like(size), size)[1] \
                    if np.ndim(self.law) else MU0 * float(self.law) * size**2 / 2
            else:
                density = MU0 * ((self.coil_b(coil, name) / MU0 + self.h[name])**2).sum(1) / 2
            total += float(region["w"] @ density)
        return total
