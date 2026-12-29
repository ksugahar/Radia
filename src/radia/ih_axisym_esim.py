"""Coil excitation and thermally dependent meridian ESIM reaction."""

from radia._region_names import exact_pattern

import math
import time

import numpy as np

from radia import ih_thermal
from radia.bem_axisym_sibc import AxisymmetricSIBC
from radia.em_material import CurieScaledBH
from radia.esim_cell_problem import ESIMFiniteSlabSolver
from radia.esim_depth import DepthMesh, TemperatureCellBatch, _aitken_weight
from radia.vol_check import LoadCheckedMesh


def _checked_mesh(path, contract, dimension):
    if contract is None:
        raise ValueError("a mesh label contract is required")
    mesh, report = LoadCheckedMesh(path, contract=contract, strict_labels=True)
    if not report["passed"]:
        raise ValueError(f"check-vol failed for {path}: {report['warnings']}")
    if mesh.dim != dimension:
        raise ValueError(f"expected a {dimension}D .vol: {path}")
    return mesh


def _incident_on_meridian(real_sol, imag_sol, source_vol, source_contract,
                          rz, *, bin_width=None, geometry_tolerance=None,
                          flux_paths=None):
    """Average each signed component of the coil-only complex potential."""
    from ngsolve import GridFunction, H1

    real, imag = [ih_thermal.ReadFieldSidecar(path)
                  for path in (real_sol, imag_sol)]
    for part, component in ((real, "real"), (imag, "imag")):
        if (part is None or part.get("component") != component
                or part.get("geometry") != "3d" or part.get("fes_order") != 1
                or part.get("producer") != "calc_inductance"
                or not part.get("phasor_pair") or part.get("unit") != "A"):
            raise ValueError(f"invalid coil incident-potential {component} sidecar")
    for key in ("phasor_pair", "boundaries", "mesh_sha256", "frequency_Hz"):
        if real.get(key) != imag.get(key):
            raise ValueError(f"incident-potential components disagree on {key}")
    frequency = float(real.get("frequency_Hz", 0))
    if not math.isfinite(frequency) or frequency <= 0:
        raise ValueError("invalid incident frequency")
    mesh = _checked_mesh(source_vol, source_contract, 3)
    points = ih_thermal.MeshVertices(mesh)
    triangles = ih_thermal.BoundaryTriangles(mesh, real["boundaries"])
    field = GridFunction(H1(mesh, order=1))
    values = []
    for path in (real_sol, imag_sol):
        ih_thermal.VerifyFieldPair(
            path, source_vol, mesh, 1,
            quantity=ih_thermal.INCIDENT_POTENTIAL_QUANTITY)
        field.Load(path)
        coefficients = field.vec.FV().NumPy()
        if not np.isfinite(coefficients).all():
            raise ValueError("nonfinite incident-potential coefficient")
        profile = ih_thermal.AxisymmetricSurfaceProfile(
            points, triangles, coefficients[:mesh.nv], bin_width=bin_width,
            axisymmetry_tolerance=geometry_tolerance)
        values.append(profile.Evaluate(rz, what="BEM meridian vertices")[0])
    flux, anchor = None, None
    if flux_paths is not None:
        flux_values = []
        for path, component in zip(flux_paths, ("real", "imag")):
            part = ih_thermal.ReadFieldSidecar(path)
            if (part is None or part.get("unit") != "Wb"
                    or part.get("producer") != "calc_inductance"
                    or part.get("component") != component
                    or any(part.get(key) != real.get(key) for key in
                           ("phasor_pair", "boundaries", "mesh_sha256",
                            "frequency_Hz", "geometry", "fes_order"))):
                raise ValueError("coil-linked flux must match the incident potential")
            if component == "real":
                anchor = part.get("carrier_anchor_rz")
            elif part.get("carrier_anchor_rz") != anchor:
                raise ValueError("coil-linked flux components have different carriers")
            ih_thermal.VerifyFieldPair(path, source_vol, mesh, 1,
                                         quantity=ih_thermal.INCIDENT_FLUX_QUANTITY)
            field.Load(path)
            coefficients = field.vec.FV().NumPy()
            if not np.isfinite(coefficients).all():
                raise ValueError("nonfinite coil-linked flux")
            profile = ih_thermal.AxisymmetricSurfaceProfile(
                points, triangles, coefficients[:mesh.nv], bin_width=bin_width,
                axisymmetry_tolerance=geometry_tolerance)
            flux_values.append(profile.Evaluate(rz, what="BEM meridian vertices")[0])
        flux = flux_values[0] + 1j*flux_values[1]
    return values[0] + 1j * values[1], frequency, flux, anchor


def _ordered_boundary(mesh, names):
    """Return all physical boundary edge numbers in positive meridian order."""
    from ngsolve import BND

    points = ih_thermal.MeshVertices(mesh)[:, :2]
    adjacency = {}
    segment = {}
    for element in mesh.Elements(BND):
        left, right = (v.nr for v in element.vertices)
        if np.all(points[[left, right], 0] == 0):
            if element.mat in names:
                raise ValueError("the symmetry axis cannot carry surface loss")
            continue
        if element.mat not in names:
            raise ValueError(f"BEM requires the entire physical boundary: {element.mat}")
        adjacency.setdefault(left, []).append(right)
        adjacency.setdefault(right, []).append(left)
        segment[frozenset((left, right))] = element.nr
    ends = [node for node, neighbours in adjacency.items() if len(neighbours) == 1]
    if not adjacency or len(ends) not in (0, 2) or max(map(len, adjacency.values())) > 2:
        raise ValueError("expected one unbranched meridian contour")
    ordered = [ends[0] if ends else next(iter(adjacency))]
    visited = set(ordered)
    while True:
        next_nodes = [node for node in adjacency[ordered[-1]] if node not in visited]
        if not next_nodes:
            break
        ordered.append(next_nodes[0])
        visited.add(next_nodes[0])
    if len(ordered) != len(adjacency):
        raise ValueError("multiple meridian contours are unsupported")
    rz = points[ordered]
    if np.sum(rz[:, 0] * np.roll(rz[:, 1], -1)
              - rz[:, 1] * np.roll(rz[:, 0], -1)) < 0:
        ordered.reverse()
        rz = points[ordered]
    closed = not ends
    successors = ordered[1:] + ([ordered[0]] if closed else [])
    elements = [segment[frozenset((a, b))] for a, b in zip(ordered, successors)]
    return rz, closed, elements


class MeridianESIMSource:
    """Update piecewise-constant heat flux from temperature-dependent cells."""

    def __init__(self, mesh, boundaries, incident, source_vol, source_contract,
                 material, *, esim_tolerance, power_tolerance, max_iterations,
                 bin_width=None, geometry_tolerance=None, flux_paths=None, meridian_drive=None):
        from ngsolve import GridFunction, L2

        if mesh.GetCurveOrder() != 1:
            raise ValueError("the P1 meridian BEM requires a straight-sided .vol")
        started = time.perf_counter()
        rz, closed, _ = _ordered_boundary(mesh, set(boundaries))
        r, z = rz.T
        radius = float(np.max(r))
        bottom, top = float(np.min(z)), float(np.max(z))
        epsilon = 1e-9 * max(radius, top - bottom)
        on_side = np.abs(r - radius) <= epsilon
        on_bottom = np.abs(z - bottom) <= epsilon
        on_top = np.abs(z - top) <= epsilon
        allowed_edges = ((on_side[:-1] & on_side[1:])
                         | (on_bottom[:-1] & on_bottom[1:])
                         | (on_top[:-1] & on_top[1:]))
        if (closed or radius <= 0 or top <= bottom or not np.all(allowed_edges)
                or max(abs(r[0]), abs(r[-1])) > epsilon):
            raise ValueError("ESIM-T requires a solid uniform round bar. Use axisymmetric FEM-BEM.")
        if not isinstance(material, CurieScaledBH):
            raise TypeError("meridian ESIM-T requires CurieScaledBH, not a scalar ESIM table")
        if meridian_drive is None:
            if closed != (flux_paths is not None):
                raise ValueError("coil-linked flux is required exactly for a bored meridian")
            meridian_drive = _incident_on_meridian(
                *incident, source_vol, source_contract, rz, bin_width=bin_width,
                geometry_tolerance=geometry_tolerance, flux_paths=flux_paths)
        self.incident, self.frequency, self.flux, anchor = meridian_drive
        if (self.incident.shape != (len(rz),) or not np.isfinite(self.incident).all()
                or closed != (self.flux is not None)
                or closed and (self.flux.shape != self.incident.shape
                               or not np.isfinite(self.flux).all())):
            raise ValueError("invalid coil excitation on the checked meridian")
        self.bem = AxisymmetricSIBC(rz, closed=closed, carrier_anchor=anchor)
        self.midpoints = rz[self.bem.edges].mean(axis=1)
        self.mesh = mesh
        self.radius = radius
        self.bottom, self.top = bottom, top
        self.side = np.abs(self.midpoints[:, 0] - radius) <= epsilon
        geometry_cells = {side:
            ESIMFiniteSlabSolver(radius if side else (top - bottom) / 2,
                                 frequency=self.frequency, material=material,
                                 geometry="cylinder" if side else "slab")
            for side in (False, True)}
        self.material = material
        # Grade more strongly than a successive-refinement seed, since the
        # update has just one nested pair to resolve the cold skin layer.
        count = max(257, math.ceil(257 * (self.frequency / 7000.)**.25))
        seed_nodes = {side: DepthMesh(cell.half_thickness, cell.delta * .1, count, side)
                      for side, cell in geometry_cells.items()}
        coarse = np.array([seed_nodes[side] for side in self.side])
        self._sample_nodes = np.sort(np.concatenate(
            (coarse, (coarse[:, :-1] + coarse[:, 1:]) / 2), axis=1), axis=1)
        r, z = self.midpoints.T[:, :, None]
        depth = np.where(self.side[:, None], self._sample_nodes[:, -1:] - self._sample_nodes,
                         self._sample_nodes)
        inward = np.where(z < (bottom + top) / 2, 1, -1)
        self._temperature_points = mesh(
            np.where(self.side[:, None], r - depth, r).ravel(),
            np.where(self.side[:, None], z, z + inward * depth).ravel())
        self.bem_seconds = 0.
        self._depth_mu = [None] * len(self.side)
        self.esim_tolerance = ih_thermal._check_tolerance(esim_tolerance, "esim_tolerance")
        self.power_tolerance = ih_thermal._check_tolerance(power_tolerance, "power_tolerance")
        if int(max_iterations) != max_iterations or max_iterations < 1:
            raise ValueError("max_iterations must be a positive integer")
        self.max_iterations = int(max_iterations)
        space = L2(mesh, order=0)
        self.gf = GridFunction(space)
        self.gf.vec[:] = 0
        elements = list(mesh.Elements())
        self._volume_dofs = np.array([space.GetDofNrs(el)[0] for el in elements])
        vertices = np.array([[mesh[v].point[:2] for v in el.vertices] for el in elements])
        if vertices.shape[1:] != (3, 2):
            raise ValueError("meridian ESIM-T deposition requires a triangular mesh")
        xi, weights = np.polynomial.legendre.leggauss(4)
        a, b = np.meshgrid((xi + 1) / 2, (xi + 1) / 2, indexing="ij")
        barycentric = np.stack(((1-a)*(1-b), a, (1-a)*b), axis=-1).reshape(-1, 3)
        points = np.einsum("qv,evd->eqd", barycentric, vertices)
        self._volume_rays = self._VolumeRays(points.reshape(-1, 2))
        weights = (weights[:, None] * weights[None, :] * (1-a)).ravel()
        self._volume_weights = points[..., 0] * weights
        self._volume_weights /= self._volume_weights.sum(axis=1, keepdims=True)
        self.deposited_power = None
        self.raw_deposited_power = None
        self.cell_seconds = 0.
        self.cell_update_seconds = []
        self.update_work = []
        self.panel_impedance = None
        self.panel_field = None
        self.impedance = None
        self.power = None
        self.previous_power = None
        self.updates = 0
        self.update_seconds = 0.0
        self.setup_seconds = time.perf_counter() - started

    def _TemperatureBatches(self, temperatures, stride):
        groups = {}
        for index, (x, t) in enumerate(zip(self._sample_nodes, temperatures)):
            base, values = x[::stride], t[::stride]
            offset = t - self.material.curie_temperature
            crossing = np.flatnonzero((offset[:-1] * offset[1:]) < 0)
            interfaces = x[crossing] - offset[crossing] * (
                (x[crossing + 1] - x[crossing]) / (offset[crossing + 1] - offset[crossing]))
            exact = x[1:-1][(offset[1:-1] == 0)
                              & ((offset[:-2] != 0) | (offset[2:] != 0))]
            interfaces = np.unique(np.r_[interfaces, exact])
            nearest = np.clip(np.searchsorted(base, interfaces), 1, len(base) - 1)
            gap = np.minimum(interfaces-base[nearest-1], base[nearest]-interfaces)
            nodes = np.sort(np.r_[base, interfaces[gap > 64*np.finfo(float).eps*base[-1]]])
            groups.setdefault(len(nodes), []).append((index, nodes, np.interp(nodes, x, t)))
        batches = []
        for rows in groups.values():
            indices, nodes, values = zip(*rows)
            indices = np.array(indices)
            batches.append((indices, TemperatureCellBatch(
                np.array(nodes), np.array(values), self.side[indices],
                self.material, self.frequency)))
        return batches

    def Update(self, temperature_field):
        started = time.perf_counter()
        previous_cell_seconds = self.cell_seconds
        previous_bem_seconds = self.bem_seconds
        bem_solves = 0
        temperatures = np.asarray(temperature_field(self._temperature_points)).reshape(
            self._sample_nodes.shape)
        coarse = self._TemperatureBatches(temperatures, 2)
        fine = self._TemperatureBatches(temperatures, 1)

        def warm_start(batches, previous):
            for indices, batch in batches:
                for row, index in enumerate(indices):
                    if previous[index] is not None:
                        nodes = batch.nodes[row]
                        batch.mu[row] = np.interp((nodes[:-1]+nodes[1:])*.5, *previous[index])

        warm_start(fine, self._depth_mu)
        self.cell_seconds += time.perf_counter() - started

        def impedance_at(field, batches, *, strict=True):
            cell_start = time.perf_counter()
            field = np.maximum(field, 1e-12)
            impedance = np.empty(len(field), dtype=complex)
            powers = np.empty(len(field))
            profiles = []
            for indices, batch in batches:
                impedance[indices], powers[indices], losses = batch.Solve(
                    field[indices], max_iter=200 if strict else 3, strict=strict)
                profiles.append((indices, batch.nodes, losses))
            self.cell_seconds += time.perf_counter() - cell_start
            return impedance, powers, profiles

        def bem_solve(impedance):
            nonlocal bem_solves
            bem_start = time.perf_counter()
            state = self.bem.Solve(self.incident, impedance, self.frequency,
                                   incident_flux=self.flux)
            self.bem_seconds += time.perf_counter() - bem_start
            bem_solves += 1
            return state

        values = self.impedance
        if values is None:
            incident_field = np.abs(np.diff(self.incident[self.bem.edges],
                                            axis=1)[:, 0]) / self.bem.lengths
            values, _, _ = impedance_at(incident_field, fine, strict=False)
        previous_power = None
        previous_residual = None
        weights = np.ones(len(values))
        for _ in range(self.max_iterations):
            state = bem_solve(values)
            field = np.abs(state["ht"])
            target, _, _ = impedance_at(field, fine, strict=False)
            residual = target - values
            error = np.max(np.abs(residual) / np.maximum(np.abs(values), 1e-30))
            power = state["power"]
            if (previous_power is not None and error <= .25*self.esim_tolerance
                    and max(batch.relative_change for _, batch in fine) <= .05*self.esim_tolerance
                    and abs(power - previous_power)
                    <= .25*self.power_tolerance * max(power, previous_power)):
                target, fine_power, profiles = impedance_at(field, fine)
                checked = bem_solve(target)
                if (np.any(abs(target-values) > self.esim_tolerance*np.maximum(abs(values), 1e-30))
                        or abs(checked["power"]-power) > self.power_tolerance*max(power, checked["power"])):
                    raise RuntimeError("ESIM-T final strict impedance or power check failed")
                values, power = target, checked["power"]
                permeability = [None] * len(self.side)
                for indices, batch in fine:
                    for index, nodes, mu in zip(indices, batch.nodes, batch.mu):
                        permeability[index] = ((nodes[:-1]+nodes[1:])*.5, mu)
                warm_start(coarse, permeability)
                coarse_z, coarse_power, _ = impedance_at(field, coarse)
                tiny = np.finfo(float).tiny
                mesh_error = np.maximum(
                    abs(coarse_z-target)/np.maximum(abs(target), tiny),
                    abs(coarse_power-fine_power)/np.maximum(fine_power, tiny))
                mesh_error = np.maximum(mesh_error, abs(coarse_z.imag-target.imag)
                                        / np.maximum(abs(target.imag), tiny))
                if np.any(mesh_error > 1e-3):
                    panel = int(np.argmax(mesh_error))
                    raise RuntimeError(
                        f"ESIM-T nested depth check failed on panel {panel}: {mesh_error[panel]:g}")
                panel_profiles = [None] * len(self.side)
                for indices, nodes, losses in profiles:
                    for index, depth, loss in zip(indices, nodes, losses):
                        panel_profiles[index] = {"mesh_points": depth, "loss_density": loss}
                self._Deposit(panel_profiles, power)
                self._depth_mu = permeability
                self.previous_power = self.power
                self.impedance, self.power = values, power
                self.updates += 1
                self.update_seconds += time.perf_counter() - started
                self.cell_update_seconds.append(self.cell_seconds - previous_cell_seconds)
                active_panels = [count for _, batch in fine + coarse
                                 for count in batch.active_counts]
                self.update_work.append({
                    "bem_solves": bem_solves,
                    "band_solves": len(active_panels),
                    "active_panels_by_band_solve": active_panels,
                    "cell_seconds": self.cell_update_seconds[-1],
                    "bem_seconds": self.bem_seconds - previous_bem_seconds,
                })
                self.panel_impedance = target
                self.panel_field = field
                return
            if previous_residual is not None:
                weights = _aitken_weight(residual[:, None], previous_residual[:, None], weights)
            trial = values + weights*residual
            weights[trial.real < 0] = .5
            values = values + weights*residual
            previous_residual, previous_power = residual, power
        raise RuntimeError("meridian BEM–ESIM did not converge in impedance and power")

    def _VolumeRays(self, points):
        r, z = points.T
        rays = []
        for side, lower in ((True, False), (False, True), (False, False)):
            select = self.side if side else (
                ~self.side & ((self.midpoints[:, 1] < (self.bottom + self.top) / 2) == lower))
            indices = np.flatnonzero(select)
            coordinate = 1 if side else 0
            coordinate_values = z if side else r
            indices = indices[np.argsort(self.midpoints[indices, coordinate])]
            mid = self.midpoints[indices, coordinate]
            if len(mid) == 0:
                continue
            edges = (mid[:-1] + mid[1:]) / 2
            owner = np.searchsorted(edges, coordinate_values)
            order = np.argsort(owner, kind="stable")
            stops = np.r_[0, np.cumsum(np.bincount(owner, minlength=len(indices)))]
            distance = r if side else z - self.bottom if lower else self.top - z
            for index, begin, end in zip(indices, stops[:-1], stops[1:]):
                owned = order[begin:end]
                rays.append((index, owned, distance[owned]))
        return rays

    def _Deposit(self, profiles, power):
        from ngsolve import Integrate, x

        density = np.zeros(self._volume_weights.size)
        for index, owned, distance in self._volume_rays:
            profile = profiles[index]
            nodes = profile["mesh_points"]
            depth_index = np.searchsorted(nodes[1:-1], distance)
            density[owned] += np.where(distance <= nodes[-1],
                                       profile["loss_density"][depth_index], 0.)
        coefficients = self.gf.vec.FV().NumPy()
        coefficients[self._volume_dofs] = np.sum(
            density.reshape(self._volume_weights.shape) * self._volume_weights, axis=1)
        raw_power = float(Integrate(self.gf * (2 * math.pi * x), self.mesh))
        if power > 0 and raw_power <= 0:
            raise RuntimeError("thermal mesh did not resolve the ESIM-T deposition")
        coefficients[self._volume_dofs] *= power / raw_power if raw_power > 0 else 0.
        self.raw_deposited_power = raw_power
        self.deposited_power = float(Integrate(self.gf * (2 * math.pi * x), self.mesh))

    def PowerConverged(self):
        return (self.previous_power is not None
                and abs(self.power - self.previous_power)
                <= self.power_tolerance * max(self.power, self.previous_power))

    def Audit(self):
        record = {"model": "axisymmetric-peec-bem-esim", "power_W": self.power,
                  "updates": self.updates, "setup_seconds": self.setup_seconds,
                  "update_seconds": self.update_seconds, "cell_seconds": self.cell_seconds,
                  "cell_update_seconds": list(self.cell_update_seconds),
                  "cells": ["cylinder_depth_T" if side else "planar_depth_T" for side in self.side],
                  "deposited_power_W": self.deposited_power,
                  "raw_deposited_power_W": self.raw_deposited_power,
                  "bem_seconds": self.bem_seconds, "update_work": list(self.update_work),
                  "raw_to_deposited_power": (None if not self.deposited_power else
                                              self.raw_deposited_power / self.deposited_power)}
        return record



class MeridianFEMBEMSource:
    """Solve for the workpiece A_phi with the coil-only exterior drive."""

    def __init__(self, mesh, boundaries, drive, material, *, order=3,
                 max_iterations=60, power_tolerance=1e-6):
        import ngsolve as ng
        from ngsolve.comp import IntegrationRuleSpace
        from scipy.sparse import coo_matrix

        started = time.perf_counter()
        if mesh.GetCurveOrder() != 1 or mesh.deformation is not None:
            raise ValueError("axisymmetric FEM-BEM requires an undeformed straight-sided mesh")
        if not isinstance(material, CurieScaledBH):
            raise TypeError("axisymmetric FEM-BEM requires CurieScaledBH")
        if order < 1 or max_iterations < 1 or not 0 < power_tolerance < 1:
            raise ValueError("invalid axisymmetric FEM-BEM solver controls")
        rz, closed, panels = _ordered_boundary(mesh, set(boundaries))
        incident, frequency, flux, anchor = drive
        if not np.isfinite(frequency) or frequency <= 0:
            raise ValueError("axisymmetric FEM-BEM requires positive frequency")
        self.omega = 2 * np.pi * frequency
        bem = AxisymmetricSIBC(rz, closed=closed, carrier_anchor=anchor)
        self.incident, self.reaction = bem.ReduceExterior(incident, incident_flux=flux)
        axis = {el.mat for el in mesh.Elements(ng.BND)
                if all(mesh[v].point[0] == 0 for v in el.vertices)}
        space = ng.H1(mesh, order=order, dirichlet=exact_pattern(sorted(axis)))
        self.free = np.flatnonzero(np.asarray(list(space.FreeDofs())))
        rows, columns, weights = [], [], []
        rule = ng.IntegrationRule(ng.ET.SEGM, 2 * order + 2)
        for column, panel in enumerate(panels):
            element = ng.ElementId(ng.BND, panel)
            transform = mesh.GetTrafo(element)
            finite_element = space.GetFE(element)
            dofs = space.GetDofNrs(element)
            integrals = np.zeros(len(dofs))
            for point, weight in zip(rule.points, rule.weights):
                radius = transform(point[0], 0).point[0]
                integrals += weight * radius * np.asarray(finite_element.CalcShape(point[0]))
            rows.extend(dofs)
            columns.extend([column] * len(dofs))
            weights.extend(bem.lengths[column] * integrals)
        self.trace = coo_matrix((weights, (rows, columns)),
                                shape=(space.ndof, len(panels))).tocsr()[self.free]
        self.mesh, self.material = mesh, material
        self.power_tolerance, self.max_iterations = power_tolerance, max_iterations
        self.space = space * space
        self.field = ng.GridFunction(self.space)
        self.coefficients = self.field.vec.FV().NumPy().reshape(2, space.ndof)
        quadrature = IntegrationRuleSpace(mesh, order=order + 1)
        self.measure = ng.dx(intrules=quadrature.GetIntegrationRules())
        self.temperature, self.sigma, self.secant, self.radial = (
            ng.GridFunction(quadrature) for _ in range(4))
        self.flux = ng.GridFunction(ng.VectorValued(quadrature, dim=4))
        self.nq = quadrature.ndof

        def curl(a):
            return (-ng.grad(a)[1], ng.grad(a)[0] + a / ng.x)

        ar, ai = self.field.components
        self.curl = ng.CF((*curl(ar), *curl(ai)))
        (ur, ui), (vr, vi) = self.space.TnT()
        trial = ng.CF((*curl(ur), *curl(ui)))
        test = ng.CF((*curl(vr), *curl(vi)))
        diffusion = self.secant * ng.InnerProduct(trial, test)
        mass = self.omega * self.sigma
        dw = self.measure
        self.residual = ng.LinearForm(self.space)
        self.residual += (self.secant * ng.InnerProduct(self.curl, test)
                          + mass * (ar * vi - ai * vr)) * ng.x * dw
        self.tangent = ng.BilinearForm(self.space)
        self.tangent += (diffusion + self.radial * ng.InnerProduct(self.flux, trial)
                         * ng.InnerProduct(self.flux, test)
                         + mass * (ur * vi - ui * vr)) * ng.x * dw
        self.preconditioner_space = ng.H1(mesh, order=order, complex=True,
                                          dirichlet=exact_pattern(sorted(axis)))
        template = ng.GridFunction(self.preconditioner_space).vec
        panel_count = self.trace.shape[1]
        self._panel_loads = ng.MultiVector(template, panel_count)
        self._panel_responses = ng.MultiVector(template, panel_count)
        for panel, column in enumerate(self.trace.tocsc().T):
            vector = self._panel_loads[panel].FV().NumPy()
            vector[:] = 0.
            vector[self.free[column.indices]] = column.data
        p, q = self.preconditioner_space.TnT()
        self.preconditioner = ng.BilinearForm(self.preconditioner_space, symmetric=True)
        self.preconditioner += (
            self.secant * ng.InnerProduct(ng.CF(curl(p)), ng.CF(curl(q)))
            + 1j * mass * p * q) * ng.x * dw
        self.loss = .5 * self.sigma * self.omega**2 * (ar**2 + ai**2)
        heat_space = ng.L2(mesh, order=0)
        self.gf = ng.GridFunction(heat_space)
        density = ng.LinearForm(heat_space)
        density += self.loss * heat_space.TestFunction() * ng.x * dw
        self.heat_load = density
        volume = ng.LinearForm(heat_space)
        volume += heat_space.TestFunction() * ng.x * dw
        volume.Assemble()
        self.heat_weights = volume.vec.FV().NumPy().copy()
        self.power = self.previous_power = None
        self.update_work = []
        self.setup_seconds = time.perf_counter() - started

    def _FactorPreconditioner(self):
        from scipy.linalg import lu_factor

        self.preconditioner.Assemble()
        inverse = self.preconditioner.mat.Inverse(
            self.preconditioner_space.FreeDofs(), inverse="sparsecholesky")
        self._panel_responses.data = inverse * self._panel_loads
        trace_response = self._panel_loads.InnerProduct(
            self._panel_responses, conjugate=False).NumPy()
        factor = lu_factor(np.eye(self.trace.shape[1]) + self.reaction @ trace_response)
        self._linear_preconditioner = inverse, factor

    def Update(self, temperature_field):
        import ngsolve as ng
        from scipy.linalg import lu_solve
        from scipy.sparse.linalg import LinearOperator, gmres

        started = time.perf_counter()
        self.temperature.Interpolate(temperature_field)
        temperature = self.temperature.vec.FV().NumPy()
        self.sigma.vec.FV().NumPy()[:] = self.material.Conductivity(temperature)
        free = self.free
        rows = np.r_[free, free + self.coefficients.shape[1]]
        scale = max(np.linalg.norm(self.trace @ self.incident), np.finfo(float).tiny)

        def evaluate(values):
            self.coefficients[:, free] = values.reshape(2, -1)
            self.flux.Interpolate(self.curl)
            flux = self.flux.vec.FV().NumPy().reshape(4, self.nq)
            amplitude = np.linalg.norm(flux, axis=0)
            secant, differential = self.material.Reluctivity(temperature, amplitude)
            self.secant.vec.FV().NumPy()[:] = secant
            self.radial.vec.FV().NumPy()[:] = np.divide(
                differential - secant, amplitude**2, out=np.zeros_like(amplitude),
                where=amplitude > 0)
            trace = self.trace.T @ (values[:len(free)] + 1j * values[len(free):])
            field = self.incident - self.reaction @ trace
            load = self.trace @ field
            self.residual.Assemble()
            residual = self.residual.vec.FV().NumPy()[rows] - np.r_[load.real, load.imag]
            return residual, trace, field

        values = self.coefficients[:, free].ravel()
        residual, trace, field = evaluate(values)
        assembly_seconds = factorization_seconds = solve_seconds = 0.
        gmres_iterations = []
        rebuild = (not hasattr(self, "_linear_preconditioner")
                   or getattr(self, "_rebuild_preconditioner", False))
        update = 0.
        for iteration in range(self.max_iterations + 1):
            error = np.linalg.norm(residual)
            if error <= 1e-8 * scale and update <= 1e-7:
                break
            if iteration == self.max_iterations:
                raise RuntimeError("axisymmetric FEM-BEM Newton iteration did not converge")
            stamp = time.perf_counter()
            self.tangent.Assemble()
            assembly_seconds += time.perf_counter() - stamp
            vector = self.field.vec.CreateVector()
            result = self.field.vec.CreateVector()

            def apply(matrix, step):
                array = vector.FV().NumPy()
                array[:] = 0.
                array[rows] = step
                result.data = matrix * vector
                return result.FV().NumPy()[rows]

            def jacobian(step):
                boundary_step = self.trace.T @ step.reshape(2, -1).T
                reaction = self.trace @ (self.reaction @ boundary_step)
                return apply(self.tangent.mat, step) + reaction.T.ravel()

            def precondition(step):
                array = preconditioner_input.FV().NumPy()
                array[:] = 0.
                array[free] = step[:len(free)] + 1j * step[len(free):]
                preconditioner_output.data = inverse * preconditioner_input
                values = preconditioner_output.FV().NumPy()[free]
                boundary = lu_solve(boundary_factor, self.reaction @ (self.trace.T @ values))
                array[free] = self.trace @ boundary
                preconditioner_output.data = inverse * preconditioner_input
                values -= preconditioner_output.FV().NumPy()[free]
                return np.r_[values.real, values.imag]

            shape = (len(rows), len(rows))
            # The frozen steel response and its boundary reaction precondition
            # the exact tangent. GMRES monitors the original coupled residual.
            restart = min(100, len(rows))
            for attempt in range(2):
                fresh = rebuild or attempt > 0
                if fresh:
                    stamp = time.perf_counter()
                    self._FactorPreconditioner()
                    factorization_seconds += time.perf_counter() - stamp
                inverse, boundary_factor = self._linear_preconditioner
                preconditioner_input = inverse.CreateColVector()
                preconditioner_output = inverse.CreateRowVector()
                history = []
                stamp = time.perf_counter()
                correction, info = gmres(
                    LinearOperator(shape, matvec=lambda v: jacobian(precondition(v)), dtype=float),
                    residual, rtol=1e-8, restart=restart, maxiter=1 if not fresh else 6,
                    callback=history.append, callback_type="pr_norm")
                step = precondition(correction)
                linear_error = np.linalg.norm(jacobian(step) - residual) / error
                solve_seconds += time.perf_counter() - stamp
                gmres_iterations.append(len(history))
                if fresh:
                    self._fresh_gmres_iterations = len(history)
                rebuild = len(history) > max(30, 3 * self._fresh_gmres_iterations // 2)
                if fresh or (np.isfinite(linear_error) and linear_error <= 1e-6):
                    break
            if not np.isfinite(linear_error) or linear_error > 1e-6:
                raise RuntimeError(
                    f"axisymmetric FEM-BEM Newton linear solve failed at iteration {iteration}: "
                    f"GMRES info={info}, relative residual={linear_error:.3e}")
            for backtrack in range(30):
                damping = .5**backtrack
                trial = values - damping * step
                trial_residual, trace, field = evaluate(trial)
                if np.linalg.norm(trial_residual) <= error * (1 - 1e-4 * damping):
                    break
            else:
                raise RuntimeError("axisymmetric FEM-BEM Newton line search failed")
            values, residual = trial, trial_residual
            update = np.linalg.norm(damping * step) / max(np.linalg.norm(values), 1e-300)

        power = float(np.pi * self.omega * np.vdot(field, 1j * trace).real)
        self.heat_load.Assemble()
        load = self.heat_load.vec.FV().NumPy()
        self.gf.vec.FV().NumPy()[:] = load / self.heat_weights
        volume = float(ng.Integrate(2*np.pi * ng.x * self.gf, self.mesh))
        if (not np.isfinite([power, volume]).all() or volume < 0
                or abs(volume - power) > self.power_tolerance * max(volume, abs(power))):
            raise RuntimeError("axisymmetric FEM-BEM electromagnetic work identity failed")
        self.previous_power, self.power = self.power, power
        self.deposited_power = volume
        self._rebuild_preconditioner = rebuild
        self.update_work.append(dict(iterations=iteration, seconds=time.perf_counter() - started,
                                     gmres_iterations=gmres_iterations,
                                     assembly_seconds=assembly_seconds,
                                     factorization_seconds=factorization_seconds,
                                     solve_seconds=solve_seconds))

    def PowerConverged(self):
        return (self.previous_power is not None and abs(self.power - self.previous_power)
                <= self.power_tolerance * max(self.power, self.previous_power))

    def Audit(self):
        return dict(model="axisymmetric-fem-bem",
                    excitation="circumferentially averaged coil-only field",
                    coil_reaction_included=False, power_W=self.power,
                    deposited_power_W=self.deposited_power, updates=len(self.update_work),
                    setup_seconds=self.setup_seconds, update_work=list(self.update_work))


def SolvePEECAxisymmetricESIMHeat(
        wp_vol, *, workpiece_contract, source_vol, source_contract,
        incident_real_sol=None, incident_imag_sol=None, heat_flux_boundaries,
        material, esim_tolerance=1e-4, power_tolerance=1e-6, max_esim_iterations=30,
        method="esim-t", fem_order=3, max_newton_iterations=60,
        bin_width=None, geometry_tolerance=None, incident_flux_real_sol=None,
        incident_flux_imag_sol=None, _meridian_drive=None, _workpiece_mesh=None,
        em_refresh_interval=None, _heat_flux_labels=None, **thermal_options):
    """Run the CPU meridian reaction and transient thermal solve.

    Supply a CurieScaledBH material. Select method="fem-bem" for the
    axisymmetric FEM-BEM coupling. The coil-only incident potential is held
    throughout, so workpiece reaction on the coil current and impedance is
    omitted. Circumferential averaging approximates a 3D excitation.
    An explicit EM refresh interval in seconds holds the volumetric load between
    updates. It must be an integer multiple of the thermal timestep.
    """
    from radia.panels.calc_heat_axisym import SolveHeatAxisymmetric

    from radia._region_names import _resolve_boundary_patterns

    mesh = (_checked_mesh(wp_vol, workpiece_contract, 2)
            if _workpiece_mesh is None else _workpiece_mesh)
    flux = incident_flux_real_sol, incident_flux_imag_sol
    incident = incident_real_sol, incident_imag_sol
    if _meridian_drive is None and not all(incident):
        raise ValueError("both incident potential components are required")
    if _meridian_drive is not None and any((*incident, *flux)):
        raise ValueError("direct meridian excitation cannot be combined with sidecars")
    if any(flux) and not all(flux):
        raise ValueError("both incident flux sidecar files are required")
    boundaries = (_resolve_boundary_patterns(mesh, heat_flux_boundaries,
                                              "--heat-flux-boundaries")
                  if _heat_flux_labels is None else _heat_flux_labels)
    flux_paths = flux if all(flux) else None
    if method == "fem-bem":
        rz, closed, _ = _ordered_boundary(mesh, set(boundaries))
        drive = _meridian_drive
        if drive is None:
            if closed != (flux_paths is not None):
                raise ValueError("coil-linked flux is required exactly for a bored meridian")
            drive = _incident_on_meridian(
                *incident, source_vol, source_contract, rz, bin_width=bin_width,
                geometry_tolerance=geometry_tolerance, flux_paths=flux_paths)
        source = MeridianFEMBEMSource(
            mesh, boundaries, drive, material, order=fem_order,
            max_iterations=max_newton_iterations, power_tolerance=power_tolerance)
    elif method == "esim-t":
        source = MeridianESIMSource(
            mesh, boundaries, (incident_real_sol, incident_imag_sol),
            source_vol, source_contract, material, esim_tolerance=esim_tolerance,
            power_tolerance=power_tolerance, max_iterations=max_esim_iterations,
            bin_width=bin_width, geometry_tolerance=geometry_tolerance,
            flux_paths=flux if all(flux) else None, meridian_drive=_meridian_drive)
    else:
        raise ValueError(f"unknown meridian heating method {method!r}")
    result = SolveHeatAxisymmetric(
        wp_vol, heat_flux_boundaries=heat_flux_boundaries, _heat_flux_labels=boundaries,
        _wp_mesh=mesh, _meridian_esim=source,
        _meridian_em_refresh_interval=em_refresh_interval, **thermal_options)
    if "error" in result:
        raise RuntimeError(result["error"])
    return result
