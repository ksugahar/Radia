"""Coil excitation and thermally dependent meridian ESIM reaction."""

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


def SolvePEECAxisymmetricESIMHeat(
        wp_vol, *, workpiece_contract, source_vol, source_contract,
        incident_real_sol=None, incident_imag_sol=None, heat_flux_boundaries,
        material, esim_tolerance, power_tolerance, max_esim_iterations,
        bin_width=None, geometry_tolerance=None, incident_flux_real_sol=None,
        incident_flux_imag_sol=None, _meridian_drive=None, _workpiece_mesh=None,
        em_refresh_interval=None, **thermal_options):
    """Run the CPU meridian reaction and transient thermal solve.

    Supply a CurieScaledBH material. The complex incident potential is held throughout.
    An explicit EM refresh interval in seconds holds the volumetric load between
    updates. It must be an integer multiple of the thermal timestep.
    """
    from radia.panels.calc_heat_axisym import SolveHeatAxisymmetric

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
    source = MeridianESIMSource(
        mesh, heat_flux_boundaries.split("|"), (incident_real_sol, incident_imag_sol),
        source_vol, source_contract, material, esim_tolerance=esim_tolerance,
        power_tolerance=power_tolerance, max_iterations=max_esim_iterations,
        bin_width=bin_width, geometry_tolerance=geometry_tolerance,
        flux_paths=flux if all(flux) else None, meridian_drive=_meridian_drive)
    result = SolveHeatAxisymmetric(
        wp_vol, heat_flux_boundaries=heat_flux_boundaries,
        _wp_mesh=mesh, _meridian_esim=source,
        _meridian_em_refresh_interval=em_refresh_interval, **thermal_options)
    if "error" in result:
        raise RuntimeError(result["error"])
    return result
