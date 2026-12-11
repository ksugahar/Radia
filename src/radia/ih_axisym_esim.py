"""Coil excitation and thermally dependent meridian ESIM reaction."""

import math
import time

import numpy as np

from radia import ih_thermal
from radia.bem_axisym_sibc import AxisymmetricSIBC
from radia.esim_cell_problem import require_esim_converged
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

    real, imag = [ih_thermal.read_field_sidecar(path)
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
    points = ih_thermal.mesh_vertices(mesh)
    triangles = ih_thermal.boundary_triangles(mesh, real["boundaries"])
    field = GridFunction(H1(mesh, order=1))
    values = []
    for path in (real_sol, imag_sol):
        ih_thermal.verify_field_pair(
            path, source_vol, mesh, 1,
            quantity=ih_thermal.INCIDENT_POTENTIAL_QUANTITY)
        field.Load(path)
        coefficients = field.vec.FV().NumPy()
        if not np.isfinite(coefficients).all():
            raise ValueError("nonfinite incident-potential coefficient")
        profile = ih_thermal.AxisymmetricSurfaceProfile(
            points, triangles, coefficients[:mesh.nv], bin_width=bin_width,
            axisymmetry_tolerance=geometry_tolerance)
        values.append(profile.evaluate(rz, what="BEM meridian vertices")[0])
    flux, anchor = None, None
    if flux_paths is not None:
        flux_values = []
        for path, component in zip(flux_paths, ("real", "imag")):
            part = ih_thermal.read_field_sidecar(path)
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
            ih_thermal.verify_field_pair(path, source_vol, mesh, 1,
                                         quantity=ih_thermal.INCIDENT_FLUX_QUANTITY)
            field.Load(path)
            coefficients = field.vec.FV().NumPy()
            if not np.isfinite(coefficients).all():
                raise ValueError("nonfinite coil-linked flux")
            profile = ih_thermal.AxisymmetricSurfaceProfile(
                points, triangles, coefficients[:mesh.nv], bin_width=bin_width,
                axisymmetry_tolerance=geometry_tolerance)
            flux_values.append(profile.evaluate(rz, what="BEM meridian vertices")[0])
        flux = flux_values[0] + 1j*flux_values[1]
    return values[0] + 1j * values[1], frequency, flux, anchor


def _ordered_boundary(mesh, names):
    """Return all physical boundary edge numbers in positive meridian order."""
    from ngsolve import BND

    points = ih_thermal.mesh_vertices(mesh)[:, :2]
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
                 cell_factory, *, esim_tolerance, power_tolerance, max_iterations,
                 bin_width=None, geometry_tolerance=None, flux_paths=None, meridian_drive=None):
        from ngsolve import BND, ElementId, GridFunction, SurfaceL2

        if mesh.GetCurveOrder() != 1:
            raise ValueError("the P1 meridian BEM requires a straight-sided .vol")
        started = time.perf_counter()
        rz, closed, elements = _ordered_boundary(mesh, set(boundaries))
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
        self.cell_factory = cell_factory
        self._evaluate_impedance = getattr(cell_factory, "evaluate_impedance", None)
        self._panel_points = mesh(self.midpoints[:, 0], self.midpoints[:, 1])
        self.esim_tolerance = ih_thermal._check_tolerance(esim_tolerance, "esim_tolerance")
        self.power_tolerance = ih_thermal._check_tolerance(power_tolerance, "power_tolerance")
        if int(max_iterations) != max_iterations or max_iterations < 1:
            raise ValueError("max_iterations must be a positive integer")
        self.max_iterations = int(max_iterations)
        space = SurfaceL2(mesh, order=0, dual_mapping=False)
        self.gf = GridFunction(space)
        self.gf.vec[:] = 0
        self._dofs = [space.GetDofNrs(ElementId(BND, nr))[0] for nr in elements]
        self.impedance = None
        self.power = None
        self.previous_power = None
        self.updates = 0
        self.update_seconds = 0.0
        self.setup_seconds = time.perf_counter() - started

    def update(self, temperature_field):
        started = time.perf_counter()
        temperatures = np.asarray(temperature_field(self._panel_points)).reshape(-1)
        if temperatures.shape != self.bem.areas.shape or not np.isfinite(temperatures).all():
            raise RuntimeError("meridian ESIM could not sample all panel temperatures")
        if self._evaluate_impedance is None:
            cells = [self.cell_factory(float(t), self.frequency) for t in temperatures]

        def impedance_at(field):
            # Direct cell solvers require a positive field.
            if self._evaluate_impedance is None:
                result = np.array([
                    require_esim_converged(
                        cell.solve(max(float(h), 1e-12)), "meridian ESIM")["Z"]
                    for cell, h in zip(cells, field)
                ], dtype=complex)
            else:
                result = np.asarray(self._evaluate_impedance(
                    temperatures, field, self.frequency), dtype=complex)
            if (result.shape != field.shape or not np.isfinite(result).all()
                    or np.any(result.real < 0)):
                raise RuntimeError("meridian ESIM returned invalid impedance")
            return result

        values = self.impedance
        if values is None:
            values = impedance_at(np.abs(np.diff(self.incident[self.bem.edges],
                                                  axis=1)[:, 0]) / self.bem.lengths)
        previous_power = None
        for _ in range(self.max_iterations):
            state = self.bem.solve(self.incident, values, self.frequency,
                                   incident_flux=self.flux)
            target = impedance_at(np.abs(state["ht"]))
            error = np.max(np.abs(target - values) / np.maximum(np.abs(values), 1e-30))
            power = state["power"]
            if (previous_power is not None and error <= self.esim_tolerance
                    and abs(power - previous_power)
                    <= self.power_tolerance * max(power, previous_power)):
                self.previous_power = self.power
                self.impedance, self.power = values, power
                self.gf.vec.FV().NumPy()[self._dofs] = state["loss_density"]
                self.updates += 1
                self.update_seconds += time.perf_counter() - started
                return
            values = (values + target) / 2
            previous_power = power
        raise RuntimeError("meridian BEM–ESIM did not converge in impedance and power")

    def power_converged(self):
        return (self.previous_power is not None
                and abs(self.power - self.previous_power)
                <= self.power_tolerance * max(self.power, self.previous_power))

    def audit(self):
        record = {"model": "axisymmetric-peec-bem-esim", "power_W": self.power,
                  "updates": self.updates, "setup_seconds": self.setup_seconds,
                  "update_seconds": self.update_seconds}
        if self._evaluate_impedance is not None and hasattr(self.cell_factory, "diagnostics"):
            record["impedance_lookup"] = self.cell_factory.diagnostics()
        return record


def solve_peec_axisym_esim_heat(
        wp_vol, *, workpiece_contract, source_vol, source_contract,
        incident_real_sol=None, incident_imag_sol=None, heat_flux_boundaries,
        cell_factory, esim_tolerance, power_tolerance, max_esim_iterations,
        bin_width=None, geometry_tolerance=None, incident_flux_real_sol=None,
        incident_flux_imag_sol=None, _meridian_drive=None, _workpiece_mesh=None,
        **thermal_options):
    """Run the CPU meridian reaction and transient thermal solve.

    Supply a factory of Radia ESIM cell solvers receiving (temperature in °C,
    frequency in Hz). The complex incident potential is held throughout.
    """
    from radia.panels.calc_heat_axisym import solve_heat_axisym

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
        source_vol, source_contract, cell_factory, esim_tolerance=esim_tolerance,
        power_tolerance=power_tolerance, max_iterations=max_esim_iterations,
        bin_width=bin_width, geometry_tolerance=geometry_tolerance,
        flux_paths=flux if all(flux) else None, meridian_drive=_meridian_drive)
    result = solve_heat_axisym(
        wp_vol, heat_flux_boundaries=heat_flux_boundaries,
        _wp_mesh=mesh, _meridian_esim=source, **thermal_options)
    if "error" in result:
        raise RuntimeError(result["error"])
    return result
