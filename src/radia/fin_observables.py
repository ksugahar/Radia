"""Common finite-region measurements for straight-prism fin comparisons.

No field solver lives here. PEEC loss is piecewise uniform over each branch's
dual surface support; this is a measurement of that discretization, not proof
of skin-effect accuracy. Surface/volume references must use the same planes
with their own clipped-cell quadrature, never unmatched centroid selections.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
import math


def _point(value):
    result = tuple(float(x) for x in value)
    if len(result) != 3 or not all(map(math.isfinite, result)):
        raise ValueError("Expected a finite SI xyz point/vector")
    return result


def _sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def _add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def _scale(a, factor):
    return tuple(x*factor for x in a)


def _dot(a, b):
    return math.fsum(x*y for x, y in zip(a, b))


def _cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])


def _area(poly):
    if len(poly) < 3:
        return 0.0
    vectors = [_cross(_sub(poly[i], poly[0]), _sub(poly[i+1], poly[0]))
               for i in range(1, len(poly)-1)]
    return 0.5*math.sqrt(math.fsum(math.fsum(v[k] for v in vectors)**2
                                  for k in range(3)))


def _clip(poly, origin, axis, limit, lower):
    """Clip by a plane; upper faces are excluded (half-open ownership)."""
    if not poly:
        return []
    def distance(p):
        d = _dot(_sub(p, origin), axis)-limit
        return d if lower else -d
    def inside(d):
        return d >= 0 if lower else d > 0
    output = []
    previous = poly[-1]
    dp = distance(previous)
    for current in poly:
        dc = distance(current)
        if inside(dp) != inside(dc):
            output.append(_add(previous, _scale(_sub(current, previous), dp/(dp-dc))))
        if inside(dc):
            output.append(current)
        previous, dp = current, dc
    return output


@dataclass(frozen=True)
class FinMeasurementRegions:
    """Disjoint body/root/shaft/tip intervals in an explicit orthonormal frame.

    Origin is on the root plane; all lengths are metres. The span interval is
    relative to origin and excludes its upper plane. These are geometry
    settings, not accuracy tolerances. No default physical region is inferred.
    """
    origin_m: tuple
    fin_axis: tuple
    span_axis: tuple
    root_half_width_m: float
    tip_start_m: float
    axial_bounds_m: tuple

    def __post_init__(self):
        for name in ("origin_m", "fin_axis", "span_axis"):
            object.__setattr__(self, name, _point(getattr(self, name)))
        bounds = tuple(float(x) for x in self.axial_bounds_m)
        if (len(bounds) != 2 or not all(map(math.isfinite, bounds))
                or bounds[0] >= bounds[1]):
            raise ValueError("An explicit increasing finite axial interval is required")
        object.__setattr__(self, "axial_bounds_m", bounds)
        if (not math.isfinite(self.root_half_width_m) or not math.isfinite(self.tip_start_m)
                or not 0 < self.root_half_width_m < self.tip_start_m):
            raise ValueError("Require 0 < root half-width < tip start in metres")
        # Numerical frame consistency only, never a physical acceptance gate.
        if (not math.isclose(_dot(self.fin_axis, self.fin_axis), 1., rel_tol=0., abs_tol=1e-12)
                or not math.isclose(_dot(self.span_axis, self.span_axis), 1., rel_tol=0., abs_tol=1e-12)
                or abs(_dot(self.fin_axis, self.span_axis)) > 1e-12):
            raise ValueError("Fin/span axes must be orthonormal; no implicit normalization")

    def Intervals(self):
        w = self.root_half_width_m
        return (("body", None, -w), ("root", -w, w),
                ("fin_shaft", w, self.tip_start_m), ("tip", self.tip_start_m, None))

    def AsDictionary(self):
        return {"schema": "radia.fin.measurement-regions.v1", **asdict(self),
                "ownership": "half-open intervals; upper boundary belongs to next region"}

    def PointRegion(self, point):
        """For reference quadrature points, not centroid-only cell assignment."""
        d = _sub(_point(point), self.origin_m)
        z, u = _dot(d, self.span_axis), _dot(d, self.fin_axis)
        if not self.axial_bounds_m[0] <= z < self.axial_bounds_m[1]:
            return None
        return next(name for name, lo, hi in self.Intervals()
                    if (lo is None or lo <= u) and (hi is None or u < hi))

    def PolygonWeights(self, vertices):
        """Exact planar clipping of a convex constant-density support polygon.

        Weights are relative to the FULL support, not renormalized to the
        axial window. The signed partition difference is reported, not hidden.
        """
        poly = [_point(p) for p in vertices]
        area = _area(poly)
        if len(poly) < 3 or area <= 0:
            raise ValueError("Positive-area convex planar support required")
        normal = _cross(_sub(poly[1], poly[0]), _sub(poly[2], poly[0]))
        norm = math.sqrt(_dot(normal, normal))
        length = max(math.dist(p, poly[0]) for p in poly)
        if norm == 0 or any(abs(_dot(_sub(p, poly[0]), normal)) > 1e-12*length*norm for p in poly):
            raise ValueError("Support must be planar with non-collinear leading vertices")
        if any(_dot(_cross(_sub(poly[(i+1) % len(poly)], poly[i]),
                          _sub(poly[(i+2) % len(poly)], poly[(i+1) % len(poly)])), normal)
               < -1e-12*length**2*norm for i in range(len(poly))):
            raise ValueError("Support must be ordered and convex")
        active = _clip(poly, self.origin_m, self.span_axis, self.axial_bounds_m[0], True)
        active = _clip(active, self.origin_m, self.span_axis, self.axial_bounds_m[1], False)
        weights = {}
        for name, lo, hi in self.Intervals():
            clipped = active
            if lo is not None:
                clipped = _clip(clipped, self.origin_m, self.fin_axis, lo, True)
            if hi is not None:
                clipped = _clip(clipped, self.origin_m, self.fin_axis, hi, False)
            weights[name] = _area(clipped)/area
        window = _area(active)/area
        return dict(area_m2=area, window_weight=window, regions=weights,
                    partition_weight_defect=math.fsum(weights.values())-window)


def _peec_fin_loss_observables(graph, resistance_diagonal_ohm, current_peak_A, regions):
    """Measure ALL longitudinal and transverse branch losses on a straight prism.

    Each branch's R|I_peak|²/2 is distributed uniformly over its dual surface
    support. This keeps the existing PEEC loss law; no BEM/FEM matching factor
    or dropped transverse modes are allowed. Dense/off-diagonal R is rejected:
    its cross terms have no uniquely defined branch-local loss allocation.
    """
    if not isinstance(regions, FinMeasurementRegions):
        raise TypeError("Explicit FinMeasurementRegions required")
    r = [float(x) for x in resistance_diagonal_ohm]
    currents = [complex(x) for x in current_peak_A]
    count = len(graph.branch_xyz)
    if len(r) != count or len(currents) != count or len(graph.branch_kind) != count:
        raise ValueError("R/current/kind arrays must include every branch")
    if (any(not math.isfinite(x) or x < 0 for x in r)
            or any(not math.isfinite(x.real) or not math.isfinite(x.imag) for x in currents)):
        raise ValueError("Finite passive branch R and finite complex peak currents required")
    ns, nl = int(graph.n_stations), int(graph.n_lanes)
    stations = tuple(graph.mesh_stations)
    if (ns < 3 or nl < 3 or stations != tuple(sorted(set(stations)))
            or any(not isinstance(s, int) or not 0 < s < ns-1 for s in stations)):
        raise ValueError("At least three stations/lanes and interior mesh stations required")
    if count != (ns-1+len(stations))*nl:
        raise ValueError("Unexpected branch topology; no implicit branch reduction")
    rings = [[_point(graph.branch_xyz[s*nl+k][0]) for k in range(nl)] for s in range(ns-1)]
    rings.append([_point(graph.branch_xyz[(ns-2)*nl+k][1]) for k in range(nl)])
    offsets = [_dot(_sub(ring[0], rings[0][0]), regions.span_axis) for ring in rings]
    if any(b <= a for a, b in zip(offsets, offsets[1:])):
        raise ValueError("Stations must increase along the declared span axis")
    for s, ring in enumerate(rings):
        for k, point in enumerate(ring):
            expected = _add(rings[0][k], _scale(regions.span_axis, offsets[s]))
            if math.dist(point, expected) > 1e-12*max(1e-3, offsets[-1]):
                raise ValueError("Only a constant-section straight prism is supported")
    totals = {name: 0. for name, _, _ in regions.Intervals()}
    by_kind = {kind: dict(total_W=0., window_W=0.) for kind in ("longitudinal", "transverse")}
    rows = []
    for index, (kind, endpoints, resistance, current) in enumerate(zip(graph.branch_kind, graph.branch_xyz, r, currents)):
        p0, p1 = map(_point, endpoints)
        patches = []
        if index < (ns-1)*nl:
            s, k = divmod(index, nl)
            if kind != "longitudinal" or p0 != rings[s][k] or p1 != rings[s+1][k]:
                raise ValueError("Longitudinal branch order/geometry mismatch")
            for neighbor in ((k-1) % nl, (k+1) % nl):
                a = _scale(_add(p0, rings[s][neighbor]), .5)
                b = _scale(_add(p1, rings[s+1][neighbor]), .5)
                patches.append((p0, a, b, p1))
        else:
            j, k = divmod(index-(ns-1)*nl, nl)
            s = stations[j]
            if kind != "transverse" or p0 != rings[s][k] or p1 != rings[s][(k+1) % nl]:
                raise ValueError("Transverse branch order/geometry mismatch")
            low = _scale(regions.span_axis, -.5*(offsets[s]-offsets[s-1]))
            high = _scale(regions.span_axis, .5*(offsets[s+1]-offsets[s]))
            patches.append((_add(p0, low), _add(p1, low), _add(p1, high), _add(p0, high)))
        measures = [regions.PolygonWeights(p) for p in patches]
        area = math.fsum(m['area_m2'] for m in measures)
        power = .5*resistance*abs(current)**2
        if not math.isfinite(power):
            raise ValueError("Nonfinite branch mean power")
        weights = {name: math.fsum(m['area_m2']*m['regions'][name] for m in measures)/area
                   for name in totals}
        window = math.fsum(m['area_m2']*m['window_weight'] for m in measures)/area
        for name, weight in weights.items():
            totals[name] += power*weight
        by_kind[kind]['total_W'] += power
        by_kind[kind]['window_W'] += power*window
        rows.append(dict(branch=index, kind=kind, mean_power_W=power,
                         support_area_m2=area, window_weight=window, region_weights=weights))
    window = math.fsum(x['window_W'] for x in by_kind.values())
    return dict(schema='radia.fin.peec-loss-observables.v1', regions=regions.AsDictionary(),
                convention='complex peak branch current; mean power=R*abs(I)^2/2',
                status='diagnostic-not-validated',
                assumption='uniform branch loss over straight-prism dual surface supports',
                all_branch_power_W=math.fsum(x['total_W'] for x in by_kind.values()),
                window_power_W=window, region_power_W=totals,
                region_fraction={name: value/window if window > 0 else None for name, value in totals.items()},
                partition_power_defect_W=math.fsum(totals.values())-window,
                by_branch_kind=by_kind, branches=rows)


def _allocate_fin_partial_inductance(region_names, original_pair_form_H_A2, *,
                                     drive_current_peak_A, convention):
    """Allocate measured ORIGINAL self/mutual forms, never infer missing entries.

    Q[g,h] is the regional current/potential pairing, with physical prefactors
    already included. Both directions are required; reciprocity is reported,
    not assumed or silently imposed. Half of each actual pair contribution is
    allocated to each participant. Signed regional contributions are retained.
    The caller includes the whole conductor (also outside the window), and
    explicitly records the partial-potential/return convention. No 1% verdict.
    """
    names = tuple(region_names)
    if (not names or any(not isinstance(x, str) or not x for x in names)
            or len(set(names)) != len(names) or not isinstance(convention, str) or not convention):
        raise ValueError("Unique nonempty region names and explicit convention required")
    current = complex(drive_current_peak_A)
    norm = abs(current)**2
    if not math.isfinite(norm) or norm <= 0:
        raise ValueError(f"Finite nonzero drive current required: {current}")
    q = tuple(tuple(complex(x) for x in row) for row in original_pair_form_H_A2)
    if len(q) != len(names) or any(len(row) != len(names) for row in q):
        raise ValueError("Both directions of every original regional pairing required")
    if any(not math.isfinite(x.real) or not math.isfinite(x.imag) for row in q for x in row):
        raise ValueError("Nonfinite original regional pairing")
    own = {name: q[i][i].real/norm for i, name in enumerate(names)}
    allocated = dict(own)
    pairs = []
    for i in range(len(names)):
        for j in range(i+1, len(names)):
            value = (q[i][j].real+q[j][i].real)/norm
            allocated[names[i]] += .5*value
            allocated[names[j]] += .5*value
            pairs.append(dict(regions=[names[i], names[j]], pair_contribution_H=value,
                              reciprocity_defect_H_A2=abs(q[i][j]-q[j][i].conjugate())))
    total = math.fsum(x.real for row in q for x in row)/norm
    return dict(schema='radia.fin.partial-inductance-allocation.v1',
                status='diagnostic-not-validated', convention=convention,
                normalization='complex peak drive-current amplitude',
                region_names=names, self_H=own, mutual_pairs=pairs,
                allocated_H=allocated, total_H=total,
                allocation_defect_H=math.fsum(allocated.values())-total,
                diagonal_imag_H_A2={name: q[i][i].imag for i, name in enumerate(names)},
                physics_tolerances=None)
