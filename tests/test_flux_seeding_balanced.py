"""Surrogate contracts for balanced (bisection) equal-flux seeding and the charts.

Assumes closed-form cell fluxes:
- g = 1 + xi * eta on the unit square: a rectangle [x0, x1] x [y0, y1]
  carries (x1 - x0)(y1 - y0) + (x1^2 - x0^2)(y1^2 - y0^2) / 4;
- g = xi - 1/2 carries 1/8 on each side of xi = 1/2, and a cell [x0, x1]
  on one side carries |(x1 - 1/2)^2 - (x0 - 1/2)^2| (y1 - y0) / 2;
- B = z_hat through a planar annulus r in [a, b]: a cell carries
  (r1^2 - r0^2) dtheta / 2, total pi (b^2 - a^2);
- B = (x, y, 0) (1 + z / H) through the cylinder r = R, z in [0, H]: a cell
  carries R^2 dtheta H (dz' + (z1'^2 - z0'^2) / 2) with z' = z / H.
The table reproduces each density exactly because it is bilinear in the chart.
"""

import numpy as np
import pytest

from radia.flux_seeding import (SampleBudget, BuildAnnularPatch, BalancedCellFluxQuadrature,
                                BalancedEqualFluxSeeds, BuildCylindricalPatch,
                                ComputeEqualFluxSeeds, BuildPlanarPatch, SurfaceCrossings)

UNIT = BuildPlanarPatch([0, 0, 0], [1, 0, 0], [0, 1, 0])


def _seed(density, n, nodes=5, chart=UNIT, **kwargs):
    grid = np.linspace(0, 1, nodes)
    return BalancedEqualFluxSeeds(density, xi_nodes=grid, eta_nodes=grid, n_lines=n,
                                     chart=chart.Chart, metric=chart.Metric, **kwargs)


@pytest.mark.parametrize("n", [1, 7, 12])
def test_every_cell_carries_the_same_closed_form_flux(n):
    """Guards: bisection fractions, exact marginal inversion and full coverage."""
    seeds = _seed(lambda xi, eta: 1 + xi * eta, n, nodes=3)
    x0, x1, y0, y1 = seeds.cells.T
    flux = (x1 - x0) * (y1 - y0) + (x1**2 - x0**2) * (y1**2 - y0**2) / 4
    np.testing.assert_allclose(flux, np.full(n, 1.25 / n), rtol=1e-13)
    assert np.sum((x1 - x0) * (y1 - y0)) == pytest.approx(1.0, abs=1e-14)
    assert (seeds.total_flux_Wb, seeds.target_cell_flux_Wb) == pytest.approx((1.25, 1.25 / n))
    # Each seed lies inside its own cell.
    xi, eta = seeds.chart_coords.T
    assert np.all((x0 < xi) & (xi < x1) & (y0 < eta) & (eta < y1))
    np.testing.assert_array_equal(seeds.ids, np.arange(n))


@pytest.mark.parametrize("sign, expected", [("positive", 1), ("negative", -1)])
def test_one_sign_of_a_sign_changing_surface_is_seeded(sign, expected):
    """Guards: the clipped density, both flux parts and the seeded side."""
    density = lambda xi, eta: xi - 0.5 + 0 * eta
    seeds = _seed(density, 5, sign=sign)
    assert seeds.orientation == expected
    assert seeds.total_flux_Wb == pytest.approx(expected * 0.125, abs=1e-15)
    assert (seeds.positive_flux_Wb, seeds.negative_flux_Wb) == pytest.approx((0.125, -0.125))
    xi = seeds.chart_coords[:, 0]
    assert np.all(xi > 0.5) if expected > 0 else np.all(xi < 0.5), xi
    # Clipped g is linear in each cell on the side it covers: (x - 1/2) dx integrates exactly.
    x0, x1, y0, y1 = seeds.cells.T
    lo, hi = (0.5, 1.0) if expected > 0 else (0.0, 0.5)
    a, b = np.clip(x0, lo, hi), np.clip(x1, lo, hi)
    flux = np.abs(((b - 0.5) ** 2 - (a - 0.5) ** 2) / 2) * (y1 - y0)
    np.testing.assert_allclose(flux, np.full(5, 0.125 / 5), rtol=1e-12)
    check = BalancedCellFluxQuadrature(density, seeds, xi_nodes=np.linspace(0, 1, 5),
                                          eta_nodes=np.linspace(0, 1, 5))
    assert check["max_relative_cell_deviation"] < 1e-12 and check["coverage"] == pytest.approx(1)



def test_a_zero_line_inside_a_table_cell_does_not_leak_seeds():
    """Guards: zero-line node insertion; the clipped support stays on one side.

    xi - 1/2 on the 2 x 2 table has its zero inside the only cell; clipping
    at the nodes alone gives total 1/4 and seeds at xi < 1/2.
    """
    density = lambda xi, eta: xi - 0.5 + 0 * eta
    seeds = _seed(density, 36, nodes=2, sign="positive")
    assert seeds.total_flux_Wb == pytest.approx(0.125, abs=1e-15)
    xi = seeds.chart_coords[:, 0]
    assert np.all(xi > 0.5), xi[xi <= 0.5]
    x0, x1, y0, y1 = seeds.cells.T
    a, b = np.clip(x0, 0.5, 1.0), np.clip(x1, 0.5, 1.0)
    flux = ((b - 0.5) ** 2 - (a - 0.5) ** 2) / 2 * (y1 - y0)
    np.testing.assert_allclose(flux, np.full(36, 0.125 / 36), rtol=1e-12)
    assert seeds.diagnostics["given_table_shape"] == [2, 2]
    assert seeds.diagnostics["table_shape"] == [2, 3]
    assert seeds.diagnostics["mixed_cell_flux_share"] == 0


def test_a_curved_zero_line_reports_its_unresolved_share():
    """Guards: every seed on the seeded sign of the caller's density."""
    density = lambda xi, eta: (xi - 0.5) ** 2 + (eta - 0.5) ** 2 - 0.09
    seeds = _seed(density, 20, nodes=9, sign="negative")
    g = density(*seeds.chart_coords.T)
    assert np.all(g < 0), g
    assert 0 < seeds.diagnostics["mixed_cell_flux_share"] < 0.5


def test_a_seed_on_the_other_sign_fails_loudly():
    """Guards: the seed sign check against the caller's density.

    Every table node is positive, but the density is negative near xi = 1/2,
    where the median seeds land.
    """
    density = lambda xi, eta: 1 - 10 * np.sin(np.pi * xi) ** 2 + 0 * eta
    with pytest.raises(ValueError, match="other sign"):
        _seed(density, 4, nodes=2, sign="positive")

def test_sign_change_requires_an_explicit_side():
    """Guards: auto never silently picks one side of a mixed surface."""
    with pytest.raises(ValueError, match="changes sign.*sign='positive'"):
        _seed(lambda xi, eta: xi - 0.5 + 0 * eta, 4)


@pytest.mark.parametrize("density, kwargs, message", [
    (lambda xi, eta: 1 + 0 * xi * eta, {"sign": "negative"}, "no negative flux"),
    (lambda xi, eta: 0 * xi * eta, {}, "identically zero"),
    (lambda xi, eta: 1 + 0 * xi * eta, {"sign": "both"}, "sign must be one of"),
    (lambda xi, eta: np.where(xi > 0.6, np.inf, 1.0) + 0 * eta, {}, "finite"),
])
def test_invalid_balanced_inputs_fail_loudly(density, kwargs, message):
    """Guards: absent, zero, nonfinite and unknown-sign requests raise."""
    with pytest.raises(ValueError, match=message):
        _seed(density, 4, **kwargs)
    with pytest.raises(ValueError, match="n_lines must be positive"):
        _seed(lambda xi, eta: 1 + 0 * xi * eta, 0)


def test_cells_stay_near_square_where_the_grid_gives_strips():
    """Guards: cuts chosen by the children's attainable aspect, not a fixed axis.

    A concentrated flux spot stretches the 6 x 6 grid's cells; the bisection
    of the same 36 seeds keeps them markedly squarer, and both layouts still
    carry equal flux to the table's accuracy.
    """
    spot = lambda xi, eta: 1 + 50 * np.exp(-((xi - 0.3) ** 2 + (eta - 0.6) ** 2) / 0.01)
    nodes = np.linspace(0, 1, 65)
    balanced = BalancedEqualFluxSeeds(spot, xi_nodes=nodes, eta_nodes=nodes, n_lines=36,
                                         chart=UNIT.Chart, metric=UNIT.Metric)
    grid = ComputeEqualFluxSeeds(spot, xi_nodes=nodes, eta_nodes=nodes, n_u=6, n_v=6,
                            chart=UNIT.Chart, metric=UNIT.Metric)
    b, g = balanced.diagnostics, grid.diagnostics
    assert b["max_cell_aspect"] < 6 < 2 * 6 < g["max_cell_aspect"], (b, g)
    assert b["median_cell_aspect"] < g["median_cell_aspect"], (b, g)
    check = BalancedCellFluxQuadrature(spot, balanced, xi_nodes=nodes, eta_nodes=nodes)
    assert check["max_relative_cell_deviation"] < 0.02 and check["coverage"] == pytest.approx(1)


def test_annulus_cells_carry_equal_flux_and_locate_inverts_the_chart():
    """Guards: polar chart, its area element, metric and locate()."""
    a, b = 0.01, 0.03
    patch = BuildAnnularPatch([0.1, 0.2, 0.3], [0, 0, 2], b, r_inner_m=a)
    field = lambda p: np.broadcast_to([0.0, 0.0, 1.0], np.shape(p))
    seeds = _seed(patch.flux_density(field), 12, nodes=9, chart=patch)
    assert seeds.total_flux_Wb == pytest.approx(np.pi * (b**2 - a**2), rel=1e-13)
    x0, x1, y0, y1 = seeds.cells.T
    r0, r1 = a + x0 * (b - a), a + x1 * (b - a)
    np.testing.assert_allclose((r1**2 - r0**2) * (y1 - y0) * 2 * np.pi / 2,
                               np.full(12, seeds.target_cell_flux_Wb), rtol=1e-12)
    s, xi, eta = patch.Locate(seeds.points_m)
    np.testing.assert_allclose(s, 0, atol=1e-15)
    np.testing.assert_allclose(np.column_stack((xi, eta)), seeds.chart_coords, atol=1e-12)
    np.testing.assert_allclose(seeds.points_m[:, 2], 0.3, atol=1e-15)


def test_cylinder_flux_points_outward_and_cells_are_equal():
    """Guards: cylinder chart orientation (outward), height scaling and locate()."""
    radius, height = 0.05, 0.2
    patch = BuildCylindricalPatch([0, 0, 0], [0, 0, height], radius)
    field = lambda p: np.asarray(p) * [1.0, 1.0, 0.0] * (1 + np.asarray(p)[..., 2:3] / height)
    seeds = _seed(patch.flux_density(field), 10, nodes=9, chart=patch)
    total = radius**2 * 2 * np.pi * height * 1.5
    assert (seeds.orientation, seeds.total_flux_Wb) == (1, pytest.approx(total, rel=1e-13))
    x0, x1, y0, y1 = seeds.cells.T
    flux = radius**2 * 2 * np.pi * (x1 - x0) * height * ((y1 - y0) + (y1**2 - y0**2) / 2)
    np.testing.assert_allclose(flux, np.full(10, total / 10), rtol=1e-12)
    s, xi, eta = patch.Locate(seeds.points_m)
    np.testing.assert_allclose(s, 0, atol=1e-15)
    np.testing.assert_allclose(np.column_stack((xi, eta)), seeds.chart_coords, atol=1e-12)


@pytest.mark.parametrize("build, message", [
    (lambda: BuildAnnularPatch([0, 0, 0], [0, 0, 1], 0.01, r_inner_m=0.02), "radii"),
    (lambda: BuildAnnularPatch([0, 0, 0], [0, 0, 0], 0.01), "nonzero"),
    (lambda: BuildAnnularPatch([0, 0, 0], [0, 0, 1], 0.01, theta_range=(0, 7)), "theta_range"),
    (lambda: BuildCylindricalPatch([0, 0, 0], [0, 0, 1], -1.0), "radius_m"),
    (lambda: BuildCylindricalPatch([0, 0, 0], [0, 0, 1], 1.0, reference=[0, 0, 2]), "parallel"),
])
def test_degenerate_charts_are_rejected(build, message):
    """Guards: inverted radii, zero axes, overlong sectors and parallel references."""
    with pytest.raises(ValueError, match=message):
        build()



@pytest.mark.parametrize("offset", [1e-9, 1e-15, 0.0, -1e-15, -1e-9])
def test_the_seed_crossing_itself_is_not_counted(offset):
    """Guards: seed exclusion for open and closed lines, on or a rounding error off the surface.

    The polyline runs +y through the seed at x = -0.2, turns, and returns
    through x = +0.2 in -y: exactly one opposite crossing.
    """
    chart = BuildPlanarPatch([-0.4, 0, -0.2], [0.8, 0, 0], [0, 0, 0.4])  # area normal -y
    path = np.array([[-0.2, -0.05, 0], [-0.2, offset, 0], [-0.2, 0.05, 0], [0.0, 0.2, 0],
                     [0.2, 0.05, 0], [0.2, -0.05, 0], [0.0, -0.2, 0]])
    assert SurfaceCrossings(path, chart, seed_vertex=1, closed=False) == [1]
    loop = np.vstack((path[1:], [[-0.2, -0.05, 0], path[1]]))
    assert SurfaceCrossings(loop, chart, seed_vertex=0, closed=True) == [1]
    assert SurfaceCrossings(loop, chart, seed_vertex=len(loop) - 1, closed=True) == [1]


def test_vertices_on_the_surface_count_a_passage_but_not_a_touch():
    """Guards: offsets that vanish at vertices (sides 0, +, 0, - and +, 0, +)."""
    through = np.array([[0.3, 0.5, 0.0], [0.4, 0.5, 0.1], [0.5, 0.5, 0.0], [0.6, 0.5, -0.1]])
    assert SurfaceCrossings(through, UNIT, seed_vertex=0, closed=False) == [-1]
    touch = np.array([[0.3, 0.5, 0.1], [0.5, 0.5, 0.0], [0.7, 0.5, 0.1]])
    assert SurfaceCrossings(touch, UNIT, seed_vertex=0, closed=False) == []


def test_a_chord_through_a_cylinder_crosses_it_twice():
    """Guards: monotone refinement of a convex offset; sector bounds.

    Both ends of the segment x = 2 -> -2 lie outside the unit cylinder, so
    endpoint signs alone see no crossing.
    """
    chord = np.array([[3.0, 0, 0.5], [2.0, 0, 0.5], [-2.0, 0, 0.5]])
    full = BuildCylindricalPatch([0, 0, 0], [0, 0, 1], 1.0)
    assert SurfaceCrossings(chord, full, seed_vertex=0, closed=False) == [-1, 1]
    quarter = BuildCylindricalPatch([0, 0, 0], [0, 0, 1], 1.0, theta_range=(-0.5, 0.5))
    assert SurfaceCrossings(chord, quarter, seed_vertex=0, closed=False) == [-1]
    grazing = np.array([[3.0, 1.0, 0.5], [2.0, 1.0, 0.5], [-2.0, 1.0, 0.5]])
    assert SurfaceCrossings(grazing, full, seed_vertex=0, closed=False) == []


def test_a_crossing_at_the_annulus_seam_is_inside():
    """Guards: theta wrap-around at a full annulus and the end of a sector."""
    ring = BuildAnnularPatch([0, 0, 0], [0, 0, 1], 1.0, r_inner_m=0.2)
    for y in (1e-13, 0.0, -1e-13):
        segment = np.array([[0.5, 0, -0.2], [0.5, y, -0.1], [0.5, y, 0.1]])
        assert SurfaceCrossings(segment, ring, seed_vertex=0, closed=False) == [1], y
    sector = BuildAnnularPatch([0, 0, 0], [0, 0, 1], 1.0, theta_range=(0.0, np.pi / 2))
    segment = np.array([[0.5, -0.01, -0.2], [0.5, -0.01, -0.1], [0.5, -0.01, 0.1]])
    assert SurfaceCrossings(segment, sector, seed_vertex=0, closed=False) == []



def test_an_exit_through_a_cylinder_sector_is_located_on_the_surface():
    """Guards: the crossing point is the offset root, not a radial interpolation.

    (0, 0.6, 0.5) -> (2, 0.6, 0.5) leaves the unit cylinder at (0.8, 0.6, 0.5),
    theta = 0.6435, inside the sector [0.60, 0.70].
    """
    sector = BuildCylindricalPatch([0, 0, 0], [0, 0, 1], 1.0, theta_range=(0.60, 0.70))
    chord = np.array([[-0.1, 0.6, 0.5], [0.0, 0.6, 0.5], [2.0, 0.6, 0.5]])  # seed at vertex 0
    assert SurfaceCrossings(chord, sector, seed_vertex=0, closed=False) == [1]


@pytest.mark.parametrize("shift", [0.0, 1e6, 1e12])
def test_crossing_counts_do_not_change_under_translation(shift):
    """Guards: the on-surface tolerance is local, not scaled by world coordinates."""
    d = np.array([shift, -0.5 * shift, 0.0])
    patch = BuildPlanarPatch(d, [1, 0, 0], [0, 1, 0])
    through = d + np.array([[0.3, 0.5, 0.0], [0.4, 0.5, 0.1], [0.5, 0.5, 0.0], [0.6, 0.5, -0.1]])
    assert SurfaceCrossings(through, patch, seed_vertex=0, closed=False) == [-1]
    touch = d + np.array([[0.3, 0.5, 0.1], [0.5, 0.5, 0.0], [0.7, 0.5, 0.1]])
    assert SurfaceCrossings(touch, patch, seed_vertex=0, closed=False) == []


def test_field_sample_budget_is_checked_before_evaluating():
    """Guards: no grid larger than MAX_FIELD_SAMPLES reaches the caller's density."""
    from radia.flux_seeding import MAX_FIELD_SAMPLES
    calls = []

    def density(xi, eta):
        calls.append(np.broadcast(xi, eta).size)
        return 1 + 0 * xi * eta

    side = int(np.sqrt(MAX_FIELD_SAMPLES)) + 1
    with pytest.raises(ValueError, match="field samples"):
        _seed(density, 4, nodes=side)
    assert calls == []
    seeds = _seed(density, 4, nodes=3)
    calls.clear()
    with pytest.raises(ValueError, match="cell flux quadrature needs"):
        BalancedCellFluxQuadrature(density, seeds, xi_nodes=np.linspace(0, 1, 400),
                                      eta_nodes=np.linspace(0, 1, 400), order=64)
    assert calls == []


def test_a_thousand_lines_fit_the_sample_budget_at_the_defaults():
    """Guards: 33 x 33 table, 1000 seeds and an order-3 cell check stay within budget."""
    from radia.flux_seeding import MAX_FIELD_SAMPLES
    used = []

    def density(xi, eta):
        used.append(np.broadcast(xi, eta).size)
        return 1 + xi * eta + 0 * xi

    budget = SampleBudget(density)
    seeds = _seed(budget, 1000, nodes=33)
    check = BalancedCellFluxQuadrature(budget, seeds, xi_nodes=np.linspace(0, 1, 33),
                                          eta_nodes=np.linspace(0, 1, 33), order=3)
    assert sum(used) == budget.used <= MAX_FIELD_SAMPLES, used
    assert check["coverage"] == pytest.approx(1, abs=1e-12)


def test_one_placement_stays_within_the_sample_budget_across_its_evaluations():
    """Guards: the table and the seed sign check of one placement share MAX_FIELD_SAMPLES.

    316 x 316 = 99,856 table samples fit alone; the 1000-point seed check would
    take the placement to 100,856, so it is refused before that evaluation.
    """
    from radia.flux_seeding import MAX_FIELD_SAMPLES
    used = []

    def density(xi, eta):
        used.append(np.broadcast(xi, eta).size)
        return 1 + 0 * xi * eta

    with pytest.raises(ValueError, match="more than 100,000 field samples"):
        _seed(density, 1000, nodes=316)
    assert used == [316 * 316] and sum(used) <= MAX_FIELD_SAMPLES


def test_a_shared_budget_refuses_the_call_that_would_exceed_it():
    """Guards: SampleBudget counts every call and refuses before evaluating."""
    probed = []
    g = SampleBudget(lambda xi, eta: probed.append(np.broadcast(xi, eta).size) or 0 * xi, 10)
    g(np.zeros(4), np.zeros(1))
    g(np.zeros(6), np.zeros(1))
    with pytest.raises(ValueError, match="more than 10 field samples"):
        g(np.zeros(1), np.zeros(1))
    assert probed == [4, 6] and g.used == 10 and g.remaining == 0