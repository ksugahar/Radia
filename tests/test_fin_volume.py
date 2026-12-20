"""Contracts of the experimental unreduced volume-lattice fin PEEC."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest

FIXTURES = Path(__file__).resolve().parent / "coil_from_cad" / "fixtures"


def _shoelace(uv):
    x, y = uv[:, 0], uv[:, 1]
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(np.roll(x, -1), y))


@pytest.fixture(scope="module")
def short_fin():
    from radia.fin_volume import SolveFinVolume

    return SolveFinVolume(FIXTURES / "beak_fin_short.step", frequency=1000.0,
                            sigma=5.8e7, current_A=2.0, n_layers=2, n_lanes=8,
                            n_stations=7, n_outline=128, tip_lanes=8, lane_grading="uniform")


def test_dense_volume_sweep_reuses_assembly_and_matches_scalar_calls(short_fin, monkeypatch):
    """A dense sweep shares setup and preserves each independently solved point."""
    import radia.fin_volume as fin

    kwargs = dict(sigma=5.8e7, current_A=2.0, n_layers=2, n_lanes=8,
                  n_stations=7, n_outline=128, tip_lanes=8, lane_grading="uniform",
                  sweep=short_fin["sweep"])
    frequency = 500.0
    second_scalar = fin.SolveFinVolume(None, frequency=frequency, **kwargs)
    assemble = fin._assemble_fin_volume
    calls = []

    def record_assembly(*args, **kwargs):
        calls.append(kwargs["_range_check"][0])
        return assemble(*args, **kwargs)

    monkeypatch.setattr(fin, "_assemble_fin_volume", record_assembly)
    points = (1000.0, frequency)
    sweep = fin.SolveFinVolume(None, frequencies=points, **kwargs)
    assert calls == [points]
    assert len(sweep) == len(points)

    for first, scalar in zip(sweep, (short_fin, second_scalar)):
        for name in ("R_ohm", "L_H"):
            assert first[name] == pytest.approx(scalar[name], rel=1e-9, abs=0.0)
        for region, losses in scalar["segment_losses"].items():
            assert first["segment_losses"][region] == pytest.approx(losses, rel=1e-9, abs=0.0)
        assert first["energy_receipt"]["L_sha256"] == scalar["energy_receipt"]["L_sha256"]


def test_volume_lattice_topology_and_tiling(short_fin):
    """Guards: the lattice is one connected graph whose longitudinal bars
    tile each section (dual areas sum to the lane polygon area, computed
    independently by the shoelace formula) and whose branch count follows
    _lattice_branch_count.
    Assumes: beak_fin_short is star-shaped about each section centroid."""
    from radia.fin_volume import LONGITUDINAL, _lattice_branch_count

    lat, sweep = short_fin["lattice"], short_fin["sweep"]
    gates = lat.gates
    assert gates["n_branches"] == _lattice_branch_count(7, 8, 2) == len(lat.branches)
    assert gates["connected_components"] == 1
    assert gates["incidence_rank"] == gates["n_nodes"] - 1
    assert gates["min_signed_cell_area_m2"] > 0

    # Interior longitudinal bar areas between stations 2 and 3 average the
    # two section tilings; compare with the two lane-polygon areas.
    lanes = [np.asarray(f.lane_uv) for f in sweep.features]
    expected = 0.5 * (_shoelace(lanes[2]) + _shoelace(lanes[3]))
    sel = (lat.kind == LONGITUDINAL) & (lat.station == 2)
    got = float(np.sum(lat.width[sel] * lat.height[sel]))
    assert abs(got - expected) <= 1e-12 * expected, (got, expected)


def test_volume_currents_balance_and_residuals(short_fin):
    """Guards: the full port current crosses every station gap, and the
    solve meets its own KCL/KVL true-residual limit.
    Assumes: one port between the first and last station."""
    from radia.fin_volume import LONGITUDINAL

    lat, current = short_fin["lattice"], short_fin["current"]
    for s in range(6):
        sel = (lat.kind == LONGITUDINAL) & (lat.station == s)
        assert abs(np.sum(current[sel]) - 2.0) < 1e-9, (s, np.sum(current[sel]))
    res = short_fin["coil_true_residual"]
    assert res["kcl_relative"] < 1e-9 and res["kvl_relative"] < 1e-9, res
    assert short_fin["R_ohm"] > 0 and short_fin["L_H"] > 0


def test_volume_lattice_rejects_points_outside_the_section():
    """Guards: a lattice point outside its section raises instead of
    meshing air (the radial map assumes a star-shaped section).
    Assumes: shrinking a station outline to half scale exposes the
    outer lattice ring."""
    import dataclasses

    from radia.fin_sweep import FinGraphFromSTEP
    from radia.fin_volume import _build_volume_lattice

    sweep = FinGraphFromSTEP(FIXTURES / "beak_fin_short.step", n_lanes=16,
                                n_stations=7, lane_grading="uniform")
    stations = list(sweep.stations)
    stations[3] = dataclasses.replace(stations[3], uv=0.5 * stations[3].uv)
    bad = dataclasses.replace(sweep, stations=tuple(stations))
    with pytest.raises(ValueError, match="outside their section"):
        _build_volume_lattice(bad, 3)


def test_branch_budget_refuses_actual_stations_before_the_lattice(monkeypatch):
    """Guards: the dense-kernel budget uses the stations actually placed
    (feature-aligned placement can add some), before any lattice is built.
    Assumes: _lattice_branch_count(29, 24, 6) = 11836 <= 12000 < 12702 (31)."""
    from types import SimpleNamespace
    import radia.fin_sweep as fsw
    import radia.fin_volume as fv

    def graph(*a, n_stations, **k):
        return SimpleNamespace(meta={"n_stations": graph.actual})

    def lattice(*a, **k):
        raise AssertionError("lattice built")

    monkeypatch.setattr(fsw, "FinGraphFromSTEP", graph)
    monkeypatch.setattr(fv, "_build_volume_lattice", lattice)
    kw = dict(sigma=5.8e7, n_layers=6, n_lanes=24, n_stations=29)
    graph.actual = 31
    with pytest.raises(ValueError, match="31 stations after feature-aligned"):
        fv._assemble_fin_volume("x.step", **kw)
    graph.actual = 29
    with pytest.raises(AssertionError, match="lattice built"):
        fv._assemble_fin_volume("x.step", **kw)

def test_segment_losses_cover_every_branch(short_fin):
    """The disjoint lattice regions account for the peak-phasor Joule loss."""
    from radia.fin_volume import _segment_losses

    lattice = short_fin["lattice"]
    current = short_fin["current"]
    length = np.linalg.norm(lattice.branch_xyz[:, 1] - lattice.branch_xyz[:, 0], axis=1)
    resistance = length / (5.8e7 * lattice.width * lattice.height)
    branch_W = resistance * np.abs(current)**2 / 2
    loss = short_fin["segment_losses"]
    terminal_W = short_fin["R_ohm"] * 2.0**2 / 2
    assert sum(region["loss_W"] for region in loss.values()) == pytest.approx(terminal_W)
    assert sum(region["fraction"] for region in loss.values()) == pytest.approx(1.0)
    for name, port in (("start_cap", lattice.port_plus), ("end_cap", lattice.port_minus)):
        incident = np.any(lattice.branches == port, axis=1)
        assert loss[name]["loss_W"] == pytest.approx(float(branch_W[incident].sum()))
        assert loss[name]["fraction"] == pytest.approx(loss[name]["loss_W"] / terminal_W)
    with pytest.raises(RuntimeError, match="segment losses sum"):
        _segment_losses(lattice, current, resistance, 2 * terminal_W)
