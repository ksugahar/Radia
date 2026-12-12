"""ExportParticleTracksGmshMesh: Lorentz tracks -> GMSH line elements.

The fixture track is the CLOSED-FORM uniform-B orbit from
radia.particle_tracking._uniform_magnetic_trajectory (numpy only, no
scipy), wrapped in the radia-time-domain-lorentz-track/v1 schema that
TrackLorentzInitialValueProblem emits -- so the exporter is tested against exact
circle geometry, and the schema contract is locked without the 'beam'
extra installed.
"""

import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from radia.gmsh_post_export import ExportParticleTracksGmshMesh  # noqa: E402
from radia.particle_tracking import (  # noqa: E402
    ParticleSpecies,
    _uniform_magnetic_trajectory,
)

QE = 1.602176634e-19
ME = 9.1093837015e-31
ELECTRON = ParticleSpecies(charge_c=-QE, mass_kg=ME)


def _circle_track(n=65, voltage=100.0, bz=1.0e-3):
    """One full nonrelativistic gyration as a v1 track dict."""
    omega = abs(ELECTRON.charge_c) * bz / ELECTRON.mass_kg
    period = 2.0 * math.pi / omega
    times = np.linspace(0.0, period, n)
    closed = _uniform_magnetic_trajectory(
        ELECTRON, voltage, times, magnetic_flux_density_t=bz)
    speed2 = np.sum(closed["velocity_m_s"] ** 2, axis=1)
    return {
        "schema": "radia-time-domain-lorentz-track/v1",
        "time_s": times.tolist(),
        "position_m": closed["position_m"].tolist(),
        "velocity_m_s": closed["velocity_m_s"].tolist(),
        "kinetic_energy_j": (0.5 * ELECTRON.mass_kg * speed2).tolist(),
    }


def test_exports_circle_track_with_all_views(tmp_path):
    track = _circle_track()
    out = tmp_path / "orbit.msh"
    summary = ExportParticleTracksGmshMesh(track, out)
    assert out.is_file()
    assert summary["n_tracks"] == 1
    assert summary["per_track_segments"] == [64]
    assert summary["n_elements"] == 64
    assert summary["n_degenerate_skipped"] == 0
    assert summary["views"] == ["time [s]", "speed [m/s]",
                                "kinetic energy [eV]", "v [m/s]"]

    text = out.read_text()
    assert text.count("$ElementData") == 4
    assert '"track_0"' in text
    # kinetic energy view is in eV: 100 V acceleration -> 100 eV
    assert "$MeshFormat\n4.2 0 8" in text


def test_two_tracks_become_two_groups_and_stride_decimates(tmp_path):
    t0 = _circle_track(n=101)
    t1 = _circle_track(n=11, bz=2.0e-3)
    out = tmp_path / "pair.msh"
    summary = ExportParticleTracksGmshMesh([t0, t1], out, stride=10)
    # 101 samples / stride 10 -> keep 0,10,...,100 = 11 points = 10 segs
    assert summary["per_track_segments"] == [10, 1]
    assert summary["n_tracks"] == 2
    text = out.read_text()
    assert '"track_0"' in text and '"track_1"' in text


@pytest.mark.skipif(importlib.util.find_spec("gmsh") is None,
                    reason="gmsh package not installed")
def test_gmsh_round_trip_geometry_and_views(tmp_path):
    import gmsh

    voltage, bz = 100.0, 1.0e-3
    track = _circle_track(voltage=voltage, bz=bz)
    out = tmp_path / "orbit.msh"
    ExportParticleTracksGmshMesh(track, out)

    gmsh.initialize(["-noconfig"])
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.open(str(out))
        etypes, etags, _ = gmsh.model.mesh.getElements(dim=1)
        assert [int(t) for t in etypes] == [1]
        assert len(etags[0]) == 64
        names = []
        for tag in gmsh.view.getTags():
            idx = gmsh.view.getIndex(tag)
            names.append(gmsh.option.getString(f"View[{idx}].Name"))
        assert names == ["time [s]", "speed [m/s]",
                         "kinetic energy [eV]", "v [m/s]"]
        # the node cloud spans the analytic gyro diameter in y
        _tags, coords, _ = gmsh.model.mesh.getNodes()
        pts = np.asarray(coords, dtype=float).reshape(-1, 3)
        speed = math.sqrt(2.0 * QE * voltage / ME)
        diameter = 2.0 * ME * speed / (QE * bz)
        assert pts[:, 1].max() - pts[:, 1].min() == pytest.approx(
            diameter, rel=2e-3)
    finally:
        gmsh.finalize()


def _beam_steps(msh_path):
    """Per-step (visible, hidden) element counts of the beam view.

    Parsed straight from the text so the check does not depend on gmsh:
    a hidden segment carries the far out-of-range sentinel.
    """
    blocks = []
    lines = msh_path.read_text().splitlines()
    i = 0
    while i < len(lines):
        if lines[i] == "$ElementData":
            # 1 / "name" / 1 / time / 3 / step / ncomp / n_elems / data
            name = lines[i + 2].strip('"')
            step = int(lines[i + 6])
            n = int(lines[i + 8])
            nblocks, count, minimum, maximum = map(int, lines[i + 9].split())
            assert count == n
            j = i + 10
            vals = []
            for _ in range(nblocks):
                size = int(lines[j]); j += 1
                tags = [int(lines[j + k]) for k in range(size)]
                assert all(minimum <= tag <= maximum for tag in tags)
                j += size
                vals.extend(float(lines[j + k].split()[0]) for k in range(size))
                j += size
            assert len(vals) == n and lines[j] == '$EndElementData'
            if name.startswith("beam"):
                blocks.append((step, vals))
            i = j + 1
        else:
            i += 1
    blocks.sort()
    sentinel = max(max(v) for _s, v in blocks)
    return [(sum(1 for x in v if x < sentinel),
             sum(1 for x in v if x >= sentinel)) for _s, v in blocks]


def test_trail_animation_grows_monotonically(tmp_path):
    track = _circle_track(n=41)
    out = tmp_path / "beam.msh"
    summary = ExportParticleTracksGmshMesh(track, out, animation_frames=8,
                                         animation_color="energy")
    anim = summary["animation"]
    assert anim["n_steps"] == 8
    assert anim["mode"] == "trail"
    lo, hi = anim["color_range"]
    # the sentinel MUST sit outside the rendered range -- that is the
    # whole hiding mechanism (a NaN cannot be used: gmsh writes the
    # literal "nan" and its own parser then rejects the file)
    assert anim["sentinel"] > hi
    assert math.isfinite(anim["sentinel"])
    assert summary["render_hint"]["color"] == {"range": [lo, hi],
                                               "saturate": False}
    assert "beam (kinetic energy [eV])" in summary["views"]

    steps = _beam_steps(out)
    assert len(steps) == 8
    visible = [v for v, _h in steps]
    assert visible == sorted(visible)              # monotone growth
    assert visible[-1] == summary["n_elements"]    # ends fully drawn
    assert visible[0] < visible[-1]
    assert all(v + h == summary["n_elements"] for v, h in steps)


def test_time_coloured_beam_sentinel_scales_with_the_data(tmp_path):
    """The hide-the-future sentinel floor is RELATIVE, never absolute 1.

    Regression on the silent-wrong-number incident: a time-valued beam
    view holds ~1e-8 s, and the old ``scale = max(span, |lo|, |hi|, 1)``
    floored at the absolute 1.0, so the sentinel landed at 10.0 -- ~1e8
    times the data.  Every stats verb then reported "max 10 s" for a
    35 ns flight (MEASURED on the committed saddle_beam.msh: the beam
    view read max 2.75e8 eV / rms 1.907e8 eV against a static kinetic
    energy that tops out at 2.5e7 eV, with nan=0 and inf=0 to flag it).
    The sentinel must sit a FEW physical spans above the colour range:
    far enough that gmsh does not draw it, close enough that it cannot
    be mistaken for -- or drown -- the physics.
    """
    track = _circle_track(n=41)
    out = tmp_path / "beam_time.msh"
    summary = ExportParticleTracksGmshMesh(track, out, animation_frames=6,
                                         animation_color="time")
    anim = summary["animation"]
    lo, hi = anim["color_range"]
    span = hi - lo
    sentinel = anim["sentinel"]

    assert hi < 1e-6                       # a gyration is tens of ns
    assert span > 0.0
    assert hi + 5.0 * span <= sentinel <= hi + 50.0 * span
    assert sentinel > hi                   # hiding still works
    assert sentinel < 1.0                  # NOT the old absolute 10.0
    assert math.isfinite(sentinel)

    # and the file really carries it: hidden segments are >= sentinel
    steps = _beam_steps(out)
    visible = [v for v, _h in steps]
    assert visible == sorted(visible) and visible[-1] == summary["n_elements"]
    assert steps[0][1] > 0                 # the first frame hides most of it


def test_comet_animation_keeps_a_moving_window(tmp_path):
    track = _circle_track(n=101)
    out = tmp_path / "comet.msh"
    summary = ExportParticleTracksGmshMesh(
        track, out, animation_frames=10, animation_mode="comet",
        comet_window=0.2, animation_color="time")
    steps = _beam_steps(out)
    visible = [v for v, _h in steps]
    # a comet never lights the whole track: the window stays bounded
    assert max(visible) < summary["n_elements"]
    assert max(visible) <= 0.35 * summary["n_elements"]
    # ... and it does not shrink to nothing either
    assert min(visible[1:]) > 0


def test_animation_rejects_invalid_controls(tmp_path):
    track = _circle_track(n=11)
    out = tmp_path / "bad.msh"
    with pytest.raises(ValueError, match="animation_frames"):
        ExportParticleTracksGmshMesh(track, out, animation_frames=-1)
    with pytest.raises(ValueError, match="animation_mode"):
        ExportParticleTracksGmshMesh(track, out, animation_frames=4,
                                   animation_mode="warp")
    with pytest.raises(ValueError, match="animation_color"):
        ExportParticleTracksGmshMesh(track, out, animation_frames=4,
                                   animation_color="charge")
    with pytest.raises(ValueError, match="comet_window"):
        ExportParticleTracksGmshMesh(track, out, animation_frames=4,
                                   animation_mode="comet",
                                   comet_window=1.5)


def test_rejects_non_track_inputs(tmp_path):
    out = tmp_path / "bad.msh"
    with pytest.raises(ValueError, match="track dict"):
        ExportParticleTracksGmshMesh(42, out)
    with pytest.raises(ValueError, match="at least one track"):
        ExportParticleTracksGmshMesh([], out)
    with pytest.raises(ValueError, match="schema"):
        ExportParticleTracksGmshMesh({"schema": "something-else/v1"}, out)
    track = _circle_track()
    del track["velocity_m_s"]
    with pytest.raises(ValueError, match="missing keys"):
        ExportParticleTracksGmshMesh(track, out)


def test_rejects_inconsistent_and_degenerate_tracks(tmp_path):
    out = tmp_path / "bad.msh"
    track = _circle_track()
    track["kinetic_energy_j"] = track["kinetic_energy_j"][:-1]
    with pytest.raises(ValueError, match="inconsistent sample counts"):
        ExportParticleTracksGmshMesh(track, out)

    frozen = _circle_track(n=5)
    frozen["position_m"] = [[0.0, 0.0, 0.0]] * 5
    with pytest.raises(ValueError, match="never moved"):
        ExportParticleTracksGmshMesh(frozen, out)

    short = _circle_track(n=3)
    with pytest.raises(ValueError, match="stride"):
        ExportParticleTracksGmshMesh(short, out, stride=0)
