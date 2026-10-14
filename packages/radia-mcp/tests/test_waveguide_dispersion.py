r"""Waveguide dispersion -- propagation above cutoff + evanescence below (#65) -- test.

beta=(2pi/c)sqrt(f^2-fc^2); lambda_g=lambda0/sqrt(1-(fc/f)^2); v_p=c/sqrt(1-(fc/f)^2);
v_g=c sqrt(1-(fc/f)^2); v_p*v_g=c^2; below cutoff alpha=(2pi/c)sqrt(fc^2-f^2). Closed-form
identities + a numerical d omega/d beta check + an FE-anchored cutoff (the propagation sequel to
the #53/#62 cutoff eigenvalues)."""
import cmath
import math
import os
import sys

import pytest

_SRC = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src"))
if _SRC not in sys.path:
    sys.path.insert(0, _SRC)

from radia_mcp.radia_ngsolve.waveguide import (rectangular_waveguide_cutoff, cutoff_frequency,
                                               waveguide_dispersion, guide_wavelength,
                                               waveguide_wave_impedance,
                                               rectangular_waveguide_te10_conductor_loss,
                                               waveguide_evanescent_attenuation,
                                               waveguide_dielectric_slab_sparams,
                                               waveguide_cascade_sparams,
                                               waveguide_offset_short_s11,
                                               waveguide_offset_short_length_from_group_delay,
                                               reflection_metrics,
                                               sparameter_group_delay,
                                               sparameter_group_delay_summary,
                                               matched_lossless_delay_line_sparameter_gate,
                                               C0)
from radia_mcp.radia_ngsolve.slot_gates import two_port_sparameter_health


def test_dielectric_slab_sparams():
    # #216: the dielectric-slab-loaded TE10 waveguide 2-port S-matrix (transmission-line) -- the MISMATCHED
    # sequel to the matched line (waveguide_dispersion / the matched-port #131). Exact gates: lossless
    # unitarity, slab->0 / eps_r=1 matched limits, quarter-wave max reflection, the air-region beta.
    a = 0.02286                                          # WR-90 width; TE10 fc = c/2a = 6.557 GHz
    s = waveguide_dielectric_slab_sparams(10e9, a, 2.2, 0.010)
    # LOSSLESS UNITARITY |S11|^2 + |S21|^2 = 1 (exact)
    assert math.isclose(s["unitarity"], 1.0, rel_tol=1e-12)
    # fc + propagation constants: beta_slab > beta_air (denser medium), Gamma < 0 for eps_r > 1
    assert math.isclose(s["fc"], 0.5 * C0 / a, rel_tol=1e-12)
    assert s["beta_slab"] > s["beta_air"] > 0.0 and s["gamma"] < 0.0
    # MATCHED limits: a zero-length slab and eps_r=1 both give S11=0, |S21|=1
    for sm in (waveguide_dielectric_slab_sparams(10e9, a, 2.2, 0.0),
               waveguide_dielectric_slab_sparams(10e9, a, 1.0, 0.010)):
        assert abs(sm["S11"]) < 1e-12 and math.isclose(sm["S21_mag"], 1.0, rel_tol=1e-12)
    # QUARTER-WAVE slab (theta=pi/2) maximises reflection at |S11| = 2|Gamma|/(1+Gamma^2)
    g = s["gamma"]
    dq = (math.pi / 2.0) / s["beta_slab"]
    sq = waveguide_dielectric_slab_sparams(10e9, a, 2.2, dq)
    assert math.isclose(sq["theta"], math.pi / 2.0, rel_tol=1e-9)
    assert math.isclose(sq["S11_mag"], 2.0 * abs(g) / (1.0 + g * g), rel_tol=1e-9)
    # the air-region beta equals the matched-line waveguide_dispersion beta (consistency with #65/#131)
    assert math.isclose(s["beta_air"], waveguide_dispersion(10e9, s["fc"])["beta"], rel_tol=1e-12)
    # validation
    with pytest.raises(ValueError):
        waveguide_dielectric_slab_sparams(5e9, a, 2.2, 0.010)        # below TE10 cutoff
    with pytest.raises(ValueError):
        waveguide_dielectric_slab_sparams(10e9, a, 0.0, 0.010)       # eps_r must be > 0


def test_reflection_metrics_return_loss_vswr():
    matched = reflection_metrics(0.0)
    assert math.isinf(matched["return_loss_db"])
    assert matched["vswr"] == 1.0
    assert matched["reflected_power_fraction"] == 0.0
    assert matched["delivered_power_fraction"] == 1.0
    assert matched["mismatch_loss_db"] == 0.0

    m = reflection_metrics(0.1j)
    assert m["gamma"] == pytest.approx(0.1)
    assert m["return_loss_db"] == pytest.approx(20.0)
    assert m["reflected_power_fraction"] == pytest.approx(0.01)
    assert m["delivered_power_fraction"] == pytest.approx(0.99)
    assert m["mismatch_loss_db"] == pytest.approx(-10.0 * math.log10(0.99))
    assert m["vswr"] == pytest.approx(1.1 / 0.9)

    short = reflection_metrics(-1.0)
    assert short["return_loss_db"] == pytest.approx(0.0)
    assert math.isinf(short["vswr"])
    assert math.isinf(short["mismatch_loss_db"])
    assert short["delivered_power_fraction"] == 0.0

    slab = waveguide_dielectric_slab_sparams(10e9, 0.02286, 2.2, 0.010)
    sm = reflection_metrics(slab["S11"])
    assert sm["gamma"] == pytest.approx(slab["S11_mag"])
    assert sm["delivered_power_fraction"] == pytest.approx(slab["S21_mag"] ** 2)

    with pytest.raises(ValueError):
        reflection_metrics(1.01)


def test_cascade_and_offset_short():
    # #221: the N-section waveguide ABCD CASCADE (generalises the single slab #216) + the OFFSET-SHORT
    # 1-port. Exact gates: one-section cascade == the slab to machine precision; det(ABCD)=1
    # (reciprocity); lossless unitarity; matched air line; transparent half-wave slab; the offset
    # short == a short-terminated air line == -exp(-2j beta_air d). (LIVE-anchored: the offset-short
    # S11(f) was reproduced by a full-wave 1-port port+PEC solve to ~3e-5, |S11|-1 ~ 5e-15.)
    a = 0.02286                                              # WR-90; TE10 fc = c/2a = 6.557 GHz
    f, er, d = 10e9, 2.2, 0.010
    # (1) ONE section reproduces waveguide_dielectric_slab_sparams to machine precision
    slab = waveguide_dielectric_slab_sparams(f, a, er, d)
    cas1 = waveguide_cascade_sparams(f, a, [(d, er)])
    assert abs(cas1["S11"] - slab["S11"]) < 1e-12 and abs(cas1["S21"] - slab["S21"]) < 1e-12
    assert cas1["n_sections"] == 1
    # reciprocity det(ABCD)=1 and lossless unitarity
    assert math.isclose(cas1["abcd_det"].real, 1.0, rel_tol=1e-12) and abs(cas1["abcd_det"].imag) < 1e-12
    assert math.isclose(cas1["unitarity"], 1.0, rel_tol=1e-12)
    # (2) a MATCHED air section (eps_r=1) -> S11=0, |S21|=1
    air = waveguide_cascade_sparams(f, a, [(d, 1.0)])
    assert abs(air["S11"]) < 1e-12 and math.isclose(air["S21_mag"], 1.0, rel_tol=1e-12)
    # (3) a HALF-WAVE slab (theta=pi) is transparent: S11=0, |S21|=1
    dhalf = math.pi / slab["beta_slab"]
    half = waveguide_cascade_sparams(f, a, [(dhalf, er)])
    assert abs(half["S11"]) < 1e-9 and math.isclose(half["S21_mag"], 1.0, rel_tol=1e-9)
    # (4) MULTI-section air|slab|air: lossless-unitary, reciprocal, and (lossless) |S11|,|S21| match
    #     the bare slab -- the air sections are reference-plane only
    multi = waveguide_cascade_sparams(f, a, [(0.005, 1.0), (d, er), (0.005, 1.0)])
    assert multi["n_sections"] == 3 and math.isclose(multi["unitarity"], 1.0, rel_tol=1e-12)
    assert math.isclose(multi["abcd_det"].real, 1.0, rel_tol=1e-9) and abs(multi["abcd_det"].imag) < 1e-9
    assert math.isclose(multi["S11_mag"], slab["S11_mag"], rel_tol=1e-9)
    assert math.isclose(multi["S21_mag"], slab["S21_mag"], rel_tol=1e-9)
    # (5) OFFSET SHORT: |S11|=1, S11 = -exp(-2j beta_air d)
    os_ = waveguide_offset_short_s11(f, a, d)
    assert math.isclose(os_["S11_mag"], 1.0, rel_tol=1e-12)
    assert abs(os_["S11"] - (-cmath.exp(-2j * os_["beta_air"] * d))) < 1e-12
    # a short-terminated air line (Gamma_L=-1) reproduces it: Gamma_in = -S21^2 (S11=S22=0)
    gin = air["S11"] + air["S21"] * air["S21"] * (-1.0) / (1.0 - air["S11"] * (-1.0))
    assert abs(gin - os_["S11"]) < 1e-9
    # the offset-short beta_air equals the matched-line dispersion beta (consistency with #65/#216)
    assert math.isclose(os_["beta_air"], waveguide_dispersion(f, os_["fc"])["beta"], rel_tol=1e-12)
    # validation
    with pytest.raises(ValueError):
        waveguide_cascade_sparams(5e9, a, [(d, er)])            # below TE10 cutoff
    with pytest.raises(ValueError):
        waveguide_cascade_sparams(f, a, [])                     # empty cascade
    with pytest.raises(ValueError):
        waveguide_offset_short_s11(5e9, a, d)                   # below cutoff


def test_sparameter_group_delay_matches_offset_short_phase_slope():
    a = 0.02286
    f0 = 10e9
    d = 0.040
    df = 1.0e6
    freqs = [f0 + k * df for k in range(-2, 3)]
    trace = [waveguide_offset_short_s11(f, a, d)["S11"] for f in freqs]
    delays = sparameter_group_delay(freqs, trace)
    ref = waveguide_offset_short_s11(f0, a, d)["group_delay"]
    recovered = waveguide_offset_short_length_from_group_delay(f0, a, ref)
    sampled = waveguide_offset_short_length_from_group_delay(f0, a, delays[2])

    assert delays[2] == pytest.approx(ref, rel=5e-7)
    assert recovered["offset_length"] == pytest.approx(d, rel=1e-14)
    assert sampled["offset_length"] == pytest.approx(d, rel=5e-7)
    assert recovered["v_group"] == pytest.approx(waveguide_dispersion(f0, recovered["fc"])["v_group"])
    assert all(t > 0.0 for t in delays)
    assert sparameter_group_delay([1.0, 2.0], [1.0, 1.0]) == pytest.approx([0.0, 0.0])

    with pytest.raises(ValueError):
        waveguide_offset_short_length_from_group_delay(f0, a, -1e-12)
    with pytest.raises(ValueError):
        waveguide_offset_short_length_from_group_delay(5e9, a, ref)
    with pytest.raises(ValueError):
        sparameter_group_delay([1.0], [1.0])
    with pytest.raises(ValueError):
        sparameter_group_delay([1.0, 1.0], [1.0, 1.0])
    with pytest.raises(ValueError):
        sparameter_group_delay([1.0, 2.0], [1.0])


def test_sparameter_group_delay_summary_unwraps_touchstone_like_phase():
    tau = 3.2e-9
    freqs = [0.9e9 + 0.025e9 * i for i in range(9)]
    trace = [0.83 * cmath.exp(-1j * 2.0 * math.pi * f * tau) for f in freqs]

    summary = sparameter_group_delay_summary(freqs, trace, expected_group_delay_s=tau, rtol=1.0e-12)

    assert summary["schema"] == "radia-ngsolve.sparameter-group-delay-summary.v1"
    assert summary["status"] == "ok"
    assert summary["n_points"] == len(freqs)
    assert summary["mean_group_delay_s"] == pytest.approx(tau, rel=1.0e-12)
    assert summary["span_group_delay_s"] < 1.0e-21
    assert summary["negative_group_delay_count"] == 0
    assert summary["max_rel_error"] < 1.0e-12


def test_continuous_loop_slot47_commercial_em_solver_touchstone_delay_line_contract():
    tau = 1.75e-9
    freqs = [1.8e9, 1.9e9, 2.0e9, 2.1e9, 2.2e9]
    s11 = 0.02 + 0.0j
    s21_abs = 0.78
    trace = [s21_abs * cmath.exp(-1j * 2.0 * math.pi * f * tau) for f in freqs]
    rows = [
        two_port_sparameter_health(s11, s21, s12=s21, s22=s11, tol=1.0e-9)
        for s21 in trace
    ]
    delays = sparameter_group_delay_summary(freqs, trace, expected_group_delay_s=tau, rtol=1.0e-12)

    assert delays["schema"] == "radia-ngsolve.sparameter-group-delay-summary.v1"
    assert delays["status"] == "ok"
    assert delays["mean_group_delay_s"] == pytest.approx(1.7500000000000024e-09)
    assert delays["span_group_delay_s"] < 2.0e-23
    assert delays["max_rel_error"] < 1.0e-12
    assert all(row["status"] == "ok" for row in rows)
    assert all(row["passive"] is True and row["reciprocal"] is True for row in rows)
    assert max(row["max_singular_value_squared"] for row in rows) == pytest.approx(0.6399999999999999)

    active = two_port_sparameter_health(0.05, 1.02, s12=1.02, s22=0.05, tol=1.0e-9)
    assert active["status"] == "needs_attention"
    assert active["passive"] is False
    assert active["max_singular_value_squared"] == pytest.approx(1.1449000000000003)


def test_continuous_loop_slot63_lossless_delay_line_phase_sampling_gate():
    tau = 3.2e-9
    freqs = [0.9e9 + 0.025e9 * i for i in range(9)]

    gate = matched_lossless_delay_line_sparameter_gate(
        freqs,
        tau,
        rtol=1.0e-12,
        tol=1.0e-12,
    )

    assert gate["schema"] == "radia-ngsolve.matched-lossless-delay-line-sparameter-gate.v1"
    assert gate["status"] == "ok"
    assert gate["checks"]["matched_ports_ok"] is True
    assert gate["checks"]["lossless_power_ok"] is True
    assert gate["checks"]["phase_sampling_step_below_pi"] is True
    assert gate["raw_phase_jump_count"] >= 1
    assert gate["max_true_phase_step_rad"] < math.pi
    assert gate["group_delay"]["mean_group_delay_s"] == pytest.approx(tau, rel=1.0e-12)
    assert gate["group_delay"]["span_group_delay_s"] < 1.0e-21
    assert all(row["s11"]["abs"] == pytest.approx(0.0) for row in gate["rows"])
    assert all(row["s21"]["abs"] == pytest.approx(1.0) for row in gate["rows"])

    sparse = matched_lossless_delay_line_sparameter_gate(
        [0.9e9, 1.1e9],
        tau,
        rtol=1.0e-12,
        tol=1.0e-12,
    )
    assert sparse["status"] == "needs_attention"
    assert sparse["checks"]["phase_sampling_step_below_pi"] is False
    assert sparse["group_delay"]["status"] == "needs_attention"


def test_dispersion_identities():
    fc = rectangular_waveguide_cutoff(0.02286, 0.01016, 1, 0)     # WR-90 TE10
    for f in (8e9, 10e9, 12e9, 15e9):
        d = waveguide_dispersion(f, fc)
        # the reciprocal velocity identity v_p * v_g = c^2 (exact)
        assert math.isclose(d["v_phase"] * d["v_group"], C0 ** 2, rel_tol=1e-12)
        # phase super-luminal, group sub-luminal
        assert d["v_phase"] > C0 > d["v_group"] > 0.0
        # guide-wavelength relation 1/lg^2 = 1/l0^2 - 1/lc^2 (exact) and lg > l0
        lam0, lam_c = C0 / f, C0 / fc
        assert math.isclose(1.0 / d["lambda_g"] ** 2, 1.0 / lam0 ** 2 - 1.0 / lam_c ** 2, rel_tol=1e-12)
        assert d["lambda_g"] > lam0
        assert math.isclose(guide_wavelength(f, fc), d["lambda_g"], rel_tol=1e-12)
        # group velocity == d omega/d beta from omega(beta) = c sqrt(beta^2 + kc^2) (central diff)
        kc = 2.0 * math.pi * fc / C0
        db = d["beta"] * 1e-6
        w = lambda bb: C0 * math.sqrt(bb * bb + kc * kc)
        vg_num = (w(d["beta"] + db) - w(d["beta"] - db)) / (2.0 * db)
        assert math.isclose(vg_num, d["v_group"], rel_tol=1e-6)


def test_waveguide_wave_impedance_limits_and_duality():
    fc = rectangular_waveguide_cutoff(0.02286, 0.01016, 1, 0)
    eta0 = 4.0e-7 * math.pi * C0

    for f in (8e9, 10e9, 20e9):
        zte = waveguide_wave_impedance(f, fc, "TE")
        ztm = waveguide_wave_impedance(f, fc, "TM")
        d = waveguide_dispersion(f, fc)
        s = math.sqrt(1.0 - d["fc_over_f"] ** 2)
        assert math.isclose(zte["Z"], eta0 / s, rel_tol=1e-12)
        assert math.isclose(ztm["Z"], eta0 * s, rel_tol=1e-12)
        assert math.isclose(zte["Z"] * ztm["Z"], eta0 ** 2, rel_tol=1e-12)

    near = waveguide_wave_impedance(1.000001 * fc, fc, "TE")["Z"]
    assert near > 700.0 * eta0
    assert waveguide_wave_impedance(100.0 * fc, fc, "TE")["Z"] == pytest.approx(eta0, rel=1e-4)
    assert waveguide_wave_impedance(1.000001 * fc, fc, "TM")["Z"] < eta0 / 700.0
    assert waveguide_wave_impedance(100.0 * fc, fc, "TM")["Z"] == pytest.approx(eta0, rel=1e-4)

    with pytest.raises(ValueError):
        waveguide_wave_impedance(fc, fc, "TE")
    with pytest.raises(ValueError):
        waveguide_wave_impedance(10e9, fc, "TEM")


def test_rectangular_waveguide_te10_conductor_loss():
    a, b, sigma = 0.02286, 0.01016, 5.8e7
    f = 10.0e9
    loss = rectangular_waveguide_te10_conductor_loss(f, a, b, sigma, length=0.10)

    fc = rectangular_waveguide_cutoff(a, b, 1, 0)
    k0 = 2.0 * math.pi * f / C0
    kc = math.pi / a
    beta = math.sqrt(k0 * k0 - kc * kc)
    eta0 = 4.0e-7 * math.pi * C0
    rs = math.sqrt(2.0 * math.pi * f * 4.0e-7 * math.pi / (2.0 * sigma))
    alpha = rs * (2.0 * b * kc * kc + a * k0 * k0) / (eta0 * k0 * beta * a * b)

    assert loss["fc"] == pytest.approx(fc)
    assert loss["surface_resistance_ohm"] == pytest.approx(rs)
    assert loss["alpha_np_per_m"] == pytest.approx(alpha)
    assert loss["alpha_db_per_m"] == pytest.approx(20.0 * math.log10(math.e) * alpha)
    assert loss["S21_mag"] == pytest.approx(math.exp(-alpha * 0.10))
    assert loss["insertion_loss_db"] == pytest.approx(20.0 * math.log10(math.e) * alpha * 0.10)
    assert loss["power_loss_fraction"] == pytest.approx(1.0 - math.exp(-2.0 * alpha * 0.10))

    # Conductivity scaling is exact at fixed frequency: R_s and alpha are proportional to 1/sqrt(sigma).
    better = rectangular_waveguide_te10_conductor_loss(f, a, b, 4.0 * sigma)
    assert better["alpha_np_per_m"] == pytest.approx(0.5 * loss["alpha_np_per_m"])
    assert better["skin_depth_m"] == pytest.approx(0.5 * loss["skin_depth_m"])

    # Near cutoff the transmitted power collapses, so wall-loss attenuation rises sharply.
    near = rectangular_waveguide_te10_conductor_loss(1.001 * fc, a, b, sigma)
    high = rectangular_waveguide_te10_conductor_loss(5.0 * fc, a, b, sigma)
    assert near["alpha_np_per_m"] > 5.0 * high["alpha_np_per_m"]

    with pytest.raises(ValueError):
        rectangular_waveguide_te10_conductor_loss(fc, a, b, sigma)
    with pytest.raises(ValueError):
        rectangular_waveguide_te10_conductor_loss(f, a, b, sigma, length=-1.0)


def test_cutoff_and_high_frequency_limits():
    fc = 6.5571e9
    # propagation branch raises at/below cutoff; evanescent branch raises at/above it
    with pytest.raises(ValueError):
        waveguide_dispersion(fc, fc)
    with pytest.raises(ValueError):
        waveguide_dispersion(0.9 * fc, fc)
    with pytest.raises(ValueError):
        waveguide_evanescent_attenuation(fc, fc)
    # just above cutoff: v_g -> 0, v_p -> inf, beta -> 0
    d = waveguide_dispersion(1.0001 * fc, fc)
    assert d["v_group"] < 0.02 * C0 and d["v_phase"] > 50.0 * C0
    assert waveguide_dispersion(1.000001 * fc, fc)["beta"] < 1.0
    # high frequency: both velocities -> c
    d = waveguide_dispersion(100.0 * fc, fc)
    assert math.isclose(d["v_phase"], C0, rel_tol=1e-3)
    assert math.isclose(d["v_group"], C0, rel_tol=1e-3)


def test_evanescent_limits():
    fc = 6.5571e9
    kc = 2.0 * math.pi * fc / C0
    # alpha -> k_c as f -> 0, and alpha -> 0 as f -> fc
    assert math.isclose(waveguide_evanescent_attenuation(1e-3 * fc, fc), kc, rel_tol=1e-3)
    assert waveguide_evanescent_attenuation(0.9999 * fc, fc) < 0.02 * kc
    assert waveguide_evanescent_attenuation(0.999999 * fc, fc) < 1.0     # continuity at cutoff
