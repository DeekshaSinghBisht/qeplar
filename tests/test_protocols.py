"""Tests for decoy-state BB84, BBM92 and protocol-level pass statistics."""

import itertools
import math
from datetime import datetime, timedelta, timezone

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from orbitq.channel import (
    background_yield_per_pulse,
    bb84_secret_key_rate,
    bbm92_key_rate,
    bbm92_parameters,
    decoy_bb84_key_rate,
    decoy_bb84_parameters,
    join_dual_downlink,
    optimal_decoy_mu,
    pass_protocol_stats,
)
from orbitq.models import PassResult

# GYS experiment parameters used by Ma, Qi, Zhao & Lo, PRA 72, 012326 (2005)
GYS = {"eta_bob": 0.045, "alpha": 0.21, "Y0": 1.7e-6, "e_d": 0.033, "f": 1.22}


def gys_rate(L_km, mu=0.48, nu=0.05):
    eta = GYS["eta_bob"] * 10 ** (-GYS["alpha"] * L_km / 10)
    # Rate per pulse: pulse_rate = 1, background expressed directly as Y0 per pulse.
    return decoy_bb84_key_rate(eta, 1.0, GYS["Y0"], mu=mu, nu=nu, intrinsic_error=GYS["e_d"],
                               reconciliation_efficiency=GYS["f"], gate_window_s=1.0)


class TestDecoy:
    def test_gys_max_distance_matches_ma_2005(self):
        """Vacuum + weak decoy (μ=0.48, ν=0.05): paper reports 140.55 km."""
        lo, hi = 100.0, 200.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if gys_rate(mid) > 0 else (lo, mid)
        assert lo == pytest.approx(140.55, abs=0.5)

    def test_gys_zero_distance_below_infinite_decoy_bound(self):
        r0 = gys_rate(0.0)
        assert 0.9 * 2.55e-3 < r0 <= 2.55e-3

    def test_rate_decreases_with_distance(self):
        rates = [gys_rate(L) for L in (0, 25, 50, 75, 100, 125)]
        assert all(a > b for a, b in itertools.pairwise(rates))

    @given(eta=st.floats(1e-6, 1.0), y0=st.floats(0.0, 1e-3))
    @settings(max_examples=60, deadline=None)
    def test_y1_lower_bound_is_valid(self, eta, y0):
        p = decoy_bb84_parameters(eta, y0, mu=0.5, nu=0.1)
        true_y1 = eta + y0 - eta * y0
        assert p["Y1_L"] <= true_y1 * (1 + 1e-9) + 1e-15
        assert 0.0 <= p["e1_U"] <= 0.5

    def test_gains_are_poisson(self):
        eta, y0 = 1e-3, 1e-6
        p = decoy_bb84_parameters(eta, y0, mu=0.5, nu=0.1)
        assert p["Q_mu"] == pytest.approx(y0 + 1 - math.exp(-eta * 0.5), rel=1e-9)
        assert p["Q_nu"] < p["Q_mu"]

    def test_zero_transmittance_gives_zero_key(self):
        assert decoy_bb84_key_rate(0.0, 1e8, 1000.0) == 0.0

    def test_decoy_below_ideal_single_photon(self):
        for eta in (1e-2, 1e-3, 1e-4):
            assert decoy_bb84_key_rate(eta, 1e8, 1000.0) < float(bb84_secret_key_rate(eta, 1e8, 1000.0))

    @pytest.mark.parametrize("mu,nu", [(0.1, 0.1), (0.1, 0.5), (0.5, 0.0), (0.5, -0.1)])
    def test_invalid_intensities_raise(self, mu, nu):
        with pytest.raises(ValueError):
            decoy_bb84_parameters(1e-3, 1e-6, mu=mu, nu=nu)

    def test_optimal_mu_beats_default(self):
        mu_opt, r_opt = optimal_decoy_mu(1e-3, 1e8, 1000.0)
        assert 0.1 < mu_opt <= 1.2
        assert r_opt >= decoy_bb84_key_rate(1e-3, 1e8, 1000.0) * (1 - 1e-12)

    def test_background_yield_per_pulse(self):
        # Poisson probability of at least one background click in the gate
        assert background_yield_per_pulse(1000.0, 1e8) == pytest.approx(-math.expm1(-1e-5), rel=1e-12)
        assert background_yield_per_pulse(1000.0, 1e8, gate_window_s=1e-9) == pytest.approx(1e-6, rel=1e-5)
        assert background_yield_per_pulse(1e12, 1e8) == pytest.approx(1.0)
        assert background_yield_per_pulse(0.0, 1e8) == 0.0

    def test_high_background_kills_key(self):
        assert decoy_bb84_key_rate(1e-4, 1e8, 1e9) == 0.0


class TestBBM92:
    def test_multipair_accidentals_without_background(self):
        """Zero background: only multi-pair accidentals A = R² η_A η_B τ add errors."""
        r, ea, eb, tau, ed = 5.9e6, 1e-2, 1e-2, 2.5e-9, 0.02
        p = bbm92_parameters(ea, eb, r, 0.0, 0.0, tau, intrinsic_error=ed)
        c, a = r * ea * eb, r**2 * ea * eb * tau
        assert p["qber"] == pytest.approx((ed * c + a / 2) / (c + a), rel=1e-12)

    def test_low_pair_rate_qber_equals_intrinsic(self):
        p = bbm92_parameters(1e-2, 1e-2, 1e3, 0.0, 0.0, intrinsic_error=0.02)
        assert p["qber"] == pytest.approx(0.02, abs=1e-5)

    def test_qber_bounded(self):
        p = bbm92_parameters(1e-6, 1e-6, 1e6, 1e7, 1e7)
        assert 0.0 <= p["qber"] <= 0.5 + 1e-12

    def test_accidentals_raise_qber(self):
        quiet = bbm92_parameters(1e-3, 1e-3, background_rate_a_hz=10.0, background_rate_b_hz=10.0)
        noisy = bbm92_parameters(1e-3, 1e-3, background_rate_a_hz=1e5, background_rate_b_hz=1e5)
        assert noisy["qber"] > quiet["qber"]

    @given(ea=st.floats(1e-6, 1.0), eb=st.floats(1e-6, 1.0))
    @settings(max_examples=40, deadline=None)
    def test_symmetric_in_stations(self, ea, eb):
        assert bbm92_key_rate(ea, eb, 5.9e6, 500.0, 2000.0) == pytest.approx(
            bbm92_key_rate(eb, ea, 5.9e6, 2000.0, 500.0), rel=1e-9, abs=1e-12)

    def test_rate_scales_with_both_links(self):
        assert bbm92_key_rate(1e-2, 1e-2) > bbm92_key_rate(1e-2, 1e-3) > bbm92_key_rate(1e-3, 1e-3)

    def test_zero_at_high_background(self):
        assert bbm92_key_rate(1e-4, 1e-4, background_rate_a_hz=1e8, background_rate_b_hz=1e8) == 0.0

    def test_zero_with_dead_link(self):
        assert bbm92_key_rate(0.0, 0.5) == 0.0

    def test_micius_order_of_magnitude(self):
        """Yin et al. 2017/2020: ~-67 dB total two-downlink loss → sub-bit/s keys."""
        eta = 10 ** (-33.5 / 10)
        p = bbm92_parameters(eta, eta, 5.9e6, 500.0, 500.0, intrinsic_error=0.03)
        assert 0.5 < p["coincidence_hz"] < 3.0
        assert 0.03 < p["qber"] < 0.06
        r = bbm92_key_rate(eta, eta, 5.9e6, 500.0, 500.0, intrinsic_error=0.03)
        assert 0.1 < r < 1.0  # asymptotic; experiment: 0.12 bit/s finite-key


def _results(start_s, n, eta=1e-3, bg=500.0):
    t0 = datetime(2024, 1, 1, tzinfo=timezone.utc)
    return [PassResult(time_utc=t0 + timedelta(seconds=10 * (start_s + i)), elevation_deg=45.0,
                       azimuth_deg=0.0, slant_range_km=800.0, transmittance_eta=eta,
                       background_rate_hz=bg, depolarizing_prob=0.01) for i in range(n)]


class TestPassProtocolStats:
    def test_join_by_timestamp(self):
        joined = join_dual_downlink(_results(0, 10), _results(4, 10))
        assert len(joined) == 6
        assert all(ra.time_utc == rb.time_utc == t for t, ra, rb in joined)

    def test_bb84_matches_direct(self):
        res = _results(0, 5)
        stats = pass_protocol_stats(res, "bb84", 1e8)
        expected = float(bb84_secret_key_rate(1e-3, 1e8, 500.0))
        assert stats["mean_skr_hz"] == pytest.approx(expected)
        assert stats["total_key_bits"] == pytest.approx(expected * 5 * 10)

    def test_decoy_below_bb84(self):
        res = _results(0, 5)
        assert (pass_protocol_stats(res, "decoy")["total_key_bits"]
                < pass_protocol_stats(res, "bb84")["total_key_bits"])

    def test_decoy_kwargs_forwarded(self):
        res = _results(0, 3)
        a = pass_protocol_stats(res, "decoy", mu=0.6, nu=0.05)["mean_skr_hz"]
        assert a == pytest.approx(decoy_bb84_key_rate(1e-3, 1e8, 500.0, mu=0.6, nu=0.05))

    def test_bbm92_uses_overlap_only(self):
        stats = pass_protocol_stats(_results(0, 10), "bbm92", 5.9e6, results_b=_results(5, 10))
        assert stats["n_steps"] == 5

    def test_bbm92_requires_second_station(self):
        with pytest.raises(ValueError, match="results_b"):
            pass_protocol_stats(_results(0, 3), "bbm92")

    def test_unknown_protocol(self):
        with pytest.raises(ValueError, match="unknown protocol"):
            pass_protocol_stats(_results(0, 3), "e91")

    def test_no_overlap_gives_zero(self):
        stats = pass_protocol_stats(_results(0, 3), "bbm92", results_b=_results(100, 3))
        assert stats["n_steps"] == 0 and stats["total_key_bits"] == 0.0
