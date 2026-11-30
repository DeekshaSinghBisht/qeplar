"""Finite-key decoy BB84 (Lim et al., PRA 89, 022307, 2014)."""

import math
from datetime import datetime, timezone

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from orbitq.finite_key import (
    FiniteKeyResult,
    decoy_expected_counts,
    decoy_finite_key,
    lim2014_key_length,
    pass_finite_key,
)

T0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)

# Lim et al. evaluation model (fibre, Sec. IV of the paper)
PDC, PAP, EBOB, EMIS = 6e-7, 4e-2, 0.1, 5e-3
# Parameters optimised by orbitq for n_X = 1e4 at 115 km (q_x, p1, p2/(1-p1), mu1, mu2)
LIM_OPT = (0.3028, 0.0388, 0.5336, 0.4839, 0.1)


def _lim_point(distance_km, n_x_target, x=LIM_OPT):
    q_x, p1, frac, m1, m2 = x
    p2 = (1 - p1) * frac
    p = (p1, p2, 1 - p1 - p2)
    mu = (m1, m2, 2e-4)
    eta = EBOB * 10 ** (-0.02 * distance_km)
    unit = decoy_expected_counts([eta], [1.0], [2 * PDC], mu, p, q_x, EMIS, PAP)
    n = n_x_target / sum(unit["n_x"])
    return decoy_finite_key(eta, n, 2 * PDC, mu, p, q_x, EMIS, 1e-15 * n_x_target * 1e-1,
                            1e-15, 1.16, PAP)


class TestLim2014Reproduction:
    def test_small_block_still_gives_key_beyond_100km(self):
        # Lim et al. Fig. 1: n_X = 1e4 gives positive key out to ~135 km.
        assert _lim_point(115.0, 1e4).key_length_bits > 0

    def test_small_block_dies_before_200km(self):
        assert _lim_point(200.0, 1e4).key_length_bits == 0

    def test_key_grows_with_block_size(self):
        rates = [_lim_point(100.0, n).key_rate_per_pulse for n in (1e5, 1e7, 1e9)]
        assert rates[0] < rates[1] < rates[2]

    def test_rate_ratio_large_blocks(self):
        # Paper: at 100 km, n_X = 1e9 gives ~1.75x the rate of n_X = 1e7.
        x = (0.9, 0.5, 0.6, 0.5, 0.15)
        r7 = _lim_point(100.0, 1e7, x).key_rate_per_pulse
        r9 = _lim_point(100.0, 1e9, x).key_rate_per_pulse
        assert 1.2 < r9 / r7 < 2.5


class TestLimKeyLength:
    def test_returns_result_model(self):
        r = decoy_finite_key(1e-3, 1e10, 1e-6)
        assert isinstance(r, FiniteKeyResult)
        assert r.key_length_bits > 0
        assert r.key_rate_per_pulse == pytest.approx(r.key_length_bits / 1e10)

    def test_no_signal_no_key(self):
        assert decoy_finite_key(0.0, 1e10, 1e-6).key_length_bits == 0

    def test_too_few_pulses_no_key(self):
        assert decoy_finite_key(1e-3, 1e5, 1e-6).key_length_bits == 0

    def test_tighter_security_shorter_key(self):
        loose = decoy_finite_key(1e-3, 1e10, 1e-6, eps_sec=1e-6).key_length_bits
        tight = decoy_finite_key(1e-3, 1e10, 1e-6, eps_sec=1e-15).key_length_bits
        assert tight < loose

    def test_high_error_kills_key(self):
        assert decoy_finite_key(1e-3, 1e10, 1e-6, intrinsic_error=0.15).key_length_bits == 0

    def test_phase_error_bounds(self):
        r = decoy_finite_key(1e-3, 1e10, 1e-6, intrinsic_error=0.02)
        assert r.qber_x < r.phase_error_x <= 0.5
        assert r.qber_x == pytest.approx(0.02, abs=0.003)

    def test_single_photon_bound_below_detections(self):
        r = decoy_finite_key(1e-3, 1e10, 1e-6)
        assert 0 < r.s_x1 < r.n_x
        assert r.s_x0 >= 0

    def test_rate_approaches_asymptote(self):
        # Per-pulse rate grows and saturates with block size.
        r1 = decoy_finite_key(1e-3, 1e10, 1e-6).key_rate_per_pulse
        r2 = decoy_finite_key(1e-3, 1e12, 1e-6).key_rate_per_pulse
        r3 = decoy_finite_key(1e-3, 1e14, 1e-6).key_rate_per_pulse
        assert r1 < r2 < r3
        assert (r3 - r2) < (r2 - r1)

    @pytest.mark.parametrize(
        "mu,p",
        [((0.1, 0.5, 0.0), (0.5, 0.25, 0.25)),   # mu1 <= mu2
         ((0.8, 0.1, 0.2), (0.5, 0.25, 0.25)),   # mu2 <= mu3
         ((0.8, 0.1, 0.0), (0.5, 0.3, 0.3))],    # probabilities do not sum to 1
    )
    def test_invalid_intensities(self, mu, p):
        with pytest.raises(ValueError):
            lim2014_key_length([1e6, 1e5, 1e3], [1e6, 1e5, 1e3], [1e4, 1e3, 5e2], 1e4, mu, p)

    def test_invalid_eps(self):
        with pytest.raises(ValueError):
            lim2014_key_length([1e6, 1e5, 1e3], [1e6, 1e5, 1e3], [1e4, 1e3, 5e2], 1e4, eps_sec=0)

    @settings(max_examples=40, deadline=None)
    @given(eta=st.floats(1e-6, 1e-1), n=st.floats(1e6, 1e13), y0=st.floats(0, 1e-4))
    def test_key_never_exceeds_detections(self, eta, n, y0):
        r = decoy_finite_key(eta, n, y0)
        assert 0 <= r.key_length_bits <= r.n_x
        assert 0 <= r.phase_error_x <= 0.5


class TestExpectedCounts:
    def test_counts_split_by_basis(self):
        c = decoy_expected_counts([1e-2], [1e9], [1e-6], q_x=0.7)
        nx, nz = sum(c["n_x"]), sum(c["n_z"])
        assert nx / nz == pytest.approx(0.49 / 0.09, rel=1e-9)
        assert c["detections_total"] == pytest.approx(nx / 0.49, rel=1e-9)

    def test_error_rate(self):
        c = decoy_expected_counts([1e-2], [1e9], [0.0], intrinsic_error=0.03)
        assert c["m_z"][0] / c["n_z"][0] == pytest.approx(0.03, rel=1e-6)

    def test_afterpulsing_increases_counts(self):
        a = decoy_expected_counts([1e-2], [1e9], [1e-6])
        b = decoy_expected_counts([1e-2], [1e9], [1e-6], afterpulse_prob=0.04)
        assert b["detections_total"] == pytest.approx(1.04 * a["detections_total"])


class TestPassFiniteKey:
    def test_simulated_pass(self, iss_tle, matera_station):
        from orbitq import simulate_pass

        res = simulate_pass(iss_tle, matera_station, start_time_utc=T0,
                            duration_s=600, step_s=5, min_elevation_deg=10)
        fk = pass_finite_key(res, pulse_rate_hz=1e8, gate_window_s=1e-9, intrinsic_error=0.01)
        assert fk.key_length_bits > 0
        assert fk.n_pulses == pytest.approx(1e8 * 5 * len(res))

    def test_empty_pass_raises(self):
        with pytest.raises(ValueError):
            pass_finite_key([])

    def test_short_pass_smaller_than_long_pass(self, iss_tle, matera_station):
        from orbitq import simulate_pass

        res = simulate_pass(iss_tle, matera_station, start_time_utc=T0,
                            duration_s=600, step_s=5, min_elevation_deg=10)
        full = pass_finite_key(res, gate_window_s=1e-9).key_length_bits
        part = pass_finite_key(res[: len(res) // 4], gate_window_s=1e-9).key_length_bits
        assert part < full
        assert math.isfinite(full)
