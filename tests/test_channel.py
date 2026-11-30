"""Tests for quantum channel mapping."""


import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from orbitq.channel import (
    background_photon_rate,
    bb84_secret_key_rate,
    depolarizing_probability,
    pass_average_skr,
    qber_estimate,
)
from orbitq.models import WeatherProfile


class TestBackground:
    def test_night_reference(self):
        r = background_photon_rate(WeatherProfile.CLEAR_NIGHT, 1.0, 50.0, 1.0, 100.0)
        assert r == pytest.approx(1100.0)

    def test_day_much_higher(self):
        night = background_photon_rate(WeatherProfile.CLEAR_NIGHT)
        day = background_photon_rate(WeatherProfile.CLEAR_DAY)
        assert day > night * 1000

    def test_aperture_scaling(self):
        r1 = background_photon_rate(WeatherProfile.CLEAR_NIGHT, telescope_diameter_m=1.0)
        r2 = background_photon_rate(WeatherProfile.CLEAR_NIGHT, telescope_diameter_m=2.0)
        # Sky component scales ×4; dark rate constant
        assert r2 > r1 * 3

    def test_dark_rate_adds(self):
        r0 = background_photon_rate(WeatherProfile.CLEAR_NIGHT, detector_dark_rate_hz=0.0)
        r100 = background_photon_rate(WeatherProfile.CLEAR_NIGHT, detector_dark_rate_hz=100.0)
        assert r100 == pytest.approx(r0 + 100.0)

    def test_elevation_factor(self):
        low = background_photon_rate(WeatherProfile.CLEAR_NIGHT, elevation_deg=10.0)
        high = background_photon_rate(WeatherProfile.CLEAR_NIGHT, elevation_deg=90.0)
        assert low > high


class TestDepolarizing:
    def test_perfect_transmittance_low_error(self):
        p = depolarizing_probability(1.0, source_rate_hz=1e8, background_rate_hz=1000.0)
        assert p < 0.001

    def test_zero_transmittance_full_error(self):
        p = depolarizing_probability(0.0, source_rate_hz=1e8, background_rate_hz=1000.0)
        assert p == pytest.approx(1.0)

    def test_monotonic_in_eta(self):
        ps = [depolarizing_probability(e) for e in [0.001, 0.01, 0.1, 0.5, 1.0]]
        assert ps == sorted(ps, reverse=True)

    def test_intrinsic_error_adds(self):
        p0 = depolarizing_probability(1.0, intrinsic_error=0.0)
        p1 = depolarizing_probability(1.0, intrinsic_error=0.05)
        assert p1 > p0

    def test_clipped_to_one(self):
        assert depolarizing_probability(0.0, intrinsic_error=0.5) <= 1.0


class TestQberAndSkr:
    def test_qber_half_of_depolarizing(self):
        p = depolarizing_probability(0.01)
        q = qber_estimate(0.01)
        assert q == pytest.approx(p / 2.0)

    def test_qber_bounded(self):
        for eta in [0.0, 1e-6, 0.001, 0.01, 0.1, 1.0]:
            assert 0.0 <= qber_estimate(eta) <= 0.5

    def test_skr_positive_at_good_eta(self):
        skr = bb84_secret_key_rate(0.1, source_rate_hz=1e8, background_rate_hz=1000.0)
        assert skr > 0

    def test_skr_zero_at_bad_eta(self):
        skr = bb84_secret_key_rate(1e-9, source_rate_hz=1e8, background_rate_hz=1e6)
        assert skr == 0.0

    def test_skr_zero_above_threshold(self):
        # Force QBER > 11% via huge background
        skr = bb84_secret_key_rate(0.5, source_rate_hz=1e6, background_rate_hz=1e9)
        assert skr == 0.0

    def test_skr_monotonic_in_eta(self):
        skrs = [bb84_secret_key_rate(e) for e in [0.001, 0.01, 0.05, 0.1, 0.5]]
        assert skrs == sorted(skrs)

    def test_skr_never_negative(self):
        for eta in [0.0, 1e-9, 0.001, 0.1, 1.0]:
            assert bb84_secret_key_rate(eta) >= 0.0


class TestPassAverage:
    def test_empty_pass(self):
        stats = pass_average_skr([])
        assert stats["n_steps"] == 0
        assert stats["mean_skr_hz"] == 0.0

    def test_synthetic_pass(self, iss_tle, matera_station):
        from datetime import datetime, timezone

        from orbitq.propagation import simulate_pass

        results = simulate_pass(
            tle_lines=iss_tle, station=matera_station, duration_s=300, step_s=60,
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
        )
        stats = pass_average_skr(results)
        assert stats["n_steps"] == len(results)
        assert stats["mean_skr_hz"] >= 0.0
        assert 0.0 <= stats["positive_fraction"] <= 1.0
        assert stats["total_key_bits"] >= 0.0


@given(eta=st.floats(min_value=0.0, max_value=1.0, allow_nan=False, allow_infinity=False))
@settings(max_examples=30)
def test_property_depolarizing_bounds(eta):
    p = depolarizing_probability(eta)
    assert 0.0 <= p <= 1.0


@given(eta=st.floats(min_value=0.0, max_value=1.0, allow_nan=False, allow_infinity=False))
@settings(max_examples=30)
def test_property_skr_nonnegative(eta):
    assert bb84_secret_key_rate(eta) >= 0.0


class TestFading:
    def test_quadrature_preserves_mean(self):
        from orbitq.channel import lognormal_fading_samples

        nodes, w = lognormal_fading_samples(1e-3, 0.5)
        assert w.sum() == pytest.approx(1.0)
        assert float((nodes * w).sum()) == pytest.approx(1e-3, rel=1e-6)

    def test_quadrature_variance(self):
        from orbitq.channel import lognormal_fading_samples

        nodes, w = lognormal_fading_samples(1e-3, 0.3)
        mean = float((nodes * w).sum())
        var = float((w * (nodes - mean) ** 2).sum())
        assert var / mean**2 == pytest.approx(0.3, rel=1e-3)  # normalised variance = σ_I²

    def test_zero_scintillation_equals_plain(self):
        from orbitq.channel import bb84_secret_key_rate_fading

        assert bb84_secret_key_rate_fading(1e-3, 0.0) == pytest.approx(bb84_secret_key_rate(1e-3))

    def test_zero_eta(self):
        from orbitq.channel import bb84_secret_key_rate_fading

        assert bb84_secret_key_rate_fading(0.0, 1.0) == 0.0

    def test_fading_helps_below_threshold(self):
        # Mean link below the QBER threshold: bright fades still yield key
        from orbitq.channel import bb84_secret_key_rate_fading

        assert bb84_secret_key_rate(1.5e-5) == 0.0
        assert bb84_secret_key_rate_fading(1.5e-5, 1.0) > 0.0

    def test_pass_average_fading_flag(self, iss_tle, matera_station):
        from datetime import datetime, timezone

        from orbitq.propagation import simulate_pass

        res = simulate_pass(iss_tle, matera_station, duration_s=300, step_s=30,
                            start_time_utc=datetime(2024, 1, 1, 15, 10, tzinfo=timezone.utc),
                            min_elevation_deg=10.0)
        plain = pass_average_skr(res)
        fade = pass_average_skr(res, fading=True)
        assert fade["total_key_bits"] > 0
        assert fade["total_key_bits"] == pytest.approx(plain["total_key_bits"], rel=0.05)


@given(
    eta=st.floats(min_value=1e-7, max_value=1.0, allow_nan=False),
    s2=st.floats(min_value=0.0, max_value=3.0, allow_nan=False),
)
@settings(max_examples=30, deadline=None)
def test_property_fading_skr_nonnegative(eta, s2):
    from orbitq.channel import bb84_secret_key_rate_fading

    assert bb84_secret_key_rate_fading(eta, s2) >= 0.0
