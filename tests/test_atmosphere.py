"""Tests for atmospheric channel models."""

import math

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from qeplar.atmosphere import (
    ATMOSPHERE_SCALE_HEIGHT_KM,
    airmass,
    beer_lambert_transmittance,
    fried_parameter,
    geometric_transmittance,
    hufnagel_valley_cn2,
    link_budget_db,
    scintillation_index,
    total_transmittance,
)


class TestAirmass:
    def test_zenith_is_one(self):
        assert airmass(90.0) == pytest.approx(1.0)

    def test_30deg_is_two(self):
        assert airmass(30.0) == pytest.approx(2.0)

    def test_horizon_clipped(self):
        assert airmass(1.0) <= 38.0
        assert airmass(0.5) <= 38.0

    def test_below_horizon_nan(self):
        assert math.isnan(airmass(-5.0))

    def test_monotonic(self):
        assert airmass(10.0) > airmass(45.0) > airmass(90.0)


class TestBeerLambert:
    def test_zero_range_is_one(self):
        assert beer_lambert_transmittance(0.0, 90.0) == pytest.approx(1.0)

    def test_zenith_clear_matches_scale_height(self):
        # Only the ~6 km attenuating layer counts: exp(-0.02 * 6) ≈ 0.887
        t = beer_lambert_transmittance(1000.0, 90.0, extinction_per_km=0.02)
        assert t == pytest.approx(math.exp(-0.02 * ATMOSPHERE_SCALE_HEIGHT_KM), rel=1e-9)
        assert 0.85 < t < 0.92

    def test_independent_of_satellite_altitude(self):
        # Beyond the atmosphere, extra slant range adds no extinction
        assert beer_lambert_transmittance(500.0, 45.0) == pytest.approx(
            beer_lambert_transmittance(2000.0, 45.0)
        )

    def test_short_path_inside_atmosphere(self):
        # A 1 km path is shorter than H*AM, so the slant range is used
        t = beer_lambert_transmittance(1.0, 90.0, extinction_per_km=0.1)
        assert t == pytest.approx(math.exp(-0.1))

    def test_cloudy_much_worse_than_clear(self):
        clear = beer_lambert_transmittance(1000.0, 60.0, extinction_per_km=0.02)
        cloudy = beer_lambert_transmittance(1000.0, 60.0, extinction_per_km=0.5)
        assert cloudy < 0.1 * clear

    def test_below_horizon_zero(self):
        assert beer_lambert_transmittance(1000.0, -10.0) == 0.0

    def test_higher_elevation_more_transparent(self):
        assert beer_lambert_transmittance(1000.0, 80.0) > beer_lambert_transmittance(1000.0, 20.0)

    def test_zero_extinction_is_one(self):
        assert beer_lambert_transmittance(1000.0, 45.0, extinction_per_km=0.0) == pytest.approx(1.0)


class TestGeometric:
    def test_short_range_high_transmittance(self):
        assert geometric_transmittance(10.0, 1.0, 10.0) > 0.99

    def test_long_range_low_transmittance(self):
        assert geometric_transmittance(2000.0, 1.0, 10.0) < 0.01

    def test_larger_telescope_better(self):
        assert geometric_transmittance(1000.0, 2.0, 10.0) > geometric_transmittance(1000.0, 0.5, 10.0)

    def test_smaller_divergence_better(self):
        assert geometric_transmittance(1000.0, 1.0, 5.0) > geometric_transmittance(1000.0, 1.0, 20.0)

    def test_far_field_limit(self):
        # Far-field: 2(a/w)^2 = D^2 / (2 theta^2 L^2) at 1000 km, D=1m, theta=10urad
        eta = geometric_transmittance(1000.0, 1.0, 10.0)
        approx = 1.0**2 / (2 * (10e-6) ** 2 * (1e6) ** 2)
        assert eta == pytest.approx(approx, rel=0.05)


class TestTotalAndBudget:
    def test_total_le_each_component(self):
        eta = total_transmittance(1000.0, 45.0, system_efficiency=0.5)
        assert eta <= geometric_transmittance(1000.0)
        assert eta <= 0.5

    def test_link_budget_positive_loss(self):
        assert link_budget_db(1000.0, 45.0) > 0

    def test_link_budget_zero_transmittance_inf(self):
        assert math.isinf(link_budget_db(1000.0, -5.0))

    def test_link_budget_realistic_leo(self):
        # Literature LEO downlinks: ~20-40 dB depending on elevation
        assert 15.0 < link_budget_db(500.0, 90.0) < 30.0
        assert 25.0 < link_budget_db(1500.0, 10.0) < 45.0

    def test_link_budget_consistency(self):
        eta = total_transmittance(800.0, 60.0)
        assert link_budget_db(800.0, 60.0) == pytest.approx(-10 * math.log10(eta))


class TestTurbulence:
    def test_cn2_positive(self):
        for h in [0.0, 100.0, 1000.0, 5000.0, 20000.0]:
            assert hufnagel_valley_cn2(h) > 0

    def test_cn2_ground_value(self):
        # At h=0, Cn2 ≈ Cn2(0) + 2.7e-16 (dominant ground term)
        assert hufnagel_valley_cn2(0.0) == pytest.approx(1.0e-14 + 2.7e-16, rel=0.05)

    def test_cn2_decays_with_altitude(self):
        assert hufnagel_valley_cn2(100.0) > hufnagel_valley_cn2(5000.0)

    def test_fried_zenith_range(self):
        r0 = fried_parameter(90.0, wavelength_nm=810.0)
        assert 0.07 < r0 < 0.2  # HV benchmark scaled to 810 nm: ~0.1 m

    def test_fried_hv57_benchmark(self):
        # HV-5/7 benchmark: r0 ≈ 5 cm at 500 nm, zenith
        assert 0.03 < fried_parameter(90.0, wavelength_nm=500.0) < 0.08

    def test_fried_worse_at_low_elevation(self):
        assert fried_parameter(20.0) < fried_parameter(90.0)

    def test_fried_wavelength_scaling(self):
        # Longer wavelength → larger r0 (r0 ∝ λ^(6/5))
        assert fried_parameter(90.0, 1550.0) > fried_parameter(90.0, 810.0)

    def test_fried_below_horizon_zero(self):
        assert fried_parameter(-10.0) == 0.0

    def test_scintillation_nonnegative(self):
        assert scintillation_index(1000.0, 45.0) >= 0.0

    def test_scintillation_clipped(self):
        assert scintillation_index(10000.0, 5.0) <= 5.0


@given(
    elev=st.floats(min_value=1.0, max_value=90.0, allow_nan=False, allow_infinity=False),
    rng=st.floats(min_value=100.0, max_value=3000.0, allow_nan=False, allow_infinity=False),
)
@settings(max_examples=30)
def test_property_transmittance_bounds(elev, rng):
    eta = total_transmittance(rng, elev)
    assert 0.0 <= eta <= 1.0
    t_atm = beer_lambert_transmittance(rng, elev)
    assert 0.0 <= t_atm <= 1.0


@given(elev=st.floats(min_value=1.0, max_value=90.0, allow_nan=False, allow_infinity=False))
@settings(max_examples=20)
def test_property_airmass_ge_one(elev):
    assert airmass(elev) >= 1.0


class TestDownlinkScintillation:
    def test_zenith_weak_turbulence(self):
        from qeplar.atmosphere import rytov_variance_downlink

        # HV-5/7 downlink at 810 nm, zenith: weak regime (σ_R² ~ 0.1)
        assert 0.03 < rytov_variance_downlink(90.0) < 0.3

    def test_independent_of_slant_range(self):
        assert scintillation_index(400.0, 60.0) == pytest.approx(scintillation_index(2000.0, 60.0))

    def test_weak_limit_equals_rytov(self):
        from qeplar.atmosphere import rytov_variance_downlink

        s_r2 = rytov_variance_downlink(90.0, wavelength_nm=1550.0)
        assert scintillation_index(1000.0, 90.0, 1550.0) == pytest.approx(s_r2, rel=0.05)

    def test_saturates_at_low_elevation(self):
        # Strong fluctuations: σ_I² saturates near/above 1 instead of diverging
        assert 0.8 < scintillation_index(1500.0, 5.0) < 2.0

    def test_longer_wavelength_weaker(self):
        from qeplar.atmosphere import rytov_variance_downlink

        ratio = rytov_variance_downlink(45.0, 810.0) / rytov_variance_downlink(45.0, 1550.0)
        assert ratio == pytest.approx((1550.0 / 810.0) ** (7.0 / 6.0), rel=1e-6)

    def test_increases_toward_horizon(self):
        vals = [scintillation_index(1000.0, e) for e in (90, 60, 30, 15)]
        assert vals == sorted(vals)
