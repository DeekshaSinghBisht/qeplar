"""Station altitude, pointing jitter, aperture averaging and moonlight (v0.3)."""

import math
from datetime import datetime, timezone

import pytest

from orbitq import (
    SimulationConfig,
    WeatherProfile,
    aperture_averaging_factor,
    beer_lambert_transmittance,
    get_builtin_station,
    moon_position,
    moonlight_sky_ratio,
    night_sky_background_scale,
    pointing_loss_factor,
    scintillation_index,
    simulate_pass,
    sky_background_scale,
    sun_elevation_deg,
    total_transmittance,
    turbulence_scale_height,
)

L1 = "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000"
L2 = "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10"
T0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)


class TestStationAltitude:
    def test_sea_level_unchanged(self):
        assert beer_lambert_transmittance(800, 40, 0.05) == beer_lambert_transmittance(
            800, 40, 0.05, station_altitude_m=0.0)

    def test_optical_depth_scales_with_exp_altitude(self):
        tau0 = -math.log(beer_lambert_transmittance(800, 40, 0.05))
        tau3 = -math.log(beer_lambert_transmittance(800, 40, 0.05, station_altitude_m=3000))
        assert tau3 / tau0 == pytest.approx(math.exp(-0.5), rel=1e-9)

    def test_mountain_site_transmits_more(self):
        assert total_transmittance(800, 40, station_altitude_m=2400) > total_transmittance(800, 40)


class TestPointing:
    def test_no_jitter_is_lossless(self):
        assert pointing_loss_factor(10.0, 0.0) == 1.0

    def test_micius_tracking(self):
        assert pointing_loss_factor(7.08, 1.2) == pytest.approx(0.897, abs=1e-3)

    def test_jitter_equal_to_half_divergence_halves_power(self):
        assert pointing_loss_factor(10.0, 5.0) == pytest.approx(0.5)

    def test_monotonic(self):
        vals = [pointing_loss_factor(10.0, s) for s in (0, 1, 2, 5, 10)]
        assert vals == sorted(vals, reverse=True)

    def test_enters_total_transmittance(self):
        base = total_transmittance(800, 40, beam_divergence_urad=10.0)
        jit = total_transmittance(800, 40, beam_divergence_urad=10.0, pointing_jitter_urad=5.0)
        assert jit == pytest.approx(0.5 * base)


class TestApertureAveraging:
    def test_scale_height_hv57(self):
        assert turbulence_scale_height() == pytest.approx(8235, rel=0.01)
        # stronger ground turbulence weights low altitudes -> lower h0
        assert turbulence_scale_height(1.7e-13) < turbulence_scale_height()

    @pytest.mark.parametrize("el,expected", [(90, 2.62e-3), (45, 3.93e-3), (20, 9.12e-3), (10, 1.99e-2)])
    def test_1m_values(self, el, expected):
        assert aperture_averaging_factor(1.0, el) == pytest.approx(expected, rel=0.02)

    def test_small_aperture_less_averaging(self):
        assert aperture_averaging_factor(0.1, 45) > aperture_averaging_factor(1.0, 45)

    def test_tiny_aperture_is_point_receiver(self):
        assert aperture_averaging_factor(1e-4, 45) == pytest.approx(1.0, abs=1e-3)

    def test_bounds(self):
        for d in (0.01, 0.3, 1.0, 4.0):
            for el in (5, 30, 60, 90):
                assert 0.0 < aperture_averaging_factor(d, el) <= 1.0

    def test_below_horizon(self):
        assert aperture_averaging_factor(1.0, -3.0) == 1.0

    def test_invalid_diameter(self):
        with pytest.raises(ValueError):
            aperture_averaging_factor(0.0, 45)

    def test_simulation_reports_power_scintillation(self, iss_tle, matera_station):
        kw = {"start_time_utc": T0, "duration_s": 300, "step_s": 30, "min_elevation_deg": 10}
        avg = simulate_pass(iss_tle, matera_station, **kw)
        point = simulate_pass(iss_tle, matera_station, aperture_averaging=False, **kw)
        for a, b in zip(avg, point):
            assert b.scintillation_index == pytest.approx(scintillation_index(b.slant_range_km, b.elevation_deg))
            assert a.scintillation_index == pytest.approx(
                b.scintillation_index * aperture_averaging_factor(1.0, a.elevation_deg))


class TestMoon:
    # Reference values from Skyfield + JPL DE421
    @pytest.mark.parametrize(
        "lat,lon,dt,el,az,frac",
        [(40.39587, 117.57746, datetime(2016, 12, 19, 16, 44), 21.676, 99.716, 0.6381),
         (40.65, 16.70, datetime(2024, 1, 25, 22, 0), 65.474, 130.907, 0.998),
         (-35.32, 149.0, datetime(2024, 2, 10, 12, 0), -25.649, 226.773, 0.0056)],
    )
    def test_against_de421(self, lat, lon, dt, el, az, frac):
        m = moon_position(dt.replace(tzinfo=timezone.utc), lat, lon)
        assert m["elevation_deg"] == pytest.approx(el, abs=0.3)
        assert (m["azimuth_deg"] - az) * math.cos(math.radians(el)) == pytest.approx(0, abs=0.3)
        assert m["illuminated_fraction"] == pytest.approx(frac, abs=0.015)

    def test_moon_below_horizon_adds_nothing(self):
        assert moonlight_sky_ratio(-5, 0, 0, 45, 0) == 0.0

    def test_full_moon_brighter_than_quarter(self):
        assert moonlight_sky_ratio(45, 0, 0, 45, 90) > moonlight_sky_ratio(45, 0, 90, 45, 90)

    def test_brighter_near_moon(self):
        assert moonlight_sky_ratio(45, 0, 0, 45, 10) > moonlight_sky_ratio(45, 0, 0, 45, 120)

    def test_full_moon_v_band_order_of_magnitude(self):
        # KS91 full moon: sky several times the dark-sky brightness in V
        assert 2 < moonlight_sky_ratio(45, 0, 0, 45, 90) < 50

    def test_nir_scaling(self):
        v = moonlight_sky_ratio(45, 0, 0, 45, 90)
        i = moonlight_sky_ratio(45, 0, 0, 45, 90, wavelength_nm=800)
        assert i / v == pytest.approx((800 / 550) ** -4)

    def test_night_scale_includes_moon(self):
        dt = datetime(2024, 1, 25, 22, 0, tzinfo=timezone.utc)  # full moon over Matera
        no_moon = night_sky_background_scale(dt, 40.65, 16.70, 45, 180, include_moon=False)
        with_moon = night_sky_background_scale(dt, 40.65, 16.70, 45, 180)
        assert no_moon == pytest.approx(sky_background_scale(sun_elevation_deg(dt, 40.65, 16.70)))
        assert with_moon > 1.5 * no_moon

    def test_daytime_scale_capped(self):
        dt = datetime(2024, 6, 21, 11, 0, tzinfo=timezone.utc)
        s = night_sky_background_scale(dt, 40.65, 16.70, 45, 180)
        assert s <= sky_background_scale(90.0)


class TestConfigWiring:
    def test_new_config_fields(self):
        cfg = SimulationConfig(station=get_builtin_station("matera"), tle_line1=L1, tle_line2=L2,
                               pointing_jitter_urad=1.2, include_moon=False, aperture_averaging=False)
        assert cfg.pointing_jitter_urad == 1.2
        assert not cfg.include_moon and not cfg.aperture_averaging

    def test_negative_jitter_rejected(self):
        with pytest.raises(ValueError):
            SimulationConfig(station=get_builtin_station("matera"), tle_line1=L1, tle_line2=L2,
                             pointing_jitter_urad=-1)

    def test_jitter_reduces_eta_in_simulation(self, iss_tle, matera_station):
        kw = {"start_time_utc": T0, "duration_s": 120, "step_s": 60, "min_elevation_deg": 10}
        a = simulate_pass(iss_tle, matera_station, **kw)
        b = simulate_pass(iss_tle, matera_station, pointing_jitter_urad=5.0, **kw)
        for x, y in zip(a, b):
            assert y.transmittance_eta == pytest.approx(0.5 * x.transmittance_eta, rel=1e-9)

    def test_moon_raises_auto_background(self):
        from orbitq.presets import micius_2016_station, micius_2016_tle

        kw = {"start_time_utc": datetime(2016, 12, 19, 16, 52, tzinfo=timezone.utc), "duration_s": 60,
                  "step_s": 30, "weather": WeatherProfile.AUTO, "min_elevation_deg": 0}
        with_moon = simulate_pass(micius_2016_tle(), micius_2016_station(), **kw)
        no_moon = simulate_pass(micius_2016_tle(), micius_2016_station(), include_moon=False, **kw)
        assert all(a.background_rate_hz > b.background_rate_hz for a, b in zip(with_moon, no_moon))
        assert len(with_moon) > 0

    def test_xinglong_builtin(self):
        st = get_builtin_station("Xinglong")
        assert st.altitude_m == 890.0
        assert st.latitude_deg == pytest.approx(40.396, abs=1e-3)
