"""Tests for orbital propagation and pass geometry."""

from datetime import datetime, timezone

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from sgp4.api import Satrec

from orbitq.models import GroundStation
from orbitq.propagation import (
    compute_pass_geometry,
    load_tle_file,
    parse_tle,
    simulate_pass,
)


class TestParseTle:
    def test_two_line(self, iss_tle):
        line1, line2 = parse_tle(f"{iss_tle[0]}\n{iss_tle[1]}")
        assert line1.startswith("1 ")
        assert line2.startswith("2 ")

    def test_three_line_with_name(self, iss_tle_text, iss_tle):
        line1, line2 = parse_tle(iss_tle_text)
        assert (line1, line2) == iss_tle

    def test_extra_whitespace(self, iss_tle):
        line1, line2 = parse_tle(f"  {iss_tle[0]}  \n\n  {iss_tle[1]}  ")
        assert line1 == iss_tle[0]
        assert line2 == iss_tle[1]

    def test_missing_line2_raises(self, iss_tle):
        with pytest.raises(ValueError):
            parse_tle(iss_tle[0])

    def test_garbage_raises(self):
        with pytest.raises(ValueError):
            parse_tle("not a tle at all")

    def test_empty_raises(self):
        with pytest.raises(ValueError):
            parse_tle("")

    def test_load_tle_file(self, tmp_path, iss_tle_text, iss_tle):
        p = tmp_path / "iss.tle"
        p.write_text(iss_tle_text)
        assert load_tle_file(p) == iss_tle

    def test_load_missing_file_raises(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_tle_file(tmp_path / "nope.tle")


class TestGeometry:
    def test_geometry_keys(self, iss_tle, matera_station):
        sat = Satrec.twoline2rv(*iss_tle)
        dt = datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc)
        g = compute_pass_geometry(sat, matera_station, dt)
        assert set(g) == {"elevation_deg", "azimuth_deg", "slant_range_km", "range_rate_km_s", "doppler_khz"}

    def test_geometry_ranges(self, iss_tle, matera_station):
        sat = Satrec.twoline2rv(*iss_tle)
        dt = datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc)
        g = compute_pass_geometry(sat, matera_station, dt)
        assert -90.0 <= g["elevation_deg"] <= 90.0
        assert 0.0 <= g["azimuth_deg"] < 360.0
        assert 300.0 < g["slant_range_km"] < 5000.0  # LEO slant range sanity
        assert abs(g["range_rate_km_s"]) < 10.0  # orbital velocity bound

    def test_naive_datetime_treated_as_utc(self, iss_tle, matera_station):
        sat = Satrec.twoline2rv(*iss_tle)
        g1 = compute_pass_geometry(sat, matera_station, datetime(2024, 1, 1, 12, 0))
        g2 = compute_pass_geometry(sat, matera_station, datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc))
        assert g1["slant_range_km"] == pytest.approx(g2["slant_range_km"])

    def test_doppler_sign_convention(self, iss_tle, matera_station):
        # Approaching (range decreasing) → positive Doppler (blueshift).
        sat = Satrec.twoline2rv(*iss_tle)
        dt = datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc)
        g = compute_pass_geometry(sat, matera_station, dt)
        # Doppler must have opposite sign to range rate (or be ~0)
        assert g["doppler_khz"] * g["range_rate_km_s"] <= 1e-9


class TestSimulatePass:
    def test_returns_expected_steps(self, iss_tle, matera_station):
        results = simulate_pass(
            tle_lines=iss_tle, station=matera_station,
            duration_s=600, step_s=60,
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
        )
        assert len(results) == 11  # 0..600 inclusive at 60 s steps

    def test_chronological_order(self, iss_tle, matera_station):
        results = simulate_pass(
            tle_lines=iss_tle, station=matera_station,
            duration_s=300, step_s=60,
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
        )
        times = [r.time_utc for r in results]
        assert times == sorted(times)

    def test_result_fields_valid(self, iss_tle, matera_station):
        results = simulate_pass(
            tle_lines=iss_tle, station=matera_station,
            duration_s=120, step_s=60,
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
        )
        for r in results:
            assert -90.0 <= r.elevation_deg <= 90.0
            assert 0.0 <= r.azimuth_deg < 360.0
            assert r.slant_range_km > 0
            assert 0.0 <= r.transmittance_eta <= 1.0
            assert r.background_rate_hz >= 0
            assert 0.0 <= r.depolarizing_prob <= 1.0

    def test_min_elevation_filter(self, iss_tle, matera_station):
        results = simulate_pass(
            tle_lines=iss_tle, station=matera_station,
            duration_s=600, step_s=60,
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
            min_elevation_deg=80.0,
        )
        for r in results:
            assert r.elevation_deg >= 80.0

    def test_accepts_tle_text(self, iss_tle_text, matera_station):
        results = simulate_pass(
            tle_lines=iss_tle_text, station=matera_station,
            duration_s=120, step_s=60,
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
        )
        assert len(results) == 3

    def test_config_object(self, iss_tle, matera_station):
        from orbitq.models import SimulationConfig

        cfg = SimulationConfig(
            station=matera_station, tle_line1=iss_tle[0], tle_line2=iss_tle[1],
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
            duration_s=120, step_s=60, min_elevation_deg=-90.0,
        )
        results = simulate_pass(tle_lines=iss_tle, station=matera_station, config=cfg)
        assert len(results) == 3

    def test_config_default_mask_filters(self, iss_tle, matera_station):
        from orbitq.models import SimulationConfig

        cfg = SimulationConfig(
            station=matera_station, tle_line1=iss_tle[0], tle_line2=iss_tle[1],
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
            duration_s=600, step_s=60,
        )
        results = simulate_pass(tle_lines=iss_tle, station=matera_station, config=cfg)
        assert all(r.elevation_deg >= cfg.min_elevation_deg for r in results)

    def test_day_vs_night_background(self, iss_tle, matera_station):
        from orbitq.models import WeatherProfile

        night = simulate_pass(
            tle_lines=iss_tle, station=matera_station, duration_s=60, step_s=60,
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
            weather=WeatherProfile.CLEAR_NIGHT,
        )
        day = simulate_pass(
            tle_lines=iss_tle, station=matera_station, duration_s=60, step_s=60,
            start_time_utc=datetime(2024, 1, 1, 12, 0, tzinfo=timezone.utc),
            weather=WeatherProfile.CLEAR_DAY,
        )
        assert day[0].background_rate_hz > night[0].background_rate_hz * 100


@given(
    lat=st.floats(min_value=-89.0, max_value=89.0, allow_nan=False, allow_infinity=False),
    lon=st.floats(min_value=-179.0, max_value=179.0, allow_nan=False, allow_infinity=False),
)
@settings(max_examples=25)
def test_property_station_geometry(lat, lon):
    station = GroundStation(name="Prop", latitude_deg=lat, longitude_deg=lon)
    assert -90.0 <= station.latitude_deg <= 90.0
    assert -180.0 <= station.longitude_deg <= 180.0


class TestRangeRateConsistency:
    """Range rate must equal the time derivative of slant range."""

    def test_range_rate_matches_finite_difference(self, iss_tle, matera_station):
        from datetime import timedelta

        sat = Satrec.twoline2rv(*iss_tle)
        t0 = datetime(2024, 1, 1, 15, 10, tzinfo=timezone.utc)
        for k in range(0, 360, 30):
            t = t0 + timedelta(seconds=k)
            h = 0.5
            r_minus = compute_pass_geometry(sat, matera_station, t - timedelta(seconds=h))["slant_range_km"]
            r_plus = compute_pass_geometry(sat, matera_station, t + timedelta(seconds=h))["slant_range_km"]
            numeric = (r_plus - r_minus) / (2 * h)
            analytic = compute_pass_geometry(sat, matera_station, t)["range_rate_km_s"]
            assert analytic == pytest.approx(numeric, abs=2e-3)  # < 2 m/s

    def test_range_rate_changes_sign_at_closest_approach(self, iss_tle, matera_station):
        from datetime import timedelta

        sat = Satrec.twoline2rv(*iss_tle)
        t0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
        geoms = [compute_pass_geometry(sat, matera_station, t0 + timedelta(seconds=s)) for s in range(0, 720, 5)]
        i_min = min(range(len(geoms)), key=lambda i: geoms[i]["slant_range_km"])
        # Approaching before closest approach, receding after; Doppler flips sign too
        assert geoms[i_min - 2]["range_rate_km_s"] < 0 < geoms[i_min + 2]["range_rate_km_s"]
        assert geoms[i_min - 2]["doppler_khz"] > 0 > geoms[i_min + 2]["doppler_khz"]
        # LEO Doppler at 810 nm is a few GHz at most (|v_r| < 8 km/s)
        assert all(abs(g["doppler_khz"]) < 8.0 / 299792.458 * 3.7e14 / 1e3 for g in geoms)


class TestSkyfieldCrossValidation:
    """Independent check of the SGP4 → TEME → ECEF → ENU pipeline."""

    def test_geometry_matches_skyfield(self, iss_tle, matera_station):
        skyfield_api = pytest.importorskip("skyfield.api")
        from datetime import timedelta

        ts = skyfield_api.load.timescale(builtin=True)
        sk_sat = skyfield_api.EarthSatellite(*iss_tle, "ISS", ts)
        topo = skyfield_api.wgs84.latlon(
            matera_station.latitude_deg, matera_station.longitude_deg,
            elevation_m=matera_station.altitude_m,
        )
        sat = Satrec.twoline2rv(*iss_tle)
        t0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
        for k in range(0, 720, 20):
            t = t0 + timedelta(seconds=k)
            g = compute_pass_geometry(sat, matera_station, t)
            diff = (sk_sat - topo).at(ts.from_datetime(t))
            alt, az, dist = diff.altaz()
            *_, range_rate = diff.frame_latlon_and_rates(topo)
            assert g["elevation_deg"] == pytest.approx(alt.degrees, abs=0.01)
            daz = abs(g["azimuth_deg"] - az.degrees)
            assert min(daz, 360 - daz) < 0.05
            assert g["slant_range_km"] == pytest.approx(dist.km, abs=0.05)
            assert g["range_rate_km_s"] == pytest.approx(range_rate.km_per_s, abs=0.005)
