"""v0.7 vectorised engine: array cores agree with the scalar reference functions."""

import time
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest
from sgp4.api import Satrec

from qeplar import (
    WeatherProfile,
    compute_pass_geometry,
    find_passes,
    get_builtin_station,
    moon_position,
    moon_position_jd,
    pass_geometry_array,
    simulate_pass,
    sun_elevation_deg,
    sun_position_jd,
)
from qeplar.solar import sun_azimuth_deg
from qeplar.turbulence import encircled_energy, encircled_energy_array, fried_parameter_site

ISS = (
    "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
    "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10",
)
T0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)


def _jd(dt):
    return dt.timestamp() / 86400.0 + 2440587.5


@pytest.mark.parametrize("station", ["matera", "canberra", "hawaii"])
def test_pass_geometry_array_matches_scalar(station):
    st = get_builtin_station(station)
    sat = Satrec.twoline2rv(*ISS)
    g = pass_geometry_array(sat, st, T0, 50, 37.0)
    for i in range(0, 50, 7):
        ref = compute_pass_geometry(sat, st, T0 + timedelta(seconds=37.0 * i))
        assert g["elevation_deg"][i] == pytest.approx(ref["elevation_deg"], abs=1e-6)
        assert g["slant_range_km"][i] == pytest.approx(ref["slant_range_km"], rel=1e-9)
        assert g["doppler_khz"][i] == pytest.approx(ref["doppler_khz"], rel=1e-6, abs=1e-6)
        az_diff = (g["azimuth_deg"][i] - ref["azimuth_deg"] + 180.0) % 360.0 - 180.0
        assert abs(az_diff) < 1e-6


def test_sun_and_moon_arrays_match_scalar():
    rng = np.random.default_rng(3)
    for _ in range(20):
        dt = datetime(2020, 1, 1, tzinfo=timezone.utc) + timedelta(seconds=float(rng.uniform(0, 3e8)))
        lat, lon = float(rng.uniform(-80, 80)), float(rng.uniform(-180, 180))
        el, az = sun_position_jd(np.array([_jd(dt)]), lat, lon)
        assert el[0] == pytest.approx(sun_elevation_deg(dt, lat, lon), abs=1e-9)
        assert az[0] == pytest.approx(sun_azimuth_deg(dt, lat, lon), abs=1e-9)
        m = moon_position_jd(np.array([_jd(dt)]), lat, lon)
        ref = moon_position(dt, lat, lon)
        for key in ("elevation_deg", "azimuth_deg", "phase_angle_deg"):
            assert m[key][0] == pytest.approx(ref[key], abs=1e-9)


def test_fried_parameter_site_array():
    el = np.array([-3.0, 0.0, 5.0, 30.0, 90.0])
    arr = fried_parameter_site(el, 810.0, 1000.0)
    ref = [fried_parameter_site(float(e), 810.0, 1000.0) for e in el]
    assert np.allclose(arr, ref, rtol=1e-12, atol=0)
    assert arr[0] == 0.0 and arr[1] == 0.0


def test_encircled_energy_array_matches_scalar():
    r0 = np.array([0.0, 0.03, 0.08, 0.2])
    for radius in (5e-6, 2.5e-5):
        arr = encircled_energy_array(radius, 1.0, r0, 810.0, True, 0.3e-6)
        ref = [0.0 if r <= 0 else encircled_energy(radius, 1.0, float(r), 810.0, True, 0.3e-6) for r in r0]
        assert np.allclose(arr, ref, atol=1e-12)


def test_simulate_pass_consistent_with_scalar_geometry():
    st = get_builtin_station("matera")
    res = simulate_pass(ISS, st, duration_s=600, step_s=20, start_time_utc=T0, weather=WeatherProfile.AUTO,
                        receiver_coupling="field_stop", min_elevation_deg=-90)
    sat = Satrec.twoline2rv(*ISS)
    for r in res[::5]:
        g = compute_pass_geometry(sat, st, r.time_utc)
        assert r.elevation_deg == pytest.approx(g["elevation_deg"], abs=1e-6)
        assert r.sun_elevation_deg == pytest.approx(sun_elevation_deg(r.time_utc, st.latitude_deg,
                                                                      st.longitude_deg), abs=1e-6)


def test_simulate_pass_min_elevation_filter_keeps_times():
    st = get_builtin_station("matera")
    full = simulate_pass(ISS, st, duration_s=720, step_s=10, start_time_utc=T0, min_elevation_deg=-90)
    cut = simulate_pass(ISS, st, duration_s=720, step_s=10, start_time_utc=T0, min_elevation_deg=20)
    by_t = {r.time_utc: r for r in full}
    assert 0 < len(cut) < len(full)
    for r in cut:
        assert r.elevation_deg >= 20
        assert by_t[r.time_utc].transmittance_eta == pytest.approx(r.transmittance_eta, rel=1e-12)


def test_simulate_pass_all_below_mask_returns_empty():
    st = get_builtin_station("matera")
    assert simulate_pass(ISS, st, duration_s=60, step_s=10, start_time_utc=T0, min_elevation_deg=89.9) == []


def test_simulate_pass_is_fast():
    st = get_builtin_station("matera")
    simulate_pass(ISS, st, duration_s=60, step_s=1, start_time_utc=T0)  # warm caches
    t = time.perf_counter()
    res = simulate_pass(ISS, st, duration_s=3600, step_s=1, start_time_utc=T0, weather=WeatherProfile.AUTO,
                        min_elevation_deg=-90)
    elapsed = time.perf_counter() - t
    assert len(res) == 3601
    assert elapsed < 0.6  # v0.6: ~0.95 s on the same machine; v0.7: ~0.035 s


def test_find_passes_fast_and_consistent():
    st = get_builtin_station("matera")
    t = time.perf_counter()
    windows = find_passes(ISS, st, datetime(2024, 1, 1, tzinfo=timezone.utc), 3 * 86400, 10.0)
    assert time.perf_counter() - t < 0.5
    sat = Satrec.twoline2rv(*ISS)
    for w in windows:
        if not w.truncated:
            assert compute_pass_geometry(sat, st, w.aos_utc)["elevation_deg"] == pytest.approx(10.0, abs=0.05)
            assert compute_pass_geometry(sat, st, w.los_utc)["elevation_deg"] == pytest.approx(10.0, abs=0.05)
