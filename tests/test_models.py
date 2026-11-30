"""Tests for Pydantic models and built-in stations."""

from datetime import datetime, timezone

import pytest
from pydantic import ValidationError

from orbitq.models import (
    EXTINCTION_PER_KM,
    GroundStation,
    PassResult,
    SimulationConfig,
    WeatherProfile,
    get_builtin_station,
    list_builtin_stations,
)


class TestGroundStation:
    def test_valid(self):
        s = GroundStation(name="Test", latitude_deg=40.0, longitude_deg=16.0)
        assert s.altitude_m == 0.0

    def test_lat_out_of_range(self):
        with pytest.raises(ValidationError):
            GroundStation(name="Bad", latitude_deg=100.0, longitude_deg=0.0)

    def test_lon_out_of_range(self):
        with pytest.raises(ValidationError):
            GroundStation(name="Bad", latitude_deg=0.0, longitude_deg=200.0)

    def test_empty_name(self):
        with pytest.raises(ValidationError):
            GroundStation(name="   ", latitude_deg=0.0, longitude_deg=0.0)

    def test_name_stripped(self):
        s = GroundStation(name="  Matera  ", latitude_deg=40.0, longitude_deg=16.0)
        assert s.name == "Matera"


class TestBuiltinStations:
    def test_list_nonempty(self):
        stations = list_builtin_stations()
        assert len(stations) >= 5

    def test_matera_exists(self):
        s = get_builtin_station("matera")
        assert s.latitude_deg == pytest.approx(40.65)

    def test_case_insensitive(self):
        assert get_builtin_station("MATERA").name == get_builtin_station("matera").name

    def test_unknown_raises(self):
        with pytest.raises(KeyError):
            get_builtin_station("atlantis")

    def test_all_valid_coords(self):
        for s in list_builtin_stations():
            assert -90.0 <= s.latitude_deg <= 90.0
            assert -180.0 <= s.longitude_deg <= 180.0


class TestSimulationConfig:
    def _cfg(self, iss_tle, **kw):
        base = {
            "station": get_builtin_station("matera"),
            "tle_line1": iss_tle[0],
            "tle_line2": iss_tle[1],
        }
        base.update(kw)
        return SimulationConfig(**base)

    def test_defaults(self, iss_tle):
        cfg = self._cfg(iss_tle)
        assert cfg.duration_s == 600.0
        assert cfg.wavelength_nm == 810.0
        assert cfg.weather == WeatherProfile.CLEAR_NIGHT

    def test_naive_datetime_made_utc(self, iss_tle):
        cfg = self._cfg(iss_tle, start_time_utc=datetime(2024, 1, 1, 12, 0))
        assert cfg.start_time_utc.tzinfo is not None

    def test_bad_tle1(self, iss_tle):
        with pytest.raises(ValidationError):
            self._cfg(iss_tle, tle_line1="2 wrong prefix")

    def test_bad_tle2(self, iss_tle):
        with pytest.raises(ValidationError):
            self._cfg(iss_tle, tle_line2="1 wrong prefix")

    def test_negative_duration(self, iss_tle):
        with pytest.raises(ValidationError):
            self._cfg(iss_tle, duration_s=-10.0)

    def test_efficiency_bounds(self, iss_tle):
        with pytest.raises(ValidationError):
            self._cfg(iss_tle, system_efficiency=1.5)

    def test_extinction_override(self, iss_tle):
        cfg = self._cfg(iss_tle, extinction_per_km=0.1)
        assert cfg.effective_extinction_per_km() == 0.1

    def test_extinction_profile_default(self, iss_tle):
        cfg = self._cfg(iss_tle, weather=WeatherProfile.CLOUDY)
        assert cfg.effective_extinction_per_km() == EXTINCTION_PER_KM[WeatherProfile.CLOUDY]


class TestPassResult:
    def test_valid(self):
        r = PassResult(
            time_utc=datetime(2024, 1, 1, tzinfo=timezone.utc),
            elevation_deg=45.0, azimuth_deg=180.0, slant_range_km=1000.0,
            transmittance_eta=0.01, background_rate_hz=1000.0, depolarizing_prob=0.05,
        )
        assert r.transmittance_eta == 0.01

    def test_eta_bounds(self):
        with pytest.raises(ValidationError):
            PassResult(
                time_utc=datetime(2024, 1, 1, tzinfo=timezone.utc),
                elevation_deg=45.0, azimuth_deg=0.0, slant_range_km=1000.0,
                transmittance_eta=1.5, background_rate_hz=0.0, depolarizing_prob=0.0,
            )

    def test_naive_time_made_utc(self):
        r = PassResult(
            time_utc=datetime(2024, 1, 1),
            elevation_deg=45.0, azimuth_deg=0.0, slant_range_km=1000.0,
            transmittance_eta=0.01, background_rate_hz=0.0, depolarizing_prob=0.0,
        )
        assert r.time_utc.tzinfo is not None
