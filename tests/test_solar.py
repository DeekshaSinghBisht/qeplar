"""Tests for solar position, illumination and the AUTO weather profile."""

import math
from datetime import datetime, timedelta, timezone

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st

from orbitq import get_builtin_station, simulate_pass
from orbitq.models import WeatherProfile
from orbitq.solar import (
    illumination_class,
    sky_background_scale,
    sun_elevation_deg,
    sun_ra_dec,
)

UTC = timezone.utc


class TestSunPosition:
    def test_june_solstice_declination(self):
        # 2024-06-20 20:51 UTC: declination = +23.44°, RA = 90°
        ra, dec = sun_ra_dec(datetime(2024, 6, 20, 20, 51, tzinfo=UTC))
        assert math.degrees(dec) == pytest.approx(23.44, abs=0.01)
        assert math.degrees(ra) == pytest.approx(90.0, abs=0.05)

    def test_march_equinox_declination(self):
        # 2024-03-20 03:06 UTC: declination crosses 0
        _, dec = sun_ra_dec(datetime(2024, 3, 20, 3, 6, tzinfo=UTC))
        assert math.degrees(dec) == pytest.approx(0.0, abs=0.01)

    def test_december_solstice_declination(self):
        # 2024-12-21 09:20 UTC: declination = -23.44°
        _, dec = sun_ra_dec(datetime(2024, 12, 21, 9, 20, tzinfo=UTC))
        assert math.degrees(dec) == pytest.approx(-23.44, abs=0.01)

    def test_equinox_noon_greenwich(self):
        # Local noon at the equinox: elevation ≈ 90° − latitude
        el = sun_elevation_deg(datetime(2024, 3, 20, 12, 7, tzinfo=UTC), 51.4769, 0.0)
        assert el == pytest.approx(90.0 - 51.4769, abs=0.5)

    def test_tropic_overhead_at_solstice(self):
        # Sun overhead on the Tropic of Cancer at local noon, June solstice
        # (12:00 UTC at lon 0 corrected by equation of time ≈ −1.6 min)
        el = sun_elevation_deg(datetime(2024, 6, 20, 12, 2, tzinfo=UTC), 23.44, 0.0)
        assert el > 89.0

    def test_midnight_is_dark(self):
        st_ = get_builtin_station("bhubaneswar")  # IST = UTC+5:30
        el = sun_elevation_deg(datetime(2026, 11, 30, 18, 30, tzinfo=UTC), st_.latitude_deg, st_.longitude_deg)
        assert el < -18.0

    def test_noon_bhubaneswar_november(self):
        st_ = get_builtin_station("bhubaneswar")
        el = sun_elevation_deg(datetime(2026, 11, 30, 6, 30, tzinfo=UTC), st_.latitude_deg, st_.longitude_deg)
        assert 44.0 < el < 51.0  # 90 − 20.3 − 21.7 ≈ 48°

    def test_naive_datetime_is_utc(self):
        a = sun_elevation_deg(datetime(2024, 1, 1, 12), 40.0, 16.0)
        b = sun_elevation_deg(datetime(2024, 1, 1, 12, tzinfo=UTC), 40.0, 16.0)
        assert a == pytest.approx(b)

    def test_daily_cycle_has_day_and_night(self):
        els = [
            sun_elevation_deg(datetime(2024, 3, 1, tzinfo=UTC) + timedelta(hours=h), 40.65, 16.70)
            for h in range(24)
        ]
        assert max(els) > 30.0
        assert min(els) < -30.0


class TestIllumination:
    @pytest.mark.parametrize(
        ("sun", "cls"),
        [(10.0, "day"), (-0.5, "day"), (-3.0, "civil"), (-9.0, "nautical"),
         (-15.0, "astronomical"), (-30.0, "night")],
    )
    def test_classes(self, sun, cls):
        assert illumination_class(sun) == cls

    def test_scale_anchors(self):
        assert sky_background_scale(-30.0) == pytest.approx(1.0)
        assert sky_background_scale(-18.0) == pytest.approx(1.0)
        assert sky_background_scale(-6.0) == pytest.approx(10**2.6)
        assert sky_background_scale(60.0) == pytest.approx(3.0e4)

    def test_twilight_gradient(self):
        # ≈0.33 dex/deg between −12° and −6° (cf. Patat et al. 2006, ~1 mag/deg)
        import math as _m

        slope = (_m.log10(sky_background_scale(-6.0)) - _m.log10(sky_background_scale(-12.0))) / 6.0
        assert 0.25 < slope < 0.45

    def test_scale_monotonic(self):
        vals = [sky_background_scale(x) for x in range(-30, 40, 2)]
        assert vals == sorted(vals)


@given(sun=st.floats(min_value=-90, max_value=90, allow_nan=False))
@settings(max_examples=40)
def test_property_scale_bounds(sun):
    assert 1.0 <= sky_background_scale(sun) <= 3.0e4


class TestAutoProfile:
    START = datetime(2024, 1, 1, 15, 7, tzinfo=UTC)  # ISS pass, sun ≈ +3° at Matera

    def _run(self, iss_tle, weather):
        return simulate_pass(
            iss_tle, get_builtin_station("matera"), duration_s=600, step_s=30,
            start_time_utc=self.START, min_elevation_deg=10.0, weather=weather,
        )

    def test_sun_elevation_recorded(self, iss_tle):
        res = self._run(iss_tle, WeatherProfile.CLEAR_NIGHT)
        assert all(r.sun_elevation_deg is not None for r in res)
        assert all(0.0 < r.sun_elevation_deg < 6.0 for r in res)

    def test_auto_daylight_background_high(self, iss_tle):
        night = self._run(iss_tle, WeatherProfile.CLEAR_NIGHT)
        auto = self._run(iss_tle, WeatherProfile.AUTO)
        assert auto[0].background_rate_hz > 100 * night[0].background_rate_hz

    def test_auto_same_transmittance_as_clear(self, iss_tle):
        night = self._run(iss_tle, WeatherProfile.CLEAR_NIGHT)
        auto = self._run(iss_tle, "auto")
        assert [r.transmittance_eta for r in auto] == pytest.approx([r.transmittance_eta for r in night])

    def test_auto_at_night_matches_clear_night(self, iss_tle, matera_station):
        # 2024-01-01 23:00 UTC: Matera sun ≈ −60°
        kw = {"duration_s": 60, "step_s": 60, "start_time_utc": datetime(2024, 1, 1, 23, 0, tzinfo=UTC),
                  "min_elevation_deg": -90.0}
        a = simulate_pass(iss_tle, matera_station, weather="auto", **kw)
        n = simulate_pass(iss_tle, matera_station, weather="clear_night", **kw)
        assert a[0].sun_elevation_deg < -18.0
        assert a[0].background_rate_hz == pytest.approx(n[0].background_rate_hz)
