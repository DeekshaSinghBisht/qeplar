"""Tests for the pass predictor (qeplar.passes)."""

import itertools
from datetime import datetime, timedelta, timezone

import pytest
from sgp4.api import Satrec

from qeplar.models import GroundStation
from qeplar.passes import PassWindow, find_passes
from qeplar.propagation import compute_pass_geometry

T0 = datetime(2024, 1, 1, tzinfo=timezone.utc)


@pytest.fixture(scope="module")
def iss():
    return (
        "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
        "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10",
    )


@pytest.fixture(scope="module")
def matera():
    return GroundStation(name="Matera", latitude_deg=40.65, longitude_deg=16.70, altitude_m=530.0)


@pytest.fixture(scope="module")
def canberra():
    return GroundStation(name="Canberra", latitude_deg=-35.40, longitude_deg=148.98, altitude_m=700.0)


@pytest.fixture(scope="module")
def matera_day(iss, matera):
    return find_passes(iss, matera, T0, duration_s=86400.0)


def _elev(iss, station, t):
    return compute_pass_geometry(Satrec.twoline2rv(*iss), station, t)["elevation_deg"]


def test_returns_pass_windows(matera_day):
    assert matera_day, "ISS must pass over Matera within 24 h"
    assert all(isinstance(p, PassWindow) for p in matera_day)


def test_passes_are_ordered_and_disjoint(matera_day):
    for a, b in itertools.pairwise(matera_day):
        assert a.los_utc < b.aos_utc
    for p in matera_day:
        assert p.aos_utc <= p.tca_utc <= p.los_utc


def test_aos_los_at_mask(iss, matera, matera_day):
    for p in matera_day:
        if p.truncated:
            continue
        assert _elev(iss, matera, p.aos_utc) == pytest.approx(10.0, abs=0.05)
        assert _elev(iss, matera, p.los_utc) == pytest.approx(10.0, abs=0.05)


def test_tca_is_maximum(iss, matera, matera_day):
    for p in matera_day:
        for dt in (-5.0, 5.0):
            assert _elev(iss, matera, p.tca_utc + timedelta(seconds=dt)) <= p.max_elevation_deg + 1e-6


def test_agrees_with_brute_force_scan(iss, matera):
    """A 1 s scan finds the same number of passes and the same peak elevations."""
    start, dur = T0 + timedelta(hours=14), 4 * 3600
    found = find_passes(iss, matera, start, duration_s=dur)
    sat = Satrec.twoline2rv(*iss)
    elev = [compute_pass_geometry(sat, matera, start + timedelta(seconds=s))["elevation_deg"]
            for s in range(dur + 1)]
    peaks, current = [], None
    for e in elev:
        if e > 10.0:
            current = e if current is None else max(current, e)
        elif current is not None:
            peaks.append(current)
            current = None
    if current is not None:
        peaks.append(current)
    assert len(found) == len(peaks)
    for p, e in zip(found, peaks):
        assert p.max_elevation_deg == pytest.approx(e, abs=0.05)


def test_known_overhead_pass(iss, matera):
    found = find_passes(iss, matera, datetime(2024, 1, 1, 15, 0, tzinfo=timezone.utc), duration_s=1800)
    assert len(found) == 1
    p = found[0]
    assert p.max_elevation_deg > 85.0
    assert 380.0 < p.duration_s < 420.0
    assert p.min_range_km < 430.0
    assert not p.is_dark  # sun ~3° above the horizon


def test_higher_mask_gives_fewer_shorter_passes(iss, matera, matera_day):
    high = find_passes(iss, matera, T0, duration_s=86400.0, min_elevation_deg=30.0)
    assert len(high) <= len(matera_day)
    assert all(p.max_elevation_deg >= 30.0 for p in high)


def test_truncated_at_start(iss, matera):
    start = datetime(2024, 1, 1, 15, 13, tzinfo=timezone.utc)  # mid-pass
    found = find_passes(iss, matera, start, duration_s=1200)
    assert found[0].truncated
    assert found[0].aos_utc == start


def test_truncated_at_end(iss, matera):
    end_mid = datetime(2024, 1, 1, 15, 12, tzinfo=timezone.utc)
    found = find_passes(iss, matera, end_mid - timedelta(minutes=10), duration_s=600)
    assert found[-1].truncated
    assert found[-1].los_utc == end_mid


def test_naive_start_treated_as_utc(iss, matera):
    a = find_passes(iss, matera, datetime(2024, 1, 1, 15, 0), duration_s=1800)
    b = find_passes(iss, matera, datetime(2024, 1, 1, 15, 0, tzinfo=timezone.utc), duration_s=1800)
    assert a[0].tca_utc == b[0].tca_utc


def test_tle_text_input(iss_tle_text, matera):
    found = find_passes(iss_tle_text, matera, datetime(2024, 1, 1, 15, 0, tzinfo=timezone.utc),
                        duration_s=1800)
    assert len(found) == 1


def test_canberra_has_dark_passes(iss, canberra):
    found = find_passes(iss, canberra, T0, duration_s=3 * 86400.0)
    dark = [p for p in found if p.is_dark]
    assert len(dark) >= 5
    for p in dark:
        assert p.sun_elevation_max_deg < -12.0
        assert p.illumination in ("night", "astronomical")


def test_matera_jan_passes_are_not_dark(matera_day):
    assert not any(p.is_dark for p in matera_day)


def test_astronomically_dark_implies_dark(iss, canberra):
    for p in find_passes(iss, canberra, T0, duration_s=86400.0):
        if p.is_astronomically_dark:
            assert p.is_dark


@pytest.mark.parametrize("kwargs", [{"duration_s": 0.0}, {"duration_s": -5.0}, {"coarse_step_s": 0.0}])
def test_bad_inputs_raise(iss, matera, kwargs):
    with pytest.raises(ValueError):
        find_passes(iss, matera, T0, **kwargs)


def test_station_never_sees_iss(iss):
    """The ISS (51.6° inclination) never rises 10° above the South Pole."""
    pole = GroundStation(name="Pole", latitude_deg=-90.0, longitude_deg=0.0, altitude_m=2835.0)
    assert find_passes(iss, pole, T0, duration_s=86400.0) == []
