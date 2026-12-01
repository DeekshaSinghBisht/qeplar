"""Constellation and multi-station campaign planning."""

import itertools
import math
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest
from sgp4.api import Satrec, jday

from qeplar import (
    Contact,
    PassWindow,
    Satellite,
    daily_key_table,
    find_passes,
    get_builtin_station,
    historical_tle,
    make_tle,
    parse_tle_catalog,
    plan_campaign,
    predict_contacts,
    schedule_contacts,
    sun_synchronous_inclination_deg,
    walker_constellation,
    write_contacts_csv,
)
from qeplar.constellation import _tle_checksum, circular_mean_motion

ISS = (
    "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
    "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10",
)
EPOCH = datetime(2025, 3, 10, 12, tzinfo=timezone.utc)
STATIONS = [get_builtin_station(n) for n in ("matera", "graz", "xinglong")]


# ----------------------------------------------------------------------------- TLE tools


def test_checksum_on_real_tles():
    """Every stored Space-Track element set carries a valid checksum."""
    from qeplar.presets import _tle_db

    keys = [k for k in _tle_db() if not k.startswith("_")]
    assert len(keys) > 10
    for k in keys:
        for line in historical_tle(k):
            assert _tle_checksum(line) == int(line[68]), (k, line)


def test_make_tle_roundtrip():
    l1, l2 = make_tle(12345, EPOCH, 97.5, 123.4, 0.0012, 45.0, 300.0, 15.2, bstar=3.7e-5)
    assert len(l1) == 69 and len(l2) == 69
    assert _tle_checksum(l1) == int(l1[68]) and _tle_checksum(l2) == int(l2[68])
    sat = Satrec.twoline2rv(l1, l2)
    assert math.degrees(sat.inclo) == pytest.approx(97.5, abs=1e-4)
    assert math.degrees(sat.nodeo) == pytest.approx(123.4, abs=1e-4)
    assert sat.ecco == pytest.approx(0.0012, abs=1e-7)
    assert sat.no_kozai * 1440 / (2 * math.pi) == pytest.approx(15.2, abs=1e-7)
    assert sat.bstar == pytest.approx(3.7e-5, rel=1e-3)
    jd, fr = jday(2025, 3, 10, 12, 0, 0)
    assert sat.jdsatepoch + sat.jdsatepochF == pytest.approx(jd + fr, abs=1e-8)


def test_make_tle_rejects_bad_input():
    with pytest.raises(ValueError):
        make_tle(0, EPOCH, 50, 0, 0, 0, 0, 15)
    with pytest.raises(ValueError):
        make_tle(1, EPOCH, 50, 0, 1.2, 0, 0, 15)


def test_orbit_helpers():
    assert sun_synchronous_inclination_deg(500.0) == pytest.approx(97.40, abs=0.05)
    assert sun_synchronous_inclination_deg(800.0) == pytest.approx(98.60, abs=0.05)
    assert circular_mean_motion(500.0) == pytest.approx(15.22, abs=0.01)


def test_walker_geometry():
    sats = walker_constellation(12, 3, 1, 97.4, 500.0, EPOCH)
    assert len(sats) == 12 and len({s.name for s in sats}) == 12
    recs = [Satrec.twoline2rv(s.tle_line1, s.tle_line2) for s in sats]
    raans = sorted({round(math.degrees(r.nodeo), 3) for r in recs})
    assert raans == [0.0, 120.0, 240.0]
    # in-plane spacing 90 deg, inter-plane phase offset f*360/t = 30 deg
    plane0 = sorted(round(math.degrees(r.mo), 3) for r in recs[:4])
    assert plane0 == [0.0, 90.0, 180.0, 270.0]
    assert math.degrees(recs[4].mo) == pytest.approx(30.0, abs=1e-3)
    jd, fr = jday(2025, 3, 10, 12, 0, 0)
    e, r, _ = recs[0].sgp4(jd, fr)
    assert e == 0 and np.linalg.norm(r) - 6378.137 == pytest.approx(500.0, abs=10.0)
    with pytest.raises(ValueError):
        walker_constellation(10, 3, 0, 50, 500, EPOCH)


def test_parse_catalog_formats():
    sats = walker_constellation(2, 1, 0, 53.0, 550.0, EPOCH)
    three = "\n".join(f"{s.name}\n{s.tle_line1}\n{s.tle_line2}" for s in sats)
    zero = "\n".join(f"0 {s.name}\n{s.tle_line1}\n{s.tle_line2}" for s in sats)
    two = "\n".join(f"{s.tle_line1}\n{s.tle_line2}" for s in sats)
    assert [s.name for s in parse_tle_catalog(three)] == [s.name for s in sats]
    assert [s.name for s in parse_tle_catalog(zero)] == [s.name for s in sats]
    assert [s.name for s in parse_tle_catalog(two)] == ["NORAD 90001", "NORAD 90002"]
    with pytest.raises(ValueError):
        parse_tle_catalog("hello\nworld")
    with pytest.raises(ValueError):
        parse_tle_catalog(sats[0].tle_line1 + "\nnot line two")


def test_satellite_validates_tle():
    with pytest.raises(ValueError):
        Satellite(name="x", tle_line1=ISS[1], tle_line2=ISS[0])


# ----------------------------------------------------------------------------- contacts


@pytest.fixture(scope="module")
def constellation():
    return walker_constellation(6, 3, 1, sun_synchronous_inclination_deg(500.0), 500.0, EPOCH)


@pytest.fixture(scope="module")
def plan(constellation):
    return plan_campaign(constellation, STATIONS, EPOCH, days=2, min_elevation_deg=20)


def test_contacts_match_find_passes(constellation):
    sat = constellation[0]
    st = STATIONS[0]
    contacts = predict_contacts([sat], [st], EPOCH, 86400, min_elevation_deg=20, dark_only=False)
    windows = find_passes(sat.tle, st, EPOCH, 86400, min_elevation_deg=20)
    assert len(contacts) == len(windows) > 0
    for c, w in zip(contacts, windows):
        assert abs((c.start - w.aos_utc).total_seconds()) < 1.0
        assert c.window.max_elevation_deg == pytest.approx(w.max_elevation_deg, abs=0.01)


def test_dark_only_filter(constellation):
    every = predict_contacts(constellation[:2], STATIONS, EPOCH, 86400, dark_only=False)
    dark = predict_contacts(constellation[:2], STATIONS, EPOCH, 86400, dark_only=True)
    assert 0 < len(dark) < len(every)
    assert all(c.window.is_dark for c in dark)


def test_contact_keys_physical(plan):
    assert plan.contacts
    for c in plan.contacts:
        assert c.key_bits >= 0 and 0 <= c.mean_qber <= 0.5
        assert c.window.max_elevation_deg >= 20
    assert max(c.key_bits for c in plan.contacts) > 1e5
    # higher passes give more key on average
    hi = [c.key_bits for c in plan.contacts if c.window.max_elevation_deg > 50]
    lo = [c.key_bits for c in plan.contacts if c.window.max_elevation_deg < 30]
    if hi and lo:
        assert np.mean(hi) > np.mean(lo)


def test_finite_key_protocol_below_asymptotic(constellation):
    kw = {"min_elevation_deg": 30}
    asym = predict_contacts(constellation[:1], STATIONS[:1], EPOCH, 2 * 86400, protocol="decoy", **kw)
    fin = predict_contacts(constellation[:1], STATIONS[:1], EPOCH, 2 * 86400, protocol="decoy_finite", **kw)
    assert len(asym) == len(fin) > 0
    for a, f in zip(asym, fin):
        assert f.key_bits <= a.key_bits * 1.6  # different key models; finite key is not wildly larger
    assert sum(f.key_bits for f in fin) < sum(a.key_bits for a in asym)


def test_predict_contacts_validation(constellation):
    with pytest.raises(ValueError):
        predict_contacts(constellation, STATIONS, EPOCH, -1)
    with pytest.raises(ValueError):
        predict_contacts(constellation, STATIONS, EPOCH, 3600, protocol="bbm92")  # type: ignore[arg-type]


# ----------------------------------------------------------------------------- scheduling


def _no_conflicts(chosen, setup_s, satellite_exclusive):
    for a, b in itertools.combinations(chosen, 2):
        if a.station == b.station:
            gap = timedelta(seconds=setup_s)
            assert a.end + gap <= b.start or b.end + gap <= a.start
        if satellite_exclusive and a.satellite == b.satellite:
            assert a.end <= b.start or b.end <= a.start


def test_schedule_is_conflict_free(plan):
    _no_conflicts(plan.scheduled, 60.0, True)
    assert 0 < len(plan.scheduled) <= len(plan.contacts)
    multi = schedule_contacts(plan.contacts, 60.0, satellite_exclusive=False)
    _no_conflicts(multi, 60.0, False)
    assert sum(c.key_bits for c in multi) >= plan.total_key_bits - 1e-6


def _fake(station, sat, start_min, dur_min, key):
    t0 = EPOCH + timedelta(minutes=start_min)
    w = PassWindow(aos_utc=t0, tca_utc=t0 + timedelta(minutes=dur_min / 2), los_utc=t0 + timedelta(minutes=dur_min),
                   max_elevation_deg=45.0, min_range_km=800.0, sun_elevation_max_deg=-30.0, illumination="night")
    return Contact(satellite=sat, station=station, window=w, key_bits=key, mean_qber=0.01, mean_skr_hz=1.0,
                   protocol="decoy")


def test_weighted_interval_scheduling_is_optimal():
    rng = np.random.default_rng(7)
    for _ in range(25):
        items = [_fake("A", f"S{i}", float(rng.uniform(0, 100)), float(rng.uniform(2, 15)),
                       float(rng.uniform(1, 10))) for i in range(9)]
        chosen = schedule_contacts(items, setup_time_s=60.0, satellite_exclusive=False)
        _no_conflicts(chosen, 60.0, False)
        best = 0.0
        for k in range(len(items) + 1):
            for sub in itertools.combinations(items, k):
                try:
                    _no_conflicts(sub, 60.0, False)
                except AssertionError:
                    continue
                best = max(best, sum(c.key_bits for c in sub))
        assert sum(c.key_bits for c in chosen) == pytest.approx(best)


def test_satellite_exclusivity():
    a = _fake("A", "SAT", 0, 10, 5.0)
    b = _fake("B", "SAT", 5, 10, 3.0)  # same satellite, overlapping, other station
    assert len(schedule_contacts([a, b], satellite_exclusive=True)) == 1
    assert len(schedule_contacts([a, b], satellite_exclusive=False)) == 2
    assert schedule_contacts([a, b], satellite_exclusive=True)[0] is a


def test_setup_time_and_zero_key():
    a = _fake("A", "S1", 0, 10, 5.0)
    b = _fake("A", "S2", 10.5, 5, 4.0)  # 30 s after a
    assert len(schedule_contacts([a, b], setup_time_s=20)) == 2
    assert len(schedule_contacts([a, b], setup_time_s=60)) == 1
    z = _fake("B", "S3", 0, 5, 0.0)
    assert schedule_contacts([z]) == []
    with pytest.raises(ValueError):
        schedule_contacts([a], setup_time_s=-1)


def test_daily_tables_and_cumulative(plan):
    daily = plan.daily()
    assert sum(sum(v.values()) for v in daily.values()) == pytest.approx(plan.total_key_bits)
    by_sat = daily_key_table(plan.scheduled, by="satellite")
    assert sum(sum(v.values()) for v in by_sat.values()) == pytest.approx(plan.total_key_bits)
    assert sum(plan.key_by_station.values()) == pytest.approx(plan.total_key_bits)
    cum = plan.cumulative_key_bits()
    assert cum[-1][1] == pytest.approx(plan.total_key_bits)
    assert all(b[1] >= a[1] for a, b in itertools.pairwise(cum))


def test_write_contacts_csv(plan, tmp_path):
    import csv

    path = write_contacts_csv(plan, tmp_path / "plan.csv")
    rows = list(csv.DictReader(path.open()))
    assert len(rows) == len(plan.contacts)
    assert sum(int(r["scheduled"]) for r in rows) == len(plan.scheduled)


def test_plan_is_fast(constellation):
    import time

    t = time.perf_counter()
    plan_campaign(constellation, STATIONS, EPOCH, days=1)
    assert time.perf_counter() - t < 5.0


def test_cli_plan(tmp_path, constellation):
    from typer.testing import CliRunner

    from qeplar.cli import app

    runner = CliRunner()
    r = runner.invoke(app, ["plan", "--walker", "4/2/1@500", "--stations", "matera,graz", "--days", "1",
                            "--start", "2025-03-10T12:00:00Z", "-o", str(tmp_path / "w.csv")])
    assert r.exit_code == 0, r.output
    assert "Scheduled key per day" in r.output and (tmp_path / "w.csv").exists()
    cat = tmp_path / "cat.tle"
    cat.write_text("\n".join(f"{s.name}\n{s.tle_line1}\n{s.tle_line2}" for s in constellation[:2]))
    r = runner.invoke(app, ["plan", "--tle", str(cat), "--stations", "xinglong", "--days", "1",
                            "--start", "2025-03-10T12:00:00Z", "--multi-terminal", "--include-day",
                            "--sky-model", "cie"])
    assert r.exit_code == 0, r.output
    for bad in (["plan"], ["plan", "--walker", "5/2/1@500"], ["plan", "--walker", "4/2/1@500", "--stations", "nowhere"],
                ["plan", "--walker", "4/2/1@500", "--protocol", "x"]):
        assert runner.invoke(app, bad).exit_code != 0
