"""v0.8: cloud climatology, exact scheduler and trusted relay."""

from __future__ import annotations

import itertools
from datetime import date, datetime, timedelta, timezone

import numpy as np
import pytest

from qeplar import (
    CloudClimatology,
    Contact,
    PassWindow,
    available_cloud_stations,
    cloud_climatology,
    list_builtin_stations,
    plan_campaign,
    schedule_contacts,
    trusted_relay_key,
    walker_constellation,
)
from qeplar.clouds import climatology_from_hourly, night_of
from qeplar.constellation import _conflicts

T0 = datetime(2025, 3, 10, 12, tzinfo=timezone.utc)


class TestClimatology:
    def test_every_builtin_station_has_data(self) -> None:
        names = {s.name.lower() for s in list_builtin_stations()}
        assert names <= set(available_cloud_stations())

    def test_probabilities_valid(self) -> None:
        for name in available_cloud_stations():
            p = cloud_climatology(name).monthly_clear_probability()
            assert len(p) == 12 and all(0.0 <= x <= 1.0 for x in p)

    def test_monsoon_seasonality(self) -> None:
        bbsr = cloud_climatology("bhubaneswar")
        assert bbsr.clear_probability(7) < 0.1
        assert bbsr.clear_probability(1) > 0.5
        matera = cloud_climatology("matera")
        assert matera.clear_probability(7) > matera.clear_probability(12)  # dry Mediterranean summer

    def test_threshold_monotonic(self) -> None:
        c = cloud_climatology("graz")
        vals = [c.clear_probability(3, t) for t in (0, 10, 20, 50, 100)]
        assert vals == sorted(vals) and vals[-1] == pytest.approx(1.0)

    def test_unknown_station(self) -> None:
        with pytest.raises(KeyError, match="fetch_cloud_climatology"):
            cloud_climatology("atlantis")

    def test_markov_reproducible_and_persistent(self) -> None:
        c = cloud_climatology("vienna")
        nights = [date(2024, 1, 1) + timedelta(days=i) for i in range(400)]
        a = c.sample_clear_nights(nights, 3)
        b = c.sample_clear_nights(nights, 3)
        assert a == b
        p_cc, p_kc = c.transition_probabilities(1)
        assert p_cc > p_kc  # weather persists

    def test_from_hourly_synthetic(self) -> None:
        times = [datetime(2020, 1, 1, tzinfo=timezone.utc) + timedelta(hours=h) for h in range(24 * 366)]
        cover = np.array([0.0 if t.month <= 6 else 100.0 for t in times])
        clim = climatology_from_hourly(times, cover, 45.0, 10.0)
        cc = CloudClimatology("x", clim["hist"], clim["markov"])
        assert cc.clear_probability(3) == pytest.approx(1.0)
        assert cc.clear_probability(9) == pytest.approx(0.0)
        assert sum(clim["markov"][2][:2]) > 0

    def test_shape_validation(self) -> None:
        with pytest.raises(ValueError):
            CloudClimatology("x", [[0] * 10] * 11, [[0] * 4] * 12)

    def test_night_of(self) -> None:
        # 01:00 local on 11 March belongs to the night of 10 March
        assert night_of(datetime(2025, 3, 11, 0, 0, tzinfo=timezone.utc), 15.0) == date(2025, 3, 10)


@pytest.fixture(scope="module")
def sats():
    return walker_constellation(6, 3, 1, 97.4, 500.0, T0)


class TestCloudPlanning:
    def test_models(self, sats) -> None:
        from qeplar import get_builtin_station

        st = [get_builtin_station(n) for n in ("matera", "bhubaneswar")]
        none = plan_campaign(sats, st, T0, days=1.0)
        exp = plan_campaign(sats, st, T0, days=1.0, cloud_model="expected")
        smp = plan_campaign(sats, st, T0, days=1.0, cloud_model="sample", rng=4)
        assert all(c.clear_probability == 1.0 and c.clear_sky_key_bits is None for c in none.contacts)
        assert exp.total_key_bits < none.total_key_bits
        for c in exp.contacts:
            assert c.key_bits == pytest.approx(c.clear_sky_key_bits * c.clear_probability)
        assert all(c.clear_probability in (0.0, 1.0) for c in smp.contacts)
        assert smp.total_key_bits <= none.total_key_bits + 1e-6

    def test_custom_climatology(self, sats) -> None:
        from qeplar import get_builtin_station

        never = CloudClimatology("x", [[0] * 9 + [10]] * 12, [[0, 1, 0, 1]] * 12)
        plan = plan_campaign(sats, [get_builtin_station("matera")], T0, days=1.0, cloud_model="expected",
                             cloud_climatologies={"matera": never})
        assert plan.total_key_bits == 0.0


def _contact(sat: str, st: str, start_min: float, dur_min: float, key: float) -> Contact:
    a = T0 + timedelta(minutes=start_min)
    w = PassWindow(aos_utc=a, tca_utc=a + timedelta(minutes=dur_min / 2), los_utc=a + timedelta(minutes=dur_min),
                   max_elevation_deg=45.0, min_range_km=700.0, sun_elevation_max_deg=-30.0, illumination="night")
    return Contact(satellite=sat, station=st, window=w, key_bits=key, mean_qber=0.02, mean_skr_hz=1.0,
                   protocol="decoy")


def _brute(contacts, setup, excl=True) -> float:
    best = 0.0
    for r in range(len(contacts) + 1):
        for sub in itertools.combinations(contacts, r):
            if all(not _conflicts(a, b, setup, excl) for a, b in itertools.combinations(sub, 2)):
                best = max(best, sum(c.key_bits for c in sub))
    return best


class TestExactScheduler:
    def test_beats_greedy(self) -> None:
        pytest.importorskip("scipy")
        # one satellite: a large contact at A overlaps two medium contacts at B and C
        cs = [_contact("S1", "A", 0, 10, 10.0), _contact("S1", "B", 0, 4, 6.0), _contact("S1", "C", 6, 4, 6.0)]
        greedy = sum(c.key_bits for c in schedule_contacts(cs, 0.0, method="greedy"))
        exact = sum(c.key_bits for c in schedule_contacts(cs, 0.0, method="exact"))
        assert greedy == pytest.approx(10.0)
        assert exact == pytest.approx(12.0)

    @pytest.mark.parametrize("seed", range(6))
    def test_equals_brute_force(self, seed: int) -> None:
        pytest.importorskip("scipy")
        rng = np.random.default_rng(seed)
        cs = [_contact(f"S{rng.integers(3)}", f"G{rng.integers(3)}", float(rng.uniform(0, 60)),
                       float(rng.uniform(3, 12)), float(rng.uniform(1, 10))) for _ in range(10)]
        sched = schedule_contacts(cs, 60.0, method="exact")
        assert sum(c.key_bits for c in sched) == pytest.approx(_brute(cs, 60.0))
        assert all(not _conflicts(a, b, 60.0, True) for a, b in itertools.combinations(sched, 2))

    def test_exact_at_least_greedy_on_constellation(self, sats) -> None:
        pytest.importorskip("scipy")
        from qeplar import get_builtin_station, predict_contacts

        st = [get_builtin_station(n) for n in ("matera", "graz", "vienna")]
        cs = predict_contacts(sats, st, T0, 86400.0)
        g = sum(c.key_bits for c in schedule_contacts(cs, method="greedy"))
        e = sum(c.key_bits for c in schedule_contacts(cs, method="exact"))
        assert e >= g - 1e-6

    def test_bad_method(self) -> None:
        with pytest.raises(ValueError):
            schedule_contacts([], method="random")  # type: ignore[arg-type]


class TestRelay:
    def test_min_rule(self) -> None:
        cs = [_contact("S1", "A", 0, 5, 100.0), _contact("S1", "B", 60, 5, 40.0), _contact("S1", "B", 120, 5, 80.0)]
        r = trusted_relay_key(cs, "A", "B")
        assert r["total_bits"] == pytest.approx(100.0)
        assert r["unmatched"]["S1"] == (pytest.approx(0.0), pytest.approx(20.0))
        assert [round(b) for _, b in r["cumulative"]] == [40, 100]

    def test_memory_cap(self) -> None:
        cs = [_contact("S1", "A", 0, 5, 100.0), _contact("S1", "B", 60, 5, 100.0)]
        assert trusted_relay_key(cs, "A", "B", satellite_memory_bits=30.0)["total_bits"] == pytest.approx(30.0)

    def test_no_cross_satellite_mixing(self) -> None:
        cs = [_contact("S1", "A", 0, 5, 100.0), _contact("S2", "B", 60, 5, 100.0)]
        assert trusted_relay_key(cs, "A", "B")["total_bits"] == 0.0

    def test_same_station_rejected(self) -> None:
        with pytest.raises(ValueError):
            trusted_relay_key([], "A", "A")
