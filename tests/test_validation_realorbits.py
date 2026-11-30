"""Second-experiment validation with historical Space-Track elements.

* SOCRATES/SOTA -> NICT Koganei, 5 Aug 2016 (Takenaka et al., Nat. Photon. 11, 502, 2017)
* Micius 23-orbit campaign (Liao et al., Nature 549, 43, 2017, Extended Data Table 2)
"""

import math
from datetime import datetime, timedelta, timezone

import pytest
from sgp4.api import Satrec
from typer.testing import CliRunner

from orbitq import GroundStation, clock_doppler, compute_pass_geometry, get_builtin_station
from orbitq.cli import app
from orbitq.presets import (
    MICIUS_CAMPAIGN,
    SOTA_2016_MEASURED,
    campaign_summary,
    historical_tle,
    micius_campaign_comparison,
    sota_2016_comparison,
)


@pytest.fixture(scope="module")
def sota():
    return sota_2016_comparison()


@pytest.fixture(scope="module")
def campaign():
    return micius_campaign_comparison()


class TestHistoricalTLEs:
    def test_all_campaign_nights_present(self):
        for row in MICIUS_CAMPAIGN:
            l1, l2 = historical_tle(f"micius_{row['night']}")
            assert Satrec.twoline2rv(l1, l2).error == 0

    def test_epoch_precedes_event(self):
        l1, _ = historical_tle("socrates_2016-08-05")
        sat = Satrec.twoline2rv(*historical_tle("socrates_2016-08-05"))
        assert l1.startswith("1 39768U 14029C")
        assert sat.epochyr == 16 and 218.0 < sat.epochdays < 218.58  # before 13:58 UTC

    def test_unknown_key(self):
        with pytest.raises(KeyError, match="Available"):
            historical_tle("micius_1999-01-01")

    def test_campaign_table_shape(self):
        assert len(MICIUS_CAMPAIGN) == 23
        assert all(0 < r["qber"] < 0.03 for r in MICIUS_CAMPAIGN)


class TestSOTA:
    def test_closest_approach_time(self, sota):
        # Published: 22:59:41.2 JST from the operator's orbit
        assert abs(sota["tca_offset_s"]) < 2.0

    def test_min_range(self, sota):
        assert sota["min_range_km"] == pytest.approx(SOTA_2016_MEASURED["min_range_km"], abs=2.0)

    def test_range_at_link_budget_epoch(self, sota):
        assert sota["range_at_225900_km"] == pytest.approx(802.0, abs=2.0)

    def test_elevation_plausible(self, sota):
        assert 45 < sota["elevation_at_225900_deg"] < 55
        assert 50 < sota["max_elevation_deg"] < 60

    def test_clock_doppler_sign_and_size(self, sota):
        # Approaching satellite -> positive shift; measured +96.5 Hz includes oscillator offset
        assert 80 < sota["clock_doppler_hz"] < 100
        assert sota["clock_doppler_hz"] == pytest.approx(96.5, rel=0.1)

    def test_clock_drift(self, sota):
        assert sota["clock_drift_hz_s"] == pytest.approx(-2.25, rel=0.2)
        assert sota["clock_drift_hz_s"] < 0

    @pytest.mark.parametrize("tx", ["Tx2", "Tx3"])
    def test_space_loss_table1(self, sota, tx):
        pub = SOTA_2016_MEASURED["coupling_loss_db"][tx]
        assert sota[f"coupling_loss_tophat_db_{tx}"] == pytest.approx(pub, abs=0.15)

    @pytest.mark.parametrize("tx", ["Tx2", "Tx3"])
    def test_gaussian_vs_tophat(self, sota, tx):
        diff = sota[f"coupling_loss_gaussian_db_{tx}"] - sota[f"coupling_loss_tophat_db_{tx}"]
        assert diff == pytest.approx(10 * math.log10(math.log(2)), abs=0.01)

    def test_cli(self):
        out = CliRunner().invoke(app, ["validate", "sota"])
        assert out.exit_code == 0, out.output
        assert "Koganei" in out.output and "Doppler" in out.output


class TestClockDoppler:
    def _sat(self):
        return Satrec.twoline2rv(*historical_tle("socrates_2016-08-05"))

    def test_zero_crossing_at_tca(self):
        st = get_builtin_station("koganei")
        tca = datetime(2016, 8, 5, 13, 59, 41, 300000, tzinfo=timezone.utc)
        shift, drift = clock_doppler(self._sat(), st, tca, 10e6)
        assert abs(shift) < 1.0
        assert drift < -2.0  # steepest at closest approach

    def test_sign_flips(self):
        st = get_builtin_station("koganei")
        tca = datetime(2016, 8, 5, 13, 59, 41, tzinfo=timezone.utc)
        before, _ = clock_doppler(self._sat(), st, tca - timedelta(minutes=2), 10e6)
        after, _ = clock_doppler(self._sat(), st, tca + timedelta(minutes=2), 10e6)
        assert before > 0 > after

    def test_scales_linearly_with_frequency(self):
        st = get_builtin_station("koganei")
        t = datetime(2016, 8, 5, 13, 58, tzinfo=timezone.utc)
        a, da = clock_doppler(self._sat(), st, t, 1e6)
        b, db = clock_doppler(self._sat(), st, t, 1e9)
        assert b == pytest.approx(1000 * a, rel=1e-9)
        assert db == pytest.approx(1000 * da, rel=1e-9)

    def test_consistent_with_optical_doppler(self):
        st = GroundStation(name="k", latitude_deg=35.71, longitude_deg=139.49, altitude_m=120)
        t = datetime(2016, 8, 5, 13, 58, 30, tzinfo=timezone.utc)
        g = compute_pass_geometry(self._sat(), st, t, wavelength_nm=800.0)
        f_opt = 299_792_458.0 / 800e-9
        shift, _ = clock_doppler(self._sat(), st, t, f_opt)
        assert shift / 1e3 == pytest.approx(g["doppler_khz"], rel=1e-6)


class TestMiciusCampaign:
    def test_at_least_twelve_geometry_matches(self, campaign):
        assert sum(r["matched"] for r in campaign) >= 12

    def test_matched_geometry_tight(self, campaign):
        s = campaign_summary(campaign)
        assert s["median_abs_range_err_km"] < 0.5
        assert s["max_abs_range_err_km"] < 2.5

    @pytest.mark.parametrize("date", ["19/12/2016", "06/01/2017", "01/12/2016", "18/05/2017"])
    def test_specific_orbits(self, campaign, date):
        r = next(r for r in campaign if r["date"] == date)
        assert r["matched"]
        assert r["model_min_range_km"] == pytest.approx(r["min_range_km"], abs=0.5)
        assert r["model_max_elevation_deg"] == pytest.approx(r["max_elevation_deg"], abs=0.1)

    def test_out_of_sample_peak_rates(self, campaign):
        s = campaign_summary(campaign)
        # Single-night fit applied to 11 other nights: right order of magnitude, ~2x scatter
        assert 0.5 < s["median_peak_ratio"] < 3.0
        assert s["fraction_within_factor_2"] >= 0.5

    def test_rate_falls_with_range(self, campaign):
        m = sorted((r for r in campaign if r["matched"]), key=lambda r: r["min_range_km"])
        assert m[0]["model_peak_sifted_kbps"] > 3 * m[-1]["model_peak_sifted_kbps"]

    def test_cli(self):
        out = CliRunner().invoke(app, ["validate", "micius-campaign"])
        assert out.exit_code == 0, out.output
        assert "orbits matched" in out.output


def test_koganei_station():
    st = get_builtin_station("koganei")
    assert st.latitude_deg == pytest.approx(35.71, abs=0.01)
