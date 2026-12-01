"""Second experiment: Micius entanglement downlinks (Yin et al. 2017, 2020), plus the turbulence-coupling campaign check."""

from __future__ import annotations

import pytest
from typer.testing import CliRunner

from qeplar.cli import app
from qeplar.models import get_builtin_station
from qeplar.presets import (
    MICIUS_2016_FITTED_EXTINCTION,
    YIN_2020_NIGHTS,
    YIN_2020_SINGLE_LINK,
    campaign_summary,
    historical_tle,
    micius_campaign_comparison,
    micius_fit_extinction,
    yin2017_coincidence_check,
    yin2020_delingha_passes,
    yin2020_single_link_comparison,
    yin2020_two_link_check,
)

# Minimum range of each night's matched pass (Extended Data Fig. 1, first point), km
EXPECTED_MIN_RANGE = {
    "2016-12-07": 591, "2016-12-09": 818, "2016-12-12": 492, "2016-12-13": 682,
    "2016-12-17": 572, "2016-12-22": 780, "2018-09-06": 720, "2018-09-10": 805,
    "2018-09-11": 506, "2018-09-15": 550, "2018-09-17": 897, "2018-10-22": 896,
}


@pytest.fixture(scope="module")
def single():
    return yin2020_single_link_comparison()


class TestStations:
    @pytest.mark.parametrize("name,alt", [("delingha", 3153.0), ("nanshan", 2028.0), ("lijiang", 3233.0)])
    def test_builtin(self, name, alt):
        st = get_builtin_station(name)
        assert st.altitude_m == alt

    def test_delingha_coordinates(self):
        st = get_builtin_station("Delingha")
        assert st.latitude_deg == pytest.approx(37 + 22 / 60 + 44.43 / 3600, abs=1e-5)
        assert st.longitude_deg == pytest.approx(97 + 43 / 60 + 37.01 / 3600, abs=1e-5)


class TestHistoricalElements:
    @pytest.mark.parametrize("night", [*YIN_2020_NIGHTS["previous"], *YIN_2020_NIGHTS["current"],
                                       "2016-11-25", "2018-11-29", "2018-10-06", "2019-04-14"])
    def test_available(self, night):
        l1, l2 = historical_tle(f"micius_{night}")
        assert l1.startswith("1 41731U") and l2.startswith("2 41731")


class TestDelinghaPasses:
    def test_geometry_matches_figure(self):
        passes = yin2020_delingha_passes()
        for plist in passes.values():
            for p in plist:
                assert p["min_range_km"] == pytest.approx(EXPECTED_MIN_RANGE[p["night"]], abs=3)
                assert 17 <= p["tca_utc"].hour <= 18


class TestSingleLink:
    @pytest.mark.parametrize("epoch", ["previous", "current"])
    def test_shape_within_half_db(self, single, epoch):
        assert single[epoch]["rms_db"] < 0.5
        assert max(abs(r) for r in single[epoch]["residual_db"]) < 0.6

    @pytest.mark.parametrize("epoch", ["previous", "current"])
    def test_slope_within_15_percent(self, single, epoch):
        s = single[epoch]
        assert s["model_slope_db_per_100km"] == pytest.approx(s["measured_slope_db_per_100km"], rel=0.15)

    def test_offsets_are_plausible_hardware_losses(self, single):
        # Tx optics (~3 dB) + Rx optics + detectors: around 10-15 dB, and smaller after the upgrade
        assert 8.0 < single["current"]["offset_db"] < single["previous"]["offset_db"] < 16.0

    def test_improvement_is_hardware(self, single):
        imp = single["improvement"]
        assert abs(imp["model_geometry_db"]) < 0.3
        assert imp["offset_difference_db"] == pytest.approx(imp["measured_mean_db"], abs=0.3)
        assert imp["measured_mean_db"] == pytest.approx(2.745, abs=1e-9)

    def test_xinglong_fitted_extinction_is_disfavoured(self):
        # The lumped Xinglong α (0.1385 /km) makes the slope ~60 % too steep at Delingha
        s = yin2020_single_link_comparison(extinction_per_km=MICIUS_2016_FITTED_EXTINCTION)
        assert s["current"]["model_slope_db_per_100km"] > 1.4 * s["current"]["measured_slope_db_per_100km"]
        assert s["current"]["rms_db"] > 1.0

    def test_measured_table(self):
        assert YIN_2020_SINGLE_LINK["current_db"][0] == 28.63
        assert len(YIN_2020_SINGLE_LINK["previous_db"]) == 4


class TestTwoLink:
    def test_within_four_db(self):
        t = yin2020_two_link_check()
        assert abs(t["model_start_db"] - t["measured_start_db"]) < 2.0
        assert abs(t["model_min_db"] - t["measured_min_db"]) < 4.5
        assert abs(t["model_end_db"] - t["measured_end_db"]) < 4.0
        assert t["range_sum_at_min_km"] == pytest.approx(1550, abs=30)

    def test_geometry(self):
        t = yin2020_two_link_check(offset_db=0.0)
        assert t["nanshan_min_range_km"] == pytest.approx(620, abs=20)
        assert t["delingha_min_range_km"] == pytest.approx(860, abs=20)


class TestYin2017:
    def test_pass_identified_from_ranges(self):
        c = yin2017_coincidence_check()
        assert c["window_s"] == pytest.approx(275, abs=5)
        assert c["delingha_min_range_km"] == pytest.approx(545, abs=5)
        assert c["delingha_max_range_km"] == pytest.approx(1680, abs=10)
        assert c["lijiang_min_range_km"] == pytest.approx(560, abs=5)
        assert c["lijiang_max_range_km"] == pytest.approx(1700, abs=10)

    def test_coincidence_rate_within_factor_two(self):
        c = yin2017_coincidence_check()
        ratio = c["model_coincidence_rate_hz"] / c["measured_coincidence_rate_hz"]
        assert 0.5 < ratio < 2.0
        assert c["model_min_attenuation_db"] == pytest.approx(64.0, abs=1.5)


class TestCampaignCoupling:
    def test_fit_reproduces_constant(self):
        assert micius_fit_extinction() == pytest.approx(MICIUS_2016_FITTED_EXTINCTION, abs=1e-3)

    def test_field_stop_does_not_explain_gap(self):
        base = campaign_summary(micius_campaign_comparison())
        alpha = micius_fit_extinction("field_stop", 20.0)
        assert alpha < MICIUS_2016_FITTED_EXTINCTION
        fs = campaign_summary(micius_campaign_comparison(alpha, 2.0, "field_stop", 20.0))
        assert fs["median_peak_ratio"] == pytest.approx(base["median_peak_ratio"], rel=0.03)
        assert fs["peak_ratio_scatter_factor"] <= base["peak_ratio_scatter_factor"] + 1e-6


def test_cli_validate_yin2020():
    res = CliRunner().invoke(app, ["validate", "yin2020"], env={"COLUMNS": "160"})
    assert res.exit_code == 0, res.output
    assert "Delingha" in res.output and "Coincidence rate" in res.output
