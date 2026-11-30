"""Validation against the Micius satellite QKD experiment (Liao et al., Nature 549, 43, 2017)."""

import pytest
from typer.testing import CliRunner

from orbitq import find_passes
from orbitq.cli import app
from orbitq.presets import (
    MICIUS_2016,
    MICIUS_2016_FITTED_EXTINCTION,
    MICIUS_2016_MEASURED,
    micius_2016_comparison,
    micius_2016_station,
    micius_2016_tle,
)


@pytest.fixture(scope="module")
def fitted():
    return micius_2016_comparison(MICIUS_2016_FITTED_EXTINCTION)


@pytest.fixture(scope="module")
def unfitted():
    return micius_2016_comparison(None)


class TestRealOrbitGeometry:
    def test_tle_is_valid(self):
        from sgp4.api import Satrec

        l1, l2 = micius_2016_tle()
        assert l1.startswith("1 41731") and l2.startswith("2 41731")
        assert len(l1) == len(l2) == 69
        assert Satrec.twoline2rv(l1, l2).error == 0

    def test_pass_geometry_matches_paper(self):
        from datetime import datetime, timezone

        p = find_passes(micius_2016_tle(), micius_2016_station(),
                        datetime(2016, 12, 19, 16, 0, tzinfo=timezone.utc), duration_s=3600,
                        min_elevation_deg=10)
        assert len(p) == 1
        # Extended Data Table 2: 47.79°, 645.08 km (no orbit fitting)
        assert p[0].min_range_km == pytest.approx(645.08, abs=1.0)
        assert p[0].max_elevation_deg == pytest.approx(47.79, abs=0.2)
        assert p[0].illumination == "night"
        assert (p[0].tca_utc.hour, p[0].tca_utc.minute) == (16, 52)  # 00:52 Beijing time

    def test_window_and_diffraction(self, fitted):
        assert fitted["window_s"] == pytest.approx(MICIUS_2016_MEASURED["duration_s"], abs=3)
        assert fitted["geometric_loss_1200km_db"] == pytest.approx(22.0, abs=0.1)


class TestOneParameterFit:
    def test_detections_reproduced(self, fitted):
        assert fitted["detections"] == pytest.approx(MICIUS_2016_MEASURED["detections"], rel=0.01)

    def test_sifted_rate_near_and_far(self, fitted):
        # Not fitted: the shape of the rate versus range is a prediction.
        assert fitted["sifted_rate_645_bps"] == pytest.approx(12e3, rel=0.15)
        assert fitted["sifted_rate_1200_bps"] == pytest.approx(1e3, rel=0.35)

    def test_sifted_total(self, fitted):
        assert fitted["sifted_bits"] == pytest.approx(MICIUS_2016_MEASURED["sifted_bits"], rel=0.1)

    def test_qber_low_percent(self, fitted):
        assert 0.005 < fitted["qber"] < 0.025

    def test_finite_key_within_factor_three(self, fitted):
        ratio = fitted["finite_key_bits"] / MICIUS_2016_MEASURED["secure_bits"]
        assert 1 / 3 < ratio < 3
        assert fitted["finite_key_bits"] < fitted["asymptotic_key_bits"]

    def test_zenith_transmittance_plausible(self):
        from orbitq import beer_lambert_transmittance

        t = beer_lambert_transmittance(500, 90, MICIUS_2016_FITTED_EXTINCTION, station_altitude_m=890)
        assert 0.3 < t < 0.8


class TestUnfitted:
    def test_clear_night_overpredicts(self, unfitted):
        # Without the fit the default clear sky is optimistic by ~3x: OrbitQ
        # does not model turbulence coupling loss / real-site aerosol.
        ratio = unfitted["detections"] / MICIUS_2016_MEASURED["detections"]
        assert 2 < ratio < 4


def test_measured_background_option():
    m = micius_2016_comparison(MICIUS_2016_FITTED_EXTINCTION, background="measured")
    model = micius_2016_comparison(MICIUS_2016_FITTED_EXTINCTION)
    assert m["detections"] == pytest.approx(model["detections"], rel=0.05)
    assert m["qber"] < model["qber"]
    with pytest.raises(ValueError):
        micius_2016_comparison(background="bogus")


def test_measured_key_check_brackets_published():
    from orbitq.presets import micius_measured_key_check

    k = micius_measured_key_check()
    assert k["finite_key_bits"] < k["published_key_bits"] < k["asymptotic_key_bits"]
    assert k["asymptotic_key_per_pulse"] == pytest.approx(1.82e-5, rel=0.02)


def test_preset_constants():
    assert MICIUS_2016["mu"] == (0.8, 0.1, 0.0)
    assert sum(MICIUS_2016["p"]) == pytest.approx(1.0)


def test_cli_validate():
    out = CliRunner().invoke(app, ["validate", "micius"])
    assert out.exit_code == 0, out.output
    assert "Detections" in out.output and "Liao" in out.output


def test_cli_validate_unknown():
    assert CliRunner().invoke(app, ["validate", "foo"]).exit_code != 0


def test_cli_benchmark_finite_key(tmp_path):
    from datetime import datetime, timezone

    from orbitq import simulate_pass, write_pass_csv

    res = simulate_pass(micius_2016_tle(), micius_2016_station(),
                        start_time_utc=datetime(2016, 12, 19, 16, 48, tzinfo=timezone.utc),
                        duration_s=420, step_s=5, wavelength_nm=848.6, system_efficiency=0.08,
                        beam_divergence_urad=7.41, min_elevation_deg=10)
    csv = tmp_path / "micius.csv"
    write_pass_csv(res, csv)
    out = CliRunner().invoke(app, ["benchmark", "-i", str(csv), "--protocol", "decoy", "--mu", "0.8",
                                   "--nu", "0.1", "--finite-key", "--intrinsic-error", "0.005",
                                   "--gate-window", "2e-9"])
    assert out.exit_code == 0, out.output
    assert "Finite-key bits" in out.output


def test_cli_finite_key_requires_decoy(tmp_path):
    out = CliRunner().invoke(app, ["benchmark", "-i", "examples/pass_data.csv", "--finite-key"])
    assert out.exit_code != 0
