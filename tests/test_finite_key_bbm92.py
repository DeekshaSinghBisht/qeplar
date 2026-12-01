"""Tests for the BBM92 finite-key analysis (Tomamichel et al. 2012) and the Yin 2020 check."""

import math
from datetime import datetime, timedelta, timezone

import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from typer.testing import CliRunner

from qeplar import (
    bbm92_finite_key_length,
    bbm92_pass_finite_key,
    bbm92_symmetric_finite_key,
)
from qeplar.channel import bbm92_parameters
from qeplar.cli import app
from qeplar.finite_key import _h2
from qeplar.models import PassResult
from qeplar.presets import YIN_2020_FINITE_KEY, yin2020_finite_key_check

runner = CliRunner()


def _results(start_s, n, eta=1e-3, bg=500.0, dt=10):
    t0 = datetime(2024, 1, 1, tzinfo=timezone.utc)
    return [PassResult(time_utc=t0 + timedelta(seconds=dt * (start_s + i)), elevation_deg=45.0,
                       azimuth_deg=0.0, slant_range_km=800.0, transmittance_eta=eta,
                       background_rate_hz=bg, depolarizing_prob=0.01) for i in range(n)]


class TestTLGR:
    def test_closed_form(self):
        """Direct evaluation of Tomamichel et al. (2012) Eq. (2)."""
        n, k, q, eps, f = 1e6, 1e5, 0.02, 1e-10, 1.1
        mu = math.sqrt((n + k) / (n * k) * (k + 1) / k * math.log(2 / eps))
        expected = n * (1 - _h2(q + mu)) - f * n * _h2(q) - math.log2(2 / (eps**3))
        r = bbm92_finite_key_length(n, k, q * k, None, eps, eps, f)
        assert r.key_length_bits == pytest.approx(expected, rel=1e-12)
        assert r.statistical_deviation == pytest.approx(mu)
        assert r.phase_error_bound == pytest.approx(q + mu)

    def test_approaches_asymptotic_rate(self):
        """For n, k → ∞ the key fraction tends to 1 − (1 + f)·h(Q)."""
        q, f = 0.03, 1.1
        n = 1e13
        r = bbm92_finite_key_length(n, n, q * n, None, 1e-10, 1e-10, f)
        assert r.key_length_bits / n == pytest.approx(1 - (1 + f) * _h2(q), abs=2e-3)

    def test_minimum_block_size(self):
        """At Q = 1 %, ε = 1e-10 the composable overhead kills blocks of a few hundred events."""
        def ell(n_total):
            # best of a coarse scan over the test fraction
            return max(bbm92_finite_key_length((1 - t) * n_total, t * n_total, 0.01 * t * n_total,
                                               None, 1e-10, 1e-10, 1.1).key_length_bits
                       for t in (0.05, 0.1, 0.2, 0.3, 0.5))
        assert ell(300) == 0.0
        assert ell(1e5) > 0.0

    def test_zero_when_no_test_data(self):
        assert bbm92_finite_key_length(1e6, 0, 0).key_length_bits == 0.0
        assert bbm92_finite_key_length(0, 1e6, 0).key_length_bits == 0.0

    def test_high_qber_gives_zero(self):
        assert bbm92_finite_key_length(1e9, 1e9, 0.12e9).key_length_bits == 0.0

    def test_key_qber_separate_from_test_qber(self):
        a = bbm92_finite_key_length(1e6, 1e6, 2e4, errors_key=2e4)
        b = bbm92_finite_key_length(1e6, 1e6, 2e4, errors_key=4e4)
        assert b.leak_ec_bits > a.leak_ec_bits
        assert b.key_length_bits < a.key_length_bits
        assert b.phase_error_bound == a.phase_error_bound

    @pytest.mark.parametrize("kwargs", [
        {"eps_sec": 0.0}, {"eps_cor": -1.0}, {"f_ec": 0.9},
    ])
    def test_rejects_bad_parameters(self, kwargs):
        with pytest.raises(ValueError):
            bbm92_finite_key_length(1e6, 1e6, 1e4, **kwargs)

    def test_rejects_negative_counts(self):
        with pytest.raises(ValueError):
            bbm92_finite_key_length(-1, 10, 0)

    @settings(max_examples=60, deadline=None)
    @given(st.floats(1e3, 1e9), st.floats(0.0, 0.1), st.floats(1e-14, 1e-3))
    def test_monotone_in_block_size_and_eps(self, n, q, eps):
        small = bbm92_finite_key_length(n, n, q * n, None, eps, eps, 1.1).key_length_bits
        big = bbm92_finite_key_length(4 * n, 4 * n, 4 * q * n, None, eps, eps, 1.1).key_length_bits
        loose = bbm92_finite_key_length(n, n, q * n, None, 10 * eps, 10 * eps, 1.1).key_length_bits
        assert big >= small - 1e-6
        assert loose >= small - 1e-6
        assert small <= n * max(1 - 2.1 * _h2(q), 0.0) + 1e-6  # never above asymptotic

    @settings(max_examples=60, deadline=None)
    @given(st.floats(1e4, 1e8), st.floats(0.0, 0.11), st.floats(0.0, 0.11))
    def test_monotone_in_qber(self, n, q1, q2):
        lo, hi = sorted((q1, q2))
        a = bbm92_finite_key_length(n, n, lo * n).key_length_bits
        b = bbm92_finite_key_length(n, n, hi * n).key_length_bits
        assert a >= b - 1e-6


class TestSymmetric:
    def test_is_two_half_eps_blocks(self):
        n, q, eps, f = 2e5, 0.03, 1e-10, 1.1
        blk = bbm92_finite_key_length(n / 2, n / 2, q * n / 2, q * n / 2, eps / 2, eps / 2, f)
        sym = bbm92_symmetric_finite_key(n, q * n, eps, eps, f)
        assert sym.key_length_bits == pytest.approx(2 * blk.key_length_bits)
        assert sym.n_key == n
        assert sym.n_sifted == n
        assert sym.n_test == n / 2

    def test_beats_single_basis_split(self):
        """Using both bases as key is worth more than disclosing half of the data."""
        n, q = 1e5, 0.03
        sym = bbm92_symmetric_finite_key(n, q * n, 1e-10, 1e-10, 1.1).key_length_bits
        single = bbm92_finite_key_length(n / 2, n / 2, q * n / 2, None, 1e-10, 1e-10, 1.1).key_length_bits
        assert sym > single > 0

    def test_rejects_negative(self):
        with pytest.raises(ValueError):
            bbm92_symmetric_finite_key(-1.0, 0.0)


class TestPass:
    def test_counts_match_bbm92_parameters(self):
        a, b = _results(0, 30, eta=1e-3), _results(0, 30, eta=2e-3, bg=800.0)
        prm = bbm92_parameters(1e-3, 2e-3, 5.9e6, 500.0, 800.0)
        total = (prm["coincidence_hz"] + prm["accidental_hz"]) * 10 * 30
        r = bbm92_pass_finite_key(a, b)
        assert r.n_key == pytest.approx(0.5 * total)
        assert r.n_sifted == pytest.approx(0.5 * total)
        assert r.qber_key == pytest.approx(prm["qber"])

    def test_asymmetric_basis_split(self):
        a, b = _results(0, 30), _results(0, 30)
        r = bbm92_pass_finite_key(a, b, p_key_basis=0.8)
        total = r.n_key / 0.64
        assert r.n_test == pytest.approx(0.04 * total)
        assert r.n_sifted == pytest.approx(0.68 * total)

    def test_only_common_steps_count(self):
        full = bbm92_pass_finite_key(_results(0, 20), _results(0, 20))
        half = bbm92_pass_finite_key(_results(0, 20), _results(10, 20))
        assert half.n_key == pytest.approx(0.5 * full.n_key)

    def test_longer_pass_more_key_per_second(self):
        short = bbm92_pass_finite_key(_results(0, 10, eta=3e-3), _results(0, 10, eta=3e-3))
        long_ = bbm92_pass_finite_key(_results(0, 100, eta=3e-3), _results(0, 100, eta=3e-3))
        assert long_.key_length_bits / 100 > short.key_length_bits / 10

    def test_errors(self):
        with pytest.raises(ValueError, match="share no time steps"):
            bbm92_pass_finite_key(_results(0, 3), _results(100, 3))
        with pytest.raises(ValueError, match="p_key_basis"):
            bbm92_pass_finite_key(_results(0, 3), _results(0, 3), p_key_basis=1.0)


class TestYin2020:
    @pytest.fixture(scope="class")
    @classmethod
    def check(cls):
        return yin2020_finite_key_check()

    def test_published_constants(self):
        assert YIN_2020_FINITE_KEY["secure_bits"] / YIN_2020_FINITE_KEY["duration_s"] == pytest.approx(0.12, rel=0.01)

    def test_optimistic_corner_reproduces_published_key(self, check):
        """f → 1, ε = 1e-9: Qeplar's composable bound gives 375 bits vs 372 published."""
        row = next(r for r in check["grid"] if r["f_ec"] == 1.0 and r["eps"] == 1e-9)
        assert row["ratio"] == pytest.approx(1.0, abs=0.05)

    def test_qeplar_never_more_optimistic_than_published(self, check):
        assert all(r["ratio"] <= 1.05 for r in check["grid"])
        assert all(r["threshold_qber"] <= check["published"]["threshold_qber"] for r in check["grid"])

    def test_threshold_close_to_published(self, check):
        row = next(r for r in check["grid"] if r["f_ec"] == 1.0 and r["eps"] == 1e-9)
        assert 0.050 <= row["threshold_qber"] <= 0.060

    def test_finite_size_costs_most_of_the_key(self, check):
        assert check["asymptotic_bits"] > 5 * check["published"]["secure_bits"]
        assert check["tlgr_single_basis_bits"] < check["published"]["secure_bits"]

    def test_forward_prediction_recorded(self, check):
        assert 0.3 < check["model_n_ratio"] < 1.5
        assert check["model_coincidence_hz"] > 0


def test_cli_validate_yin2020_shows_finite_key():
    result = runner.invoke(app, ["validate", "yin2020"], env={"COLUMNS": "160"})
    assert result.exit_code == 0, result.output
    assert "BBM92 finite key" in result.output
    assert "372" in result.output


def _two_station_csvs(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    paths = []
    for station in ("matera", "graz"):
        out = tmp_path / f"{station}.csv"
        r = runner.invoke(app, ["simulate", "--tle", str(tle), "--station", station,
                                "--start", "2024-01-01T15:07:00Z", "--duration", "720",
                                "--weather", "clear_night", "--output", str(out)])
        assert r.exit_code == 0, r.output
        paths.append(str(out))
    return paths


def test_cli_benchmark_bbm92_finite_key(tmp_path, iss_tle_text):
    a, b = _two_station_csvs(tmp_path, iss_tle_text)
    result = runner.invoke(app, ["benchmark", "-i", a, "--input-b", b, "--protocol", "bbm92", "--finite-key"],
                           env={"COLUMNS": "160"})
    assert result.exit_code == 0, result.output
    assert "Finite-key bits" in result.output
    assert "Sifted events" in result.output


def test_cli_finite_key_rejected_for_bb84(tmp_path, iss_tle_text):
    a, _ = _two_station_csvs(tmp_path, iss_tle_text)
    result = runner.invoke(app, ["benchmark", "-i", a, "--protocol", "bb84", "--finite-key"])
    assert result.exit_code != 0
