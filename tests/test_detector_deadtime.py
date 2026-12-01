"""BBM92 detector dead time, saturation and afterpulsing."""

import numpy as np
import pytest
from hypothesis import given
from hypothesis import strategies as st

from orbitq import bbm92_key_rate, bbm92_parameters, detector_live_fraction


def test_live_fraction_ideal_and_values():
    assert detector_live_fraction(1e7, 0.0) == 1.0
    # 4 detectors, 4e6 Hz → 1e6 Hz each; τ = 100 ns → rτ = 0.1
    assert detector_live_fraction(4e6, 100e-9) == pytest.approx(1 / 1.1)
    assert detector_live_fraction(4e6, 100e-9, paralyzable=True) == pytest.approx(np.exp(-0.1))
    arr = detector_live_fraction(np.array([0.0, 4e6]), 100e-9)
    assert arr.shape == (2,) and arr[0] == 1.0


def test_live_fraction_rejects_bad_input():
    with pytest.raises(ValueError):
        detector_live_fraction(1e6, -1e-9)
    with pytest.raises(ValueError):
        detector_live_fraction(1e6, 1e-9, n_detectors=0)


def test_nonparalyzable_registered_rate_saturates():
    tau, n = 50e-9, 4
    rates = np.logspace(4, 11, 50)
    registered = rates * detector_live_fraction(rates, tau, n)
    assert np.all(np.diff(registered) > 0)  # monotone
    assert registered[-1] < n / tau and registered[-1] > 0.95 * n / tau


def test_paralyzable_registered_rate_peaks_then_falls():
    tau, n = 50e-9, 1
    rates = np.logspace(5, 9, 400)
    registered = rates * detector_live_fraction(rates, tau, n, paralyzable=True)
    k = int(np.argmax(registered))
    assert rates[k] == pytest.approx(1 / tau, rel=0.05)
    assert registered[-1] < 0.5 * registered[k]


def test_bbm92_defaults_unchanged():
    a = bbm92_parameters(1e-3, 2e-3, 5.9e6, 800.0, 1200.0)
    b = bbm92_parameters(1e-3, 2e-3, 5.9e6, 800.0, 1200.0, dead_time_s=0.0, afterpulse_prob=0.0)
    for k in ("coincidence_hz", "accidental_hz", "qber", "singles_a_hz", "singles_b_hz"):
        assert a[k] == b[k]
    assert a["live_fraction_a"] == 1.0


def test_dead_time_reduces_coincidences_by_live_fractions():
    eta, bg, tc = 1e-2, 1e5, 1e-10
    p0 = bbm92_parameters(eta, eta, 1e9, bg, bg, tc)
    p1 = bbm92_parameters(eta, eta, 1e9, bg, bg, tc, dead_time_s=50e-9)
    eps = p1["live_fraction_a"]
    assert 0.0 < eps < 1.0
    assert p1["coincidence_hz"] == pytest.approx(p0["coincidence_hz"] * eps**2)
    assert p1["singles_a_hz"] == pytest.approx(p0["singles_a_hz"] * eps)
    # accidentals scale the same way, so the QBER is unchanged and only the rate drops
    assert p1["qber"] == pytest.approx(p0["qber"])
    ideal = bbm92_key_rate(eta, eta, 1e9, bg, bg, tc)
    assert 0.0 < bbm92_key_rate(eta, eta, 1e9, bg, bg, tc, dead_time_s=50e-9) < ideal


def test_high_pair_rate_saturates_key_rate():
    """Raising the pair rate stops helping once the detectors saturate (paralyzable: it hurts)."""
    eta = 3e-2
    rates = np.logspace(7, 10.5, 30)
    ideal = [bbm92_key_rate(eta, eta, r, 1e3, 1e3, coincidence_window_s=0.5e-9) for r in rates]
    para = [bbm92_key_rate(eta, eta, r, 1e3, 1e3, coincidence_window_s=0.5e-9, dead_time_s=50e-9,
                           paralyzable=True) for r in rates]
    k = int(np.argmax(para))
    assert 0 < k < len(rates) - 1  # interior optimum
    assert para[-1] < 0.5 * para[k]
    assert max(para) < max(ideal)


def test_afterpulsing_raises_qber():
    a = bbm92_parameters(1e-3, 1e-3, 5.9e6, 2e4, 2e4)
    b = bbm92_parameters(1e-3, 1e-3, 5.9e6, 2e4, 2e4, afterpulse_prob=0.05)
    assert b["qber"] > a["qber"]
    assert b["accidental_hz"] == pytest.approx(a["accidental_hz"] * 1.05**2)
    with pytest.raises(ValueError):
        bbm92_parameters(1e-3, 1e-3, afterpulse_prob=1.0)


@given(tau=st.floats(0.0, 1e-6), bg=st.floats(0.0, 1e8), eta=st.floats(1e-6, 0.1))
def test_dead_time_never_increases_key(tau, bg, eta):
    assert bbm92_key_rate(eta, eta, 5.9e6, bg, bg, dead_time_s=tau) <= bbm92_key_rate(eta, eta, 5.9e6, bg, bg) + 1e-9


def test_finite_key_and_cli_accept_dead_time(tmp_path):
    from datetime import datetime, timezone

    from typer.testing import CliRunner

    from orbitq import bbm92_pass_finite_key, get_builtin_station, simulate_pass, write_pass_csv
    from orbitq.cli import app
    tle = (
        "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
        "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10",
    )
    t0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
    kw = {"duration_s": 720, "step_s": 5, "start_time_utc": t0, "min_elevation_deg": 5}
    ra = simulate_pass(tle, get_builtin_station("matera"), **kw)
    rb = simulate_pass(tle, get_builtin_station("graz"), **kw)
    if not ra or not rb:
        pytest.skip("no common visibility")
    ideal = bbm92_pass_finite_key(ra, rb, pair_rate_hz=5e9)
    dead = bbm92_pass_finite_key(ra, rb, pair_rate_hz=5e9, dead_time_s=100e-9, paralyzable=True)
    assert dead.n_sifted < ideal.n_sifted
    pa, pb = tmp_path / "a.csv", tmp_path / "b.csv"
    write_pass_csv(ra, pa)
    write_pass_csv(rb, pb)
    out = CliRunner().invoke(app, ["benchmark", "-i", str(pa), "--input-b", str(pb), "--protocol", "bbm92",
                                   "--dead-time", "50", "--afterpulse", "0.01"])
    assert out.exit_code == 0, out.output
    bad = CliRunner().invoke(app, ["benchmark", "-i", str(pa), "--protocol", "decoy", "--dead-time", "50"])
    assert bad.exit_code != 0
