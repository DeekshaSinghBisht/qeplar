"""v0.8: Bell/CHSH, Monte Carlo uncertainty, AERONET sky check, uplinks/ISL and CV-QKD."""

from __future__ import annotations

import math
from datetime import datetime, timezone

import numpy as np
import pytest
from hypothesis import given, settings
from hypothesis import strategies as st
from typer.testing import CliRunner

from orbitq import (
    MICIUS_UPLINK,
    UncertaintySpec,
    aeronet_sky_comparison,
    chsh_from_qber,
    chsh_statistical_error,
    cv_key_rate,
    cv_pass_key,
    diffraction_limited_divergence_urad,
    fading_excess_noise,
    get_builtin_station,
    holevo_bound,
    isl_geometry,
    isl_transmittance,
    micius_uplink_check,
    monte_carlo_key,
    mutual_information,
    optimal_modulation,
    plob_bound,
    qber_from_chsh,
    simulate_isl,
    simulate_pass_arrays,
    simulate_uplink_arrays,
    sky_radiance_rt,
    uplink_transmittance,
    vegetation_albedo,
    walker_constellation,
    yin_chsh_check,
)
from orbitq.cli import app
from orbitq.cvqkd import _entropy_from_nu
from orbitq.skyradiance import SkyAtmosphere

L1 = "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000"
L2 = "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10"
T0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
MATERA = get_builtin_station("matera")


# ----------------------------------------------------------------- CHSH
class TestCHSH:
    def test_limits(self) -> None:
        assert chsh_from_qber(0.0) == pytest.approx(2 * math.sqrt(2))
        assert chsh_from_qber(0.5) == pytest.approx(0.0)
        assert chsh_from_qber((1 - 1 / math.sqrt(2)) / 2) == pytest.approx(2.0)

    @given(st.floats(0.0, 0.5))
    def test_inverse(self, q: float) -> None:
        assert qber_from_chsh(float(chsh_from_qber(q))) == pytest.approx(q, abs=1e-12)

    def test_array(self) -> None:
        out = chsh_from_qber(np.array([0.0, 0.1]))
        assert isinstance(out, np.ndarray) and out.shape == (2,)

    def test_statistical_error(self) -> None:
        assert chsh_statistical_error(0, 2.4) == math.inf
        e1, e4 = chsh_statistical_error(1000, 2.4), chsh_statistical_error(4000, 2.4)
        assert e1 / e4 == pytest.approx(2.0)
        assert chsh_statistical_error(1167, 2.37) == pytest.approx(0.064, abs=0.002)

    def test_yin_published(self) -> None:
        r = yin_chsh_check()
        for c in r["consistency"].values():
            assert abs(c["deviation_sigma"]) < 1.0
        assert r["consistency"]["2017"]["predicted_chsh"] == pytest.approx(2.334, abs=0.002)
        assert r["consistency"]["2020"]["predicted_chsh"] == pytest.approx(2.574, abs=0.002)
        for f in r["forward_2017"].values():
            assert f["chsh_upper_bound"] > 2.6
            assert abs(f["chsh_forward"] - 2.37) < 0.09  # within the published 1σ
            assert 0.03 < f["implied_intrinsic_error"] < 0.10
        assert r["window_s"] == pytest.approx(275, abs=10)

    def test_chsh_pass(self) -> None:
        from orbitq import chsh_pass, simulate_pass

        kw = {"duration_s": 300, "step_s": 10, "start_time_utc": T0, "min_elevation_deg": 10}
        a = simulate_pass((L1, L2), MATERA, **kw)
        b = simulate_pass((L1, L2), get_builtin_station("matera"), **kw)
        r = chsh_pass(a, b, pair_rate_hz=1e8, intrinsic_error=0.02)
        assert 2.0 < r["chsh"] < 2 * math.sqrt(2)
        assert r["violation_sigma"] > 3
        with pytest.raises(ValueError):
            chsh_pass(a, [], pair_rate_hz=1e8)

    def test_cli(self) -> None:
        r = CliRunner().invoke(app, ["validate", "bell"])
        assert r.exit_code == 0 and "2.37" in r.output


# ----------------------------------------------------------------- Monte Carlo
_MC_KW = {"duration_s": 600, "step_s": 10, "start_time_utc": T0, "min_elevation_deg": 10}


class TestUncertainty:
    KW = _MC_KW

    def test_zero_spread_is_degenerate(self) -> None:
        u = monte_carlo_key((L1, L2), MATERA, n_samples=5, spec=UncertaintySpec(0, 0, 0, 0), rng=0, **self.KW)
        assert np.allclose(u.samples_bits, u.nominal_bits)

    def test_reproducible_and_band(self) -> None:
        a = monte_carlo_key((L1, L2), MATERA, n_samples=60, rng=7, **self.KW)
        b = monte_carlo_key((L1, L2), MATERA, n_samples=60, rng=7, **self.KW)
        np.testing.assert_array_equal(a.samples_bits, b.samples_bits)
        lo, hi = a.interval_bits
        assert lo < a.nominal_bits < hi
        assert "90% range" in a.summary()
        sens = a.sensitivity()
        assert max(sens, key=lambda k: abs(sens[k])) == "model_offset_db"
        assert sens["model_offset_db"] < -0.8

    def test_model_offset_matches_lognormal(self) -> None:
        from orbitq.uncertainty import lognormal_interval

        u = monte_carlo_key((L1, L2), MATERA, n_samples=400, rng=1,
                            spec=UncertaintySpec(0.0, 0.0, 0.0, 2.5), **self.KW)
        lo, hi = u.interval_bits
        elo, ehi = lognormal_interval(u.median_bits, 2.5 * math.log(10) / 10)
        assert hi / lo == pytest.approx(ehi / elo, rel=0.25)

    def test_validation(self) -> None:
        with pytest.raises(ValueError):
            UncertaintySpec(model_sigma_db=-1)
        with pytest.raises(ValueError):
            monte_carlo_key((L1, L2), MATERA, n_samples=1)

    def test_cli(self, tmp_path) -> None:
        f = tmp_path / "iss.tle"
        f.write_text(f"ISS\n{L1}\n{L2}\n")
        r = CliRunner().invoke(app, ["simulate", "-t", str(f), "--start", "2024-01-01T15:07:00", "--step", "20",
                                     "-o", str(tmp_path / "p.csv"), "--monte-carlo", "20", "--seed", "1"])
        assert r.exit_code == 0, r.output
        assert "90% range" in r.output


# ----------------------------------------------------------------- AERONET
class TestAeronet:
    @pytest.fixture(scope="class")
    @classmethod
    def veg(cls):
        return aeronet_sky_comparison("vegetation")

    def test_cloud_screen(self, veg) -> None:
        assert veg["n_scans"] == 27
        assert 20 <= veg["n_clear_scans"] <= 27

    def test_agreement(self, veg) -> None:
        for wl, v in veg["by_wavelength"].items():
            assert 0.8 < v["median_ratio"] < 1.25, wl
            assert v["within_factor_2"] > 0.85
            assert v["rms_dex"] < 0.3
            assert 0.8 < v["bands"]["20-60"] < 1.25

    def test_albedo_helps_in_nir(self, veg) -> None:
        bare = aeronet_sky_comparison(0.0)
        assert veg["by_wavelength"][870.1]["rms_dex"] < bare["by_wavelength"][870.1]["rms_dex"]
        assert veg["by_wavelength"][870.1]["bands"]["100-180"] > bare["by_wavelength"][870.1]["bands"]["100-180"]

    def test_default_albedo_unchanged(self) -> None:
        a = sky_radiance_rt(30.0, 90.0, 40.0, 0.0)
        b = sky_radiance_rt(30.0, 90.0, 40.0, 0.0, atmosphere=SkyAtmosphere(surface_albedo=0.0))
        assert a == b
        c = sky_radiance_rt(30.0, 90.0, 40.0, 0.0, atmosphere=SkyAtmosphere(surface_albedo=0.3))
        assert c > a
        night = sky_radiance_rt(30.0, 90.0, -30.0, 0.0, atmosphere=SkyAtmosphere(surface_albedo=0.3))
        assert night == 0.0

    def test_vegetation_albedo(self) -> None:
        assert vegetation_albedo(600.0) == pytest.approx(0.05, abs=0.01)
        assert vegetation_albedo(900.0) == pytest.approx(0.30, abs=0.01)
        with pytest.raises(ValueError):
            SkyAtmosphere(surface_albedo=1.5)

    def test_cli(self) -> None:
        r = CliRunner().invoke(app, ["validate", "aeronet"])
        assert r.exit_code == 0 and "AERONET" in r.output


# ----------------------------------------------------------------- links
class TestUplink:
    def test_micius_validation(self) -> None:
        r = micius_uplink_check()
        assert r["rms_db"] < 1.5
        for row in r["rows"]:
            assert abs(row["model_db"] - row["measured_db"]) < 2.0
            assert row["model_db"] > row["model_no_turbulence_db"]

    def test_turbulence_and_range(self) -> None:
        kw = {"divergence_urad": 14.0, "rx_diameter_m": 0.3, "wavelength_nm": 780.0, "station_altitude_m": 0.0}
        near = uplink_transmittance(500.0, 80.0, **kw)
        far = uplink_transmittance(1500.0, 15.0, **kw)
        assert far["loss_db"] > near["loss_db"] + 8
        strong = uplink_transmittance(500.0, 80.0, cn2_ground=1e-13, **kw)
        assert strong["loss_db"] > near["loss_db"]
        assert uplink_transmittance(500.0, -5.0, **kw)["total"] == 0.0

    def test_vectorised(self) -> None:
        r = uplink_transmittance(np.array([500.0, 1000.0]), np.array([80.0, 30.0]))
        assert r["total"].shape == (2,) and r["total"][0] > r["total"][1]

    def test_simulate_uplink(self) -> None:
        from orbitq.presets import historical_tle

        arr = simulate_uplink_arrays(historical_tle("micius_2016-12-19"), get_builtin_station("ngari"),
                                     duration_s=400, step_s=10,
                                     start_time_utc=datetime(2016, 12, 19, 18, 26, tzinfo=timezone.utc),
                                     pointing_jitter_urad=MICIUS_UPLINK["pointing_jitter_urad"])
        assert len(arr) > 10
        loss = -10 * np.log10(arr.transmittance_eta)
        assert 40 < loss.min() < 55
        down = simulate_pass_arrays(historical_tle("micius_2016-12-19"), get_builtin_station("ngari"),
                                    duration_s=400, step_s=10, telescope_diameter_m=0.3,
                                    start_time_utc=datetime(2016, 12, 19, 18, 26, tzinfo=timezone.utc))
        assert loss.min() > -10 * np.log10(down.transmittance_eta.max())  # uplink is worse than downlink


class TestISL:
    def test_friis_limit(self) -> None:
        eta = isl_transmittance(2000.0, tx_diameter_m=0.1, rx_diameter_m=0.1, wavelength_nm=810.0)
        friis = (math.pi * 0.1 * 0.1 / (4 * 810e-9 * 2e6)) ** 2
        assert eta == pytest.approx(0.8145 * friis, rel=1e-3)
        assert isl_transmittance(1e-6, tx_diameter_m=0.1, rx_diameter_m=0.1) == pytest.approx(1.0)

    def test_divergence(self) -> None:
        assert diffraction_limited_divergence_urad(0.1, 810.0) == pytest.approx(5.78, abs=0.02)
        with pytest.raises(ValueError):
            diffraction_limited_divergence_urad(0.0)
        a = isl_transmittance(1000.0, divergence_urad=10.0, pointing_jitter_urad=0.0)
        b = isl_transmittance(1000.0, divergence_urad=10.0, pointing_jitter_urad=3.0)
        assert b < a

    def test_geometry_and_occultation(self) -> None:
        t0 = datetime(2025, 3, 10, 12, tzinfo=timezone.utc)
        sats = walker_constellation(2, 1, 0, 53.0, 550.0, t0)  # 180° apart in one plane
        g = isl_geometry(sats[0].tle, sats[1].tle, t0, 600.0, 60.0)
        assert not g["visible"].any()
        assert np.all(g["range_km"] > 2 * 6371)
        sats = walker_constellation(12, 1, 0, 53.0, 550.0, t0)  # 30° apart
        r = simulate_isl(sats[0].tle, sats[1].tle, t0, 600.0, 60.0, tx_diameter_m=0.2, rx_diameter_m=0.2)
        assert r["visible"].all()
        assert r["range_km"].mean() == pytest.approx(2 * (6371 + 550) * math.sin(math.radians(15)), rel=0.02)
        assert r["total_key_bits"] > 0


# ----------------------------------------------------------------- CV-QKD
_OM = np.array([[0.0, 1.0], [-1.0, 0.0]])


def _symp(g: np.ndarray) -> np.ndarray:
    n = g.shape[0] // 2
    return np.sort(np.abs(np.linalg.eigvals(1j * np.kron(np.eye(n), _OM) @ g)))[::2]


def _chi_numeric(t: float, va: float, xi: float, det: str) -> float:
    v = va + 1.0
    i2, z = np.eye(2), np.diag([1.0, -1.0])
    c = math.sqrt(t * (v * v - 1)) * z
    w = t * (v + 1 / t - 1 + xi)
    g_ab = np.block([[v * i2, c], [c, w * i2]])
    if det == "homodyne":
        x = np.diag([1.0, 0.0])
        g_cond = v * i2 - c @ np.linalg.pinv(x @ (w * i2) @ x) @ c.T
    else:
        g_cond = v * i2 - c @ np.linalg.inv((w + 1) * i2) @ c.T
    s = lambda g: float(sum(_entropy_from_nu(np.array(x)) for x in _symp(g)))
    return s(g_ab) - s(g_cond)


class TestCV:
    @pytest.mark.parametrize("det", ["homodyne", "heterodyne"])
    @pytest.mark.parametrize("t,va,xi", [(0.5, 4.0, 0.0), (0.1, 4.0, 0.01), (0.01, 10.0, 0.02), (0.9, 2.0, 0.05)])
    def test_holevo_matches_covariance_matrix(self, det: str, t: float, va: float, xi: float) -> None:
        assert holevo_bound(t, va, xi, 1.0, 0.0, det) == pytest.approx(_chi_numeric(t, va, xi, det), abs=1e-9)

    def test_high_loss_limit(self) -> None:
        _, k = optimal_modulation(1e-3, xi=0.0, eta=1.0, v_el=0.0, beta=1.0, v_a_range=(1.0, 1e4))
        assert k == pytest.approx(1e-3 / (2 * math.log(2)), rel=0.02)

    @settings(max_examples=40, deadline=None)
    @given(st.floats(1e-4, 0.99), st.floats(0.5, 50.0), st.sampled_from(["homodyne", "heterodyne"]))
    def test_below_plob(self, t: float, va: float, det: str) -> None:
        k = cv_key_rate(t, va, 0.0, 1.0, 0.0, 1.0, det, symbol_rate_hz=1.0)  # type: ignore[arg-type]
        assert k <= plob_bound(t) + 1e-9

    def test_excess_noise_kills_key(self) -> None:
        ks = [cv_key_rate(0.1, 4.0, xi) for xi in (0.0, 0.02, 0.05, 0.2)]
        assert ks == sorted(ks, reverse=True)
        assert ks[-1] == 0.0

    def test_trusted_detector_noise(self) -> None:
        trusted = cv_key_rate(0.1, 4.0, 0.01, eta=0.6, v_el=0.0, symbol_rate_hz=1.0)
        untrusted = cv_key_rate(0.06, 4.0, 0.01 / 0.6, eta=1.0, v_el=0.0, symbol_rate_hz=1.0)
        assert trusted >= untrusted
        assert mutual_information(0.1, 4.0, 0.0, 0.6, 0.1) < mutual_information(0.1, 4.0, 0.0, 0.6, 0.0)

    def test_inputs(self) -> None:
        assert cv_key_rate(0.0) == 0.0
        with pytest.raises(ValueError):
            cv_key_rate(0.1, beta=1.5)
        with pytest.raises(ValueError):
            cv_key_rate(0.1, detection="photon")  # type: ignore[arg-type]
        with pytest.raises(ValueError):
            cv_key_rate(0.1, eta=0.0)

    def test_fading_noise(self) -> None:
        assert fading_excess_noise(4.0, 0.0) == 0.0
        s2 = math.log1p(0.1)
        assert fading_excess_noise(4.0, 0.1) == pytest.approx(4.0 * math.expm1(s2 / 4))

    def test_pass(self) -> None:
        arr = simulate_pass_arrays((L1, L2), MATERA, duration_s=300, step_s=10, start_time_utc=T0,
                                   wavelength_nm=1550, receiver_coupling="smf", min_elevation_deg=20)
        r = cv_pass_key(arr)
        assert r["total_key_bits"] > 0
        assert np.all(r["xi"] >= 0.01)
        r0 = cv_pass_key(arr, include_fading=False)
        assert r0["total_key_bits"] >= r["total_key_bits"]
