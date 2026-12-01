"""Sun-angle dependent sky background: CIE standard skies and radiative transfer."""

import math
from datetime import datetime, timezone

import numpy as np
import pytest

from orbitq import (
    SimulationConfig,
    SkyAtmosphere,
    WeatherProfile,
    cie_relative_radiance,
    cie_sky_background_scale,
    get_builtin_station,
    rt_sky_background_scale,
    simulate_pass,
    sky_background_scale,
    sky_radiance_rt,
    solar_spectral_irradiance,
)
from orbitq.skyradiance import (
    CIE_SKY_TYPES,
    NIGHT_SKY_RADIANCE_REF,
    aerosol_optical_depth,
    henyey_greenstein,
    radiance_to_background_scale,
    rayleigh_optical_depth,
    rayleigh_phase,
    scattering_angle_deg,
    twilight_floor_scale,
)

ISS = (
    "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
    "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10",
)
DAY_T0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)  # Matera: sun at +2..+4 deg


# ----------------------------------------------------------------------------- inputs


def test_solar_irradiance_near_810nm():
    assert 1.0 < solar_spectral_irradiance(810.0) < 1.25  # ASTM E-490 ≈ 1.13 W m⁻² nm⁻¹
    assert solar_spectral_irradiance(500.0) > solar_spectral_irradiance(1550.0)


def test_rayleigh_and_aerosol_depths():
    assert rayleigh_optical_depth(810.0) == pytest.approx(0.0203, rel=0.02)
    assert rayleigh_optical_depth(400.0) == pytest.approx(0.36, rel=0.05)
    assert aerosol_optical_depth(550.0, 0.2) == pytest.approx(0.2)
    assert aerosol_optical_depth(1100.0, 0.2, 1.0) == pytest.approx(0.1)


@pytest.mark.parametrize("phase", [rayleigh_phase, lambda c: henyey_greenstein(c, 0.7)])
def test_phase_functions_normalised(phase):
    mu = np.linspace(-1.0, 1.0, 200001)
    integral = 2.0 * math.pi * np.trapezoid(phase(mu), mu) if hasattr(np, "trapezoid") else \
        2.0 * math.pi * np.trapz(phase(mu), mu)
    assert integral == pytest.approx(1.0, rel=1e-4)


def test_scattering_angle():
    assert scattering_angle_deg(30, 100, 30, 100) == pytest.approx(0.0, abs=1e-6)
    assert scattering_angle_deg(90, 0, 0, 0) == pytest.approx(90.0)
    assert scattering_angle_deg(10, 0, 10, 180) == pytest.approx(160.0)


# ----------------------------------------------------------------------------- CIE


@pytest.mark.parametrize("sky_type", sorted(CIE_SKY_TYPES))
def test_cie_zenith_is_one(sky_type):
    for sun_el in (5.0, 30.0, 70.0):
        assert cie_relative_radiance(90.0, 0.0, sun_el, 123.0, sky_type) == pytest.approx(1.0)


def test_cie_brighter_toward_sun_and_horizon():
    near_sun = cie_relative_radiance(35.0, 180.0, 30.0, 180.0)
    anti_sun = cie_relative_radiance(35.0, 0.0, 30.0, 180.0)
    assert near_sun > 3.0 * anti_sun
    # minimum of a clear sky lies ~90 deg from the sun, darker than the zenith
    assert cie_relative_radiance(60.0, 0.0, 30.0, 180.0) < 1.0
    # azimuthal symmetry about the solar vertical
    assert cie_relative_radiance(40, 150, 20, 180) == pytest.approx(cie_relative_radiance(40, 210, 20, 180))


def test_cie_unknown_type():
    with pytest.raises(ValueError):
        cie_relative_radiance(45, 0, 30, 0, sky_type=3)


def test_cie_background_scale_limits():
    # night: unchanged from the elevation-only model
    assert cie_sky_background_scale(-30.0, 0.0, 45.0, 0.0) == pytest.approx(sky_background_scale(-30.0))
    # day, zenith view: equal to the zenith level
    assert cie_sky_background_scale(30.0, 0.0, 90.0, 0.0) == pytest.approx(sky_background_scale(30.0))
    arr = cie_sky_background_scale(np.array([30.0, 30.0]), 180.0, np.array([35.0, 35.0]), np.array([180.0, 0.0]))
    assert arr[0] > arr[1]


# ----------------------------------------------------------------------------- radiative transfer


def test_rt_thin_rayleigh_limit_matches_analytic():
    """Optically thin, Rayleigh only, zenith view: L = F P(Θ) τ."""
    atm = SkyAtmosphere(aerosol_optical_depth_550=0.0, multiple_scattering=False, n_los=400, n_sun=64)
    lam = 2000.0
    rad = sky_radiance_rt(90.0, 0.0, 60.0, 0.0, wavelength_nm=lam, atmosphere=atm)
    analytic = solar_spectral_irradiance(lam) * rayleigh_optical_depth(lam) * rayleigh_phase(math.cos(math.radians(30)))
    assert rad == pytest.approx(analytic, rel=5e-3)


def test_rt_daylight_magnitude():
    """Clear-sky zenith radiance at ~800 nm, sun at 30°: a few mW m⁻² sr⁻¹ nm⁻¹."""
    rad = sky_radiance_rt(90.0, 0.0, 30.0, 180.0)
    assert 2e-3 < rad < 2e-2
    assert 1e4 < radiance_to_background_scale(rad) < 1e5  # matches the 3e4 CLEAR_DAY anchor in order
    assert radiance_to_background_scale(NIGHT_SKY_RADIANCE_REF) == pytest.approx(1.0)


def test_rt_zero_at_night_and_monotone_with_sun():
    assert sky_radiance_rt(90.0, 0.0, -30.0, 0.0) == 0.0
    sun = np.array([-10.0, -6.0, -3.0, 0.0, 5.0, 15.0, 30.0, 60.0])
    rad = sky_radiance_rt(90.0, 0.0, sun, 180.0)
    assert np.all(np.diff(rad) > 0)


def test_rt_earth_shadow_gives_twilight():
    """Civil twilight from geometry alone: ~2-3 decades from sun 0° to −6°."""
    r0 = sky_radiance_rt(90.0, 0.0, 0.0, 180.0)
    r6 = sky_radiance_rt(90.0, 0.0, -6.0, 180.0)
    assert 1e-4 < r6 / r0 < 0.05


def test_rt_sun_angle_dependence():
    near = sky_radiance_rt(30.0, 180.0, 25.0, 180.0)
    anti = sky_radiance_rt(30.0, 0.0, 25.0, 180.0)
    assert near > 5.0 * anti


def test_rt_aerosol_and_altitude():
    clean = SkyAtmosphere(aerosol_optical_depth_550=0.03)
    hazy = SkyAtmosphere(aerosol_optical_depth_550=0.4)
    assert sky_radiance_rt(45, 90, 30, 180, atmosphere=hazy) > 2 * sky_radiance_rt(45, 90, 30, 180, atmosphere=clean)
    assert sky_radiance_rt(90, 0, 30, 180, station_altitude_m=3000) < sky_radiance_rt(90, 0, 30, 180)


def test_rt_haze_dims_low_sun_horizon():
    """Low sun: haze extinguishes the grazing sunlight, so the opposite horizon gets darker."""
    clean = SkyAtmosphere(aerosol_optical_depth_550=0.05)
    hazy = SkyAtmosphere(aerosol_optical_depth_550=0.8)
    assert sky_radiance_rt(5, 0, 2, 180, atmosphere=hazy) < sky_radiance_rt(5, 0, 2, 180, atmosphere=clean)


def test_rt_broadcasts():
    out = sky_radiance_rt(np.array([20.0, 50.0, 80.0]), 0.0, 30.0, 180.0)
    assert out.shape == (3,) and np.all(out > 0)


def test_twilight_floor_continuity():
    assert twilight_floor_scale(5.0) == 0.0
    assert twilight_floor_scale(-30.0) == pytest.approx(0.0)
    assert twilight_floor_scale(-9.0) == pytest.approx(sky_background_scale(-9.0) - 1.0)
    s = rt_sky_background_scale(np.array([-0.01, 0.01]), 180.0, 45.0, 0.0)
    assert s[1] == pytest.approx(s[0], rel=0.01)
    assert rt_sky_background_scale(-30.0, 0.0, 45.0, 0.0) == pytest.approx(1.0)
    no_floor = rt_sky_background_scale(-9.0, 0.0, 45.0, 0.0, twilight_floor=False)
    assert no_floor < rt_sky_background_scale(-9.0, 0.0, 45.0, 0.0)


# ----------------------------------------------------------------------------- simulate_pass wiring


def _bg(**kw):
    st = get_builtin_station("matera")
    res = simulate_pass(ISS, st, duration_s=720, step_s=30, start_time_utc=DAY_T0, weather=WeatherProfile.AUTO,
                        min_elevation_deg=1, **kw)
    return np.array([r.background_rate_hz for r in res])


def test_simulate_pass_uniform_is_default():
    assert np.array_equal(_bg(), _bg(sky_model="uniform"))


def test_simulate_pass_sky_models_differ_and_depend_on_direction():
    uni, cie, rt = _bg(), _bg(sky_model="cie"), _bg(sky_model="radiative_transfer")
    assert not np.allclose(uni, cie) and not np.allclose(uni, rt)
    # the uniform model is nearly flat; the angular models vary by several times across the pass
    assert uni.max() / uni.min() < 1.5
    assert cie.max() / cie.min() > 2.0 and rt.max() / rt.min() > 3.0


def test_simulate_pass_sky_model_validation():
    st = get_builtin_station("matera")
    with pytest.raises(ValueError, match="AUTO"):
        simulate_pass(ISS, st, duration_s=60, start_time_utc=DAY_T0, sky_model="cie")
    with pytest.raises(ValueError, match="unknown sky_model"):
        simulate_pass(ISS, st, duration_s=60, start_time_utc=DAY_T0, weather=WeatherProfile.AUTO, sky_model="x")


def test_config_sky_fields():
    st = get_builtin_station("matera")
    cfg = SimulationConfig(station=st, tle_line1=ISS[0], tle_line2=ISS[1], start_time_utc=DAY_T0,
                           duration_s=720, step_s=60, weather=WeatherProfile.AUTO, min_elevation_deg=1,
                           sky_model="radiative_transfer", aerosol_optical_depth_550=0.3)
    hazy = np.array([r.background_rate_hz for r in simulate_pass(ISS, st, config=cfg)])
    cfg2 = cfg.model_copy(update={"aerosol_optical_depth_550": 0.05})
    clean = np.array([r.background_rate_hz for r in simulate_pass(ISS, st, config=cfg2)])
    # the aerosol setting reaches the model (with the sun only ~3 deg up, haze can brighten or
    # dim the sky depending on direction, because it also attenuates the grazing sunlight)
    assert not np.allclose(hazy, clean, rtol=0.05)


def test_cli_sky_model(tmp_path):
    from typer.testing import CliRunner

    from orbitq.cli import app

    tle = tmp_path / "iss.tle"
    tle.write_text("\n".join(ISS))
    out = tmp_path / "p.csv"
    r = CliRunner().invoke(app, ["simulate", "-t", str(tle), "--start", "2024-01-01T15:07:00Z", "--duration", "600",
                                 "--weather", "auto", "--sky-model", "radiative_transfer", "--aod", "0.2",
                                 "-o", str(out)])
    assert r.exit_code == 0, r.output
    bad = CliRunner().invoke(app, ["simulate", "-t", str(tle), "--sky-model", "cie", "-o", str(out)])
    assert bad.exit_code != 0
