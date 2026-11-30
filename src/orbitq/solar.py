"""Solar position and sky illumination.

Computes the topocentric solar elevation with the NOAA / Meeus
low-precision algorithm (J. Meeus, *Astronomical Algorithms*, 2nd ed.,
Willmann-Bell, 1998, ch. 25), accurate to ~0.01° for 1950–2050 — far
better than needed to classify day / twilight / night. No ephemeris
download is required.

The sky background scale factor is a smooth, piecewise log-linear
interpolation of twilight sky-brightness curves (cf. Patat et al.,
A&A 455, 385 (2006)): full night for a sun below −18° (astronomical
twilight), rising through civil twilight to full daylight.
"""

from __future__ import annotations

import math
from datetime import datetime, timezone

import numpy as np

from orbitq.models import BACKGROUND_SCALE, WeatherProfile

#: Sun elevation boundaries (deg) for illumination classes.
CIVIL_TWILIGHT_DEG: float = -6.0
NAUTICAL_TWILIGHT_DEG: float = -12.0
ASTRONOMICAL_TWILIGHT_DEG: float = -18.0
#: Apparent sunrise/sunset (refraction + solar semi-diameter).
SUNRISE_DEG: float = -0.833

# Anchors for log10(background scale) vs. sun elevation (deg).
# Between −12° and −6° the slope is ≈0.33 dex/deg (≈0.8 mag/deg), close
# to the ≈1 mag/deg zenith twilight gradient measured by Patat et al.
# (2006); the gradient is shallower here because the night reference is
# itself brighter than a pristine dark site.
_SUN_ANCHORS_DEG = np.array([-18.0, -15.0, -12.0, -9.0, -6.0, 0.0, 10.0])
_LOG_SCALE_ANCHORS = np.array(
    [0.0, 0.1, 0.6, 1.6, 2.6, 3.9, math.log10(BACKGROUND_SCALE[WeatherProfile.CLEAR_DAY])]
)


def _julian_date(dt: datetime) -> float:
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    dt = dt.astimezone(timezone.utc)
    return dt.timestamp() / 86400.0 + 2440587.5


def _gmst_rad(jd: float) -> float:
    """Greenwich mean sidereal time (IAU 1982), radians."""
    t = (jd - 2451545.0) / 36525.0
    gmst_deg = (
        280.46061837
        + 360.98564736629 * (jd - 2451545.0)
        + 0.000387933 * t * t
        - t**3 / 38710000.0
    )
    return math.radians(gmst_deg % 360.0)


def sun_ra_dec(dt: datetime) -> tuple[float, float]:
    """Apparent solar right ascension and declination (radians)."""
    jd = _julian_date(dt)
    t = (jd - 2451545.0) / 36525.0
    l0 = (280.46646 + t * (36000.76983 + 0.0003032 * t)) % 360.0
    m = math.radians(357.52911 + t * (35999.05029 - 0.0001537 * t))
    c = (
        math.sin(m) * (1.914602 - t * (0.004817 + 0.000014 * t))
        + math.sin(2 * m) * (0.019993 - 0.000101 * t)
        + math.sin(3 * m) * 0.000289
    )
    true_long = l0 + c
    omega = math.radians(125.04 - 1934.136 * t)
    lam = math.radians(true_long - 0.00569 - 0.00478 * math.sin(omega))
    eps0 = 23.0 + (26.0 + (21.448 - t * (46.815 + t * (0.00059 - t * 0.001813))) / 60.0) / 60.0
    eps = math.radians(eps0 + 0.00256 * math.cos(omega))
    ra = math.atan2(math.cos(eps) * math.sin(lam), math.cos(lam))
    dec = math.asin(math.sin(eps) * math.sin(lam))
    return ra, dec


def sun_elevation_deg(dt: datetime, latitude_deg: float, longitude_deg: float) -> float:
    """Geometric solar elevation (deg) seen from a ground location.

    Parameters
    ----------
    dt:
        Time (naive datetimes are treated as UTC).
    latitude_deg, longitude_deg:
        Geodetic latitude / longitude (east positive).
    """
    ra, dec = sun_ra_dec(dt)
    lst = _gmst_rad(_julian_date(dt)) + math.radians(longitude_deg)
    ha = lst - ra
    lat = math.radians(latitude_deg)
    sin_el = math.sin(lat) * math.sin(dec) + math.cos(lat) * math.cos(dec) * math.cos(ha)
    return math.degrees(math.asin(max(-1.0, min(1.0, sin_el))))


def illumination_class(sun_elevation: float) -> str:
    """Classify illumination: ``day``, ``civil``, ``nautical``, ``astronomical`` or ``night``."""
    if sun_elevation > SUNRISE_DEG:
        return "day"
    if sun_elevation > CIVIL_TWILIGHT_DEG:
        return "civil"
    if sun_elevation > NAUTICAL_TWILIGHT_DEG:
        return "nautical"
    if sun_elevation > ASTRONOMICAL_TWILIGHT_DEG:
        return "astronomical"
    return "night"


def sky_background_scale(sun_elevation: float | np.ndarray) -> float | np.ndarray:
    """Sky background multiplier (relative to dark clear night = 1).

    Piecewise log-linear in sun elevation through the anchors
    (−18°, 1), (−15°, 1.3), (−12°, 4), (−9°, 40), (−6°, 400),
    (0°, 8000), (+10°, 3×10⁴), clamped outside. Continuous and
    monotonic non-decreasing.
    """
    log_s = np.interp(np.asarray(sun_elevation, dtype=float), _SUN_ANCHORS_DEG, _LOG_SCALE_ANCHORS)
    # Clamp to the exact anchor range (10**log10(x) can round above x).
    out = np.clip(np.power(10.0, log_s), 1.0, BACKGROUND_SCALE[WeatherProfile.CLEAR_DAY])
    if np.ndim(sun_elevation) == 0:
        return float(out)
    return out


# ---------------------------------------------------------------------------
# Moon: position, phase and scattered moonlight (Krisciunas & Schaefer 1991)
# ---------------------------------------------------------------------------



def moon_position(dt: datetime, latitude_deg: float, longitude_deg: float) -> dict[str, float]:
    """Topocentric lunar elevation/azimuth and phase.

    Low-precision lunar theory from the *Astronomical Almanac* (also
    Meeus 1998, ch. 47, main terms). Accuracy is about 0.3° in
    ecliptic longitude and 0.2° in latitude. Parallax is applied to the
    elevation (up to 0.95°), so the result is the topocentric position
    to within ~0.5°. That is ample for sky-brightness modelling.

    Returns
    -------
    dict
        ``elevation_deg``, ``azimuth_deg`` (from north, eastward),
        ``phase_angle_deg`` (0 = full, 180 = new) and
        ``illuminated_fraction`` (0–1).
    """
    jd = _julian_date(dt)
    t = (jd - 2451545.0) / 36525.0

    def sd(a: float) -> float:
        return math.sin(math.radians(a))

    def cd(a: float) -> float:
        return math.cos(math.radians(a))

    lam = (218.32 + 481267.881 * t
           + 6.29 * sd(135.0 + 477198.87 * t) - 1.27 * sd(259.3 - 413335.36 * t)
           + 0.66 * sd(235.7 + 890534.22 * t) + 0.21 * sd(269.9 + 954397.74 * t)
           - 0.19 * sd(357.5 + 35999.05 * t) - 0.11 * sd(186.5 + 966404.03 * t))
    beta = (5.13 * sd(93.3 + 483202.02 * t) + 0.28 * sd(228.2 + 960400.89 * t)
            - 0.28 * sd(318.3 + 6003.15 * t) - 0.17 * sd(217.6 - 407332.21 * t))
    parallax = (0.9508 + 0.0518 * cd(135.0 + 477198.87 * t) + 0.0095 * cd(259.3 - 413335.36 * t)
                + 0.0078 * cd(235.7 + 890534.22 * t) + 0.0028 * cd(269.9 + 954397.74 * t))
    eps = math.radians(23.439291 - 0.0130042 * t)
    lam_r, beta_r = math.radians(lam % 360.0), math.radians(beta)
    ra = math.atan2(math.sin(lam_r) * math.cos(eps) - math.tan(beta_r) * math.sin(eps), math.cos(lam_r))
    dec = math.asin(math.sin(beta_r) * math.cos(eps) + math.cos(beta_r) * math.sin(eps) * math.sin(lam_r))

    lat = math.radians(latitude_deg)
    ha = _gmst_rad(jd) + math.radians(longitude_deg) - ra
    sin_el = math.sin(lat) * math.sin(dec) + math.cos(lat) * math.cos(dec) * math.cos(ha)
    el_geo = math.asin(max(-1.0, min(1.0, sin_el)))
    az = math.atan2(-math.cos(dec) * math.sin(ha),
                    math.sin(dec) * math.cos(lat) - math.cos(dec) * math.sin(lat) * math.cos(ha))
    # Topocentric parallax in altitude: el_topo = el_geo - asin(sin π cos el_geo)
    el_topo = el_geo - math.asin(math.sin(math.radians(parallax)) * math.cos(el_geo))

    # Phase angle from the Sun–Moon elongation ψ (Earth–Sun distance ≫ Earth–Moon)
    ra_s, dec_s = sun_ra_dec(dt)
    cos_psi = math.sin(dec_s) * math.sin(dec) + math.cos(dec_s) * math.cos(dec) * math.cos(ra_s - ra)
    psi = math.acos(max(-1.0, min(1.0, cos_psi)))
    phase_angle = math.pi - psi
    return {
        "elevation_deg": math.degrees(el_topo),
        "azimuth_deg": math.degrees(az) % 360.0,
        "phase_angle_deg": math.degrees(phase_angle),
        "illuminated_fraction": 0.5 * (1.0 + math.cos(phase_angle)),
    }


def _ks_airmass(zenith_deg: float) -> float:
    """Krisciunas & Schaefer (1991) eq. 3 airmass ``(1 − 0.96 sin²Z)^(-1/2)``."""
    return (1.0 - 0.96 * math.sin(math.radians(min(max(zenith_deg, 0.0), 90.0))) ** 2) ** -0.5


def _angular_separation_deg(el1: float, az1: float, el2: float, az2: float) -> float:
    e1, e2 = math.radians(el1), math.radians(el2)
    c = math.sin(e1) * math.sin(e2) + math.cos(e1) * math.cos(e2) * math.cos(math.radians(az1 - az2))
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def moonlight_sky_ratio(
    moon_elevation_deg: float,
    moon_azimuth_deg: float,
    phase_angle_deg: float,
    target_elevation_deg: float,
    target_azimuth_deg: float,
    extinction_mag: float = 0.172,
    dark_sky_v_mag: float = 21.587,
    wavelength_nm: float = 550.0,
) -> float:
    """Scattered-moonlight sky brightness relative to the dark sky, same direction.

    Krisciunas & Schaefer, PASP 103, 1033 (1991), V band:

    * ``I* = 10^(−0.4 (3.84 + 0.026|α| + 4×10⁻⁹ α⁴))`` (lunar illuminance, α = phase angle)
    * ``f(ρ) = 10^5.36 (1.06 + cos²ρ) + 10^(6.15 − ρ/40)`` (Rayleigh + Mie; ``6.2×10⁷ ρ⁻²`` for ρ < 10°)
    * ``B_moon = f(ρ) I* 10^(−0.4 k X(Z_m)) [1 − 10^(−0.4 k X(Z))]`` (nL)
    * ``B_dark = B_zen X(Z) 10^(−0.4 k (X(Z) − 1))``, ``B_zen = 34.08 exp(20.7233 − 0.92104 V_zen)``

    Returns ``B_moon / B_dark`` (0 when the moon is below the horizon).
    KS91 is a V-band model (8–23 % accuracy). For other wavelengths the
    ratio is scaled by ``(λ / 550 nm)^-4``. Moonlight is mostly Rayleigh
    scattered and the airglow-dominated dark sky gets brighter toward the
    near infrared. The scaling reproduces the full-moon sky contrast
    measured at CTIO (Walker 1987): the moon adds 4.2× the dark sky in V
    and 0.9× in I (800 nm), a ratio of 0.21, against 0.22 from the power law.
    """
    if moon_elevation_deg <= 0.0 or target_elevation_deg <= 0.0:
        return 0.0
    alpha = abs(phase_angle_deg)
    i_star = 10.0 ** (-0.4 * (3.84 + 0.026 * alpha + 4e-9 * alpha**4))
    rho = max(_angular_separation_deg(moon_elevation_deg, moon_azimuth_deg,
                                      target_elevation_deg, target_azimuth_deg), 0.25)
    f_mie = 10.0 ** (6.15 - rho / 40.0) if rho >= 10.0 else 6.2e7 * rho**-2
    f_rho = 10.0**5.36 * (1.06 + math.cos(math.radians(rho)) ** 2) + f_mie
    x_moon = _ks_airmass(90.0 - moon_elevation_deg)
    x_sky = _ks_airmass(90.0 - target_elevation_deg)
    b_moon = f_rho * i_star * 10.0 ** (-0.4 * extinction_mag * x_moon) * (
        1.0 - 10.0 ** (-0.4 * extinction_mag * x_sky))
    b_zen = 34.08 * math.exp(20.7233 - 0.92104 * dark_sky_v_mag)
    b_dark = b_zen * x_sky * 10.0 ** (-0.4 * extinction_mag * (x_sky - 1.0))
    return b_moon / b_dark * (wavelength_nm / 550.0) ** -4


def night_sky_background_scale(
    dt: datetime,
    latitude_deg: float,
    longitude_deg: float,
    target_elevation_deg: float,
    target_azimuth_deg: float,
    include_moon: bool = True,
    wavelength_nm: float = 810.0,
) -> float:
    """Total sky background multiplier: twilight (sun) plus scattered moonlight.

    ``S = S_sun(θ_sun) + B_moon/B_dark``. The moon term only matters at
    night: in daylight ``S_sun`` is 10³–10⁴ times larger.
    """
    s = float(sky_background_scale(sun_elevation_deg(dt, latitude_deg, longitude_deg)))
    if include_moon:
        m = moon_position(dt, latitude_deg, longitude_deg)
        s += moonlight_sky_ratio(m["elevation_deg"], m["azimuth_deg"], m["phase_angle_deg"],
                                 target_elevation_deg, target_azimuth_deg,
                                 wavelength_nm=wavelength_nm)
    return min(s, float(BACKGROUND_SCALE[WeatherProfile.CLEAR_DAY]))
