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
