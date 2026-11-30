"""Orbital propagation and pass geometry.

Uses SGP4 (via the ``sgp4`` package) for TLE propagation — fast,
dependency-light, and reproducible without downloading ephemerides
(unlike Skyfield's DE421). Skyfield is supported as an optional
backend for users who need higher-fidelity ephemeris work.

Conventions
-----------
* Positions are computed in ECI (J2000-ish, SGP4 native) then
  rotated to ECEF using the Greenwich Mean Sidereal Time (GMST).
* Elevation/azimuth are topocentric, computed in the local ENU frame.
* All angles in degrees, distances in km, velocities in km/s
  unless stated otherwise.
"""

from __future__ import annotations

import math
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np
from sgp4.api import Satrec, jday

from orbitq.atmosphere import (
    aperture_averaging_factor,
    beer_lambert_transmittance,
    geometric_transmittance,
    scintillation_index,
    total_transmittance,
)
from orbitq.channel import background_photon_rate, depolarizing_probability
from orbitq.models import (
    GroundStation,
    PassResult,
    SimulationConfig,
    WeatherProfile,
)
from orbitq.solar import night_sky_background_scale, sun_elevation_deg
from orbitq.turbulence import field_stop_coupling, fried_parameter_site, smf_coupling_efficiency

#: Earth rotation rate (rad/s), IERS conventional value.
_OMEGA_EARTH_RAD_S = 7.292115e-5

# WGS84 ellipsoid
_WGS84_A_KM = 6378.137
_WGS84_F = 1.0 / 298.257223563
_WGS84_E2 = _WGS84_F * (2.0 - _WGS84_F)

# Speed of light (km/s) for Doppler computation
_C_KM_S = 299792.458


# ---------------------------------------------------------------------------
# TLE handling
# ---------------------------------------------------------------------------

def parse_tle(tle_text: str) -> tuple[str, str]:
    """Parse TLE text into (line1, line2).

    Accepts a 2-line string, a 3-line string with a satellite name
    header, or text containing extra whitespace/newlines.

    Raises
    ------
    ValueError
        If fewer than two TLE lines are found.
    """
    lines = [ln.strip() for ln in tle_text.strip().splitlines() if ln.strip()]
    tle_lines = [ln for ln in lines if ln.startswith(("1 ", "2 "))]
    if len(tle_lines) < 2:
        raise ValueError(
            "TLE text must contain a line starting with '1 ' and a line "
            "starting with '2 '. Got: " + repr(tle_text[:200])
        )
    line1 = next(ln for ln in tle_lines if ln.startswith("1 "))
    line2 = next(ln for ln in tle_lines if ln.startswith("2 "))
    return line1, line2


def load_tle_file(path: str | Path) -> tuple[str, str]:
    """Load a TLE file from disk and return (line1, line2)."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    return parse_tle(text)


# ---------------------------------------------------------------------------
# Coordinate transforms
# ---------------------------------------------------------------------------

def _gmst_rad(jd: float) -> float:
    """Greenwich Mean Sidereal Time in radians (IAU 1982 formula)."""
    # Julian centuries since J2000.0
    t = (jd - 2451545.0) / 36525.0
    gmst_deg = (
        280.46061837
        + 360.98564736629 * (jd - 2451545.0)
        + 0.000387933 * t * t
        - (t * t * t) / 38710000.0
    )
    return math.radians(gmst_deg % 360.0)


def _geodetic_to_ecef(lat_deg: float, lon_deg: float, alt_m: float) -> np.ndarray:
    """Convert WGS84 geodetic (deg, deg, m) to ECEF (km)."""
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    alt_km = alt_m / 1000.0
    sin_lat = math.sin(lat)
    n = _WGS84_A_KM / math.sqrt(1.0 - _WGS84_E2 * sin_lat * sin_lat)
    x = (n + alt_km) * math.cos(lat) * math.cos(lon)
    y = (n + alt_km) * math.cos(lat) * math.sin(lon)
    z = (n * (1.0 - _WGS84_E2) + alt_km) * sin_lat
    return np.array([x, y, z], dtype=float)


def _eci_to_ecef(r_eci: np.ndarray, gmst: float) -> np.ndarray:
    """Rotate an ECI vector to ECEF given GMST (radians)."""
    c, s = math.cos(gmst), math.sin(gmst)
    # R3(gmst) rotation: ECEF = R3 * ECI
    x = c * r_eci[0] + s * r_eci[1]
    y = -s * r_eci[0] + c * r_eci[1]
    z = r_eci[2]
    return np.array([x, y, z], dtype=float)


def _ecef_to_enu(r_ecef: np.ndarray, lat_deg: float, lon_deg: float) -> np.ndarray:
    """Rotate an ECEF vector into the local ENU frame at (lat, lon)."""
    lat = math.radians(lat_deg)
    lon = math.radians(lon_deg)
    # ENU basis vectors expressed in ECEF
    east = np.array([-math.sin(lon), math.cos(lon), 0.0])
    north = np.array(
        [-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)]
    )
    up = np.array(
        [math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)]
    )
    return np.array(
        [float(np.dot(r_ecef, east)), float(np.dot(r_ecef, north)), float(np.dot(r_ecef, up))]
    )


# ---------------------------------------------------------------------------
# Core geometry
# ---------------------------------------------------------------------------

def _satellite_ecef(sat: Satrec, dt: datetime) -> tuple[np.ndarray, np.ndarray, float]:
    """Return (r_ecef_km, v_ecef_km_s, jd) for the satellite at ``dt``."""
    jd, fr = jday(
        dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second + dt.microsecond / 1e6
    )
    jd_total = jd + fr
    err, r_eci, v_eci = sat.sgp4(jd, fr)
    if err != 0:
        raise RuntimeError(f"SGP4 propagation failed with error code {err}")
    r_eci = np.asarray(r_eci, dtype=float)
    v_eci = np.asarray(v_eci, dtype=float)
    gmst = _gmst_rad(jd_total)
    r_ecef = _eci_to_ecef(r_eci, gmst)
    # Velocity transport into the rotating frame: v_ecef = R·v_teme − ω × r_ecef
    v_rot = _eci_to_ecef(v_eci, gmst)
    v_ecef = v_rot - np.cross(np.array([0.0, 0.0, _OMEGA_EARTH_RAD_S]), r_ecef)
    return r_ecef, v_ecef, jd_total


def compute_pass_geometry(
    sat: Satrec,
    station: GroundStation,
    dt: datetime,
    wavelength_nm: float = 810.0,
) -> dict:
    """Compute topocentric geometry for one epoch.

    Returns a dict with elevation/azimuth (deg), slant range (km),
    range rate (km/s) and Doppler shift (kHz, downlink convention:
    positive = approaching, i.e. blueshifted).
    """
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    r_sat, v_sat, _ = _satellite_ecef(sat, dt)
    r_sta = _geodetic_to_ecef(station.latitude_deg, station.longitude_deg, station.altitude_m)
    rho_ecef = r_sat - r_sta
    slant_range = float(np.linalg.norm(rho_ecef))
    rho_enu = _ecef_to_enu(rho_ecef, station.latitude_deg, station.longitude_deg)
    east, north, up = float(rho_enu[0]), float(rho_enu[1]), float(rho_enu[2])
    elevation = math.degrees(math.atan2(up, math.hypot(east, north)))
    azimuth = (math.degrees(math.atan2(east, north)) + 360.0) % 360.0
    # Range rate: component of relative velocity along line of sight.
    # The station is fixed in ECEF, so the Earth-fixed satellite velocity
    # (including the −ω×r transport term) gives the relative velocity.
    los = rho_ecef / slant_range if slant_range > 0 else np.zeros(3)
    range_rate = float(np.dot(v_sat, los))  # km/s, +ve = receding
    # Doppler: f_obs = f0 * (1 - v_r/c) for receding-positive convention,
    # so approaching (v_r < 0) gives positive shift.
    freq_hz = _C_KM_S * 1e3 / (wavelength_nm * 1e-9)  # c / lambda
    doppler_khz = -range_rate / _C_KM_S * freq_hz / 1e3
    return {
        "elevation_deg": elevation,
        "azimuth_deg": azimuth,
        "slant_range_km": slant_range,
        "range_rate_km_s": range_rate,
        "doppler_khz": doppler_khz,
    }


# ---------------------------------------------------------------------------
# Full pass simulation
# ---------------------------------------------------------------------------

def simulate_pass(
    tle_lines: tuple[str, str] | str,
    station: GroundStation,
    duration_s: float = 600.0,
    step_s: float = 10.0,
    start_time_utc: datetime | None = None,
    wavelength_nm: float = 810.0,
    telescope_diameter_m: float = 1.0,
    beam_divergence_urad: float = 10.0,
    system_efficiency: float = 0.5,
    weather: WeatherProfile = WeatherProfile.CLEAR_NIGHT,
    extinction_per_km: float | None = None,
    source_rate_hz: float = 1.0e8,
    detector_dark_rate_hz: float = 100.0,
    field_of_view_urad: float = 50.0,
    filter_bandwidth_nm: float = 1.0,
    min_elevation_deg: float | None = None,
    config: SimulationConfig | None = None,
    pointing_jitter_urad: float = 0.0,
    aperture_averaging: bool = True,
    include_moon: bool = True,
    receiver_coupling: str = "none",
    rx_tracking_jitter_urad: float = 0.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> list[PassResult]:
    """Simulate a satellite pass and return per-step quantum channel results.

    Parameters mirror :class:`~orbitq.models.SimulationConfig`. If
    ``config`` is given it takes precedence and the other keyword
    arguments are ignored (except ``tle_lines``/``station`` overrides
    are still taken from ``config`` when present).

    Returns
    -------
    list[PassResult]
        One entry per time step, in chronological order. Steps below
        ``min_elevation_deg`` are still returned (with their physical
        values) so callers can filter — pass ``min_elevation_deg`` to
        drop them instead.

    Notes
    -----
    * Extinction accounts for the station altitude (``station.altitude_m``).
    * ``pointing_jitter_urad`` multiplies η by ``θ²/(θ² + 4σ²)``.
    * With ``aperture_averaging`` the stored ``scintillation_index`` is the
      power scintillation index of the telescope (``A σ_I²``), which is
      what fading-averaged key rates should use. Set it to ``False`` for
      the point-receiver value.
    * In ``AUTO`` weather the background includes twilight and, if
      ``include_moon``, scattered moonlight toward the satellite
      (Krisciunas & Schaefer 1991).
    * ``receiver_coupling`` adds turbulence-dependent loss *after* the
      pupil (:mod:`orbitq.turbulence`):

      - ``"none"`` (default) applies no such loss;
      - ``"field_stop"`` is the encircled energy of the short-exposure
        Kolmogorov PSF inside ``field_of_view_urad`` (full angle), the same
        FOV that sets the background;
      - ``"smf"`` is single-mode-fibre coupling (Dikmelik & Davidson 2005).

      ``rx_tracking_jitter_urad`` is the residual one-axis tracking error of
      the receiver's fine-pointing loop. The factor is stored in
      ``coupling_efficiency`` and multiplied into η.
    * ``fried_parameter_m`` uses the Hufnagel–Valley profile referenced
      to the station altitude (:func:`orbitq.turbulence.fried_parameter_site`).
      ``cn2_ground`` and ``wind_rms_ms`` set the profile (HV-5/7 by default).
    """
    if config is not None:
        station = config.station
        tle_lines = (config.tle_line1, config.tle_line2)
        duration_s = config.duration_s
        step_s = config.step_s
        start_time_utc = config.start_time_utc
        wavelength_nm = config.wavelength_nm
        telescope_diameter_m = config.telescope_diameter_m
        beam_divergence_urad = config.beam_divergence_urad
        system_efficiency = config.system_efficiency
        weather = config.weather
        extinction_per_km = config.extinction_per_km
        source_rate_hz = config.source_rate_hz
        detector_dark_rate_hz = config.detector_dark_rate_hz
        field_of_view_urad = config.field_of_view_urad
        filter_bandwidth_nm = config.filter_bandwidth_nm
        min_elevation_deg = config.min_elevation_deg
        pointing_jitter_urad = config.pointing_jitter_urad
        aperture_averaging = config.aperture_averaging
        include_moon = config.include_moon
        receiver_coupling = config.receiver_coupling
        rx_tracking_jitter_urad = config.rx_tracking_jitter_urad

    if isinstance(tle_lines, str):
        line1, line2 = parse_tle(tle_lines)
    else:
        line1, line2 = tle_lines[0].strip(), tle_lines[1].strip()
    sat = Satrec.twoline2rv(line1, line2)

    if start_time_utc is None:
        start_time_utc = datetime.now(timezone.utc)
    if start_time_utc.tzinfo is None:
        start_time_utc = start_time_utc.replace(tzinfo=timezone.utc)

    if receiver_coupling not in ("none", "field_stop", "smf"):
        raise ValueError("receiver_coupling must be 'none', 'field_stop' or 'smf'")

    if extinction_per_km is None:
        from orbitq.models import EXTINCTION_PER_KM

        extinction_per_km = EXTINCTION_PER_KM[weather]

    n_steps = int(duration_s / step_s) + 1
    results: list[PassResult] = []
    for i in range(n_steps):
        dt = start_time_utc + timedelta(seconds=i * step_s)
        geom = compute_pass_geometry(sat, station, dt, wavelength_nm=wavelength_nm)
        elev = geom["elevation_deg"]
        rng = geom["slant_range_km"]

        if min_elevation_deg is not None and elev < min_elevation_deg:
            continue

        # --- Atmospheric channel ---
        eta_atm = beer_lambert_transmittance(rng, elev, extinction_per_km=extinction_per_km,
                                             station_altitude_m=station.altitude_m)
        eta_geo = geometric_transmittance(
            rng, telescope_diameter_m=telescope_diameter_m,
            beam_divergence_urad=beam_divergence_urad,
        )
        eta = total_transmittance(
            rng, elev,
            telescope_diameter_m=telescope_diameter_m,
            beam_divergence_urad=beam_divergence_urad,
            system_efficiency=system_efficiency,
            extinction_per_km=extinction_per_km,
            station_altitude_m=station.altitude_m,
            pointing_jitter_urad=pointing_jitter_urad,
        )
        r0 = fried_parameter_site(elev, wavelength_nm, station.altitude_m, cn2_ground, wind_rms_ms)
        if receiver_coupling == "field_stop":
            coupling = field_stop_coupling(field_of_view_urad, telescope_diameter_m, r0, wavelength_nm,
                                           residual_jitter_urad=rx_tracking_jitter_urad)
        elif receiver_coupling == "smf":
            coupling = smf_coupling_efficiency(telescope_diameter_m, r0)
        else:
            coupling = 1.0
        eta = eta * coupling
        sigma_i2 = scintillation_index(rng, elev, wavelength_nm=wavelength_nm,
                                       cn2_ground=cn2_ground, wind_rms_ms=wind_rms_ms)
        if aperture_averaging and elev > 0.0:
            sigma_i2 *= aperture_averaging_factor(telescope_diameter_m, elev, wavelength_nm,
                                                  cn2_ground=cn2_ground, wind_rms_ms=wind_rms_ms)

        # --- Illumination ---
        sun_el = sun_elevation_deg(dt, station.latitude_deg, station.longitude_deg)
        bg_scale = (
            night_sky_background_scale(dt, station.latitude_deg, station.longitude_deg,
                                       elev, geom["azimuth_deg"], include_moon=include_moon,
                                       wavelength_nm=wavelength_nm)
            if weather == WeatherProfile.AUTO else None
        )

        # --- Quantum mapping ---
        r_bg = background_photon_rate(
            weather=weather,
            background_scale=bg_scale,
            telescope_diameter_m=telescope_diameter_m,
            field_of_view_urad=field_of_view_urad,
            filter_bandwidth_nm=filter_bandwidth_nm,
            detector_dark_rate_hz=detector_dark_rate_hz,
        )
        p_err = depolarizing_probability(
            eta, source_rate_hz=source_rate_hz, background_rate_hz=r_bg
        )

        results.append(
            PassResult(
                time_utc=dt,
                elevation_deg=elev,
                azimuth_deg=geom["azimuth_deg"],
                slant_range_km=rng,
                doppler_khz=geom["doppler_khz"],
                transmittance_eta=float(eta),
                background_rate_hz=r_bg,
                depolarizing_prob=float(p_err),
                fried_parameter_m=float(r0),
                scintillation_index=float(sigma_i2),
                geometric_transmittance=float(eta_geo),
                atmospheric_transmittance=float(eta_atm),
                sun_elevation_deg=sun_el,
                coupling_efficiency=float(coupling),
            )
        )
    return results


def clock_doppler(
    sat: Satrec,
    station: GroundStation,
    dt: datetime,
    frequency_hz: float,
    delta_s: float = 0.5,
) -> tuple[float, float]:
    """First-order Doppler shift and drift of a downlinked clock or carrier.

    Returns ``(shift_hz, drift_hz_per_s)`` for a tone at ``frequency_hz``
    transmitted by the satellite and received at the station at time ``dt``.
    ``shift = -f ṙ / c`` (positive while approaching), and the drift is a
    central finite difference of the shift over ``±delta_s``. This is how the
    SOTA experiment (Takenaka et al. 2017) recovered its 10 MHz clock: about
    ±200 Hz of shift and about −2 Hz/s drift for a 600 km LEO.
    """
    c_km_s = 299_792.458

    def shift(t: datetime) -> float:
        rr = compute_pass_geometry(sat, station, t)["range_rate_km_s"]
        return float(-frequency_hz * rr / c_km_s)

    d = timedelta(seconds=delta_s)
    return shift(dt), (shift(dt + d) - shift(dt - d)) / (2.0 * delta_s)

