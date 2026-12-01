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
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any

import numpy as np
from sgp4.api import Satrec, jday

from qeplar.atmosphere import (
    aperture_averaging_factor,
    beer_lambert_transmittance,
    geometric_transmittance,
    scintillation_index,
    total_transmittance,
)
from qeplar.channel import background_photon_rate, depolarizing_probability
from qeplar.models import (
    GroundStation,
    PassResult,
    SimulationConfig,
    WeatherProfile,
)
from qeplar.skyradiance import SkyAtmosphere, cie_sky_background_scale, rt_sky_background_scale
from qeplar.solar import (
    moon_position_jd,
    moonlight_sky_ratio,
    sky_background_scale,
    sun_position_jd,
)
from qeplar.turbulence import (
    encircled_energy_array,
    fried_parameter_site,
    smf_coupling_efficiency,
)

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
# Vectorised geometry (many epochs at once)
# ---------------------------------------------------------------------------


def time_grid(start_time_utc: datetime, n_steps: int, step_s: float) -> dict[str, np.ndarray]:
    """Epoch arrays for ``n_steps`` samples ``start + i·step_s``.

    Returns ``offset_s``, the SGP4 split Julian date (``jd``, ``fr``) and the
    UTC Julian date ``jd_utc`` (``unix/86400 + 2440587.5``) that the solar and
    lunar models use.
    """
    if start_time_utc.tzinfo is None:
        start_time_utc = start_time_utc.replace(tzinfo=timezone.utc)
    dt = start_time_utc
    jd0, fr0 = jday(dt.year, dt.month, dt.day, dt.hour, dt.minute, dt.second + dt.microsecond / 1e6)
    off = np.arange(n_steps, dtype=float) * float(step_s)
    return {
        "offset_s": off,
        "jd": np.full(n_steps, jd0),
        "fr": fr0 + off / 86400.0,
        "jd_utc": start_time_utc.timestamp() / 86400.0 + 2440587.5 + off / 86400.0,
    }


def _gmst_rad_vec(jd: np.ndarray) -> np.ndarray:
    t = (jd - 2451545.0) / 36525.0
    gmst_deg = 280.46061837 + 360.98564736629 * (jd - 2451545.0) + 0.000387933 * t * t - (t * t * t) / 38710000.0
    return np.radians(gmst_deg % 360.0)


def satellite_ecef_array(sat: Satrec, jd: np.ndarray, fr: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Earth-fixed position (km) and velocity (km/s), shape ``(n, 3)``, from one SGP4 array call.

    Raises
    ------
    RuntimeError
        If SGP4 fails at any epoch (for example a decayed orbit).
    """
    err, r, v = sat.sgp4_array(np.asarray(jd, dtype=float), np.asarray(fr, dtype=float))
    if np.any(err != 0):
        code = int(err[np.flatnonzero(err)[0]])
        raise RuntimeError(f"SGP4 propagation failed with error code {code}")
    gmst = _gmst_rad_vec(jd + fr)
    c, s = np.cos(gmst), np.sin(gmst)
    r_ecef = np.column_stack([c * r[:, 0] + s * r[:, 1], -s * r[:, 0] + c * r[:, 1], r[:, 2]])
    v_rot = np.column_stack([c * v[:, 0] + s * v[:, 1], -s * v[:, 0] + c * v[:, 1], v[:, 2]])
    # v_ecef = R·v_teme − ω × r_ecef, with ω = (0, 0, Ω)
    v_ecef = v_rot + _OMEGA_EARTH_RAD_S * np.column_stack([r_ecef[:, 1], -r_ecef[:, 0], np.zeros(len(r_ecef))])
    return r_ecef, v_ecef


def topocentric_array(
    r_sat_ecef: np.ndarray,
    v_sat_ecef: np.ndarray,
    station: GroundStation,
    wavelength_nm: float = 810.0,
) -> dict[str, np.ndarray]:
    """Vectorised :func:`compute_pass_geometry` from Earth-fixed satellite states.

    Satellite states can be shared between stations, which is what makes
    contact planning for many stations cheap.
    """
    lat, lon = math.radians(station.latitude_deg), math.radians(station.longitude_deg)
    r_sta = _geodetic_to_ecef(station.latitude_deg, station.longitude_deg, station.altitude_m)
    rho = r_sat_ecef - r_sta
    rng = np.linalg.norm(rho, axis=1)
    east_v = np.array([-math.sin(lon), math.cos(lon), 0.0])
    north_v = np.array([-math.sin(lat) * math.cos(lon), -math.sin(lat) * math.sin(lon), math.cos(lat)])
    up_v = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
    e, n, u = rho @ east_v, rho @ north_v, rho @ up_v
    elev = np.degrees(np.arctan2(u, np.hypot(e, n)))
    az = (np.degrees(np.arctan2(e, n)) + 360.0) % 360.0
    safe = np.where(rng > 0.0, rng, 1.0)
    rr = np.einsum("ij,ij->i", v_sat_ecef, rho) / safe
    rr = np.where(rng > 0.0, rr, 0.0)
    freq_hz = _C_KM_S * 1e3 / (wavelength_nm * 1e-9)
    return {
        "elevation_deg": elev,
        "azimuth_deg": az,
        "slant_range_km": rng,
        "range_rate_km_s": rr,
        "doppler_khz": -rr / _C_KM_S * freq_hz / 1e3,
    }


def pass_geometry_array(
    sat: Satrec,
    station: GroundStation,
    start_time_utc: datetime,
    n_steps: int,
    step_s: float,
    wavelength_nm: float = 810.0,
) -> dict[str, np.ndarray]:
    """Geometry at ``start + i·step_s`` for ``i < n_steps`` (arrays), plus the epoch arrays."""
    tg = time_grid(start_time_utc, n_steps, step_s)
    r, v = satellite_ecef_array(sat, tg["jd"], tg["fr"])
    out = topocentric_array(r, v, station, wavelength_nm)
    out.update(tg)
    return out


# ---------------------------------------------------------------------------
# Full pass simulation
# ---------------------------------------------------------------------------

_PASS_FIELDS = (
    "elevation_deg", "azimuth_deg", "slant_range_km", "doppler_khz", "transmittance_eta",
    "background_rate_hz", "depolarizing_prob", "fried_parameter_m", "scintillation_index",
    "geometric_transmittance", "atmospheric_transmittance", "sun_elevation_deg", "coupling_efficiency",
)


@dataclass
class PassArrays:
    """Column-oriented pass results: one NumPy array per :class:`~qeplar.models.PassResult` field.

    ``offset_s`` holds seconds from ``start_time_utc``. ``len()`` is the number of steps.
    """

    start_time_utc: datetime
    offset_s: np.ndarray
    elevation_deg: np.ndarray
    azimuth_deg: np.ndarray
    slant_range_km: np.ndarray
    doppler_khz: np.ndarray
    transmittance_eta: np.ndarray
    background_rate_hz: np.ndarray
    depolarizing_prob: np.ndarray
    fried_parameter_m: np.ndarray
    scintillation_index: np.ndarray
    geometric_transmittance: np.ndarray
    atmospheric_transmittance: np.ndarray
    sun_elevation_deg: np.ndarray
    coupling_efficiency: np.ndarray

    def __len__(self) -> int:
        return int(self.offset_s.size)

    @classmethod
    def empty(cls, start_time_utc: datetime) -> PassArrays:
        z = np.zeros(0)
        return cls(start_time_utc, z, *([z] * len(_PASS_FIELDS)))

    @classmethod
    def from_results(cls, results: list[PassResult]) -> PassArrays:
        """Build from a list of :class:`~qeplar.models.PassResult` (for example a loaded CSV)."""
        if not results:
            return cls.empty(datetime.now(timezone.utc))
        t0 = results[0].time_utc
        cols = {f: np.array([float(getattr(r, f) if getattr(r, f) is not None else np.nan) for r in results])
                for f in _PASS_FIELDS}
        off = np.array([(r.time_utc - t0).total_seconds() for r in results])
        return cls(start_time_utc=t0, offset_s=off, **cols)

    @property
    def times(self) -> list[datetime]:
        """UTC timestamps of every step."""
        return [self.start_time_utc + timedelta(seconds=float(o)) for o in self.offset_s]

    @property
    def step_s(self) -> float:
        """Time step (s); 1.0 for passes shorter than two steps."""
        return float(self.offset_s[1] - self.offset_s[0]) if len(self) > 1 else 1.0

    def to_dict(self) -> dict[str, np.ndarray]:
        """Columns as a dictionary, with ``time_utc`` as ``datetime64[us]``."""
        t0 = np.datetime64(self.start_time_utc.replace(tzinfo=None), "us")
        out: dict[str, np.ndarray] = {"time_utc": t0 + (self.offset_s * 1e6).astype("timedelta64[us]")}
        out.update({f: getattr(self, f) for f in _PASS_FIELDS})
        return out

    def to_dataframe(self) -> Any:
        """A ``pandas.DataFrame`` (needs ``pip install qeplar[analysis]``); ``time_utc`` is tz-aware."""
        import pandas as pd

        df = pd.DataFrame(self.to_dict())
        df["time_utc"] = df["time_utc"].dt.tz_localize("UTC")
        return df

    def to_results(self) -> list[PassResult]:
        """Convert to a list of validated :class:`~qeplar.models.PassResult` rows."""
        cols = [getattr(self, f) for f in _PASS_FIELDS]
        out = []
        for k, off in enumerate(self.offset_s):
            vals = {f: float(c[k]) for f, c in zip(_PASS_FIELDS, cols)}
            if math.isnan(vals["sun_elevation_deg"]):
                vals["sun_elevation_deg"] = None  # type: ignore[assignment]
            out.append(PassResult(time_utc=self.start_time_utc + timedelta(seconds=float(off)), **vals))
        return out


def simulate_pass_arrays(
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
    sky_model: str = "uniform",
    cie_sky_type: int = 12,
    sky_atmosphere: SkyAtmosphere | None = None,
    spectral_extinction: bool = False,
) -> PassArrays:
    """Vectorised core of :func:`simulate_pass`: same parameters, results as NumPy arrays.

    Returns a :class:`PassArrays` (one array per :class:`~qeplar.models.PassResult`
    column). It skips building one Pydantic object per step, which is about
    10× faster for long passes and Monte Carlo loops. Convert with
    :meth:`PassArrays.to_results` or :meth:`PassArrays.to_dataframe`.

    ``spectral_extinction=True`` scales the weather-preset extinction (defined
    at 810 nm) to ``wavelength_nm`` with
    :func:`qeplar.atmosphere.extinction_at_wavelength`. This is recommended for
    1550 nm, where the clear-sky optical depth is about 2.5× smaller. It is off by
    default so that published validations reproduce exactly.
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
        sky_model = config.sky_model
        cie_sky_type = config.cie_sky_type
        if sky_atmosphere is None:
            sky_atmosphere = SkyAtmosphere(aerosol_optical_depth_550=config.aerosol_optical_depth_550)

    if sky_model not in ("uniform", "cie", "radiative_transfer"):
        raise ValueError(f"unknown sky_model {sky_model!r} (uniform | cie | radiative_transfer)")
    if sky_model != "uniform" and weather != WeatherProfile.AUTO:
        raise ValueError(f"sky_model={sky_model!r} needs weather=WeatherProfile.AUTO")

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
        from qeplar.models import EXTINCTION_PER_KM

        extinction_per_km = EXTINCTION_PER_KM[weather]
        if spectral_extinction:
            from qeplar.atmosphere import extinction_at_wavelength

            extinction_per_km = float(extinction_at_wavelength(extinction_per_km, wavelength_nm))

    n_steps = int(duration_s / step_s) + 1
    g = pass_geometry_array(sat, station, start_time_utc, n_steps, step_s, wavelength_nm)
    idx: np.ndarray = np.arange(n_steps)
    if min_elevation_deg is not None:
        idx = idx[g["elevation_deg"] >= min_elevation_deg]
    if idx.size == 0:
        return PassArrays.empty(start_time_utc)
    elev = g["elevation_deg"][idx]
    az = g["azimuth_deg"][idx]
    rng = g["slant_range_km"][idx]
    jd_utc = g["jd_utc"][idx]

    # --- Atmospheric channel (vectorised) ---
    eta_atm = np.asarray(beer_lambert_transmittance(rng, elev, extinction_per_km=extinction_per_km,
                                                    station_altitude_m=station.altitude_m))
    eta_geo = np.asarray(geometric_transmittance(rng, telescope_diameter_m=telescope_diameter_m,
                                                 beam_divergence_urad=beam_divergence_urad))
    eta = np.asarray(total_transmittance(
        rng, elev,
        telescope_diameter_m=telescope_diameter_m,
        beam_divergence_urad=beam_divergence_urad,
        system_efficiency=system_efficiency,
        extinction_per_km=extinction_per_km,
        station_altitude_m=station.altitude_m,
        pointing_jitter_urad=pointing_jitter_urad,
    ))
    r0 = np.asarray(fried_parameter_site(elev, wavelength_nm, station.altitude_m, cn2_ground, wind_rms_ms))
    if receiver_coupling == "field_stop":
        coupling = encircled_energy_array(0.5 * field_of_view_urad * 1e-6, telescope_diameter_m, r0,
                                          wavelength_nm, True, rx_tracking_jitter_urad * 1e-6)
    elif receiver_coupling == "smf":
        coupling = np.array([smf_coupling_efficiency(telescope_diameter_m, float(r)) for r in r0])
    else:
        coupling = np.ones_like(elev)
    eta = eta * coupling
    sigma_i2 = np.asarray(scintillation_index(rng, elev, wavelength_nm=wavelength_nm,
                                              cn2_ground=cn2_ground, wind_rms_ms=wind_rms_ms))
    if aperture_averaging:
        sigma_i2 = sigma_i2 * np.where(
            elev > 0.0,
            aperture_averaging_factor(telescope_diameter_m, elev, wavelength_nm,
                                      cn2_ground=cn2_ground, wind_rms_ms=wind_rms_ms),
            1.0,
        )

    # --- Illumination ---
    sun_el, sun_az = sun_position_jd(jd_utc, station.latitude_deg, station.longitude_deg)
    if weather == WeatherProfile.AUTO:
        if sky_model == "cie":
            bg_scale = np.asarray(cie_sky_background_scale(sun_el, sun_az, elev, az, cie_sky_type), dtype=float)
        elif sky_model == "radiative_transfer":
            bg_scale = np.asarray(rt_sky_background_scale(sun_el, sun_az, elev, az, wavelength_nm,
                                                          station.altitude_m, sky_atmosphere), dtype=float)
        else:
            bg_scale = np.asarray(sky_background_scale(sun_el), dtype=float)
        if include_moon:
            m = moon_position_jd(jd_utc, station.latitude_deg, station.longitude_deg)
            bg_scale = bg_scale + np.asarray(moonlight_sky_ratio(
                m["elevation_deg"], m["azimuth_deg"], m["phase_angle_deg"], elev, az,
                wavelength_nm=wavelength_nm))
        from qeplar.models import BACKGROUND_SCALE

        if sky_model == "uniform":
            bg_scale = np.minimum(bg_scale, float(BACKGROUND_SCALE[WeatherProfile.CLEAR_DAY]))
        per_unit = background_photon_rate(weather=weather, background_scale=1.0,
                                          telescope_diameter_m=telescope_diameter_m,
                                          field_of_view_urad=field_of_view_urad,
                                          filter_bandwidth_nm=filter_bandwidth_nm, detector_dark_rate_hz=0.0)
        r_bg = per_unit * bg_scale + detector_dark_rate_hz
    else:
        r_bg = np.full(elev.shape, background_photon_rate(
            weather=weather, telescope_diameter_m=telescope_diameter_m,
            field_of_view_urad=field_of_view_urad, filter_bandwidth_nm=filter_bandwidth_nm,
            detector_dark_rate_hz=detector_dark_rate_hz))

    # --- Quantum mapping ---
    p_err = np.asarray(depolarizing_probability(eta, source_rate_hz=source_rate_hz, background_rate_hz=r_bg))

    return PassArrays(
        start_time_utc=start_time_utc,
        offset_s=idx.astype(float) * step_s,
        elevation_deg=elev,
        azimuth_deg=az,
        slant_range_km=rng,
        doppler_khz=g["doppler_khz"][idx],
        transmittance_eta=eta,
        background_rate_hz=np.asarray(r_bg, dtype=float),
        depolarizing_prob=p_err,
        fried_parameter_m=r0,
        scintillation_index=sigma_i2,
        geometric_transmittance=eta_geo,
        atmospheric_transmittance=eta_atm,
        sun_elevation_deg=np.asarray(sun_el, dtype=float),
        coupling_efficiency=np.asarray(coupling, dtype=float),
    )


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
    sky_model: str = "uniform",
    cie_sky_type: int = 12,
    sky_atmosphere: SkyAtmosphere | None = None,
    spectral_extinction: bool = False,
) -> list[PassResult]:
    """Simulate a satellite pass and return per-step quantum channel results.

    Parameters mirror :class:`~qeplar.models.SimulationConfig`. If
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
      pupil (:mod:`qeplar.turbulence`):

      - ``"none"`` (default) applies no such loss;
      - ``"field_stop"`` is the encircled energy of the short-exposure
        Kolmogorov PSF inside ``field_of_view_urad`` (full angle), the same
        FOV that sets the background;
      - ``"smf"`` is single-mode-fibre coupling (Dikmelik & Davidson 2005).

      ``rx_tracking_jitter_urad`` is the residual one-axis tracking error of
      the receiver's fine-pointing loop. The factor is stored in
      ``coupling_efficiency`` and multiplied into η.
    * ``fried_parameter_m`` uses the Hufnagel–Valley profile referenced
      to the station altitude (:func:`qeplar.turbulence.fried_parameter_site`).
      ``cn2_ground`` and ``wind_rms_ms`` set the profile (HV-5/7 by default).
    * ``sky_model`` (``AUTO`` weather only) selects the scattered-sunlight
      background toward the satellite (:mod:`qeplar.skyradiance`):

      - ``"uniform"`` (default): solar elevation only, capped at the
        ``CLEAR_DAY`` level (the v0.6 behaviour);
      - ``"cie"``: the same zenith level times the CIE S 011 angular
        distribution of sky type ``cie_sky_type`` (brighter near the sun and
        the horizon);
      - ``"radiative_transfer"``: absolute single-scattering radiance in a
        spherical atmosphere with Earth shadow (``sky_atmosphere`` sets
        aerosols), with a multiple-scattering twilight floor.

      Moonlight is added on top in every model.
    * Every step is computed in one vectorised pass (a single SGP4 array
      call). v0.7 is about 25× faster than v0.6 with identical results.
    """
    return simulate_pass_arrays(tle_lines=tle_lines, station=station, duration_s=duration_s, step_s=step_s, start_time_utc=start_time_utc, wavelength_nm=wavelength_nm, telescope_diameter_m=telescope_diameter_m, beam_divergence_urad=beam_divergence_urad, system_efficiency=system_efficiency, weather=weather, extinction_per_km=extinction_per_km, source_rate_hz=source_rate_hz, detector_dark_rate_hz=detector_dark_rate_hz, field_of_view_urad=field_of_view_urad, filter_bandwidth_nm=filter_bandwidth_nm, min_elevation_deg=min_elevation_deg, config=config, pointing_jitter_urad=pointing_jitter_urad, aperture_averaging=aperture_averaging, include_moon=include_moon, receiver_coupling=receiver_coupling, rx_tracking_jitter_urad=rx_tracking_jitter_urad, cn2_ground=cn2_ground, wind_rms_ms=wind_rms_ms, sky_model=sky_model, cie_sky_type=cie_sky_type, sky_atmosphere=sky_atmosphere, spectral_extinction=spectral_extinction).to_results()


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

