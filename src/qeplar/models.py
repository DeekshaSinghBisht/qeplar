"""Pydantic data models for Qeplar.

All public inputs are validated through these models so that
research scripts fail fast with clear error messages instead of
producing silently wrong physics.
"""

from __future__ import annotations

from datetime import datetime, timezone
from enum import Enum
from typing import Literal

from pydantic import BaseModel, Field, field_validator


class WeatherProfile(str, Enum):
    """Atmospheric / illumination conditions for a link."""

    CLEAR_NIGHT = "clear_night"
    CLEAR_DAY = "clear_day"
    CLEAR_TWILIGHT = "clear_twilight"
    CLOUDY = "cloudy"
    HAZY = "hazy"
    #: Clear sky with illumination computed from the true solar
    #: elevation at each time step (see :mod:`qeplar.solar`).
    AUTO = "auto"


# Extinction coefficient (per km) at ~810 nm for each profile.
# Values are representative of literature (Vallone et al. 2015,
# Villoresi et al. 2008) and can be overridden per-simulation.
EXTINCTION_PER_KM: dict[WeatherProfile, float] = {
    WeatherProfile.CLEAR_NIGHT: 0.02,
    WeatherProfile.CLEAR_DAY: 0.03,
    WeatherProfile.CLEAR_TWILIGHT: 0.025,
    WeatherProfile.CLOUDY: 0.50,
    WeatherProfile.HAZY: 0.15,
    WeatherProfile.AUTO: 0.02,
}

# Background radiance scaling factor (relative to clear night = 1.0).
# The night reference (1 kHz for a 1 m / 50 µrad / 1 nm receiver) is a
# conservative sky radiance of ~3e-7 W m^-2 sr^-1 nm^-1 at 810 nm. A clear
# daytime sky away from the sun is ~0.01-0.03 W m^-2 sr^-1 nm^-1, i.e.
# 3e4-1e5 times brighter; we use the conservative lower end. See
# docs/physics.md §6.
BACKGROUND_SCALE: dict[WeatherProfile, float] = {
    WeatherProfile.CLEAR_NIGHT: 1.0,
    WeatherProfile.CLEAR_DAY: 3.0e4,
    WeatherProfile.CLEAR_TWILIGHT: 100.0,
    WeatherProfile.CLOUDY: 10.0,
    WeatherProfile.HAZY: 5.0,
    # AUTO: replaced per step by qeplar.solar.sky_background_scale(sun_elev)
    WeatherProfile.AUTO: 1.0,
}


class GroundStation(BaseModel):
    """Ground station location in WGS84 geodetic coordinates."""

    name: str = Field(default="Custom", description="Station display name")
    latitude_deg: float = Field(..., ge=-90.0, le=90.0)
    longitude_deg: float = Field(..., ge=-180.0, le=180.0)
    altitude_m: float = Field(default=0.0, ge=-500.0, le=9000.0)

    @field_validator("name")
    @classmethod
    def _name_not_empty(cls, v: str) -> str:
        v = v.strip()
        if not v:
            raise ValueError("station name must not be empty")
        return v


# Built-in stations used by the CLI (`--station matera`).
_BUILTIN_STATIONS: dict[str, GroundStation] = {
    "matera": GroundStation(
        name="Matera", latitude_deg=40.65, longitude_deg=16.70, altitude_m=530.0
    ),
    "tsinghua": GroundStation(
        name="Tsinghua", latitude_deg=40.00, longitude_deg=116.33, altitude_m=50.0
    ),
    "vienna": GroundStation(
        name="Vienna", latitude_deg=48.20, longitude_deg=16.37, altitude_m=170.0
    ),
    "graz": GroundStation(
        name="Graz", latitude_deg=47.07, longitude_deg=15.44, altitude_m=350.0
    ),
    "delhi": GroundStation(
        name="Delhi", latitude_deg=28.61, longitude_deg=77.21, altitude_m=216.0
    ),
    "bhubaneswar": GroundStation(
        name="Bhubaneswar", latitude_deg=20.30, longitude_deg=85.82, altitude_m=25.0
    ),
    "canberra": GroundStation(
        name="Canberra", latitude_deg=-35.40, longitude_deg=148.98, altitude_m=700.0
    ),
    "hawaii": GroundStation(
        name="Hawaii", latitude_deg=19.82, longitude_deg=-155.47, altitude_m=3000.0
    ),
    # NICT optical ground station, Koganei, Tokyo (ILRS KGNI), SOTA/SOCRATES receiver
    "koganei": GroundStation(
        name="Koganei", latitude_deg=35.7103, longitude_deg=139.4881, altitude_m=123.5
    ),
    # Xinglong Observatory, the Micius QKD ground station (Liao et al. 2017)
    "xinglong": GroundStation(
        name="Xinglong", latitude_deg=40.39587, longitude_deg=117.57746, altitude_m=890.0
    ),
    # Micius entanglement-distribution stations (Yin et al. 2017, Science 356, 1140)
    "delingha": GroundStation(
        name="Delingha", latitude_deg=37.379008, longitude_deg=97.726947, altitude_m=3153.0
    ),
    "nanshan": GroundStation(
        name="Nanshan", latitude_deg=43.475461, longitude_deg=87.176686, altitude_m=2028.0
    ),
    "lijiang": GroundStation(
        name="Lijiang", latitude_deg=26.693931, longitude_deg=100.029319, altitude_m=3233.0
    ),
    # Micius uplink (teleportation) transmitter (Ren et al. 2017, Nature 549, 70; arXiv:1912.06317)
    "ngari": GroundStation(
        name="Ngari", latitude_deg=32.325853, longitude_deg=80.026161, altitude_m=5047.0
    ),
}


def list_builtin_stations() -> list[GroundStation]:
    """Return all built-in ground stations."""
    return list(_BUILTIN_STATIONS.values())


def get_builtin_station(name: str) -> GroundStation:
    """Look up a built-in station by case-insensitive name.

    Raises
    ------
    KeyError
        If the station is unknown. The message lists valid names.
    """
    key = name.strip().lower()
    if key not in _BUILTIN_STATIONS:
        valid = ", ".join(sorted(_BUILTIN_STATIONS))
        raise KeyError(f"Unknown station {name!r}. Valid stations: {valid}")
    return _BUILTIN_STATIONS[key]


class SimulationConfig(BaseModel):
    """Full configuration for one pass simulation."""

    station: GroundStation
    tle_line1: str = Field(..., min_length=10)
    tle_line2: str = Field(..., min_length=10)
    start_time_utc: datetime = Field(
        default_factory=lambda: datetime.now(timezone.utc),
        description="Simulation start (UTC). Naive datetimes are treated as UTC.",
    )
    duration_s: float = Field(default=600.0, gt=0.0, le=86400.0)
    step_s: float = Field(default=10.0, gt=0.0, le=3600.0)
    wavelength_nm: float = Field(default=810.0, gt=100.0, lt=20000.0)
    telescope_diameter_m: float = Field(default=1.0, gt=0.0, le=20.0)
    beam_divergence_urad: float = Field(default=10.0, gt=0.0, le=1000.0)
    system_efficiency: float = Field(
        default=0.5, gt=0.0, le=1.0, description="Optical + detector efficiency"
    )
    weather: WeatherProfile = WeatherProfile.CLEAR_NIGHT
    extinction_per_km: float | None = Field(
        default=None, ge=0.0, description="Override extinction coefficient"
    )
    source_rate_hz: float = Field(
        default=1.0e8, gt=0.0, description="Photon pair / pulse source rate"
    )
    detector_dark_rate_hz: float = Field(default=100.0, ge=0.0)
    field_of_view_urad: float = Field(default=50.0, gt=0.0, le=10000.0)
    filter_bandwidth_nm: float = Field(default=1.0, gt=0.0, le=100.0)
    min_elevation_deg: float = Field(default=10.0, ge=-90.0, le=90.0)
    pointing_jitter_urad: float = Field(
        default=0.0, ge=0.0, le=1000.0, description="RMS transmitter pointing error per axis"
    )
    aperture_averaging: bool = Field(
        default=True, description="Report the aperture-averaged (collected-power) scintillation index"
    )
    include_moon: bool = Field(default=True, description="Add scattered moonlight in AUTO weather")
    receiver_coupling: Literal["none", "field_stop", "smf"] = Field(
        default="none",
        description="Turbulence-dependent loss after the pupil: field stop (FOV) or single-mode fibre",
    )
    rx_tracking_jitter_urad: float = Field(
        default=0.0, ge=0.0, le=100.0, description="Residual receiver tracking error per axis (µrad)"
    )
    sky_model: Literal["uniform", "cie", "radiative_transfer"] = Field(
        default="uniform",
        description="AUTO-weather sky background: solar elevation only, CIE angular model, or radiative transfer",
    )
    cie_sky_type: int = Field(default=12, ge=12, le=15, description="CIE S 011 clear-sky type for sky_model='cie'")
    aerosol_optical_depth_550: float = Field(
        default=0.1, ge=0.0, le=5.0, description="Aerosol optical depth at 550 nm for sky_model='radiative_transfer'"
    )

    @field_validator("start_time_utc")
    @classmethod
    def _ensure_tz_aware(cls, v: datetime) -> datetime:
        if v.tzinfo is None:
            return v.replace(tzinfo=timezone.utc)
        return v.astimezone(timezone.utc)

    @field_validator("tle_line1")
    @classmethod
    def _tle1_prefix(cls, v: str) -> str:
        v = v.strip()
        if not v.startswith("1 "):
            raise ValueError("TLE line 1 must start with '1 '")
        return v

    @field_validator("tle_line2")
    @classmethod
    def _tle2_prefix(cls, v: str) -> str:
        v = v.strip()
        if not v.startswith("2 "):
            raise ValueError("TLE line 2 must start with '2 '")
        return v

    def effective_extinction_per_km(self) -> float:
        """Extinction coefficient actually used (override or profile default)."""
        if self.extinction_per_km is not None:
            return self.extinction_per_km
        return EXTINCTION_PER_KM[self.weather]


class PassResult(BaseModel):
    """One time-step of a simulated pass (the CSV row schema)."""

    time_utc: datetime
    elevation_deg: float
    azimuth_deg: float
    slant_range_km: float
    doppler_khz: float = 0.0
    transmittance_eta: float = Field(ge=0.0, le=1.0)
    background_rate_hz: float = Field(ge=0.0)
    depolarizing_prob: float = Field(ge=0.0, le=1.0)
    fried_parameter_m: float = 0.0
    scintillation_index: float = 0.0
    geometric_transmittance: float = Field(default=0.0, ge=0.0, le=1.0)
    atmospheric_transmittance: float = Field(default=0.0, ge=0.0, le=1.0)
    sun_elevation_deg: float | None = Field(default=None, ge=-90.0, le=90.0)
    coupling_efficiency: float = Field(default=1.0, ge=0.0, le=1.0)

    @field_validator("time_utc")
    @classmethod
    def _ensure_tz_aware(cls, v: datetime) -> datetime:
        if v.tzinfo is None:
            return v.replace(tzinfo=timezone.utc)
        return v.astimezone(timezone.utc)
