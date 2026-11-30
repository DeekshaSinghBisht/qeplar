"""Pass prediction: find visibility windows of a satellite over a station.

A coarse elevation scan detects mask crossings; rise (AOS) and set (LOS)
times are refined by bisection to ``tolerance_s`` and the culmination
(TCA) by golden-section search. Each window records the solar elevation
so dark-sky passes, the only useful ones for most QKD downlinks, can be
selected directly.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from datetime import datetime, timedelta, timezone

from pydantic import BaseModel, Field
from sgp4.api import Satrec

from orbitq.models import GroundStation
from orbitq.propagation import compute_pass_geometry, parse_tle
from orbitq.solar import (
    ASTRONOMICAL_TWILIGHT_DEG,
    NAUTICAL_TWILIGHT_DEG,
    illumination_class,
    sun_elevation_deg,
)

_GOLDEN = (math.sqrt(5.0) - 1.0) / 2.0


class PassWindow(BaseModel):
    """One visibility window above the elevation mask."""

    aos_utc: datetime = Field(description="Rise above the mask")
    tca_utc: datetime = Field(description="Time of maximum elevation")
    los_utc: datetime = Field(description="Set below the mask")
    max_elevation_deg: float
    min_range_km: float
    sun_elevation_max_deg: float = Field(description="Highest solar elevation during the pass")
    illumination: str = Field(description="day | civil | nautical | astronomical | night (worst case)")
    truncated: bool = Field(default=False, description="Window clipped by the search interval")

    @property
    def duration_s(self) -> float:
        return (self.los_utc - self.aos_utc).total_seconds()

    @property
    def is_dark(self) -> bool:
        """Sun below −12° (nautical twilight) for the whole pass."""
        return self.sun_elevation_max_deg < NAUTICAL_TWILIGHT_DEG

    @property
    def is_astronomically_dark(self) -> bool:
        return self.sun_elevation_max_deg < ASTRONOMICAL_TWILIGHT_DEG


def _bisect(f: Callable[[datetime], float], lo: datetime, hi: datetime, tol_s: float) -> datetime:
    """Root of ``f`` in ``[lo, hi]`` given a sign change (time domain)."""
    f_lo = f(lo)
    while (hi - lo).total_seconds() > tol_s:
        mid = lo + (hi - lo) / 2
        f_mid = f(mid)
        if (f_mid > 0) == (f_lo > 0):
            lo, f_lo = mid, f_mid
        else:
            hi = mid
    return lo + (hi - lo) / 2


def _golden_max(f: Callable[[datetime], float], lo: datetime, hi: datetime, tol_s: float) -> datetime:
    """Maximiser of a unimodal ``f`` on ``[lo, hi]``."""
    a, b = lo, hi
    c = b - (b - a) * _GOLDEN
    d = a + (b - a) * _GOLDEN
    fc, fd = f(c), f(d)
    while (b - a).total_seconds() > tol_s:
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - (b - a) * _GOLDEN
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + (b - a) * _GOLDEN
            fd = f(d)
    return a + (b - a) / 2


def find_passes(
    tle_lines: tuple[str, str] | str,
    station: GroundStation,
    start_time_utc: datetime,
    duration_s: float = 86400.0,
    min_elevation_deg: float = 10.0,
    coarse_step_s: float = 30.0,
    tolerance_s: float = 0.1,
) -> list[PassWindow]:
    """Find all passes above ``min_elevation_deg`` in a time interval.

    Parameters
    ----------
    coarse_step_s:
        Scan step. Passes whose time above the mask is shorter than this
        can be missed. 30 s is safe for LEO with masks of 10° or more.
    tolerance_s:
        Precision of the AOS / LOS / TCA times.
    """
    if duration_s <= 0 or coarse_step_s <= 0:
        raise ValueError("duration_s and coarse_step_s must be positive")
    if isinstance(tle_lines, str):
        line1, line2 = parse_tle(tle_lines)
    else:
        line1, line2 = tle_lines[0].strip(), tle_lines[1].strip()
    sat = Satrec.twoline2rv(line1, line2)
    if start_time_utc.tzinfo is None:
        start_time_utc = start_time_utc.replace(tzinfo=timezone.utc)
    end = start_time_utc + timedelta(seconds=duration_s)

    def above(t: datetime) -> float:
        return compute_pass_geometry(sat, station, t)["elevation_deg"] - min_elevation_deg

    def elev(t: datetime) -> float:
        return compute_pass_geometry(sat, station, t)["elevation_deg"]

    passes: list[PassWindow] = []
    n = math.ceil(duration_s / coarse_step_s)
    times = [min(start_time_utc + timedelta(seconds=i * coarse_step_s), end) for i in range(n + 1)]
    vals = [above(t) for t in times]

    aos: datetime | None = times[0] if vals[0] > 0 else None
    truncated_start = vals[0] > 0
    for i in range(1, len(times)):
        if vals[i - 1] <= 0 < vals[i]:
            aos = _bisect(above, times[i - 1], times[i], tolerance_s)
            truncated_start = False
        elif vals[i - 1] > 0 >= vals[i] and aos is not None:
            los = _bisect(above, times[i - 1], times[i], tolerance_s)
            passes.append(_make_window(sat, station, aos, los, elev, tolerance_s, truncated_start))
            aos, truncated_start = None, False
    if aos is not None:  # still above the mask at the end of the interval
        passes.append(_make_window(sat, station, aos, end, elev, tolerance_s, True))
    return passes


def _make_window(
    sat: Satrec,
    station: GroundStation,
    aos: datetime,
    los: datetime,
    elev: Callable[[datetime], float],
    tol_s: float,
    truncated: bool,
) -> PassWindow:
    tca = _golden_max(elev, aos, los, tol_s) if los > aos else aos
    geom = compute_pass_geometry(sat, station, tca)
    suns = [sun_elevation_deg(t, station.latitude_deg, station.longitude_deg) for t in (aos, tca, los)]
    worst = max(suns)
    return PassWindow(
        aos_utc=aos, tca_utc=tca, los_utc=los,
        max_elevation_deg=geom["elevation_deg"], min_range_km=geom["slant_range_km"],
        sun_elevation_max_deg=worst, illumination=illumination_class(worst), truncated=truncated,
    )
