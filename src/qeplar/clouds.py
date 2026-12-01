"""Cloud climatology: how often is the sky actually clear at a station?

Optical QKD needs a cloud-free line of sight. Qeplar's link models assume
clear air, so the campaign planner multiplies by the probability that the
night is clear (``cloud_model="expected"``) or draws random weather
(``cloud_model="sample"``).

Data: ``data/cloud_climatology.json`` holds 10 years (2014–2023) of hourly
ERA5 reanalysis total cloud cover (Hersbach et al. 2020) for every built-in
station, reduced to:

* per month, a histogram of **night-time** cloud cover (sun below −12°) in
  ten 10 % bins; and
* per month, night-to-night transition counts of "clear" nights (median
  night-hour cover ≤ 20 %), which form a two-state Markov chain capturing
  the persistence of weather systems.

``P(clear)`` at threshold ``c`` is the fraction of night hours with total
cover ≤ ``c`` (default 20 %). ERA5 cloud fraction is a grid-box (~31 km)
average, so a 20 % box can still have clouds on the line of sight. This
estimate of cloud-free line-of-sight probability is therefore first-order,
and slightly optimistic. Build a climatology for any site with
:func:`fetch_cloud_climatology` (network access to the free Open-Meteo
archive API).
"""

from __future__ import annotations

import json
import math
import urllib.request
from datetime import date, datetime, timedelta, timezone
from functools import lru_cache
from importlib import resources
from typing import Any

import numpy as np

from qeplar.solar import sun_position_jd

_BINS = np.array([0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100], dtype=float)
CLEAR_NIGHT_THRESHOLD_PERCENT = 20.0


@lru_cache(maxsize=1)
def _db() -> dict[str, Any]:
    text = resources.files("qeplar").joinpath("data/cloud_climatology.json").read_text()
    return dict(json.loads(text))


def available_cloud_stations() -> list[str]:
    """Names (lower case) of stations with a bundled cloud climatology."""
    return sorted(_db()["stations"])


class CloudClimatology:
    """Monthly night-time cloud statistics for one site.

    Parameters
    ----------
    hist:
        12 × 10 counts of night hours per 10 % cloud-cover bin (January first).
    markov:
        12 × 4 counts ``[clear→clear, from clear, cloudy→clear, from cloudy]``
        for night-to-night transitions.
    """

    def __init__(self, name: str, hist: list[list[float]], markov: list[list[float]]):
        self.name = name
        self.hist = np.asarray(hist, dtype=float)
        self.markov = np.asarray(markov, dtype=float)
        if self.hist.shape != (12, 10) or self.markov.shape != (12, 4):
            raise ValueError("hist must be 12×10 and markov 12×4")

    def clear_probability(self, month: int, threshold_percent: float = CLEAR_NIGHT_THRESHOLD_PERCENT) -> float:
        """Fraction of night hours in ``month`` (1–12) with total cloud cover ≤ ``threshold_percent``.

        Interpolates linearly inside the 10 % bins.
        """
        if not 1 <= month <= 12:
            raise ValueError("month must be 1..12")
        h = self.hist[month - 1]
        tot = h.sum()
        if tot <= 0:
            return 0.0
        cdf = np.concatenate([[0.0], np.cumsum(h) / tot])
        return float(np.interp(min(max(threshold_percent, 0.0), 100.0), _BINS, cdf))

    def monthly_clear_probability(self, threshold_percent: float = CLEAR_NIGHT_THRESHOLD_PERCENT) -> list[float]:
        """:meth:`clear_probability` for January to December."""
        return [self.clear_probability(m, threshold_percent) for m in range(1, 13)]

    def transition_probabilities(self, month: int) -> tuple[float, float]:
        """``(P(clear | previous night clear), P(clear | previous night cloudy))`` at the 20 % threshold."""
        cc, nc, kc, nk = self.markov[month - 1]
        p_stationary = self.clear_probability(month)
        p_cc = (cc + p_stationary) / (nc + 1.0)  # +1 pseudo-count toward the climatology
        p_kc = (kc + p_stationary) / (nk + 1.0)
        return float(p_cc), float(p_kc)

    def sample_clear_nights(self, nights: list[date], rng: np.random.Generator | int | None = None) -> dict[date, bool]:
        """Random clear/cloudy sequence for consecutive ``nights`` from the Markov chain.

        The first night is drawn from the monthly climatology. A gap of more
        than one day between listed nights restarts the chain.
        """
        g = rng if isinstance(rng, np.random.Generator) else np.random.default_rng(rng)
        out: dict[date, bool] = {}
        prev: tuple[date, bool] | None = None
        for d in sorted(set(nights)):
            if prev is not None and (d - prev[0]).days == 1:
                p_cc, p_kc = self.transition_probabilities(d.month)
                p = p_cc if prev[1] else p_kc
            else:
                p = self.clear_probability(d.month)
            out[d] = bool(g.random() < p)
            prev = (d, out[d])
        return out


def cloud_climatology(station: Any) -> CloudClimatology:
    """Bundled climatology for a built-in station (name or :class:`~qeplar.models.GroundStation`).

    Raises
    ------
    KeyError
        If no climatology is bundled for that station. Use
        :func:`fetch_cloud_climatology` for other sites.
    """
    name = (station if isinstance(station, str) else station.name).strip().lower()
    db = _db()["stations"]
    if name not in db:
        raise KeyError(f"No bundled cloud climatology for {name!r}. Available: {', '.join(sorted(db))}. "
                       "Use qeplar.clouds.fetch_cloud_climatology(lat, lon) for other sites.")
    return CloudClimatology(name, db[name]["hist"], db[name]["markov"])


def night_of(t: datetime, longitude_deg: float) -> date:
    """Local calendar date on which the night containing ``t`` began (local noon to noon)."""
    local = t.astimezone(timezone.utc) + timedelta(hours=longitude_deg / 15.0)
    return (local - timedelta(hours=12)).date()


# ---------------------------------------------------------------------------
# Building climatologies
# ---------------------------------------------------------------------------


def climatology_from_hourly(
    times_utc: list[datetime],
    cloud_cover_percent: np.ndarray | list[float],
    latitude_deg: float,
    longitude_deg: float,
    threshold_percent: float = CLEAR_NIGHT_THRESHOLD_PERCENT,
) -> dict[str, list[list[float]]]:
    """Reduce an hourly cloud-cover series to ``{"hist": 12×10, "markov": 12×4}`` (see module docstring)."""
    cover = np.asarray(cloud_cover_percent, dtype=float)
    if len(times_utc) != cover.size:
        raise ValueError("times and cloud cover must have the same length")
    jd = np.array([t.timestamp() / 86400.0 + 2440587.5 for t in times_utc])
    sun_el, _ = sun_position_jd(jd, latitude_deg, longitude_deg)
    ok = np.isfinite(cover) & (sun_el < -12.0)
    hist = np.zeros((12, 10))
    months = np.array([t.month for t in times_utc])
    bins = np.clip((cover / 10.0).astype(int), 0, 9)
    for m in range(1, 13):
        sel = ok & (months == m)
        hist[m - 1] = np.bincount(bins[sel], minlength=10)[:10]
    nightly: dict[date, list[float]] = {}
    for t, c, good in zip(times_utc, cover, ok):
        if good:
            nightly.setdefault(night_of(t, longitude_deg), []).append(float(c))
    clear = {d: float(np.median(v)) <= threshold_percent for d, v in nightly.items() if len(v) >= 2}
    markov = np.zeros((12, 4))
    for d, c in clear.items():
        prev = d - timedelta(days=1)
        if prev in clear:
            k = d.month - 1
            if clear[prev]:
                markov[k, 0] += c
                markov[k, 1] += 1
            else:
                markov[k, 2] += c
                markov[k, 3] += 1
    return {"hist": hist.tolist(), "markov": markov.tolist()}


def fetch_hourly_cloud_cover(latitude_deg: float, longitude_deg: float, start_date: str, end_date: str,
                             timeout_s: float = 120.0) -> tuple[list[datetime], np.ndarray]:
    """Hourly ERA5 total cloud cover (%) from the Open-Meteo archive API (needs network access)."""
    url = ("https://archive-api.open-meteo.com/v1/archive?"
           f"latitude={latitude_deg:.4f}&longitude={longitude_deg:.4f}&start_date={start_date}"
           f"&end_date={end_date}&hourly=cloud_cover&timezone=GMT")
    req = urllib.request.Request(url, headers={"User-Agent": "qeplar"})
    with urllib.request.urlopen(req, timeout=timeout_s) as r:
        data = json.loads(r.read().decode())
    times = [datetime.fromisoformat(t).replace(tzinfo=timezone.utc) for t in data["hourly"]["time"]]
    cover = np.array([math.nan if v is None else float(v) for v in data["hourly"]["cloud_cover"]])
    return times, cover


def fetch_cloud_climatology(latitude_deg: float, longitude_deg: float, name: str = "custom",
                            start_year: int = 2014, end_year: int = 2023) -> CloudClimatology:
    """Download ERA5 cloud cover for any site and build its :class:`CloudClimatology`."""
    t, c = fetch_hourly_cloud_cover(latitude_deg, longitude_deg, f"{start_year}-01-01", f"{end_year}-12-31")
    clim = climatology_from_hourly(t, c, latitude_deg, longitude_deg)
    return CloudClimatology(name, clim["hist"], clim["markov"])
