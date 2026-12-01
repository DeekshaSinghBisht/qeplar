"""Constellation and multi-station contact planning.

Plans a QKD campaign for several satellites and several ground stations
over several days:

1. :func:`predict_contacts` finds every pass of every satellite over every
   station. Each satellite is propagated once on a coarse grid (one SGP4
   array call) and that ephemeris is shared by all stations. Every pass is
   then simulated (:func:`qeplar.propagation.simulate_pass`) and its
   expected key is computed with the chosen protocol (asymptotic or
   finite-key decoy BB84).
2. :func:`schedule_contacts` resolves conflicts. A station tracks one
   satellite at a time and needs ``setup_time_s`` between contacts to slew
   and reacquire. With ``satellite_exclusive`` a satellite (one optical
   terminal) serves one station at a time. Contacts are chosen to maximise
   the total key. Without satellite exclusivity the problem splits into
   independent per-station problems, and weighted interval scheduling
   solves each exactly by dynamic programming. With it, a greedy
   highest-key-first heuristic is used (the general problem is NP-hard).
3. :func:`daily_key_table` and :class:`CampaignPlan` accumulate key per
   day, per station and per satellite.

:func:`plan_campaign` chains the three steps, and ``qeplar plan`` is the
command-line front end.
"""

from __future__ import annotations

import csv
import math
from collections import defaultdict
from collections.abc import Sequence
from datetime import date, datetime, timedelta, timezone
from pathlib import Path
from typing import Any, Literal

import numpy as np
from pydantic import BaseModel, Field, field_validator
from sgp4.api import Satrec, jday

from qeplar.channel import pass_protocol_stats
from qeplar.models import GroundStation, WeatherProfile
from qeplar.passes import PassWindow, windows_from_scan
from qeplar.propagation import satellite_ecef_array, simulate_pass, topocentric_array


class Satellite(BaseModel):
    """A named satellite with its TLE."""

    name: str = Field(min_length=1)
    tle_line1: str = Field(min_length=10)
    tle_line2: str = Field(min_length=10)

    @field_validator("tle_line1")
    @classmethod
    def _l1(cls, v: str) -> str:
        v = v.strip()
        if not v.startswith("1 "):
            raise ValueError("TLE line 1 must start with '1 '")
        return v

    @field_validator("tle_line2")
    @classmethod
    def _l2(cls, v: str) -> str:
        v = v.strip()
        if not v.startswith("2 "):
            raise ValueError("TLE line 2 must start with '2 '")
        return v

    @property
    def tle(self) -> tuple[str, str]:
        return (self.tle_line1, self.tle_line2)


def parse_tle_catalog(text: str) -> list[Satellite]:
    """Parse a multi-satellite TLE file (2-line or 3-line "name + TLE" format).

    Unnamed satellites take the name ``NORAD <catalog number>``.

    Raises
    ------
    ValueError
        If no complete TLE is found or a line 1 is not followed by its line 2.
    """
    lines = [ln.rstrip() for ln in text.splitlines() if ln.strip()]
    sats: list[Satellite] = []
    i = 0
    pending_name: str | None = None
    while i < len(lines):
        ln = lines[i].strip()
        if ln.startswith("1 ") and len(ln) >= 60:
            if i + 1 >= len(lines) or not lines[i + 1].strip().startswith("2 "):
                raise ValueError(f"TLE line 1 at line {i + 1} is not followed by a line 2")
            name = pending_name or f"NORAD {ln[2:7].strip()}"
            sats.append(Satellite(name=name, tle_line1=ln, tle_line2=lines[i + 1].strip()))
            pending_name = None
            i += 2
            continue
        pending_name = ln[2:].strip() if ln.startswith("0 ") else ln
        i += 1
    if not sats:
        raise ValueError("no TLE found in catalog text")
    return sats


def load_tle_catalog(path: str | Path) -> list[Satellite]:
    """Read a multi-satellite TLE file; see :func:`parse_tle_catalog`."""
    return parse_tle_catalog(Path(path).read_text(encoding="utf-8", errors="replace"))


_MU_EARTH_KM3_S2 = 398600.4418
_R_EQ_KM = 6378.137
_J2 = 1.08262668e-3


def _tle_checksum(line: str) -> int:
    return sum(int(ch) if ch.isdigit() else (1 if ch == "-" else 0) for ch in line[:68]) % 10


def make_tle(
    catalog_number: int,
    epoch_utc: datetime,
    inclination_deg: float,
    raan_deg: float,
    eccentricity: float,
    arg_perigee_deg: float,
    mean_anomaly_deg: float,
    mean_motion_rev_day: float,
    bstar: float = 0.0,
) -> tuple[str, str]:
    """Format orbital elements as a valid two-line element set, checksums included.

    Intended for synthetic constellations and design studies. The elements
    are SGP4 mean elements, so the propagated orbit follows them only to
    SGP4 accuracy.
    """
    if not 0 < catalog_number < 100000:
        raise ValueError("catalog_number must be in 1..99999")
    if not 0.0 <= eccentricity < 1.0:
        raise ValueError("eccentricity must be in [0, 1)")
    if epoch_utc.tzinfo is None:
        epoch_utc = epoch_utc.replace(tzinfo=timezone.utc)
    epoch_utc = epoch_utc.astimezone(timezone.utc)
    start_of_year = datetime(epoch_utc.year, 1, 1, tzinfo=timezone.utc)
    doy = 1.0 + (epoch_utc - start_of_year).total_seconds() / 86400.0
    epoch = f"{epoch_utc.year % 100:02d}{doy:012.8f}"
    if bstar == 0.0:
        bstar_s = " 00000-0"
    else:
        exp = math.floor(math.log10(abs(bstar))) + 1
        mant = round(abs(bstar) / 10.0**exp * 1e5)
        if mant >= 100000:
            mant //= 10
            exp += 1
        bstar_s = f"{'-' if bstar < 0 else ' '}{mant:05d}{'-' if exp < 0 else '+'}{abs(exp):d}"
    intl = f"{epoch_utc.year % 100:02d}{min(catalog_number % 1000, 999):03d}A"
    l1 = f"1 {catalog_number:05d}U {intl:<8} {epoch} {' .00000000':>10} {' 00000-0':>8} {bstar_s:>8} 0  999"
    ecc7 = f"{eccentricity:.7f}"[2:]
    l2 = (f"2 {catalog_number:05d} {inclination_deg % 180.0 if inclination_deg != 180.0 else 180.0:8.4f} "
          f"{raan_deg % 360.0:8.4f} {ecc7} {arg_perigee_deg % 360.0:8.4f} {mean_anomaly_deg % 360.0:8.4f} "
          f"{mean_motion_rev_day:11.8f}{0:5d}")
    return l1 + str(_tle_checksum(l1)), l2 + str(_tle_checksum(l2))


def circular_mean_motion(altitude_km: float) -> float:
    """Keplerian mean motion (rev/day) of a circular orbit at ``altitude_km``."""
    a = _R_EQ_KM + altitude_km
    return math.sqrt(_MU_EARTH_KM3_S2 / a**3) * 86400.0 / (2.0 * math.pi)


def sun_synchronous_inclination_deg(altitude_km: float) -> float:
    """Inclination of a circular sun-synchronous orbit (J2 nodal precession = 360°/yr).

    ``cos i = −Ω̇_ss / (1.5 n J2 (R/a)²)`` (Vallado 2013, §9.6); about 97.4° at 500 km.
    """
    a = _R_EQ_KM + altitude_km
    n = math.sqrt(_MU_EARTH_KM3_S2 / a**3)
    omega_ss = 2.0 * math.pi / (365.2421897 * 86400.0)
    c = -omega_ss / (1.5 * n * _J2 * (_R_EQ_KM / a) ** 2)
    if abs(c) > 1.0:
        raise ValueError("no sun-synchronous circular orbit at this altitude")
    return math.degrees(math.acos(c))


def walker_from_spec(spec: str, epoch_utc: datetime, name_prefix: str = "QSAT") -> list[Satellite]:
    """Walker-delta constellation from ``"T/P/F@ALT_KM[:INC_DEG]"`` (sun-synchronous if INC is omitted).

    Example: ``walker_from_spec("12/3/1@500", t0)`` or ``"24/4/1@550:53"``.
    """
    try:
        tpf, _, rest = spec.partition("@")
        t_s, p_s, f_s = tpf.split("/")
        alt_s, _, inc_s = rest.partition(":")
        alt = float(alt_s)
        inc = float(inc_s) if inc_s else sun_synchronous_inclination_deg(alt)
        return walker_constellation(int(t_s), int(p_s), int(f_s), inc, alt, epoch_utc, name_prefix=name_prefix)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"invalid Walker spec {spec!r} (expected T/P/F@ALT_KM[:INC_DEG]): {exc}") from exc


def walker_constellation(
    total: int,
    planes: int,
    phasing: int,
    inclination_deg: float,
    altitude_km: float,
    epoch_utc: datetime,
    raan0_deg: float = 0.0,
    name_prefix: str = "QSAT",
    first_catalog_number: int = 90001,
) -> list[Satellite]:
    """Walker-delta constellation ``i: t/p/f`` (Walker 1984) as synthetic circular-orbit TLEs.

    Plane ``k`` has RAAN ``Ω₀ + 360°·k/p``. Satellite ``j`` in that plane has
    mean anomaly ``360°·j/(t/p) + 360°·f·k/t``. Satellites are named
    ``{name_prefix}-{k+1}{j+1:02d}`` (for example ``QSAT-101``).
    """
    if total < 1 or planes < 1 or total % planes:
        raise ValueError("total must be a positive multiple of planes")
    if not 0 <= phasing < planes:
        raise ValueError("phasing must be in 0..planes-1")
    per_plane = total // planes
    n = circular_mean_motion(altitude_km)
    sats: list[Satellite] = []
    for k in range(planes):
        for j in range(per_plane):
            num = first_catalog_number + k * per_plane + j
            l1, l2 = make_tle(num, epoch_utc, inclination_deg, raan0_deg + 360.0 * k / planes, 0.0001, 0.0,
                              360.0 * j / per_plane + 360.0 * phasing * k / total, n)
            sats.append(Satellite(name=f"{name_prefix}-{k + 1}{j + 1:02d}", tle_line1=l1, tle_line2=l2))
    return sats


class Contact(BaseModel):
    """One satellite–station pass and its expected key."""

    satellite: str
    station: str
    window: PassWindow
    key_bits: float = Field(ge=0.0, description="Expected secret key from the pass (bits)")
    mean_qber: float = Field(ge=0.0, le=0.5, description="Count-weighted mean QBER (p_err / 2)")
    mean_skr_hz: float = Field(ge=0.0)
    protocol: str
    clear_probability: float = Field(default=1.0, ge=0.0, le=1.0,
                                     description="Probability of a cloud-free night (1 without a cloud model)")
    clear_sky_key_bits: float | None = Field(default=None, ge=0.0,
                                             description="Key before cloud weighting (None without a cloud model)")

    @property
    def start(self) -> datetime:
        return self.window.aos_utc

    @property
    def end(self) -> datetime:
        return self.window.los_utc

    @property
    def duration_s(self) -> float:
        return self.window.duration_s


def _ephemeris(sat: Satrec, start: datetime, offsets: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    jd0, fr0 = jday(start.year, start.month, start.day, start.hour, start.minute,
                    start.second + start.microsecond / 1e6)
    return satellite_ecef_array(sat, np.full(offsets.shape, jd0), fr0 + offsets / 86400.0)


def predict_contacts(
    satellites: Sequence[Satellite],
    stations: Sequence[GroundStation],
    start_time_utc: datetime,
    duration_s: float = 86400.0,
    min_elevation_deg: float = 20.0,
    dark_only: bool = True,
    protocol: Literal["bb84", "decoy", "decoy_finite"] = "decoy",
    step_s: float = 5.0,
    coarse_step_s: float = 30.0,
    source_rate_hz: float = 1.0e8,
    protocol_kwargs: dict[str, Any] | None = None,
    **simulate_kwargs: Any,
) -> list[Contact]:
    """Every pass of every satellite over every station, with its expected key.

    Parameters
    ----------
    dark_only:
        Keep only passes with the sun below −12° throughout (nautical night),
        the usual operating condition for QKD downlinks. With
        ``dark_only=False``, set ``weather=WeatherProfile.AUTO`` so that
        daylight passes get the right background.
    protocol:
        ``"bb84"`` or ``"decoy"`` (asymptotic rates integrated over the pass,
        :func:`qeplar.channel.pass_protocol_stats`) or ``"decoy_finite"``
        (the composable Lim et al. 2014 bound with the pass as one block,
        :func:`qeplar.finite_key.pass_finite_key`).
    step_s:
        Time step of the per-pass simulation.
    protocol_kwargs:
        Extra arguments for the key-rate function.
    **simulate_kwargs:
        Forwarded to :func:`qeplar.propagation.simulate_pass` (telescope,
        weather, sky model and so on). ``min_elevation_deg`` from this
        function's signature is used for both the pass mask and the simulation.

    Returns
    -------
    list[Contact]
        Sorted by start time. Passes with zero key are kept, so the planner
        can show why a station is idle.
    """
    if duration_s <= 0 or coarse_step_s <= 0 or step_s <= 0:
        raise ValueError("duration_s, coarse_step_s and step_s must be positive")
    if protocol not in ("bb84", "decoy", "decoy_finite"):
        raise ValueError(f"unknown protocol {protocol!r} (bb84 | decoy | decoy_finite)")
    if start_time_utc.tzinfo is None:
        start_time_utc = start_time_utc.replace(tzinfo=timezone.utc)
    pk = dict(protocol_kwargs or {})
    simulate_kwargs.setdefault("weather", WeatherProfile.CLEAR_NIGHT)
    n = math.ceil(duration_s / coarse_step_s)
    offsets = np.minimum(np.arange(n + 1) * coarse_step_s, duration_s)
    contacts: list[Contact] = []
    for sat in satellites:
        rec = Satrec.twoline2rv(sat.tle_line1, sat.tle_line2)
        r_ecef, v_ecef = _ephemeris(rec, start_time_utc, offsets)  # shared by all stations
        for st in stations:
            el = topocentric_array(r_ecef, v_ecef, st)["elevation_deg"]
            if not np.any(el > min_elevation_deg):
                continue
            windows = windows_from_scan(rec, st, start_time_utc, offsets, el - min_elevation_deg,
                                        min_elevation_deg, tolerance_s=0.5)
            for w in windows:
                if dark_only and not w.is_dark:
                    continue
                contacts.append(_evaluate_contact(sat, st, w, protocol, step_s, source_rate_hz,
                                                  min_elevation_deg, pk, simulate_kwargs))
    contacts.sort(key=lambda c: (c.start, c.station, c.satellite))
    return contacts


def _evaluate_contact(
    sat: Satellite,
    station: GroundStation,
    window: PassWindow,
    protocol: str,
    step_s: float,
    source_rate_hz: float,
    min_elevation_deg: float,
    protocol_kwargs: dict[str, Any],
    simulate_kwargs: dict[str, Any],
) -> Contact:
    duration = max(window.duration_s, step_s)
    results = simulate_pass(sat.tle, station, duration_s=duration, step_s=step_s,
                            start_time_utc=window.aos_utc, source_rate_hz=source_rate_hz,
                            min_elevation_deg=min_elevation_deg, **simulate_kwargs)
    if not results:
        key = skr = 0.0
        qber = 0.5
    else:
        if protocol == "decoy_finite":
            from qeplar.finite_key import pass_finite_key

            key = float(pass_finite_key(results, pulse_rate_hz=source_rate_hz, **protocol_kwargs).key_length_bits)
            skr = key / duration
        else:
            stats = pass_protocol_stats(results, protocol, source_rate_hz=source_rate_hz, **protocol_kwargs)
            key, skr = float(stats["total_key_bits"]), float(stats["mean_skr_hz"])
        w = np.array([source_rate_hz * r.transmittance_eta + r.background_rate_hz for r in results])
        p = np.array([r.depolarizing_prob for r in results])
        qber = float(np.sum(w * p) / np.sum(w) / 2.0) if np.sum(w) > 0 else 0.5
    return Contact(satellite=sat.name, station=station.name, window=window, key_bits=max(key, 0.0),
                   mean_qber=min(max(qber, 0.0), 0.5), mean_skr_hz=max(skr, 0.0), protocol=protocol)


def _conflicts(a: Contact, b: Contact, setup_s: float, satellite_exclusive: bool) -> bool:
    gap = timedelta(seconds=setup_s)
    if a.station == b.station and a.start < b.end + gap and b.start < a.end + gap:
        return True
    return satellite_exclusive and a.satellite == b.satellite and a.start < b.end and b.start < a.end


def _weighted_interval_schedule(items: list[Contact], setup_s: float) -> list[Contact]:
    """Exact maximum-key subset of non-overlapping contacts at one station (O(n log n))."""
    items = sorted(items, key=lambda c: c.end)
    ends = [c.end + timedelta(seconds=setup_s) for c in items]
    n = len(items)
    best = [0.0] * (n + 1)
    take = [False] * n
    prev = [0] * n
    for j, c in enumerate(items):
        lo, hi = 0, j  # last i < j with ends[i] <= c.start
        while lo < hi:
            mid = (lo + hi) // 2
            if ends[mid] <= c.start:
                lo = mid + 1
            else:
                hi = mid
        prev[j] = lo
        with_c = c.key_bits + best[lo]
        take[j] = with_c > best[j]
        best[j + 1] = with_c if take[j] else best[j]
    chosen: list[Contact] = []
    j = n
    while j > 0:
        if take[j - 1]:
            chosen.append(items[j - 1])
            j = prev[j - 1]
        else:
            j -= 1
    return chosen[::-1]


def _exact_schedule(pool: list[Contact], setup_s: float, satellite_exclusive: bool) -> list[Contact] | None:
    """Maximum-key conflict-free subset by mixed-integer programming (``scipy.optimize.milp``).

    Conflicts form interval graphs (per station, intervals padded by the setup
    time; per satellite, the raw intervals). The maximal cliques of an
    interval graph are the sets of intervals that contain some interval's
    start, so ``Σ_{j∈clique} x_j ≤ 1`` for those cliques is an exact and tight
    formulation. Returns ``None`` if SciPy is unavailable or the solver fails.
    """
    try:
        from scipy.optimize import Bounds, LinearConstraint, milp
        from scipy.sparse import lil_matrix
    except ImportError:  # pragma: no cover - SciPy is optional
        return None
    n = len(pool)
    if n == 0:
        return []
    t0 = min(c.start for c in pool)
    start = np.array([(c.start - t0).total_seconds() for c in pool])
    end = np.array([(c.end - t0).total_seconds() for c in pool])
    rows: list[np.ndarray] = []
    groups: list[tuple[dict[str, list[int]], float]] = []
    by_station: dict[str, list[int]] = defaultdict(list)
    by_sat: dict[str, list[int]] = defaultdict(list)
    for i, c in enumerate(pool):
        by_station[c.station].append(i)
        by_sat[c.satellite].append(i)
    groups.append((by_station, setup_s))
    if satellite_exclusive:
        groups.append((by_sat, 0.0))
    for grp, pad in groups:
        for members in grp.values():
            m = np.array(members)
            for i in m:
                clique = m[(start[m] <= start[i]) & (start[i] < end[m] + pad)]
                if clique.size > 1:
                    rows.append(clique)
    w = np.array([c.key_bits for c in pool])
    if rows:
        a = lil_matrix((len(rows), n))
        for r, cl in enumerate(rows):
            a[r, cl] = 1.0
        cons = [LinearConstraint(a.tocsr(), -np.inf, 1.0)]
    else:
        cons = []
    res = milp(c=-w, constraints=cons, integrality=np.ones(n), bounds=Bounds(0, 1))
    if not res.success or res.x is None:
        return None
    return [pool[i] for i in np.flatnonzero(res.x > 0.5)]


def schedule_contacts(
    contacts: Sequence[Contact],
    setup_time_s: float = 60.0,
    satellite_exclusive: bool = True,
    min_key_bits: float = 0.0,
    method: Literal["auto", "exact", "greedy"] = "auto",
) -> list[Contact]:
    """Choose a conflict-free subset of contacts that maximises the total key.

    Parameters
    ----------
    setup_time_s:
        Minimum gap between two contacts at the same station (slew and
        reacquisition).
    satellite_exclusive:
        A satellite can serve only one station at a time (single optical
        terminal). If ``False``, each station is scheduled independently and
        optimally (weighted interval scheduling). If ``True``, contacts are
        taken greedily in order of decreasing key, skipping any that conflict
        with one already chosen.
    min_key_bits:
        Ignore contacts below this key (for example passes with no key).
    method:
        ``"exact"`` solves the coupled problem to optimality with a MILP
        (needs SciPy ≥ 1.9; see :func:`_exact_schedule`). ``"greedy"`` uses the
        highest-key-first heuristic. ``"auto"`` (default) is exact when SciPy is
        installed and there are at most 3000 contacts, otherwise greedy. Without
        satellite exclusivity, every method is exact (per-station dynamic
        programming).
    """
    if method not in ("auto", "exact", "greedy"):
        raise ValueError("method must be 'auto', 'exact' or 'greedy'")
    if setup_time_s < 0:
        raise ValueError("setup_time_s must be non-negative")
    pool = [c for c in contacts if c.key_bits > min_key_bits or (min_key_bits == 0.0 and c.key_bits > 0.0)]
    if not satellite_exclusive:
        by_station: dict[str, list[Contact]] = defaultdict(list)
        for c in pool:
            by_station[c.station].append(c)
        chosen = [c for items in by_station.values() for c in _weighted_interval_schedule(items, setup_time_s)]
    else:
        exact = None
        if method == "exact" or (method == "auto" and len(pool) <= 3000):
            exact = _exact_schedule(pool, setup_time_s, True)
            if exact is None and method == "exact":
                raise RuntimeError("exact scheduling needs scipy>=1.9 (pip install scipy)")
        if exact is not None:
            return sorted(exact, key=lambda c: (c.start, c.station))
        chosen = []
        for c in sorted(pool, key=lambda c: (-c.key_bits, c.start)):
            if not any(_conflicts(c, d, setup_time_s, True) for d in chosen):
                chosen.append(c)
    return sorted(chosen, key=lambda c: (c.start, c.station))


def daily_key_table(contacts: Sequence[Contact], by: Literal["station", "satellite"] = "station"
                    ) -> dict[date, dict[str, float]]:
    """Key bits per UTC day (date of AOS) and per station or satellite."""
    table: dict[date, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    for c in contacts:
        table[c.start.date()][c.station if by == "station" else c.satellite] += c.key_bits
    return {d: dict(v) for d, v in sorted(table.items())}


def trusted_relay_key(
    contacts: Sequence[Contact],
    station_a: str,
    station_b: str,
    satellite_memory_bits: float = float("inf"),
) -> dict[str, Any]:
    """Key shared by two stations through trusted-node satellites (Micius-style relay).

    A satellite establishes key ``K_A`` with station A on one pass and ``K_B``
    with station B on a later (or earlier) pass. It then broadcasts
    ``K_A ⊕ K_B``, which gives A and B a common key of ``min(K_A, K_B)`` bits
    (Liao et al., PRL 120, 030501, 2018). Per satellite, the contacts are
    replayed in time order: key with each station accumulates in an on-board
    buffer (capped at ``satellite_memory_bits``), and matched amounts are
    released as relayed key immediately.

    Returns the total relayed bits, the bits per satellite, the time series
    ``[(time, cumulative_bits)]``, and the unmatched key left in the buffers.
    """
    if station_a == station_b:
        raise ValueError("station_a and station_b must differ")
    by_sat: dict[str, list[Contact]] = defaultdict(list)
    for c in contacts:
        if c.station in (station_a, station_b):
            by_sat[c.satellite].append(c)
    events: list[tuple[datetime, float]] = []
    per_sat: dict[str, float] = {}
    leftover: dict[str, tuple[float, float]] = {}
    for sat, items in by_sat.items():
        buf = {station_a: 0.0, station_b: 0.0}
        relayed = 0.0
        for c in sorted(items, key=lambda c: c.end):
            buf[c.station] = min(buf[c.station] + c.key_bits, satellite_memory_bits)
            r = min(buf[station_a], buf[station_b])
            if r > 0:
                buf[station_a] -= r
                buf[station_b] -= r
                relayed += r
                events.append((c.end, r))
        per_sat[sat] = relayed
        leftover[sat] = (buf[station_a], buf[station_b])
    events.sort()
    total, series = 0.0, []
    for t, r in events:
        total += r
        series.append((t, total))
    return {"total_bits": total, "per_satellite": per_sat, "cumulative": series, "unmatched": leftover}


def apply_cloud_model(
    contacts: Sequence[Contact],
    stations: Sequence[GroundStation],
    cloud_model: Literal["expected", "sample"] = "expected",
    climatologies: dict[str, Any] | None = None,
    threshold_percent: float = 20.0,
    rng: np.random.Generator | int | None = None,
) -> list[Contact]:
    """Return copies of ``contacts`` with cloud-weighted (or cloud-sampled) keys; see :func:`plan_campaign`."""
    from qeplar.clouds import cloud_climatology, night_of

    if cloud_model not in ("expected", "sample"):
        raise ValueError("cloud_model must be 'expected' or 'sample'")
    climatologies = {k.lower(): v for k, v in (climatologies or {}).items()}
    lon = {st.name: st.longitude_deg for st in stations}
    clim = {st.name: climatologies.get(st.name.lower()) or cloud_climatology(st) for st in stations}
    nights: dict[str, dict[date, bool]] = {}
    if cloud_model == "sample":
        g = rng if isinstance(rng, np.random.Generator) else np.random.default_rng(rng)
        for st in stations:
            ds = {night_of(c.window.tca_utc, lon[st.name]) for c in contacts if c.station == st.name}
            if ds:
                lo, hi = min(ds), max(ds)
                span = [lo + timedelta(days=i) for i in range((hi - lo).days + 1)]
                nights[st.name] = clim[st.name].sample_clear_nights(span, g)
    out = []
    for c in contacts:
        d = night_of(c.window.tca_utc, lon[c.station])
        if cloud_model == "expected":
            p = clim[c.station].clear_probability(d.month, threshold_percent)
        else:
            p = 1.0 if nights[c.station][d] else 0.0
        out.append(c.model_copy(update={"clear_probability": p, "clear_sky_key_bits": c.key_bits,
                                        "key_bits": c.key_bits * p}))
    return out


class CampaignPlan(BaseModel):
    """Result of :func:`plan_campaign`."""

    start_utc: datetime
    duration_s: float
    contacts: list[Contact] = Field(description="All predicted contacts (before conflict resolution)")
    scheduled: list[Contact] = Field(description="Conflict-free schedule")

    @property
    def total_key_bits(self) -> float:
        return float(sum(c.key_bits for c in self.scheduled))

    @property
    def key_by_station(self) -> dict[str, float]:
        out: dict[str, float] = defaultdict(float)
        for c in self.scheduled:
            out[c.station] += c.key_bits
        return dict(out)

    @property
    def key_by_satellite(self) -> dict[str, float]:
        out: dict[str, float] = defaultdict(float)
        for c in self.scheduled:
            out[c.satellite] += c.key_bits
        return dict(out)

    def daily(self, by: Literal["station", "satellite"] = "station") -> dict[date, dict[str, float]]:
        """Key per day of the conflict-free schedule; see :func:`daily_key_table`."""
        return daily_key_table(self.scheduled, by)

    def relay_key(self, station_a: str, station_b: str,
                  satellite_memory_bits: float = float("inf")) -> dict[str, Any]:
        """Trusted-relay key between two stations from the schedule; see :func:`trusted_relay_key`."""
        return trusted_relay_key(self.scheduled, station_a, station_b, satellite_memory_bits)

    def cumulative_key_bits(self) -> list[tuple[datetime, float]]:
        """Running total of scheduled key at each contact's LOS."""
        total = 0.0
        out = []
        for c in sorted(self.scheduled, key=lambda c: c.end):
            total += c.key_bits
            out.append((c.end, total))
        return out


def plan_campaign(
    satellites: Sequence[Satellite],
    stations: Sequence[GroundStation],
    start_time_utc: datetime,
    days: float = 1.0,
    setup_time_s: float = 60.0,
    satellite_exclusive: bool = True,
    schedule_method: Literal["auto", "exact", "greedy"] = "auto",
    cloud_model: Literal["none", "expected", "sample"] = "none",
    cloud_climatologies: dict[str, Any] | None = None,
    cloud_threshold_percent: float = 20.0,
    rng: np.random.Generator | int | None = None,
    **predict_kwargs: Any,
) -> CampaignPlan:
    """Predict, evaluate and schedule all contacts over ``days`` days.

    ``predict_kwargs`` go to :func:`predict_contacts` (mask, protocol,
    ``dark_only``, telescope parameters and so on).

    Clouds (:mod:`qeplar.clouds`):

    * ``"none"`` (default): clear sky everywhere, as before.
    * ``"expected"``: each contact's key is multiplied by the monthly
      probability that the station's night-time cloud cover is at most
      ``cloud_threshold_percent``, so totals are climatological expectations.
    * ``"sample"``: one random weather realisation. Clear and cloudy nights
      are drawn per station from a two-state Markov chain fitted to ERA5. Keys
      on cloudy nights are set to 0, and the scheduler (which has perfect
      knowledge of the weather) skips them. Use several ``rng`` seeds to get
      the spread.

    ``cloud_climatologies`` maps station names (lower case) to
    :class:`~qeplar.clouds.CloudClimatology`. Missing stations use the
    bundled data (built-in stations only).
    """
    if days <= 0:
        raise ValueError("days must be positive")
    if start_time_utc.tzinfo is None:
        start_time_utc = start_time_utc.replace(tzinfo=timezone.utc)
    duration = days * 86400.0
    contacts = predict_contacts(satellites, stations, start_time_utc, duration, **predict_kwargs)
    if cloud_model != "none":
        contacts = apply_cloud_model(contacts, stations, cloud_model, cloud_climatologies,
                                     cloud_threshold_percent, rng)
    scheduled = schedule_contacts(contacts, setup_time_s, satellite_exclusive, method=schedule_method)
    return CampaignPlan(start_utc=start_time_utc, duration_s=duration, contacts=contacts, scheduled=scheduled)


_CSV_FIELDS = ["satellite", "station", "aos_utc", "tca_utc", "los_utc", "duration_s", "max_elevation_deg",
               "sun_elevation_max_deg", "protocol", "key_bits", "mean_skr_hz", "mean_qber", "scheduled"]


def write_contacts_csv(plan: CampaignPlan, path: str | Path) -> Path:
    """Write every predicted contact, with a ``scheduled`` flag, to CSV."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    chosen = {(c.satellite, c.station, c.start) for c in plan.scheduled}
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=_CSV_FIELDS)
        w.writeheader()
        for c in plan.contacts:
            w.writerow({
                "satellite": c.satellite, "station": c.station,
                "aos_utc": c.window.aos_utc.isoformat(), "tca_utc": c.window.tca_utc.isoformat(),
                "los_utc": c.window.los_utc.isoformat(), "duration_s": f"{c.duration_s:.1f}",
                "max_elevation_deg": f"{c.window.max_elevation_deg:.2f}",
                "sun_elevation_max_deg": f"{c.window.sun_elevation_max_deg:.2f}",
                "protocol": c.protocol, "key_bits": f"{c.key_bits:.6g}",
                "mean_skr_hz": f"{c.mean_skr_hz:.6g}", "mean_qber": f"{c.mean_qber:.6g}",
                "scheduled": int((c.satellite, c.station, c.start) in chosen),
            })
    return path
