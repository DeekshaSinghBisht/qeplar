"""Uplinks (ground → satellite) and inter-satellite links (ISL).

Uplink
------
In an uplink the turbulence sits right after the transmitter, so it
*spreads and steers the beam* over the whole path (the "shower-curtain"
effect). This costs 10–20 dB more than a downlink with the same hardware.
The long-term (time-averaged) beam radius at range ``L`` is (Yura 1973;
Andrews & Phillips 2005, §12):

``W_LT² = (θ L)² + 2 (2 L / (k ρ₀))²``,  ``ρ₀ = r₀ / 2.1``

Here ``θ`` is the 1/e² half-angle divergence of the transmitter (as in the
downlink model), ``k = 2π/λ``, and ``r₀`` is the slant-path Fried parameter
at the transmitter site (:func:`qeplar.turbulence.fried_parameter_site`).
The second term contains both beam wander and short-term spreading. The
satellite aperture of radius ``a`` then collects
``η_geo = 1 − exp(−2a²/W_LT²)``. On top of this come the residual pointing
loss of the ground terminal (:func:`qeplar.atmosphere.pointing_loss_factor`),
Beer–Lambert extinction and the system efficiency.

:func:`micius_uplink_check` compares this with the Micius teleportation
uplink from Ngari (Ren et al. 2017): 41 dB at 500 km and 52 dB at 1400 km.

Inter-satellite links
---------------------
Vacuum propagation means pure diffraction plus pointing. With a given
divergence, ``η = (1 − exp(−2a²/(θL)²)) · θ²/(θ² + 4σ²) · η_sys``. For a
diffraction-limited transmitter of diameter ``D_t`` (Gaussian with optimal
truncation ``w₀ = 0.892 D_t/2``, :func:`diffraction_limited_divergence_urad`),
the far-field collection is ``0.8145 · (π D_t D_r / 4λL)²``, which is 81.45 % of
the uniform-aperture Friis value (Klein & Degnan 1974), saturating to 1 in
the near field.
:func:`isl_geometry` propagates two TLEs with SGP4 and flags when the line of
sight grazes below ``min_grazing_altitude_km`` (atmosphere or Earth
blocking the path).
"""

from __future__ import annotations

import math
from datetime import datetime, timezone
from typing import Any

import numpy as np
from sgp4.api import Satrec, jday

from qeplar.atmosphere import beer_lambert_transmittance, pointing_loss_factor
from qeplar.channel import depolarizing_probability
from qeplar.models import EXTINCTION_PER_KM, GroundStation, WeatherProfile
from qeplar.propagation import PassArrays, parse_tle, simulate_pass_arrays
from qeplar.turbulence import fried_parameter_site

_R_EARTH_KM = 6371.0


def diffraction_limited_divergence_urad(tx_diameter_m: float, wavelength_nm: float = 810.0) -> float:
    """1/e² half-angle divergence (µrad) of a Gaussian beam optimally truncated by a ``tx_diameter_m`` aperture."""
    if tx_diameter_m <= 0:
        raise ValueError("tx_diameter_m must be positive")
    w0 = 0.892 * tx_diameter_m / 2.0
    return wavelength_nm * 1e-9 / (math.pi * w0) * 1e6


def uplink_long_term_beam_radius_m(
    slant_range_km: float | np.ndarray,
    elevation_deg: float | np.ndarray,
    divergence_urad: float = 14.0,
    wavelength_nm: float = 780.0,
    station_altitude_m: float = 0.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
    turbulence: bool = True,
) -> float | np.ndarray:
    """Long-term 1/e² beam radius (m) at the satellite (see the module docstring)."""
    rng_m = np.asarray(slant_range_km, dtype=float) * 1e3
    w2 = (divergence_urad * 1e-6 * rng_m) ** 2
    if turbulence:
        r0 = np.asarray(fried_parameter_site(elevation_deg, wavelength_nm, station_altitude_m, cn2_ground,
                                             wind_rms_ms), dtype=float)
        k = 2.0 * math.pi / (wavelength_nm * 1e-9)
        rho0 = np.where(r0 > 0, r0 / 2.1, np.nan)
        w2 = w2 + 2.0 * (2.0 * rng_m / (k * rho0)) ** 2
    w = np.sqrt(w2)
    return float(w) if np.ndim(w) == 0 else w


def uplink_transmittance(
    slant_range_km: float | np.ndarray,
    elevation_deg: float | np.ndarray,
    divergence_urad: float = 14.0,
    rx_diameter_m: float = 0.3,
    wavelength_nm: float = 780.0,
    station_altitude_m: float = 0.0,
    extinction_per_km: float = 0.02,
    pointing_jitter_urad: float = 0.0,
    system_efficiency: float = 1.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
    turbulence: bool = True,
) -> dict[str, Any]:
    """Uplink channel budget: geometric (incl. turbulence), atmospheric, pointing and total transmittance.

    Returns arrays (or floats) ``geometric``, ``atmospheric``, ``pointing``,
    ``total``, ``beam_radius_m`` and ``loss_db``. ``pointing_jitter_urad`` is
    the residual RMS per-axis pointing error of the ground terminal, applied
    relative to the turbulence-broadened divergence.
    """
    el = np.asarray(elevation_deg, dtype=float)
    rng = np.asarray(slant_range_km, dtype=float)
    w = np.asarray(uplink_long_term_beam_radius_m(rng, el, divergence_urad, wavelength_nm, station_altitude_m,
                                                  cn2_ground, wind_rms_ms, turbulence))
    a = rx_diameter_m / 2.0
    geo = np.where(np.isfinite(w) & (el > 0), 1.0 - np.exp(-2.0 * a * a / np.where(w > 0, w, np.inf) ** 2), 0.0)
    atm = np.asarray(beer_lambert_transmittance(rng, el, extinction_per_km=extinction_per_km,
                                                station_altitude_m=station_altitude_m), dtype=float)
    theta_eff = np.where(rng > 0, w / np.maximum(rng * 1e3, 1e-9) * 1e6, divergence_urad)
    pt = np.array([pointing_loss_factor(float(t), pointing_jitter_urad) for t in np.atleast_1d(theta_eff)])
    pt = pt.reshape(np.shape(theta_eff))
    total = geo * atm * pt * system_efficiency
    with np.errstate(divide="ignore"):
        loss = -10.0 * np.log10(np.maximum(total, 1e-300))
    out = {"geometric": geo, "atmospheric": atm, "pointing": pt, "total": total, "beam_radius_m": w,
           "loss_db": loss}
    if np.ndim(slant_range_km) == 0 and np.ndim(elevation_deg) == 0:
        return {k: float(v) for k, v in out.items()}
    return out


def simulate_uplink_arrays(
    tle_lines: tuple[str, str] | str,
    station: GroundStation,
    duration_s: float = 600.0,
    step_s: float = 10.0,
    start_time_utc: datetime | None = None,
    wavelength_nm: float = 780.0,
    divergence_urad: float = 14.0,
    rx_diameter_m: float = 0.3,
    system_efficiency: float = 0.13,
    weather: WeatherProfile = WeatherProfile.CLEAR_NIGHT,
    extinction_per_km: float | None = None,
    pointing_jitter_urad: float = 0.0,
    source_rate_hz: float = 1.0e8,
    background_rate_hz: float = 500.0,
    min_elevation_deg: float = 10.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> PassArrays:
    """Simulate a ground → satellite pass. Same geometry as the downlink, with the uplink channel.

    The result is a :class:`~qeplar.propagation.PassArrays`, so every
    downstream tool (protocols, finite key, exporters) works unchanged.
    ``background_rate_hz`` is the count rate of the *satellite* detector:
    dark counts plus Earthshine and city light in its field of view (a few
    hundred Hz at night for a narrow-FOV receiver). ``system_efficiency``
    defaults to 0.13 (−9 dB), the antenna (1.5 dB) and coupling/detection
    (7.5 dB) budget of the Micius uplink.
    """
    ext = EXTINCTION_PER_KM[weather] if extinction_per_km is None else extinction_per_km
    geo = simulate_pass_arrays(tle_lines, station, duration_s=duration_s, step_s=step_s,
                               start_time_utc=start_time_utc, wavelength_nm=wavelength_nm,
                               min_elevation_deg=min_elevation_deg, weather=weather, extinction_per_km=ext,
                               cn2_ground=cn2_ground, wind_rms_ms=wind_rms_ms)
    if len(geo) == 0:
        return geo
    b = uplink_transmittance(geo.slant_range_km, geo.elevation_deg, divergence_urad, rx_diameter_m, wavelength_nm,
                             station.altitude_m, ext, pointing_jitter_urad, system_efficiency, cn2_ground,
                             wind_rms_ms)
    geo.transmittance_eta = np.asarray(b["total"], dtype=float)
    geo.geometric_transmittance = np.asarray(b["geometric"], dtype=float) * np.asarray(b["pointing"], dtype=float)
    geo.atmospheric_transmittance = np.asarray(b["atmospheric"], dtype=float)
    geo.background_rate_hz = np.full(len(geo), float(background_rate_hz))
    geo.depolarizing_prob = np.asarray(depolarizing_probability(geo.transmittance_eta, source_rate_hz,
                                                                geo.background_rate_hz), dtype=float)
    geo.coupling_efficiency = np.ones(len(geo))
    geo.scintillation_index = np.zeros(len(geo))  # long-term average; uplink fading is not modelled per step
    return geo


#: Micius ground-to-satellite teleportation uplink from Ngari (Ren et al.,
#: Nature 549, 70, 2017; transmitter details in Yong et al., arXiv:1912.06317):
#: 130 mm transmitter, 14 µrad locally tested divergence, 780 nm, 300 mm
#: satellite receiver, ground tracking error < 3 µrad. System losses of 1.5 dB
#: (antenna) + 7.5 dB (coupling and detection) are from the published budget.
#: Measured channel loss is 52 dB at 1400 km (elevation 14.5°) and 41 dB at
#: 500 km (76.0°).
MICIUS_UPLINK: dict[str, Any] = {
    "station": "ngari", "wavelength_nm": 780.0, "divergence_urad": 14.0, "rx_diameter_m": 0.30,
    "tx_diameter_m": 0.13, "pointing_jitter_urad": 3.0, "system_loss_db": 9.0,
    "points": ((1400.0, 14.5, 52.0), (500.0, 76.0, 41.0)),
    "published_budget_db": (51.9, 42.4),
}


def micius_uplink_check(pointing_jitter_urad: float | None = None) -> dict[str, Any]:
    """Predict the Micius uplink loss at the published range/elevation end points. Nothing is fitted.

    Returns the model loss with and without turbulence, the measured loss,
    and the published (diffraction-only) budget.
    """
    m = MICIUS_UPLINK
    from qeplar.models import get_builtin_station

    st = get_builtin_station(m["station"])
    jit = m["pointing_jitter_urad"] if pointing_jitter_urad is None else pointing_jitter_urad
    eff = 10.0 ** (-m["system_loss_db"] / 10.0)
    rows = []
    for (rng, el, meas), budget in zip(m["points"], m["published_budget_db"]):
        kw = {"divergence_urad": m["divergence_urad"], "rx_diameter_m": m["rx_diameter_m"],
              "wavelength_nm": m["wavelength_nm"], "station_altitude_m": st.altitude_m,
              "extinction_per_km": EXTINCTION_PER_KM[WeatherProfile.CLEAR_NIGHT],
              "pointing_jitter_urad": jit, "system_efficiency": eff}
        full = uplink_transmittance(rng, el, **kw)
        noturb = uplink_transmittance(rng, el, turbulence=False, **kw)
        rows.append({"range_km": rng, "elevation_deg": el, "measured_db": meas, "published_budget_db": budget,
                     "model_db": full["loss_db"], "model_no_turbulence_db": noturb["loss_db"],
                     "beam_radius_m": full["beam_radius_m"],
                     "r0_m": float(fried_parameter_site(el, m["wavelength_nm"], st.altitude_m))})
    return {"rows": rows, "rms_db": math.sqrt(sum((r["model_db"] - r["measured_db"]) ** 2 for r in rows) / len(rows))}


# ---------------------------------------------------------------------------
# Inter-satellite links
# ---------------------------------------------------------------------------


def isl_transmittance(
    range_km: float | np.ndarray,
    divergence_urad: float | None = None,
    tx_diameter_m: float = 0.1,
    rx_diameter_m: float = 0.1,
    wavelength_nm: float = 810.0,
    pointing_jitter_urad: float = 0.0,
    system_efficiency: float = 1.0,
) -> float | np.ndarray:
    """Vacuum link transmittance. ``divergence_urad=None`` means diffraction-limited from ``tx_diameter_m``."""
    rng_m = np.maximum(np.asarray(range_km, dtype=float) * 1e3, 1e-9)
    a = rx_diameter_m / 2.0
    if divergence_urad is None:
        th = diffraction_limited_divergence_urad(tx_diameter_m, wavelength_nm)
        x = 0.8145 * (math.pi * tx_diameter_m * rx_diameter_m / (4.0 * wavelength_nm * 1e-9 * rng_m)) ** 2
    else:
        th = divergence_urad
        x = 2.0 * a * a / (th * 1e-6 * rng_m) ** 2
    eta = (1.0 - np.exp(-x)) * pointing_loss_factor(th, pointing_jitter_urad)
    eta = eta * system_efficiency
    return float(eta) if np.ndim(eta) == 0 else eta


def _teme_positions(line1: str, line2: str, start: datetime, offsets: np.ndarray) -> np.ndarray:
    sat = Satrec.twoline2rv(line1, line2)
    jd0, fr0 = jday(start.year, start.month, start.day, start.hour, start.minute,
                    start.second + start.microsecond / 1e6)
    err, r, _ = sat.sgp4_array(np.full(offsets.shape, jd0), fr0 + offsets / 86400.0)
    if np.any(err != 0):
        raise RuntimeError(f"SGP4 propagation failed with error code {int(err[np.flatnonzero(err)[0]])}")
    return np.asarray(r)


def isl_geometry(
    tle_a: tuple[str, str] | str,
    tle_b: tuple[str, str] | str,
    start_time_utc: datetime,
    duration_s: float = 5400.0,
    step_s: float = 10.0,
    min_grazing_altitude_km: float = 100.0,
) -> dict[str, np.ndarray]:
    """Range, range rate and line-of-sight visibility between two satellites.

    ``grazing_altitude_km`` is the lowest altitude along the straight segment
    between the satellites. The link is ``visible`` when that altitude is
    above ``min_grazing_altitude_km`` (default 100 km, above the
    turbulent and absorbing atmosphere).
    """
    if start_time_utc.tzinfo is None:
        start_time_utc = start_time_utc.replace(tzinfo=timezone.utc)
    la = parse_tle(tle_a) if isinstance(tle_a, str) else tle_a
    lb = parse_tle(tle_b) if isinstance(tle_b, str) else tle_b
    t = np.arange(0.0, duration_s + 1e-9, step_s)
    ra = _teme_positions(la[0].strip(), la[1].strip(), start_time_utc, t)
    rb = _teme_positions(lb[0].strip(), lb[1].strip(), start_time_utc, t)
    d = rb - ra
    rng = np.linalg.norm(d, axis=1)
    # closest approach of the segment ra + s d (0 ≤ s ≤ 1) to the Earth's centre
    s = np.clip(-np.sum(ra * d, axis=1) / np.maximum(rng**2, 1e-12), 0.0, 1.0)
    closest = np.linalg.norm(ra + s[:, None] * d, axis=1)
    graze = closest - _R_EARTH_KM
    rr = np.gradient(rng, step_s) if len(t) > 1 else np.zeros_like(rng)
    return {"offset_s": t, "range_km": rng, "range_rate_km_s": rr, "grazing_altitude_km": graze,
            "visible": graze >= min_grazing_altitude_km}


def simulate_isl(
    tle_a: tuple[str, str] | str,
    tle_b: tuple[str, str] | str,
    start_time_utc: datetime,
    duration_s: float = 5400.0,
    step_s: float = 10.0,
    divergence_urad: float | None = None,
    tx_diameter_m: float = 0.1,
    rx_diameter_m: float = 0.1,
    wavelength_nm: float = 810.0,
    pointing_jitter_urad: float = 0.5,
    system_efficiency: float = 0.5,
    source_rate_hz: float = 1.0e8,
    background_rate_hz: float = 100.0,
    protocol: str = "decoy",
    min_grazing_altitude_km: float = 100.0,
) -> dict[str, Any]:
    """Inter-satellite QKD over time: geometry, transmittance, key rate and total key.

    ``background_rate_hz`` is the detector dark count rate plus stray light,
    which is small in space unless the sun or the sunlit Earth is in the
    field of view. Rates are zero when the line of sight is blocked.
    """
    from qeplar.channel import bb84_secret_key_rate, decoy_bb84_key_rate

    g = isl_geometry(tle_a, tle_b, start_time_utc, duration_s, step_s, min_grazing_altitude_km)
    eta = np.asarray(isl_transmittance(g["range_km"], divergence_urad, tx_diameter_m, rx_diameter_m, wavelength_nm,
                                       pointing_jitter_urad, system_efficiency), dtype=float)
    eta = np.where(g["visible"], eta, 0.0)
    if protocol == "decoy":
        skr = np.array([decoy_bb84_key_rate(e, source_rate_hz, background_rate_hz) if e > 0 else 0.0 for e in eta])
    elif protocol == "bb84":
        skr = np.array([float(bb84_secret_key_rate(e, source_rate_hz, background_rate_hz)) if e > 0 else 0.0
                        for e in eta])
    else:
        raise ValueError("protocol must be 'decoy' or 'bb84'")
    return {**g, "transmittance_eta": eta, "loss_db": -10.0 * np.log10(np.maximum(eta, 1e-300)),
            "skr_hz": skr, "total_key_bits": float(np.sum(skr) * step_s),
            "visible_fraction": float(np.mean(g["visible"]))}
