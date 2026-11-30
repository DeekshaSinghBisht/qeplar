"""Published mission configurations for validation and reproduction.

Currently: the Micius satellite-to-ground decoy-state QKD experiment
(S.-K. Liao et al., "Satellite-to-ground quantum key distribution",
Nature 549, 43–47 (2017); arXiv:1707.00542), Xinglong station, pass of
19 December 2016.

Historical Micius TLEs are not freely redistributable, so
:func:`micius_2016_tle` builds a sun-synchronous orbit (500 km, 97.37°)
whose node and phase are fitted so that the Xinglong pass reproduces the
geometry reported in the paper: culmination near 00:45 local time
(16:45 UTC) with a minimum slant range of 645 km. Only the reported
geometry enters the fit; the measured count rates do not.
"""

from __future__ import annotations

import math
from datetime import datetime, timezone

from orbitq.models import GroundStation, get_builtin_station

__all__ = [
    "MICIUS_2016",
    "MICIUS_2016_FITTED_EXTINCTION",
    "MICIUS_2016_MEASURED",
    "micius_2016_comparison",
    "micius_2016_station",
    "micius_2016_tle",
]

#: Link parameters as published by Liao et al. (2017). ``beam_divergence_urad``
#: is the 1/e² half-angle that gives the quoted 22 dB diffraction loss at
#: 1200 km for the 1 m receiver (the paper quotes "~10 µrad" divergence
#: without specifying the convention; 7.41 µrad half-angle ≈ 8.7 µrad FWHM
#: full angle).
MICIUS_2016: dict[str, float | tuple[float, ...]] = {
    "wavelength_nm": 848.6,
    "pulse_rate_hz": 1.0e8,
    "mu": (0.8, 0.1, 0.0),
    "p": (0.5, 0.25, 0.25),
    "telescope_diameter_m": 1.0,
    "beam_divergence_urad": 7.41,
    "pointing_jitter_urad": 1.2,
    # 16 % telescope + coupling optics × 50 % detector efficiency
    "system_efficiency": 0.16 * 0.5,
    # 4 detectors × < 25 Hz dark counts
    "detector_dark_rate_hz": 100.0,
    "gate_window_s": 2.0e-9,
    "eps_sec": 1.0e-9,
}

#: Values measured by Liao et al. (2017) on the 19 Dec 2016 pass (and, for
#: the peak/1034.7 km entries, on other days in their Extended Data).
MICIUS_2016_MEASURED: dict[str, float] = {
    "duration_s": 273.0,
    "detections": 3_551_136.0,
    "sifted_bits": 1_671_072.0,
    "secure_bits": 300_939.0,
    "min_range_km": 645.0,
    "max_range_km": 1200.0,
    "sifted_rate_at_645km_bps": 12.0e3,
    "sifted_rate_at_1200km_bps": 1.0e3,
    "mean_qber": 0.011,
    "diffraction_loss_1200km_db": 22.0,
}

_EPOCH = datetime(2016, 12, 19, 12, 0, tzinfo=timezone.utc)
_RAAN_DEG = 108.03
_MEAN_ANOMALY_DEG = 312.0
_ALTITUDE_KM = 500.0
_INCLINATION_DEG = 97.37


def micius_2016_station() -> GroundStation:
    """Xinglong Observatory (40°23′45″N, 117°34′39″E, 890 m)."""
    return get_builtin_station("xinglong")


def micius_2016_tle() -> tuple[str, str]:
    """Two-line elements of a Micius-like orbit reproducing the 19 Dec 2016 pass.

    Circular (e = 0.0005) sun-synchronous orbit at 500 km and 97.37°,
    epoch 2016-12-19 12:00 UTC. Over Xinglong it culminates at
    ≈16:44 UTC at 49.6° elevation with a 645 km minimum range.
    """
    from sgp4.api import WGS72, Satrec
    from sgp4.exporter import export_tle

    days_1949 = (_EPOCH - datetime(1949, 12, 31, tzinfo=timezone.utc)).total_seconds() / 86400.0
    a_km = 6378.135 + _ALTITUDE_KM
    n_rad_min = math.sqrt(398600.4418 / a_km**3) * 60.0
    sat = Satrec()
    sat.sgp4init(
        WGS72, "i", 41731, days_1949, 0.0, 0.0, 0.0, 0.0005, math.radians(90.0),
        math.radians(_INCLINATION_DEG), math.radians(_MEAN_ANOMALY_DEG), n_rad_min,
        math.radians(_RAAN_DEG),
    )
    line1, line2 = export_tle(sat)
    return line1, line2


#: Zenith-referenced extinction (per km, exponential layer H = 6 km) fitted to
#: the measured detection total of the 19 Dec 2016 pass: zenith transmittance
#: 0.48 at 848.6 nm. It lumps aerosol extinction with every loss OrbitQ does
#: not model (turbulence-induced coupling loss, residual pointing).
MICIUS_2016_FITTED_EXTINCTION: float = 0.1429


def micius_2016_comparison(
    extinction_per_km: float | None = None,
    intrinsic_error: float = 1.0 / 281.0,
    step_s: float = 1.0,
) -> dict[str, float]:
    """Simulate the 19 Dec 2016 Micius–Xinglong pass and return model predictions.

    Parameters
    ----------
    extinction_per_km:
        ``None`` uses the clear-night default (no fitted parameter). Pass
        :data:`MICIUS_2016_FITTED_EXTINCTION` for the one-parameter fit.
    intrinsic_error:
        Optical error ``e_d``. The default ``1/281`` follows from the
        reported 280:1 polarisation contrast.

    Returns
    -------
    dict
        ``window_s`` (time with range ≤ 1200 km), ``detections``,
        ``sifted_bits``, ``sifted_rate_645_bps``, ``sifted_rate_1200_bps``,
        ``qber``, ``finite_key_bits`` (Lim et al. 2014, key from the X basis
        with ``q_x = 0.5``, ε_sec = 10⁻⁹) and ``asymptotic_key_bits`` (GLLP
        with vacuum + weak decoy bounds, signal pulses in both bases), plus
        ``geometric_loss_1200km_db``.
    """
    from datetime import timedelta

    from orbitq.atmosphere import geometric_transmittance
    from orbitq.channel import _h2, decoy_bb84_parameters
    from orbitq.finite_key import decoy_expected_counts, lim2014_key_length
    from orbitq.models import WeatherProfile
    from orbitq.propagation import simulate_pass

    cfg = MICIUS_2016
    mu: tuple[float, float, float] = cfg["mu"]  # type: ignore[assignment]
    p: tuple[float, float, float] = cfg["p"]  # type: ignore[assignment]
    rep = float(cfg["pulse_rate_hz"])  # type: ignore[arg-type]
    gate = float(cfg["gate_window_s"])  # type: ignore[arg-type]
    mean_photons = sum(k * pk for k, pk in zip(mu, p))
    results = simulate_pass(
        micius_2016_tle(), micius_2016_station(), duration_s=900, step_s=step_s,
        start_time_utc=datetime(2016, 12, 19, 16, 36, tzinfo=timezone.utc),
        wavelength_nm=float(cfg["wavelength_nm"]),  # type: ignore[arg-type]
        telescope_diameter_m=float(cfg["telescope_diameter_m"]),  # type: ignore[arg-type]
        beam_divergence_urad=float(cfg["beam_divergence_urad"]),  # type: ignore[arg-type]
        system_efficiency=float(cfg["system_efficiency"]),  # type: ignore[arg-type]
        pointing_jitter_urad=float(cfg["pointing_jitter_urad"]),  # type: ignore[arg-type]
        detector_dark_rate_hz=float(cfg["detector_dark_rate_hz"]),  # type: ignore[arg-type]
        weather=WeatherProfile.AUTO, extinction_per_km=extinction_per_km,
        source_rate_hz=rep * mean_photons, min_elevation_deg=0.0,
    )
    win = [r for r in results if r.slant_range_km <= MICIUS_2016_MEASURED["max_range_km"]]
    if not win:
        raise RuntimeError("reconstructed pass does not reach 1200 km range")
    pulses = rep * step_s
    eta = [r.transmittance_eta for r in win]
    y0 = [-math.expm1(-r.background_rate_hz * gate) for r in win]
    counts = decoy_expected_counts(eta, [pulses] * len(win), y0, mu, p, 0.5, intrinsic_error)
    fk = lim2014_key_length(counts["n_x"], counts["n_z"], counts["m_z"],  # type: ignore[arg-type]
                            float(sum(counts["m_x"])), mu, p,  # type: ignore[arg-type]
                            float(cfg["eps_sec"]), 1e-15, 1.16,  # type: ignore[arg-type]
                            n_pulses=float(counts["n_pulses"]))  # type: ignore[arg-type]

    def det_rate(i: int) -> float:
        return rep * sum(pk * (1.0 - (1.0 - y0[i]) * math.exp(-eta[i] * k)) for k, pk in zip(mu, p))

    asym = 0.0
    for e, y in zip(eta, y0):
        d = decoy_bb84_parameters(e, y, mu[0], mu[1], intrinsic_error)
        per_pulse = d["Q1_L"] * (1 - _h2(d["e1_U"])) - 1.16 * d["Q_mu"] * _h2(d["E_mu"])
        asym += 0.5 * p[0] * pulses * max(per_pulse, 0.0)
    i_min = min(range(len(win)), key=lambda i: win[i].slant_range_km)
    i_max = max(range(len(win)), key=lambda i: win[i].slant_range_km)
    detections = float(counts["detections_total"])  # type: ignore[arg-type]
    return {
        "window_s": (win[-1].time_utc - win[0].time_utc + timedelta(seconds=step_s)).total_seconds(),
        "min_range_km": win[i_min].slant_range_km,
        "max_elevation_deg": win[i_min].elevation_deg,
        "detections": detections,
        "sifted_bits": 0.5 * detections,
        "sifted_rate_645_bps": 0.5 * det_rate(i_min),
        "sifted_rate_1200_bps": 0.5 * det_rate(i_max),
        "qber": fk.qber_x,
        "finite_key_bits": fk.key_length_bits,
        "asymptotic_key_bits": asym,
        "geometric_loss_1200km_db": -10.0 * math.log10(geometric_transmittance(
            1200.0, float(cfg["telescope_diameter_m"]),  # type: ignore[arg-type]
            float(cfg["beam_divergence_urad"]))),  # type: ignore[arg-type]
    }
