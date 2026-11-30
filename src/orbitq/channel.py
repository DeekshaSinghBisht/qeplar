"""Quantum channel mapping: physical link → qubit noise parameters.

Maps the classical link budget (transmittance, background) to the
quantities quantum protocols actually consume:

* Channel transmittance ``η(t)``
* Background photon rate ``R_bg``
* Equivalent depolarizing probability ``p_err``
* QBER estimate and asymptotic BB84 secret-key rate

References: Vallone et al., Phys. Rev. Lett. 115, 040502 (2015);
Shor & Preskill, Phys. Rev. Lett. 85, 441 (2000).
"""

from __future__ import annotations

import math

import numpy as np

from orbitq.models import BACKGROUND_SCALE, WeatherProfile

# Reference background photon rate (Hz) for a 1 m telescope,
# 50 µrad FOV, 1 nm filter, clear night. Scaled by aperture area,
# solid angle and weather factor in `background_photon_rate`.
_REF_BACKGROUND_HZ = 1000.0
_REF_TELESCOPE_M = 1.0
_REF_FOV_URAD = 50.0
_REF_FILTER_NM = 1.0


def background_photon_rate(
    weather: WeatherProfile = WeatherProfile.CLEAR_NIGHT,
    telescope_diameter_m: float = 1.0,
    field_of_view_urad: float = 50.0,
    filter_bandwidth_nm: float = 1.0,
    detector_dark_rate_hz: float = 100.0,
    elevation_deg: float | None = None,
    background_scale: float | None = None,
) -> float:
    """Background (noise) photon count rate at the detector (Hz).

    Scales the reference night-sky rate by:

    * aperture area ``(D / D_ref)²``
    * field-of-view solid angle ``(Ω / Ω_ref)²`` (small-angle)
    * filter bandwidth ``(Δλ / Δλ_ref)``
    * weather/illumination factor (day ≈ 3×10⁴ × night)

    An optional elevation dependence (brighter near horizon) can be
    enabled via ``elevation_deg``: factor ``1 + 0.5 / max(sin(el), 0.1)``.

    ``background_scale`` overrides the weather illumination factor —
    used with :attr:`WeatherProfile.AUTO` to apply the sun-dependent
    value from :func:`orbitq.solar.sky_background_scale`.
    """
    scale = BACKGROUND_SCALE[weather] if background_scale is None else float(background_scale)
    if scale < 0:
        raise ValueError("background_scale must be non-negative")
    area_factor = (telescope_diameter_m / _REF_TELESCOPE_M) ** 2
    fov_factor = (field_of_view_urad / _REF_FOV_URAD) ** 2
    bw_factor = filter_bandwidth_nm / _REF_FILTER_NM
    elev_factor = 1.0
    if elevation_deg is not None and elevation_deg > 0:
        elev_factor = 1.0 + 0.5 / max(math.sin(math.radians(elevation_deg)), 0.1)
    r_sky = _REF_BACKGROUND_HZ * scale * area_factor * fov_factor * bw_factor * elev_factor
    return float(r_sky + detector_dark_rate_hz)


def depolarizing_probability(
    transmittance_eta: float | np.ndarray,
    source_rate_hz: float = 1.0e8,
    background_rate_hz: float = 1000.0,
    intrinsic_error: float = 0.0,
) -> float | np.ndarray:
    """Equivalent depolarizing probability for the quantum channel.

    Model: signal counts ``S = R_src · η`` compete with background
    counts ``B = R_bg``. A background count randomises the qubit
    (depolarizing), so

    ``p_err = B / (S + B) + intrinsic_error`` (clipped to [0, 1]).

    At high transmittance p_err → intrinsic error; in deep loss
    p_err → 1 (fully depolarized).
    """
    eta = np.asarray(transmittance_eta, dtype=float)
    signal = source_rate_hz * eta
    p = background_rate_hz / np.maximum(signal + background_rate_hz, 1e-300)
    p = p + intrinsic_error
    p = np.clip(p, 0.0, 1.0)
    if np.ndim(transmittance_eta) == 0:
        return float(p)
    return p


def qber_estimate(
    transmittance_eta: float | np.ndarray,
    source_rate_hz: float = 1.0e8,
    background_rate_hz: float = 1000.0,
    intrinsic_error: float = 0.0,
) -> float | np.ndarray:
    """Quantum bit error rate (QBER) estimate.

    For a depolarizing channel with probability ``p``, the QBER is
    ``QBER = p / 2 + intrinsic_error`` (a depolarized qubit is wrong
    half the time). This is the standard first-order mapping used
    for link-level SKR estimates.
    """
    p = np.asarray(
        depolarizing_probability(
            transmittance_eta, source_rate_hz, background_rate_hz, intrinsic_error
        ),
        dtype=float,
    )
    qber = p / 2.0 + intrinsic_error
    qber = np.clip(qber, 0.0, 0.5)
    if np.ndim(transmittance_eta) == 0:
        return float(qber)
    return qber


def _binary_entropy(x: float) -> float:
    """Binary Shannon entropy h₂(x) in bits (0 for x outside (0,1))."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


def bb84_secret_key_rate(
    transmittance_eta: float | np.ndarray,
    source_rate_hz: float = 1.0e8,
    background_rate_hz: float = 1000.0,
    intrinsic_error: float = 0.0,
    reconciliation_efficiency: float = 1.1,
    sifting_factor: float = 0.5,
) -> float | np.ndarray:
    """Asymptotic BB84 secret-key rate (bits/s), Shor–Preskill formula.

    ``SKR = R_src · η · s · [1 − f·h₂(QBER) − h₂(QBER)]``

    with sifting factor ``s = 1/2`` for standard BB84, error-correction
    efficiency ``f ≈ 1.1``, and QBER from :func:`qber_estimate`.
    Returns 0 when QBER ≥ 11% (the Shor–Preskill security threshold
    for the asymptotic formula with f = 1; with f > 1 the effective
    threshold is slightly lower, handled naturally by the formula).
    """
    eta = np.asarray(transmittance_eta, dtype=float)
    qber = np.asarray(
        qber_estimate(transmittance_eta, source_rate_hz, background_rate_hz, intrinsic_error),
        dtype=float,
    )
    # Vectorised entropy
    q = np.clip(qber, 1e-12, 1.0 - 1e-12)
    h2 = -q * np.log2(q) - (1.0 - q) * np.log2(1.0 - q)
    skr = source_rate_hz * eta * sifting_factor * (
        1.0 - reconciliation_efficiency * h2 - h2
    )
    skr = np.where(qber >= 0.11, 0.0, skr)
    skr = np.maximum(skr, 0.0)
    if np.ndim(transmittance_eta) == 0:
        return float(skr)
    return skr


#: Gauss–Hermite order used for log-normal fading averages.
_GH_ORDER = 48
_GH_X, _GH_W = np.polynomial.hermite.hermgauss(_GH_ORDER)


def lognormal_fading_samples(
    eta_mean: float, scintillation_idx: float
) -> tuple[np.ndarray, np.ndarray]:
    """Quadrature nodes/weights for a log-normal fading transmittance.

    Weak-turbulence scintillation is modelled as a log-normal
    probability distribution of transmittance (PDT) with mean
    ``eta_mean`` and normalised variance ``sigma_I^2``:

    ``ln eta ~ N(mu, s^2)``, ``s^2 = ln(1 + sigma_I^2)``,
    ``mu = ln(eta_mean) - s^2/2``  (so that ``E[eta] = eta_mean``).

    Returns ``(eta_nodes, weights)`` with weights summing to 1. Nodes
    are clipped to ``[0, 1]``.
    """
    if eta_mean <= 0.0:
        return np.array([0.0]), np.array([1.0])
    s2 = math.log1p(max(scintillation_idx, 0.0))
    if s2 <= 0.0:
        return np.array([min(eta_mean, 1.0)]), np.array([1.0])
    s = math.sqrt(s2)
    mu = math.log(eta_mean) - s2 / 2.0
    nodes = np.exp(mu + math.sqrt(2.0) * s * _GH_X)
    weights = _GH_W / math.sqrt(math.pi)
    return np.clip(nodes, 0.0, 1.0), weights


def bb84_secret_key_rate_fading(
    eta_mean: float,
    scintillation_idx: float,
    source_rate_hz: float = 1.0e8,
    background_rate_hz: float = 1000.0,
    intrinsic_error: float = 0.0,
    reconciliation_efficiency: float = 1.1,
) -> float:
    """BB84 secret-key rate averaged over log-normal turbulence fading.

    ``<SKR> = E_eta[ SKR(eta) ]`` with eta drawn from the log-normal
    PDT of :func:`lognormal_fading_samples` (evaluated by 48-point
    Gauss–Hermite quadrature). Because SKR(eta) is non-linear — and is
    clipped to zero above the QBER threshold — fading changes the
    expected key rate even though the mean transmittance is unchanged
    (Vasylyev, Semenov & Vogel, PRL 117, 090501 (2016)). Reduces
    exactly to :func:`bb84_secret_key_rate` for ``sigma_I^2 = 0``.
    """
    nodes, weights = lognormal_fading_samples(eta_mean, scintillation_idx)
    rates = np.array(
        [
            bb84_secret_key_rate(
                float(e), source_rate_hz, background_rate_hz,
                intrinsic_error=intrinsic_error,
                reconciliation_efficiency=reconciliation_efficiency,
            )
            for e in nodes
        ]
    )
    return float(np.sum(weights * rates))


def pass_average_skr(
    results: list,
    source_rate_hz: float = 1.0e8,
    reconciliation_efficiency: float = 1.1,
    fading: bool = False,
) -> dict:
    """Aggregate SKR statistics over a simulated pass.

    Returns mean/max SKR, total key bits (SKR integrated over the
    pass duration assuming uniform steps), and the fraction of the
    pass with positive key rate. With ``fading=True`` each step's SKR
    is averaged over log-normal scintillation using the step's
    ``scintillation_index`` (:func:`bb84_secret_key_rate_fading`).
    """
    if not results:
        return {"mean_skr_hz": 0.0, "max_skr_hz": 0.0, "total_key_bits": 0.0,
                "positive_fraction": 0.0, "n_steps": 0}
    etas = np.array([r.transmittance_eta for r in results], dtype=float)
    bgs = np.array([r.background_rate_hz for r in results], dtype=float)
    # Per-step SKR (background varies per step in general)
    if fading:
        sigmas = [float(getattr(r, "scintillation_index", 0.0) or 0.0) for r in results]
        skrs = np.array(
            [
                bb84_secret_key_rate_fading(
                    e, sg, source_rate_hz, b, reconciliation_efficiency=reconciliation_efficiency
                )
                for e, b, sg in zip(etas, bgs, sigmas)
            ],
            dtype=float,
        )
    else:
        skrs = np.array(
            [
                bb84_secret_key_rate(
                    e, source_rate_hz, b, reconciliation_efficiency=reconciliation_efficiency
                )
                for e, b in zip(etas, bgs)
            ],
            dtype=float,
        )
    # Infer step duration from timestamps
    if len(results) >= 2:
        dt_s = (results[1].time_utc - results[0].time_utc).total_seconds()
    else:
        dt_s = 1.0
    total_bits = float(np.sum(skrs) * dt_s)
    return {
        "mean_skr_hz": float(np.mean(skrs)),
        "max_skr_hz": float(np.max(skrs)),
        "total_key_bits": total_bits,
        "positive_fraction": float(np.mean(skrs > 0.0)),
        "n_steps": len(results),
    }
