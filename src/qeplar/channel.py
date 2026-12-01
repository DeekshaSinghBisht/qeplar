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
from typing import Any

import numpy as np

from qeplar.models import BACKGROUND_SCALE, WeatherProfile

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
    value from :func:`qeplar.solar.sky_background_scale`.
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
    background_rate_hz: float | np.ndarray = 1000.0,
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


# ---------------------------------------------------------------------------
# Decoy-state BB84 (weak coherent pulses)
# ---------------------------------------------------------------------------

def _h2(x: float) -> float:
    """Binary entropy, safe at the boundaries."""
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return float(-x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x))


def background_yield_per_pulse(
    background_rate_hz: float, pulse_rate_hz: float, gate_window_s: float | None = None
) -> float:
    """Background click probability per pulse slot, ``Y0 = 1 − exp(−R_bg·τ)``.

    ``τ`` defaults to the full pulse period ``1/pulse_rate``, matching the
    ungated assumption of :func:`depolarizing_probability`. Pass a detector
    gate (e.g. 1 ns) to model time-filtered receivers.
    """
    tau = (1.0 / pulse_rate_hz) if gate_window_s is None else gate_window_s
    return float(-math.expm1(-max(background_rate_hz, 0.0) * tau))


def decoy_bb84_parameters(
    transmittance_eta: float,
    background_yield: float,
    mu: float = 0.5,
    nu: float = 0.1,
    intrinsic_error: float = 0.0,
) -> dict[str, float]:
    """Simulated observables and single-photon bounds for vacuum + weak decoy BB84.

    Follows Ma, Qi, Zhao & Lo, PRA 72, 012326 (2005). For intensity
    ``λ ∈ {μ, ν}`` the expected gain and error are

    ``Q_λ = Y0 + 1 − e^{−ηλ}``,  ``E_λ Q_λ = Y0/2 + e_d (1 − e^{−ηλ})``,

    and the vacuum + weak-decoy bounds are

    ``Y1 ≥ μ/(μν − ν²) [Q_ν e^ν − Q_μ e^μ ν²/μ² − (μ² − ν²)/μ² · Y0]``,
    ``e1 ≤ (E_ν Q_ν e^ν − Y0/2) / (Y1 ν)``,  ``Q1 = Y1 μ e^{−μ}``.
    """
    if not 0.0 < nu < mu:
        raise ValueError("decoy intensities must satisfy 0 < nu < mu")
    eta = min(max(transmittance_eta, 0.0), 1.0)
    y0 = min(max(background_yield, 0.0), 1.0)
    e_d = intrinsic_error

    def gain(lam: float) -> float:
        return y0 + 1.0 - math.exp(-eta * lam)

    def err_gain(lam: float) -> float:
        return 0.5 * y0 + e_d * (1.0 - math.exp(-eta * lam))

    q_mu, q_nu = gain(mu), gain(nu)
    e_mu = err_gain(mu) / q_mu if q_mu > 0 else 0.5
    e_nu = err_gain(nu) / q_nu if q_nu > 0 else 0.5
    out = decoy_bounds_from_observed(q_mu, q_nu, e_mu, e_nu, y0, mu, nu)
    return {"Q_mu": q_mu, "E_mu": e_mu, "Q_nu": q_nu, "Y0": y0,
            "Y1_L": out["Y1_L"], "e1_U": out["e1_U"], "Q1_L": out["Q1_L"]}


def decoy_bounds_from_observed(
    q_mu: float,
    q_nu: float,
    e_mu: float,
    e_nu: float,
    y0: float,
    mu: float = 0.8,
    nu: float = 0.1,
    e0: float = 0.5,
) -> dict[str, float]:
    """Single-photon bounds from *measured* decoy-state gains and error rates.

    Same vacuum + weak-decoy estimators as :func:`decoy_bb84_parameters`
    (Ma et al. 2005), but fed with observed ``Q_μ, Q_ν, E_μ, E_ν, Y0``. Use it
    to re-analyse published experimental data (e.g. Micius, Extended Data
    Table 4 of Liao et al. 2017).
    """
    if not 0.0 < nu < mu:
        raise ValueError("decoy intensities must satisfy 0 < nu < mu")
    y1_l = mu / (mu * nu - nu**2) * (
        q_nu * math.exp(nu) - q_mu * math.exp(mu) * nu**2 / mu**2 - (mu**2 - nu**2) / mu**2 * y0
    )
    y1_l = max(y1_l, 0.0)
    if y1_l > 0:
        e1_u = min(max((e_nu * q_nu * math.exp(nu) - e0 * y0) / (y1_l * nu), 0.0), 0.5)
    else:
        e1_u = 0.5
    return {"Y1_L": y1_l, "e1_U": e1_u, "Q1_L": y1_l * mu * math.exp(-mu)}


def decoy_key_rate_from_observed(
    q_mu: float,
    q_nu: float,
    e_mu: float,
    e_nu: float,
    y0: float,
    mu: float = 0.8,
    nu: float = 0.1,
    f_ec: float = 1.16,
    sifting: float = 1.0,
) -> float:
    """GLLP key per signal pulse from measured gains:
    ``R = q [Q1 (1 − h(e1)) − f Q_μ h(E_μ)]`` (``q`` = ``sifting``), clipped at 0."""
    b = decoy_bounds_from_observed(q_mu, q_nu, e_mu, e_nu, y0, mu, nu)
    r = b["Q1_L"] * (1.0 - _h2(b["e1_U"])) - f_ec * q_mu * _h2(e_mu)
    return max(sifting * r, 0.0)


def decoy_bb84_key_rate(
    transmittance_eta: float,
    pulse_rate_hz: float = 1.0e8,
    background_rate_hz: float = 1000.0,
    mu: float = 0.5,
    nu: float = 0.1,
    intrinsic_error: float = 0.0,
    reconciliation_efficiency: float = 1.1,
    gate_window_s: float | None = None,
    sifting_factor: float = 0.5,
) -> float:
    """Asymptotic decoy-state BB84 key rate (bit/s) with weak coherent pulses.

    GLLP / decoy formula (Ma et al. 2005):

    ``R = s · R_pulse · max(0, Q1 [1 − h2(e1)] − f · Q_μ · h2(E_μ))``

    using the lower bound on ``Q1`` and upper bound on ``e1`` from the
    vacuum + weak decoy method (:func:`decoy_bb84_parameters`). Unlike
    :func:`bb84_secret_key_rate`, which assumes an ideal single-photon
    source, this models the attenuated-laser sources used in practice,
    e.g. on Micius.
    """
    y0 = background_yield_per_pulse(background_rate_hz, pulse_rate_hz, gate_window_s)
    p = decoy_bb84_parameters(transmittance_eta, y0, mu, nu, intrinsic_error)
    per_pulse = p["Q1_L"] * (1.0 - _h2(p["e1_U"])) - reconciliation_efficiency * p["Q_mu"] * _h2(p["E_mu"])
    return float(sifting_factor * pulse_rate_hz * max(per_pulse, 0.0))


def optimal_decoy_mu(
    transmittance_eta: float,
    pulse_rate_hz: float = 1.0e8,
    background_rate_hz: float = 1000.0,
    nu: float = 0.1,
    intrinsic_error: float = 0.0,
    reconciliation_efficiency: float = 1.1,
    gate_window_s: float | None = None,
) -> tuple[float, float]:
    """Signal intensity maximising the decoy key rate (grid search, μ ∈ (ν, 1.2]).

    Returns ``(mu_opt, rate_bits_per_s)``.
    """
    best = (max(2 * nu, 0.5), 0.0)
    for mu in np.linspace(nu + 0.02, 1.2, 60):
        r = decoy_bb84_key_rate(
            transmittance_eta, pulse_rate_hz, background_rate_hz, float(mu), nu,
            intrinsic_error, reconciliation_efficiency, gate_window_s,
        )
        if r > best[1]:
            best = (float(mu), r)
    return best


# ---------------------------------------------------------------------------
# BBM92 entanglement-based QKD (dual downlink)
# ---------------------------------------------------------------------------

#: Typical single-photon detector parameters. ``efficiency`` is the detection
#: efficiency at the design wavelength; ``dark_rate_hz`` the dark count rate;
#: ``dead_time_s`` the recovery time. Sources: Hadfield, Nat. Photon. 3, 696 (2009);
#: Zhang et al., Light Sci. Appl. 4, e286 (2015); Reddy et al., Optica 7, 1649 (2020).
DETECTOR_PRESETS: dict[str, dict[str, float]] = {
    "si_spad": {"wavelength_nm": 810.0, "efficiency": 0.60, "dark_rate_hz": 100.0, "dead_time_s": 50e-9},
    "ingaas_spad": {"wavelength_nm": 1550.0, "efficiency": 0.20, "dark_rate_hz": 1.0e3, "dead_time_s": 10e-6},
    "ingaas_free_running": {"wavelength_nm": 1550.0, "efficiency": 0.10, "dark_rate_hz": 2.0e3,
                            "dead_time_s": 20e-6},
    "snspd": {"wavelength_nm": 1550.0, "efficiency": 0.85, "dark_rate_hz": 100.0, "dead_time_s": 40e-9},
}


def detector_preset(name: str) -> dict[str, float]:
    """Copy of a :data:`DETECTOR_PRESETS` entry (``si_spad``, ``ingaas_spad``, ``ingaas_free_running``, ``snspd``)."""
    key = name.lower()
    if key not in DETECTOR_PRESETS:
        raise KeyError(f"unknown detector {name!r}; available: {', '.join(DETECTOR_PRESETS)}")
    return dict(DETECTOR_PRESETS[key])


def detector_live_fraction(
    incident_rate_hz: float | np.ndarray,
    dead_time_s: float = 0.0,
    n_detectors: int = 4,
    paralyzable: bool = False,
) -> float | np.ndarray:
    """Fraction of photons registered by a receiver with dead-time-limited detectors.

    The incident rate ``R`` (signal plus background, before dead time) is
    split evenly over ``n_detectors`` (4 for a passive BB84/BBM92 analyser),
    so each detector sees ``r = R / n``. Standard counter models (Knoll,
    *Radiation Detection and Measurement*, ch. 4; Müller, NIM 112, 47 (1973)):

    * non-paralyzable (active quenching, a time tagger): ``ε = 1 / (1 + r τ)``,
      so the registered rate saturates at ``n / τ``;
    * paralyzable (passive quenching): ``ε = exp(−r τ)``, so the registered
      rate peaks at ``r = 1/τ`` and then falls (the detector goes blind).

    ``dead_time_s = 0`` gives ``ε = 1``.
    """
    if dead_time_s < 0.0 or n_detectors < 1:
        raise ValueError("dead_time_s must be >= 0 and n_detectors >= 1")
    r = np.maximum(np.asarray(incident_rate_hz, dtype=float), 0.0) / n_detectors
    x = r * dead_time_s
    eps = np.exp(-x) if paralyzable else 1.0 / (1.0 + x)
    if np.ndim(incident_rate_hz) == 0:
        return float(eps)
    return eps


def bbm92_parameters(
    eta_a: float,
    eta_b: float,
    pair_rate_hz: float = 5.9e6,
    background_rate_a_hz: float = 1000.0,
    background_rate_b_hz: float = 1000.0,
    coincidence_window_s: float = 2.5e-9,
    intrinsic_error: float = 0.0,
    dead_time_s: float = 0.0,
    n_detectors: int = 4,
    paralyzable: bool = False,
    afterpulse_prob: float = 0.0,
) -> dict[str, float]:
    """Coincidence and error rates for a satellite pair source feeding two stations.

    * true coincidences ``C = R_pair η_A η_B``
    * singles ``S_X = R_pair η_X + R_bg,X``
    * accidental coincidences ``A = S_A S_B τ_c`` (includes multi-pair emission)
    * QBER ``E = (e_d C + A/2) / (C + A)``

    Detector non-idealities (all off by default):

    * **dead time** ``dead_time_s`` with :func:`detector_live_fraction`: each
      station registers a fraction ``ε_X`` of its incident photons, so
      ``C → ε_A ε_B C`` and ``S_X → ε_X S_X``. Under strong (for example
      daytime) background the singles saturate, and so do the
      coincidences: this is the **saturation** regime.
    * **afterpulsing** ``afterpulse_prob``: each registered click causes a
      further false click with that probability. Afterpulses are uncorrelated
      with the partner station, so they add only to the singles and therefore
      to the accidentals.

    The returned dictionary also gives ``live_fraction_a``/``live_fraction_b``.
    """
    if not 0.0 <= afterpulse_prob < 1.0:
        raise ValueError("afterpulse_prob must be in [0, 1)")
    c = pair_rate_hz * max(eta_a, 0.0) * max(eta_b, 0.0)
    s_a = pair_rate_hz * max(eta_a, 0.0) + max(background_rate_a_hz, 0.0)
    s_b = pair_rate_hz * max(eta_b, 0.0) + max(background_rate_b_hz, 0.0)
    eps_a = eps_b = 1.0
    if dead_time_s > 0.0:
        eps_a = float(detector_live_fraction(s_a, dead_time_s, n_detectors, paralyzable))
        eps_b = float(detector_live_fraction(s_b, dead_time_s, n_detectors, paralyzable))
        c, s_a, s_b = c * eps_a * eps_b, s_a * eps_a, s_b * eps_b
    if afterpulse_prob > 0.0:
        s_a, s_b = s_a * (1.0 + afterpulse_prob), s_b * (1.0 + afterpulse_prob)
    acc = s_a * s_b * coincidence_window_s
    total = c + acc
    qber = (intrinsic_error * c + 0.5 * acc) / total if total > 0 else 0.5
    return {"coincidence_hz": c, "accidental_hz": acc, "singles_a_hz": s_a,
            "singles_b_hz": s_b, "qber": min(qber, 0.5),
            "live_fraction_a": eps_a, "live_fraction_b": eps_b}


def bbm92_key_rate(
    eta_a: float,
    eta_b: float,
    pair_rate_hz: float = 5.9e6,
    background_rate_a_hz: float = 1000.0,
    background_rate_b_hz: float = 1000.0,
    coincidence_window_s: float = 2.5e-9,
    intrinsic_error: float = 0.0,
    reconciliation_efficiency: float = 1.1,
    sifting_factor: float = 0.5,
    dead_time_s: float = 0.0,
    n_detectors: int = 4,
    paralyzable: bool = False,
    afterpulse_prob: float = 0.0,
) -> float:
    """Asymptotic BBM92 key rate (bit/s) for a dual downlink.

    ``R = s · (C + A) · max(0, 1 − f·h2(E) − h2(E))``, the entanglement-based
    analogue of Shor–Preskill (Bennett, Brassard & Mermin 1992; Ma, Fung &
    Lo, PRA 76, 012307 (2007)), with the source in the satellite and no
    trust assumption on it. The detector arguments (dead time, saturation,
    afterpulsing) are described in :func:`bbm92_parameters`.
    """
    p = bbm92_parameters(eta_a, eta_b, pair_rate_hz, background_rate_a_hz,
                         background_rate_b_hz, coincidence_window_s, intrinsic_error,
                         dead_time_s, n_detectors, paralyzable, afterpulse_prob)
    h = _h2(p["qber"])
    total = p["coincidence_hz"] + p["accidental_hz"]
    return float(sifting_factor * total * max(1.0 - reconciliation_efficiency * h - h, 0.0))


def join_dual_downlink(results_a: list, results_b: list) -> list[tuple]:
    """Pair two stations' pass results by identical timestamps.

    Returns ``[(time_utc, result_a, result_b), ...]`` for steps where both
    stations see the satellite. Simulate both with the same start and step.
    """
    b_by_time = {r.time_utc: r for r in results_b}
    return [(ra.time_utc, ra, b_by_time[ra.time_utc]) for ra in results_a if ra.time_utc in b_by_time]


def pass_protocol_stats(
    results: list,
    protocol: str = "bb84",
    source_rate_hz: float = 1.0e8,
    results_b: list | None = None,
    **kwargs: Any,
) -> dict:
    """Pass-integrated key statistics for ``bb84`` (ideal single photons),
    ``decoy`` (weak-coherent-pulse decoy BB84) or ``bbm92`` (dual downlink,
    needs ``results_b``; ``source_rate_hz`` is then the pair rate).

    Extra keyword arguments are forwarded to the per-step rate function.
    """
    protocol = protocol.lower()
    if protocol == "bbm92":
        if results_b is None:
            raise ValueError("bbm92 needs results for a second station (results_b)")
        joined = join_dual_downlink(results, results_b)
        times = [t for t, _, _ in joined]
        rates = [
            bbm92_key_rate(ra.transmittance_eta, rb.transmittance_eta, source_rate_hz,
                           ra.background_rate_hz, rb.background_rate_hz, **kwargs)
            for _, ra, rb in joined
        ]
    elif protocol == "decoy":
        times = [r.time_utc for r in results]
        rates = [decoy_bb84_key_rate(r.transmittance_eta, source_rate_hz, r.background_rate_hz, **kwargs)
                 for r in results]
    elif protocol == "bb84":
        times = [r.time_utc for r in results]
        rates = [float(bb84_secret_key_rate(r.transmittance_eta, source_rate_hz, r.background_rate_hz, **kwargs))
                 for r in results]
    else:
        raise ValueError(f"unknown protocol {protocol!r} (bb84 | decoy | bbm92)")
    if not rates:
        return {"protocol": protocol, "mean_skr_hz": 0.0, "max_skr_hz": 0.0,
                "total_key_bits": 0.0, "positive_fraction": 0.0, "n_steps": 0}
    arr = np.asarray(rates, dtype=float)
    dt_s = (times[1] - times[0]).total_seconds() if len(times) >= 2 else 1.0
    return {
        "protocol": protocol,
        "mean_skr_hz": float(arr.mean()), "max_skr_hz": float(arr.max()),
        "total_key_bits": float(arr.sum() * dt_s),
        "positive_fraction": float((arr > 0).mean()), "n_steps": len(arr),
    }


# ---------------------------------------------------------------------------
# Bell test (CHSH) on the entanglement-distribution link
# ---------------------------------------------------------------------------

_TSIRELSON = 2.0 * math.sqrt(2.0)


def chsh_from_qber(qber: float | np.ndarray) -> float | np.ndarray:
    """CHSH parameter of a Werner-type (isotropically noisy) Bell state with error rate ``Q``.

    The correlation visibility is ``V = 1 − 2Q``, which is the same in every
    measurement basis for white noise such as accidental coincidences. At
    the optimal analyser angles ``S = 2√2 V`` (Clauser, Horne, Shimony & Holt
    1969; Tsirelson bound 2√2). A local-realistic model requires
    ``S ≤ 2``, i.e. ``Q < (1 − 1/√2)/2 ≈ 14.6 %``.
    """
    q = np.clip(np.asarray(qber, dtype=float), 0.0, 0.5)
    s = _TSIRELSON * (1.0 - 2.0 * q)
    return float(s) if np.ndim(qber) == 0 else s


def qber_from_chsh(s_value: float) -> float:
    """Inverse of :func:`chsh_from_qber`: the QBER implied by a measured CHSH value."""
    return float(min(max((1.0 - s_value / _TSIRELSON) / 2.0, 0.0), 0.5))


def chsh_statistical_error(n_coincidences: float, s_value: float) -> float:
    """1σ statistical error of ``S`` from ``N`` coincidences split evenly over the four setting pairs.

    Each correlator ``E = S/(2√2)`` is estimated from ``N/4`` events with
    variance ``(1 − E²)/(N/4)``, so ``σ_S = 4 √((1 − E²)/N)``.
    """
    if n_coincidences <= 0:
        return float("inf")
    e = min(abs(s_value) / _TSIRELSON, 1.0)
    return float(4.0 * math.sqrt((1.0 - e * e) / n_coincidences))


def chsh_pass(
    results_a: list,
    results_b: list,
    pair_rate_hz: float = 5.9e6,
    coincidence_window_s: float = 2.5e-9,
    intrinsic_error: float = 0.0,
    **detector_kwargs: Any,
) -> dict[str, float]:
    """Expected CHSH violation over a simulated dual-downlink pass.

    Per step, :func:`bbm92_parameters` gives true plus accidental coincidences
    and the QBER. The pass ``S`` is computed from the count-weighted QBER
    (:func:`chsh_from_qber`), its error from :func:`chsh_statistical_error`,
    and ``violation_sigma = (S − 2)/σ_S``. Detector dead time and
    afterpulsing (``dead_time_s`` and so on) are passed on.
    """
    joined = join_dual_downlink(results_a, results_b)
    if not joined:
        raise ValueError("the two passes share no time steps")
    dt_s = (joined[1][0] - joined[0][0]).total_seconds() if len(joined) > 1 else 1.0
    n = err = 0.0
    for _, ra, rb in joined:
        p = bbm92_parameters(ra.transmittance_eta, rb.transmittance_eta, pair_rate_hz, ra.background_rate_hz,
                             rb.background_rate_hz, coincidence_window_s, intrinsic_error, **detector_kwargs)
        c = (p["coincidence_hz"] + p["accidental_hz"]) * dt_s
        n += c
        err += c * p["qber"]
    q = err / n if n > 0 else 0.5
    s = float(chsh_from_qber(q))
    sigma = chsh_statistical_error(n, s)
    return {"chsh": s, "sigma": sigma, "violation_sigma": (s - 2.0) / sigma if math.isfinite(sigma) else 0.0,
            "qber": q, "coincidences": n, "duration_s": dt_s * len(joined)}
