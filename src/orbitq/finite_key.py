"""Finite-key security for decoy-state BB84 (Lim et al. 2014).

Implements the composable finite-key bounds of C. C. W. Lim, M. Curty,
N. Walenta, F. Xu & H. Zbinden, "Concise security bounds for practical
decoy-state quantum key distribution", Phys. Rev. A 89, 022307 (2014),
Eqs. (1)–(5). These hold against general (coherent) attacks.

Protocol: three intensities ``μ1 > μ2 + μ3``, ``μ2 > μ3 ≥ 0`` sent with
probabilities ``p``; bases X (key) and Z (test) chosen with
probabilities ``q_x`` and ``1 − q_x``. All intensities contribute to
the key.

Two entry points:

* :func:`lim2014_key_length` takes *observed counts*, so it can be
  applied to real experimental data.
* :func:`decoy_finite_key` / :func:`pass_finite_key` first compute the
  *expected* counts from a channel model (single transmittance or a whole
  simulated pass treated as one block) and then apply the bounds.
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from pydantic import BaseModel

__all__ = [
    "FiniteKeyResult",
    "decoy_expected_counts",
    "decoy_finite_key",
    "lim2014_key_length",
    "pass_finite_key",
]


class FiniteKeyResult(BaseModel):
    """Output of the Lim et al. (2014) finite-key analysis."""

    key_length_bits: float
    n_pulses: float
    n_x: float
    n_z: float
    s_x0: float
    s_x1: float
    s_z1: float
    v_z1: float
    phase_error_x: float
    qber_x: float
    leak_ec_bits: float
    eps_sec: float
    eps_cor: float

    @property
    def key_rate_per_pulse(self) -> float:
        return self.key_length_bits / self.n_pulses if self.n_pulses > 0 else 0.0


def _h2(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log2(x) - (1.0 - x) * math.log2(1.0 - x)


def _gamma(a: float, b: float, c: float, d: float) -> float:
    """Serfling-type correction γ(a, b, c, d) of Lim et al. Eq. (5)."""
    if c <= 0 or d <= 0 or not 0.0 < b < 1.0:
        return 0.0
    arg = (c + d) / (c * d * (1.0 - b) * b) * 21.0**2 / a**2
    return math.sqrt((c + d) * (1.0 - b) * b / (c * d * math.log(2.0)) * math.log2(arg))


def _validate(mu: Sequence[float], p: Sequence[float]) -> None:
    if len(mu) != 3 or len(p) != 3:
        raise ValueError("need exactly three intensities and three probabilities")
    m1, m2, m3 = mu
    if not (m1 > m2 + m3 and m2 > m3 >= 0.0):
        raise ValueError("intensities must satisfy mu1 > mu2 + mu3 and mu2 > mu3 >= 0")
    if any(x <= 0 for x in p) or abs(sum(p) - 1.0) > 1e-9:
        raise ValueError("intensity probabilities must be positive and sum to 1")


def _vacuum_and_single(
    n_k: Sequence[float], mu: Sequence[float], p: Sequence[float], eps_sec: float
) -> tuple[float, float]:
    """Lower bounds (s_0, s_1) on vacuum and single-photon events, Eqs. (2)–(3)."""
    m1, m2, m3 = mu
    n_tot = float(sum(n_k))
    delta = math.sqrt(n_tot / 2.0 * math.log(21.0 / eps_sec))
    plus = [math.exp(k) / pk * (nk + delta) for k, pk, nk in zip(mu, p, n_k)]
    minus = [math.exp(k) / pk * (nk - delta) for k, pk, nk in zip(mu, p, n_k)]
    tau0 = sum(math.exp(-k) * pk for k, pk in zip(mu, p))
    tau1 = sum(math.exp(-k) * k * pk for k, pk in zip(mu, p))
    s0 = max(tau0 * (m2 * minus[2] - m3 * plus[1]) / (m2 - m3), 0.0)
    num = tau1 * m1 * (minus[1] - plus[2] - (m2**2 - m3**2) / m1**2 * (plus[0] - s0 / tau0))
    den = m1 * (m2 - m3) - m2**2 + m3**2
    return s0, max(num / den, 0.0)


def lim2014_key_length(
    n_x: Sequence[float],
    n_z: Sequence[float],
    m_z: Sequence[float],
    m_x_total: float,
    mu: Sequence[float] = (0.8, 0.1, 0.0),
    p: Sequence[float] = (0.5, 0.25, 0.25),
    eps_sec: float = 1e-9,
    eps_cor: float = 1e-15,
    f_ec: float = 1.16,
    n_pulses: float = 0.0,
) -> FiniteKeyResult:
    """Secret-key length from observed counts (Lim et al. 2014, Eqs. 1–5).

    Parameters
    ----------
    n_x, n_z:
        Detected events per intensity ``(μ1, μ2, μ3)`` where Alice and Bob
        both used basis X (key) or Z (test).
    m_z:
        Bit errors per intensity in the Z basis.
    m_x_total:
        Total bit errors in X, used for the error-correction leakage
        ``leak_EC = f_EC · n_X · h(m_X / n_X)``.
    eps_sec, eps_cor:
        Secrecy and correctness parameters (total security ε = sum).
    n_pulses:
        Number of pulses sent (only used to report a rate per pulse).

    Returns
    -------
    FiniteKeyResult
        ``key_length_bits`` is ``max(ℓ, 0)``.
    """
    _validate(mu, p)
    if eps_sec <= 0 or eps_cor <= 0:
        raise ValueError("eps_sec and eps_cor must be positive")
    _m1, m2, m3 = mu
    nx_tot, nz_tot = float(sum(n_x)), float(sum(n_z))
    s_x0, s_x1 = _vacuum_and_single(n_x, mu, p, eps_sec)
    _s_z0, s_z1 = _vacuum_and_single(n_z, mu, p, eps_sec)

    mz_tot = float(sum(m_z))
    delta_m = math.sqrt(mz_tot / 2.0 * math.log(21.0 / eps_sec))
    m_plus = [math.exp(k) / pk * (mk + delta_m) for k, pk, mk in zip(mu, p, m_z)]
    m_minus = [math.exp(k) / pk * (mk - delta_m) for k, pk, mk in zip(mu, p, m_z)]
    tau1 = sum(math.exp(-k) * k * pk for k, pk in zip(mu, p))
    v_z1 = max(tau1 * (m_plus[1] - m_minus[2]) / (m2 - m3), 0.0)

    if s_z1 > 0 and s_x1 > 0:
        ratio = min(v_z1 / s_z1, 0.5)
        phi = min(ratio + _gamma(eps_sec, ratio, s_z1, s_x1), 0.5)
    else:
        phi = 0.5
    qber_x = m_x_total / nx_tot if nx_tot > 0 else 0.5
    leak = f_ec * nx_tot * _h2(qber_x)
    ell = (s_x0 + s_x1 - s_x1 * _h2(phi) - leak
           - 6.0 * math.log2(21.0 / eps_sec) - math.log2(2.0 / eps_cor))
    return FiniteKeyResult(
        key_length_bits=max(math.floor(ell), 0.0), n_pulses=n_pulses, n_x=nx_tot, n_z=nz_tot,
        s_x0=s_x0, s_x1=s_x1, s_z1=s_z1, v_z1=v_z1, phase_error_x=phi, qber_x=qber_x,
        leak_ec_bits=leak, eps_sec=eps_sec, eps_cor=eps_cor,
    )


def decoy_expected_counts(
    eta: Sequence[float] | np.ndarray,
    pulses: Sequence[float] | np.ndarray,
    background_yield: Sequence[float] | np.ndarray,
    mu: Sequence[float] = (0.8, 0.1, 0.0),
    p: Sequence[float] = (0.5, 0.25, 0.25),
    q_x: float = 0.5,
    intrinsic_error: float = 0.01,
    afterpulse_prob: float = 0.0,
) -> dict[str, list[float] | float]:
    """Expected detection and error counts summed over channel segments.

    For each segment ``j`` with transmittance ``η_j`` (including the
    receiver efficiency), ``N_j`` pulses and background click
    probability ``Y0_j`` per pulse, intensity ``k`` gives

    * detection probability ``D_k = 1 − (1 − Y0) e^{−η k}``, times ``(1 + p_ap)``
    * error probability ``E_k = Y0/2 + e_d (1 − e^{−η k}) + p_ap D_k / 2``

    following the model of Lim et al. (2014). The counts are summed over
    all segments, so a whole pass is processed as one block.
    """
    eta_a = np.clip(np.asarray(eta, dtype=float), 0.0, 1.0)
    n_a = np.asarray(pulses, dtype=float)
    y0_a = np.clip(np.asarray(background_yield, dtype=float), 0.0, 1.0)
    if not (eta_a.shape == n_a.shape == y0_a.shape):
        raise ValueError("eta, pulses and background_yield must have the same shape")
    if not 0.0 < q_x < 1.0:
        raise ValueError("q_x must be in (0, 1)")
    n_x, n_z, m_x, m_z = [], [], [], []
    for k, pk in zip(mu, p):
        sig = 1.0 - np.exp(-eta_a * k)
        det = (1.0 - (1.0 - y0_a) * np.exp(-eta_a * k)) * (1.0 + afterpulse_prob)
        err = 0.5 * y0_a + intrinsic_error * sig + afterpulse_prob * det / 2.0
        sent = n_a * pk
        n_x.append(float(np.sum(sent * q_x**2 * det)))
        n_z.append(float(np.sum(sent * (1 - q_x) ** 2 * det)))
        m_x.append(float(np.sum(sent * q_x**2 * err)))
        m_z.append(float(np.sum(sent * (1 - q_x) ** 2 * err)))
    return {"n_x": n_x, "n_z": n_z, "m_x": m_x, "m_z": m_z,
            "n_pulses": float(np.sum(n_a)),
            "detections_total": float(sum(
                np.sum(n_a * pk * (1.0 - (1.0 - y0_a) * np.exp(-eta_a * k)) * (1.0 + afterpulse_prob))
                for k, pk in zip(mu, p)))}


def decoy_finite_key(
    eta: float,
    n_pulses: float,
    background_yield: float,
    mu: Sequence[float] = (0.8, 0.1, 0.0),
    p: Sequence[float] = (0.5, 0.25, 0.25),
    q_x: float = 0.5,
    intrinsic_error: float = 0.01,
    eps_sec: float = 1e-9,
    eps_cor: float = 1e-15,
    f_ec: float = 1.16,
    afterpulse_prob: float = 0.0,
) -> FiniteKeyResult:
    """Finite-key length for ``n_pulses`` sent through a fixed transmittance ``eta``."""
    c = decoy_expected_counts([eta], [n_pulses], [background_yield], mu, p, q_x,
                              intrinsic_error, afterpulse_prob)
    return lim2014_key_length(c["n_x"], c["n_z"], c["m_z"], float(sum(c["m_x"])),  # type: ignore[arg-type]
                              mu, p, eps_sec, eps_cor, f_ec, n_pulses=n_pulses)


def pass_finite_key(
    results: list,
    pulse_rate_hz: float = 1.0e8,
    mu: Sequence[float] = (0.8, 0.1, 0.0),
    p: Sequence[float] = (0.5, 0.25, 0.25),
    q_x: float = 0.5,
    intrinsic_error: float = 0.01,
    eps_sec: float = 1e-9,
    eps_cor: float = 1e-15,
    f_ec: float = 1.16,
    gate_window_s: float | None = None,
) -> FiniteKeyResult:
    """Finite-key length of a whole simulated pass processed as one block.

    Each time step contributes ``pulse_rate × Δt`` pulses with its own
    transmittance and background (``Y0 = 1 − exp(−R_bg τ_gate)``, with
    ``τ_gate = 1/pulse_rate`` by default). Unlike the asymptotic rate,
    the result depends on the pass length: short or lossy passes may not
    collect enough statistics to give any key.
    """
    if not results:
        raise ValueError("Cannot analyse an empty pass")
    dt_s = (results[1].time_utc - results[0].time_utc).total_seconds() if len(results) > 1 else 1.0
    gate = gate_window_s if gate_window_s is not None else 1.0 / pulse_rate_hz
    eta = [r.transmittance_eta for r in results]
    y0 = [-math.expm1(-r.background_rate_hz * gate) for r in results]
    pulses = [pulse_rate_hz * dt_s] * len(results)
    c = decoy_expected_counts(eta, pulses, y0, mu, p, q_x, intrinsic_error)
    return lim2014_key_length(c["n_x"], c["n_z"], c["m_z"], float(sum(c["m_x"])),  # type: ignore[arg-type]
                              mu, p, eps_sec, eps_cor, f_ec, n_pulses=float(c["n_pulses"]))  # type: ignore[arg-type]
