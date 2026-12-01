"""Finite-key security for decoy-state BB84 (Lim et al. 2014) and BBM92 (Tomamichel et al. 2012).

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

Entanglement-based BBM92 needs no decoy states. Its finite-key length follows
M. Tomamichel, C. C. W. Lim, N. Gisin & R. Renner, "Tight finite-key analysis
for quantum cryptography", Nat. Commun. 3, 634 (2012), Eq. (2), which holds
against coherent attacks:

* :func:`bbm92_finite_key_length` takes observed counts and uses one key
  basis and one disclosed test basis (the original TLGR protocol);
* :func:`bbm92_symmetric_finite_key` uses all sifted events as key, with
  each basis's phase error bounded by the other basis's bit errors. These are
  two TLGR blocks with ε/2 each, composed, as in the Micius experiments;
* :func:`bbm92_pass_finite_key` takes two simulated passes (dual downlink).
"""

from __future__ import annotations

import math
from collections.abc import Sequence

import numpy as np
from pydantic import BaseModel

__all__ = [
    "BBM92FiniteKeyResult",
    "FiniteKeyResult",
    "bbm92_finite_key_length",
    "bbm92_pass_finite_key",
    "bbm92_symmetric_finite_key",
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


# --------------------------------------------------------------------------- BBM92


class BBM92FiniteKeyResult(BaseModel):
    """Output of the Tomamichel et al. (2012) finite-key analysis."""

    key_length_bits: float
    n_sifted: float
    n_key: float
    n_test: float
    qber_key: float
    qber_test: float
    statistical_deviation: float
    phase_error_bound: float
    leak_ec_bits: float
    eps_sec: float
    eps_cor: float


def bbm92_finite_key_length(
    n_key: float,
    n_test: float,
    errors_test: float,
    errors_key: float | None = None,
    eps_sec: float = 1e-10,
    eps_cor: float = 1e-10,
    f_ec: float = 1.1,
) -> BBM92FiniteKeyResult:
    """Secret-key length of an entanglement-based (BBM92) block.

    Tomamichel, Lim, Gisin & Renner, Nat. Commun. 3, 634 (2012), Eq. (2)::

        ℓ = n [1 − h(Q + μ)] − leak_EC − log2(2 / (ε_sec² ε_cor))
        μ = sqrt( (n + k)/(n k) · (k + 1)/k · ln(2/ε_sec) )

    Here ``n = n_key`` events (both stations in the key basis) form the raw
    key, and ``k = n_test`` events (both in the other basis) estimate the
    phase error, ``Q = errors_test / k``. The term ``Q + μ`` is the
    sampling-corrected phase-error bound. Error correction leaks
    ``f_ec · n · h(Q_key)``, with ``Q_key = errors_key / n``; if
    ``errors_key`` is ``None``, ``Q_key = Q``.

    The bound assumes mutually unbiased bases and basis-independent
    detection efficiency (fair sampling). Satellite BBM92 receivers are
    built to guarantee this; see Yin et al. (2020).

    Returns
    -------
    BBM92FiniteKeyResult
        ``key_length_bits`` is ``max(ℓ, 0)``.
    """
    if eps_sec <= 0 or eps_cor <= 0:
        raise ValueError("eps_sec and eps_cor must be positive")
    if n_key < 0 or n_test < 0 or errors_test < 0:
        raise ValueError("counts must be non-negative")
    if f_ec < 1.0:
        raise ValueError("f_ec must be >= 1 (Shannon limit)")
    n, k = float(n_key), float(n_test)
    q_test = errors_test / k if k > 0 else 0.5
    q_key = (errors_key / n if errors_key is not None and n > 0 else q_test)
    if n <= 0 or k <= 0:
        mu = float("inf")
    else:
        mu = math.sqrt((n + k) / (n * k) * (k + 1.0) / k * math.log(2.0 / eps_sec))
    e_ph = min(q_test + mu, 0.5)
    leak = f_ec * n * _h2(q_key)
    ell = n * (1.0 - _h2(e_ph)) - leak - math.log2(2.0 / (eps_sec**2 * eps_cor)) if e_ph < 0.5 else 0.0
    return BBM92FiniteKeyResult(
        key_length_bits=max(ell, 0.0), n_sifted=n + k, n_key=n, n_test=k, qber_key=q_key, qber_test=q_test,
        statistical_deviation=mu, phase_error_bound=e_ph, leak_ec_bits=leak,
        eps_sec=eps_sec, eps_cor=eps_cor,
    )


def bbm92_symmetric_finite_key(
    n_sifted: float,
    errors: float,
    eps_sec: float = 1e-10,
    eps_cor: float = 1e-10,
    f_ec: float = 1.1,
) -> BBM92FiniteKeyResult:
    """Finite key when *both* bases yield key (symmetric BBM92).

    The ``n_sifted`` compatible-basis events split evenly between the bases.
    The block from basis Z is a TLGR key whose phase error is sampled from the
    bit errors of basis X, and vice versa. Error correction reveals each
    block's errors, so nothing extra is disclosed. Each block gets
    ``ε_sec/2`` and ``ε_cor/2``, so the sum of the two block keys is
    ``(ε_sec + ε_cor)``-secure by composability. Uniform errors are assumed:
    ``errors`` are split evenly between the bases.

    In the returned object ``key_length_bits`` is the total of both blocks
    and ``n_key = n_sifted``, because every sifted event is key. ``n_test`` is the sample size behind each
    phase-error estimate (``n_sifted/2``) and ``leak_ec_bits`` is the total
    leakage.
    """
    if n_sifted < 0 or errors < 0:
        raise ValueError("counts must be non-negative")
    half = 0.5 * float(n_sifted)
    blk = bbm92_finite_key_length(half, half, 0.5 * errors, 0.5 * errors, 0.5 * eps_sec, 0.5 * eps_cor, f_ec)
    return BBM92FiniteKeyResult(
        key_length_bits=2.0 * blk.key_length_bits, n_sifted=float(n_sifted), n_key=float(n_sifted),
        n_test=half,
        qber_key=blk.qber_key, qber_test=blk.qber_test, statistical_deviation=blk.statistical_deviation,
        phase_error_bound=blk.phase_error_bound, leak_ec_bits=2.0 * blk.leak_ec_bits,
        eps_sec=eps_sec, eps_cor=eps_cor,
    )


def bbm92_pass_finite_key(
    results_a: list,
    results_b: list,
    pair_rate_hz: float = 5.9e6,
    coincidence_window_s: float = 2.5e-9,
    intrinsic_error: float = 0.0,
    p_key_basis: float | None = None,
    eps_sec: float = 1e-10,
    eps_cor: float = 1e-10,
    f_ec: float = 1.1,
    dead_time_s: float = 0.0,
    n_detectors: int = 4,
    paralyzable: bool = False,
    afterpulse_prob: float = 0.0,
) -> BBM92FiniteKeyResult:
    """Finite-key length of a simulated dual-downlink pass processed as one block.

    Coincidences per step come from :func:`qeplar.channel.bbm92_parameters`
    (true plus accidental, with each station's own transmittance and background).
    Half of them have compatible bases (passive 50:50 basis choice).

    * ``p_key_basis=None`` (default): symmetric protocol in which both bases
      give key; see :func:`bbm92_symmetric_finite_key`.
    * ``p_key_basis=p``: both stations pick the key basis with probability
      ``p``, so a fraction ``p²`` of all coincidences is key and ``(1 − p)²``
      is disclosed test data; see :func:`bbm92_finite_key_length`.

    Detector dead time, saturation and afterpulsing are passed on to
    :func:`qeplar.channel.bbm92_parameters`.

    Simulate both stations with the same start time and step.
    """
    from qeplar.channel import bbm92_parameters, join_dual_downlink

    if p_key_basis is not None and not 0.0 < p_key_basis < 1.0:
        raise ValueError("p_key_basis must be in (0, 1)")
    joined = join_dual_downlink(results_a, results_b)
    if not joined:
        raise ValueError("the two passes share no time steps")
    times = [t for t, _, _ in joined]
    dt_s = (times[1] - times[0]).total_seconds() if len(times) > 1 else 1.0
    n_tot = err_tot = 0.0
    for _, ra, rb in joined:
        prm = bbm92_parameters(ra.transmittance_eta, rb.transmittance_eta, pair_rate_hz,
                               ra.background_rate_hz, rb.background_rate_hz,
                               coincidence_window_s, intrinsic_error,
                               dead_time_s, n_detectors, paralyzable, afterpulse_prob)
        counts = (prm["coincidence_hz"] + prm["accidental_hz"]) * dt_s
        n_tot += counts
        err_tot += counts * prm["qber"]
    if p_key_basis is None:
        return bbm92_symmetric_finite_key(0.5 * n_tot, 0.5 * err_tot, eps_sec, eps_cor, f_ec)
    pk, pt = p_key_basis**2, (1.0 - p_key_basis) ** 2
    return bbm92_finite_key_length(pk * n_tot, pt * n_tot, pt * err_tot, pk * err_tot,
                                   eps_sec, eps_cor, f_ec)
