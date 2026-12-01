"""Continuous-variable QKD (Gaussian-modulated coherent states, GG02).

Alice sends coherent states with Gaussian modulation variance ``V_A`` (shot-
noise units, SNU). Bob measures with a shot-noise-limited local oscillator,
by homodyne (one quadrature) or heterodyne (both) detection. The detector
has efficiency ``η`` and electronic noise ``v_el``, and both are treated as
*trusted*. The asymptotic key rate per symbol under collective attacks with
reverse reconciliation is

``K = β I_AB − χ_BE``

Here ``I_AB`` is the Shannon mutual information and ``χ_BE`` Eve's Holevo
bound, computed from the symplectic eigenvalues of the entanglement-based
covariance matrix (Lodewyck et al. 2007; Fossier et al. 2009; Laudenbach et
al. 2018, *Adv. Quantum Technol.* 1, 1800011). With ``V = V_A + 1``,
channel transmittance ``T`` and excess noise ``ξ`` (SNU, at the channel input):

* ``χ_line = 1/T − 1 + ξ``
* ``χ_hom = (1 + v_el)/η − 1`` and ``χ_het = (2 − η + 2 v_el)/η``
* ``χ_tot = χ_line + χ_det/T``

Why CV for satellites? The local oscillator acts as a mode filter
(single spatial, temporal and spectral mode), so sky background is almost
completely rejected and CV-QKD can run in daylight. The price is that the
signal must be coupled into the LO mode, i.e. a single-mode fibre
(``receiver_coupling="smf"`` in :func:`qeplar.propagation.simulate_pass`). In
addition, atmospheric *fading* turns into excess noise:
``ξ_fad = V_A · Var(√T)/⟨√T⟩²`` (Dequal et al., *npj Quantum Inf.* 7, 3, 2021),
which :func:`fading_excess_noise` computes from the scintillation index.
"""

from __future__ import annotations

import math
from typing import Any, Literal

import numpy as np

Detection = Literal["homodyne", "heterodyne"]

#: Transmittances below this (−120 dB) give zero key; the floor avoids overflow.
_T_MIN = 1e-12


def _g(x: np.ndarray) -> np.ndarray:
    """Von Neumann entropy of a thermal state with mean photon number ``x``: ``(x+1)log₂(x+1) − x log₂x``."""
    x = np.maximum(np.asarray(x, dtype=float), 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = (x + 1.0) * np.log2(x + 1.0) - np.where(x > 0, x * np.log2(np.where(x > 0, x, 1.0)), 0.0)
    return out


def _entropy_from_nu(nu: np.ndarray) -> np.ndarray:
    """Entropy of a mode with symplectic eigenvalue ``ν`` (SNU, ν ≥ 1): ``G((ν − 1)/2)``."""
    return _g((np.maximum(nu, 1.0) - 1.0) / 2.0)


def _detector_chi(detection: Detection, eta: float, v_el: float) -> float:
    if not 0.0 < eta <= 1.0:
        raise ValueError("detector efficiency must be in (0, 1]")
    if v_el < 0:
        raise ValueError("electronic noise must be ≥ 0")
    if detection == "homodyne":
        return (1.0 + v_el) / eta - 1.0
    if detection == "heterodyne":
        return (2.0 - eta + 2.0 * v_el) / eta
    raise ValueError("detection must be 'homodyne' or 'heterodyne'")


def mutual_information(transmittance: float | np.ndarray, v_a: float, xi: float = 0.0, eta: float = 1.0,
                       v_el: float = 0.0, detection: Detection = "homodyne") -> float | np.ndarray:
    """Alice–Bob mutual information ``I_AB`` (bits per symbol)."""
    t = np.maximum(np.asarray(transmittance, dtype=float), _T_MIN)
    v = v_a + 1.0
    chi_tot = 1.0 / t - 1.0 + xi + _detector_chi(detection, eta, v_el) / t
    fac = 0.5 if detection == "homodyne" else 1.0
    out = fac * np.log2((v + chi_tot) / (1.0 + chi_tot))
    return float(out) if np.ndim(transmittance) == 0 else out


def holevo_bound(transmittance: float | np.ndarray, v_a: float, xi: float = 0.0, eta: float = 1.0,
                 v_el: float = 0.0, detection: Detection = "homodyne") -> float | np.ndarray:
    """Eve's Holevo information ``χ_BE`` (bits per symbol), reverse reconciliation, trusted detector noise."""
    t = np.maximum(np.asarray(transmittance, dtype=float), _T_MIN)
    v = v_a + 1.0
    chi_line = 1.0 / t - 1.0 + xi
    chi_d = _detector_chi(detection, eta, v_el)
    chi_tot = chi_line + chi_d / t
    a = v * v * (1.0 - 2.0 * t) + 2.0 * t + t * t * (v + chi_line) ** 2
    b = t * t * (v * chi_line + 1.0) ** 2
    disc = np.sqrt(np.maximum(a * a - 4.0 * b, 0.0))
    l1 = np.sqrt(np.maximum((a + disc) / 2.0, 1.0))
    l2 = np.sqrt(np.maximum((a - disc) / 2.0, 1.0))
    sb = np.sqrt(b)
    if detection == "homodyne":
        c = (v * sb + t * (v + chi_line) + a * chi_d) / (t * (v + chi_tot))
        d = sb * (v + sb * chi_d) / (t * (v + chi_tot))
    else:
        c = (a * chi_d**2 + b + 1.0 + 2.0 * chi_d * (v * sb + t * (v + chi_line)) + 2.0 * t * (v * v - 1.0)) \
            / (t * (v + chi_tot)) ** 2
        d = ((v + sb * chi_d) / (t * (v + chi_tot))) ** 2
    disc2 = np.sqrt(np.maximum(c * c - 4.0 * d, 0.0))
    l3 = np.sqrt(np.maximum((c + disc2) / 2.0, 1.0))
    l4 = np.sqrt(np.maximum((c - disc2) / 2.0, 1.0))
    out = _entropy_from_nu(l1) + _entropy_from_nu(l2) - _entropy_from_nu(l3) - _entropy_from_nu(l4)
    out = np.maximum(out, 0.0)
    return float(out) if np.ndim(transmittance) == 0 else out


def cv_key_rate(
    transmittance: float | np.ndarray,
    v_a: float = 4.0,
    xi: float = 0.01,
    eta: float = 0.6,
    v_el: float = 0.05,
    beta: float = 0.95,
    detection: Detection = "homodyne",
    symbol_rate_hz: float = 1.0e8,
) -> float | np.ndarray:
    """Asymptotic GG02 secret key rate in bit/s: ``symbol_rate · max(β I_AB − χ_BE, 0)``.

    Defaults: ``V_A = 4`` SNU, ``ξ = 0.01`` SNU, ``η = 0.6``, ``v_el = 0.05`` SNU,
    reconciliation efficiency ``β = 0.95`` and 100 MBaud. These are typical
    for current fibre CV-QKD systems (Laudenbach et al. 2018; Jain et al. 2022).
    """
    if not 0.0 < beta <= 1.0:
        raise ValueError("beta must be in (0, 1]")
    if v_a <= 0:
        raise ValueError("v_a must be positive")
    i_ab = np.asarray(mutual_information(transmittance, v_a, xi, eta, v_el, detection))
    chi = np.asarray(holevo_bound(transmittance, v_a, xi, eta, v_el, detection))
    k = symbol_rate_hz * np.maximum(beta * i_ab - chi, 0.0)
    k = np.where(np.asarray(transmittance) > _T_MIN, k, 0.0)
    return float(k) if np.ndim(transmittance) == 0 else k


def optimal_modulation(transmittance: float, xi: float = 0.01, eta: float = 0.6, v_el: float = 0.05,
                       beta: float = 0.95, detection: Detection = "homodyne",
                       v_a_range: tuple[float, float] = (0.05, 100.0)) -> tuple[float, float]:
    """``(V_A, key per symbol)`` maximising the key rate on a log grid followed by golden-section refinement."""
    grid = np.geomspace(*v_a_range, 80)
    vals = [float(cv_key_rate(transmittance, v, xi, eta, v_el, beta, detection, 1.0)) for v in grid]
    i = int(np.argmax(vals))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(40):
        a = hi - gr * (hi - lo)
        b = lo + gr * (hi - lo)
        if cv_key_rate(transmittance, a, xi, eta, v_el, beta, detection, 1.0) > \
                cv_key_rate(transmittance, b, xi, eta, v_el, beta, detection, 1.0):
            hi = b
        else:
            lo = a
    v_best = 0.5 * (lo + hi)
    return v_best, float(cv_key_rate(transmittance, v_best, xi, eta, v_el, beta, detection, 1.0))


def fading_excess_noise(v_a: float, scintillation_index: float | np.ndarray) -> float | np.ndarray:
    """Excess noise from transmittance fluctuations, ``V_A · Var(√T)/⟨√T⟩²`` (Dequal et al. 2021).

    For log-normal fading with scintillation index ``σ_I²`` (log-variance
    ``s² = ln(1 + σ_I²)``), ``√T`` is log-normal with log-variance ``s²/4``, so
    ``Var(√T)/⟨√T⟩² = exp(s²/4) − 1``.
    """
    s2 = np.log1p(np.maximum(np.asarray(scintillation_index, dtype=float), 0.0))
    out = v_a * np.expm1(s2 / 4.0)
    return float(out) if np.ndim(scintillation_index) == 0 else out


def plob_bound(transmittance: float | np.ndarray) -> float | np.ndarray:
    """Repeaterless secret-key capacity of a pure-loss channel, ``−log₂(1 − T)`` (Pirandola et al. 2017)."""
    t = np.clip(np.asarray(transmittance, dtype=float), 0.0, 1.0 - 1e-15)
    out = -np.log2(1.0 - t)
    return float(out) if np.ndim(transmittance) == 0 else out


def cv_pass_key(
    arrays: Any,
    v_a: float = 4.0,
    xi: float = 0.01,
    eta: float = 0.6,
    v_el: float = 0.05,
    beta: float = 0.95,
    detection: Detection = "homodyne",
    symbol_rate_hz: float = 1.0e8,
    include_fading: bool = True,
    detector_in_transmittance: bool = True,
) -> dict[str, float | np.ndarray]:
    """GG02 key over a simulated pass (:class:`~qeplar.propagation.PassArrays`).

    The channel transmittance per step is ``transmittance_eta``. Use
    ``receiver_coupling="smf"`` so that it includes single-mode coupling into
    the LO mode. If ``detector_in_transmittance`` (default), the pass
    transmittance already includes the ``system_efficiency`` of the simulator,
    so ``eta`` is set to 1 here to avoid counting the detector twice. The
    detector loss is then treated as untrusted channel loss, which is
    conservative. With ``include_fading``, ``ξ`` gets the fading excess noise
    from the per-step scintillation index.
    """
    t = np.asarray(arrays.transmittance_eta, dtype=float)
    if t.size == 0:
        return {"total_key_bits": 0.0, "mean_skr_hz": 0.0, "skr_hz": t, "xi": t, "positive_fraction": 0.0}
    xi_t = np.full_like(t, xi)
    if include_fading:
        xi_t = xi_t + np.asarray(fading_excess_noise(v_a, np.asarray(arrays.scintillation_index)))
    eta_eff = 1.0 if detector_in_transmittance else eta
    skr = np.array([cv_key_rate(float(ti), v_a, float(x), eta_eff, v_el, beta, detection, symbol_rate_hz)
                    for ti, x in zip(t, xi_t)])
    step = float(arrays.step_s)
    return {"total_key_bits": float(skr.sum() * step), "mean_skr_hz": float(skr.mean()), "skr_hz": skr,
            "xi": xi_t, "positive_fraction": float(np.mean(skr > 0))}
