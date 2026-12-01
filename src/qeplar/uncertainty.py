"""Monte Carlo uncertainty bands for pass keys.

Point predictions hide how much the inputs vary from night to night. Here
the main uncertain inputs are sampled and the pass is re-simulated for each
sample:

=========================  ======================================  =================
input                      distribution                            default spread
=========================  ======================================  =================
aerosol extinction         log-normal around the weather profile   σ_ln = 0.3
ground turbulence C_n²(0)  log-normal around 1e-14 m^-2/3          σ_ln = 0.7 (×2)
pointing jitter            nominal ⊕ half-normal (quadrature)      σ = 1 µrad
residual model error       normal offset on η, in dB               σ = 2.5 dB
=========================  ======================================  =================

The 2.5 dB model error is the per-link scatter left after the Micius
validations (docs/physics.md §15, §19). The result reads as
"key = X bits, 90 % range Y–Z".

The sampled inputs are treated as independent and constant over a pass. This
is the *between-night* spread; fast scintillation within a pass is already
in the per-step channel model.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from qeplar.models import EXTINCTION_PER_KM, GroundStation, WeatherProfile
from qeplar.propagation import PassArrays, simulate_pass_arrays


@dataclass(frozen=True)
class UncertaintySpec:
    """Spreads of the sampled inputs (see the module docstring). Set any spread to 0 to switch it off."""

    extinction_sigma_ln: float = 0.3
    cn2_sigma_ln: float = 0.7
    pointing_jitter_sigma_urad: float = 1.0
    model_sigma_db: float = 2.5

    def __post_init__(self) -> None:
        for name in ("extinction_sigma_ln", "cn2_sigma_ln", "pointing_jitter_sigma_urad", "model_sigma_db"):
            if getattr(self, name) < 0:
                raise ValueError(f"{name} must be ≥ 0")


@dataclass
class KeyUncertainty:
    """Result of :func:`monte_carlo_key`. All keys are in bits per pass."""

    nominal_bits: float
    samples_bits: np.ndarray
    protocol: str
    inputs: dict[str, np.ndarray] = field(default_factory=dict)
    level: float = 0.90

    @property
    def median_bits(self) -> float:
        return float(np.median(self.samples_bits))

    @property
    def mean_bits(self) -> float:
        return float(np.mean(self.samples_bits))

    @property
    def interval_bits(self) -> tuple[float, float]:
        """Central ``level`` interval (default 5th–95th percentile)."""
        a = (1.0 - self.level) / 2.0
        lo, hi = np.quantile(self.samples_bits, [a, 1.0 - a])
        return float(lo), float(hi)

    @property
    def zero_key_probability(self) -> float:
        return float(np.mean(self.samples_bits <= 0.0))

    def sensitivity(self) -> dict[str, float]:
        """Spearman rank correlation between each sampled input and the key (which input dominates)."""
        out: dict[str, float] = {}
        rk = _rank(self.samples_bits)
        for name, x in self.inputs.items():
            if np.ptp(x) > 0 and np.ptp(rk) > 0:
                out[name] = float(np.corrcoef(_rank(x), rk)[0, 1])
        return out

    def summary(self) -> str:
        lo, hi = self.interval_bits
        return (f"key = {self.nominal_bits:.3g} bits (nominal), median {self.median_bits:.3g}, "
                f"{self.level:.0%} range {lo:.3g}–{hi:.3g}; P(no key) = {self.zero_key_probability:.0%}")


def _rank(x: np.ndarray) -> np.ndarray:
    order = np.argsort(x, kind="mergesort")
    r = np.empty(len(x))
    r[order] = np.arange(len(x))
    return r


def pass_key_from_arrays(arrays: PassArrays, protocol: str = "decoy", source_rate_hz: float = 1.0e8,
                         **protocol_kwargs: Any) -> float:
    """Pass-integrated key (bits) from :class:`~qeplar.propagation.PassArrays`.

    ``protocol`` is ``bb84``, ``decoy`` or ``decoy_finite``.
    """
    if len(arrays) == 0:
        return 0.0
    if protocol == "decoy_finite":
        from qeplar.finite_key import pass_finite_key

        return float(pass_finite_key(arrays.to_results(), pulse_rate_hz=source_rate_hz,
                                     **protocol_kwargs).key_length_bits)
    from qeplar.channel import bb84_secret_key_rate, decoy_bb84_key_rate

    eta, bg = arrays.transmittance_eta, arrays.background_rate_hz
    if protocol == "bb84":
        rates = np.array([float(bb84_secret_key_rate(e, source_rate_hz, b, **protocol_kwargs))
                          for e, b in zip(eta, bg)])
    elif protocol == "decoy":
        rates = np.array([decoy_bb84_key_rate(e, source_rate_hz, b, **protocol_kwargs) for e, b in zip(eta, bg)])
    else:
        raise ValueError(f"unknown protocol {protocol!r} (bb84 | decoy | decoy_finite)")
    return float(np.sum(rates) * arrays.step_s)


def monte_carlo_key(
    tle_lines: tuple[str, str] | str,
    station: GroundStation,
    n_samples: int = 200,
    protocol: str = "decoy",
    spec: UncertaintySpec | None = None,
    rng: np.random.Generator | int | None = None,
    level: float = 0.90,
    protocol_kwargs: dict[str, Any] | None = None,
    **simulate_kwargs: Any,
) -> KeyUncertainty:
    """Sample the uncertain inputs, re-simulate the pass and return the spread of the key.

    ``simulate_kwargs`` go to :func:`~qeplar.propagation.simulate_pass_arrays`
    (``duration_s``, ``step_s``, ``start_time_utc``, ``weather`` and so on). Their
    ``extinction_per_km``, ``cn2_ground`` and ``pointing_jitter_urad`` are the
    nominal values that the samples scatter around.

    Example
    -------
    >>> u = monte_carlo_key(tle, matera, n_samples=200, start_time_utc=t0, duration_s=600)  # doctest: +SKIP
    >>> print(u.summary())                                                                   # doctest: +SKIP
    key = 8.7e+07 bits (nominal), median 8.1e+07, 90% range 2.2e+07–2.5e+08; P(no key) = 0%
    """
    if n_samples < 2:
        raise ValueError("n_samples must be ≥ 2")
    if not 0 < level < 1:
        raise ValueError("level must be in (0, 1)")
    spec = spec or UncertaintySpec()
    g = rng if isinstance(rng, np.random.Generator) else np.random.default_rng(rng)
    pk = dict(protocol_kwargs or {})
    src = float(simulate_kwargs.get("source_rate_hz", 1.0e8))
    weather = WeatherProfile(simulate_kwargs.get("weather", WeatherProfile.CLEAR_NIGHT))
    ext0 = simulate_kwargs.pop("extinction_per_km", None)
    if ext0 is None:
        ext0 = EXTINCTION_PER_KM[weather]
    cn2_0 = float(simulate_kwargs.pop("cn2_ground", 1.0e-14))
    jit0 = float(simulate_kwargs.pop("pointing_jitter_urad", 0.0))

    nominal = simulate_pass_arrays(tle_lines, station, extinction_per_km=ext0, cn2_ground=cn2_0,
                                   pointing_jitter_urad=jit0, **simulate_kwargs)
    nominal_bits = pass_key_from_arrays(nominal, protocol, src, **pk)

    ext = ext0 * np.exp(spec.extinction_sigma_ln * g.standard_normal(n_samples))
    cn2 = cn2_0 * np.exp(spec.cn2_sigma_ln * g.standard_normal(n_samples))
    jit = np.hypot(jit0, spec.pointing_jitter_sigma_urad * np.abs(g.standard_normal(n_samples)))
    off = spec.model_sigma_db * g.standard_normal(n_samples)
    bits = np.empty(n_samples)
    for i in range(n_samples):
        arr = simulate_pass_arrays(tle_lines, station, extinction_per_km=float(ext[i]), cn2_ground=float(cn2[i]),
                                   pointing_jitter_urad=float(jit[i]), **simulate_kwargs)
        if len(arr):
            arr.transmittance_eta = np.clip(arr.transmittance_eta * 10.0 ** (-off[i] / 10.0), 0.0, 1.0)
        bits[i] = max(pass_key_from_arrays(arr, protocol, src, **pk), 0.0)
    inputs = {"extinction_per_km": ext, "cn2_ground": cn2, "pointing_jitter_urad": jit, "model_offset_db": off}
    return KeyUncertainty(nominal_bits=max(nominal_bits, 0.0), samples_bits=bits, protocol=protocol,
                          inputs=inputs, level=level)


def lognormal_interval(median: float, sigma_ln: float, level: float = 0.90) -> tuple[float, float]:
    """Central interval of a log-normal: a quick analytic check of :func:`monte_carlo_key` bands."""
    from statistics import NormalDist

    z = NormalDist().inv_cdf(0.5 + level / 2.0)
    return median * math.exp(-z * sigma_ln), median * math.exp(z * sigma_ln)
