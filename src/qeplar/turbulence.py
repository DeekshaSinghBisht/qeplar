"""Turbulence effects on the *receiver* side of a downlink, plus beam wander.

The Beer–Lambert and geometric terms in :mod:`qeplar.atmosphere` describe
how much light reaches the telescope pupil. Turbulence also changes what
happens *after* the pupil:

* **Field-stop / multimode-fibre coupling.** The focal spot broadens from
  the diffraction limit ``~λ/D`` to the seeing limit ``~λ/r0``. A receiver
  whose field stop (or multimode fibre core) subtends a small angle loses
  the light that falls outside it. Because ``r0 ∝ sin(el)^{3/5}``, this loss
  grows towards the horizon. Computed exactly from the short-exposure
  Kolmogorov optical transfer function (Fried 1966) as encircled energy.
* **Single-mode-fibre coupling** (Dikmelik & Davidson 2005). This matters
  for fibre-coupled telecom receivers: ``η ≈ 0.81`` without turbulence,
  dropping roughly as ``(r0/D)²`` once ``D ≫ r0``.
* **Tilt / angle-of-arrival** variance (Tyler 1994). This is what the receiver's
  fine-tracking loop must remove.
* **Beam wander.** Large for *uplinks*, where turbulence sits next to the
  transmitter (Andrews & Phillips 2005, ch. 12). Negligible for downlinks,
  because the beam is metres wide when it meets the atmosphere and the
  lever arm is only the ~10 km from the turbulence to the receiver.
  :func:`beam_wander_downlink_m2` quantifies this, so users need not take
  it on faith.

The Hufnagel–Valley integral here is referenced to the *site altitude*.
The free-atmosphere terms are functions of altitude above sea level, and the
100 m surface layer follows the local ground. A 3 km site such as
Delingha therefore sees a larger ``r0`` than a sea-level site.
"""

from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from qeplar.atmosphere import _trapezoid

__all__ = [
    "beam_wander_downlink_m2",
    "beam_wander_uplink_m2",
    "encircled_energy",
    "field_stop_coupling",
    "fried_parameter_site",
    "smf_coupling_efficiency",
    "tilt_variance_rad2",
]


# --------------------------------------------------------------------------- Cn² profile


def _hv_free(h_asl: np.ndarray, wind_rms_ms: float) -> np.ndarray:
    """HV free-atmosphere terms (altitude above sea level, m)."""
    return (5.94e-53 * (wind_rms_ms / 27.0) ** 2 * h_asl**10 * np.exp(-h_asl / 1000.0)
            + 2.7e-16 * np.exp(-h_asl / 1500.0))


@lru_cache(maxsize=64)
@lru_cache(maxsize=256)
def _site_moments(station_altitude_m: float, cn2_ground: float, wind_rms_ms: float) -> tuple[float, float]:
    """``(∫Cn² dh, ∫Cn² (h−h_s)² dh)`` from the site to 30 km (SI units)."""
    hs = max(float(station_altitude_m), 0.0)
    z = np.concatenate([[0.0], np.geomspace(0.01, 30_000.0 - hs, 20_000)])  # height above site
    cn2 = _hv_free(hs + z, wind_rms_ms) + cn2_ground * np.exp(-z / 100.0)
    return float(_trapezoid(cn2, z)), float(_trapezoid(cn2 * z**2, z))


def fried_parameter_site(
    elevation_deg: float | np.ndarray,
    wavelength_nm: float = 810.0,
    station_altitude_m: float = 0.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> float | np.ndarray:
    """Slant-path Fried parameter ``r0`` (m) for a site at ``station_altitude_m``.

    ``r0 = [0.423 k² sec ζ ∫_{h_s}^{∞} Cn²(h) dh]^{-3/5}``. Here the
    Hufnagel–Valley free-atmosphere terms use altitude above sea level, and
    the surface layer uses height above the site. With ``station_altitude_m=0``
    this equals :func:`qeplar.atmosphere.fried_parameter`. Accepts an
    array of elevations (returns 0 at or below the horizon).
    """
    if np.ndim(elevation_deg) == 0:
        if elevation_deg <= 0.0:
            return 0.0
        mu0, _ = _site_moments(station_altitude_m, cn2_ground, wind_rms_ms)
        k = 2.0 * math.pi / (wavelength_nm * 1e-9)
        sec_z = 1.0 / math.sin(math.radians(elevation_deg))
        return float((0.423 * k**2 * sec_z * mu0) ** (-3.0 / 5.0))
    el = np.asarray(elevation_deg, dtype=float)
    mu0, _ = _site_moments(station_altitude_m, cn2_ground, wind_rms_ms)
    k = 2.0 * math.pi / (wavelength_nm * 1e-9)
    up = el > 0.0
    out = np.zeros_like(el)
    out[up] = (0.423 * k**2 / np.sin(np.radians(el[up])) * mu0) ** (-3.0 / 5.0)
    return out


# --------------------------------------------------------------------------- tilt, wander


def tilt_variance_rad2(telescope_diameter_m: float, r0_m: float, wavelength_nm: float = 810.0) -> float:
    """One-axis gradient-tilt (angle-of-arrival) variance, rad².

    ``σ²_G = 0.170 (λ/D)² (D/r0)^{5/3}`` (Tyler 1994, Kolmogorov, infinite
    outer scale). The receiver's fine-tracking loop must follow this
    image motion. Micius ground stations report 0.41 µrad residual tracking
    error (Yin et al. 2017).
    """
    if r0_m <= 0.0:
        return float("inf")
    lam = wavelength_nm * 1e-9
    return 0.170 * (lam / telescope_diameter_m) ** 2 * (telescope_diameter_m / r0_m) ** (5.0 / 3.0)


def beam_wander_uplink_m2(
    elevation_deg: float,
    satellite_altitude_km: float,
    beam_radius_m: float,
    wavelength_nm: float = 810.0,
    station_altitude_m: float = 0.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> float:
    """Long-term beam-wander variance ``<r_c²>`` (m², two-axis) of an *uplink*.

    Collimated Gaussian beam of radius ``W0`` launched from the ground,
    Kolmogorov turbulence (Andrews & Phillips 2005, eq. 12.48):

    ``<r_c²> = 0.54 (H − h0)² sec²ζ (λ / 2W0)² (2W0 / r0)^{5/3}``

    with ``r0`` the slant-path Fried parameter at the transmitter. Example:
    a 15 cm beam radius at 45° to a 500 km satellite gives an RMS wander
    of ~4 m (~6 µrad), comparable to the diffraction spread. This is
    why uplinks lose 10–20 dB more than downlinks.
    """
    r0 = float(fried_parameter_site(elevation_deg, wavelength_nm, station_altitude_m, cn2_ground, wind_rms_ms))
    if r0 <= 0.0:
        return float("inf")
    lam = wavelength_nm * 1e-9
    sec_z = 1.0 / math.sin(math.radians(elevation_deg))
    path = (satellite_altitude_km * 1e3 - station_altitude_m)
    return (0.54 * path**2 * sec_z**2 * (lam / (2.0 * beam_radius_m)) ** 2
            * (2.0 * beam_radius_m / r0) ** (5.0 / 3.0))


def beam_wander_downlink_m2(
    elevation_deg: float,
    beam_radius_at_ground_m: float,
    station_altitude_m: float = 0.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> float:
    """Geometric-optics estimate of downlink beam-wander variance (m², two-axis).

    A turbulent layer at height ``z`` above the receiver tilts a beam of
    diameter ``2W`` by ``<α²> = 2 × 2.84 (2W)^{-1/3} Cn² dz`` (two-axis
    G-tilt, Tyler 1994). The tilt displaces the spot by ``α z sec ζ``:

    ``<r_c²> ≈ 5.68 (2W)^{-1/3} sec³ζ ∫ Cn²(z) z² dz``

    For a LEO downlink ``W`` is several metres, so ``<r_c²>^{1/2}`` is only
    millimetres to centimetres. That is negligible against the beam, and is
    why Qeplar omits it from downlink link budgets.
    """
    if elevation_deg <= 0.0:
        return 0.0
    _, mu2 = _site_moments(station_altitude_m, cn2_ground, wind_rms_ms)
    sec_z = 1.0 / math.sin(math.radians(elevation_deg))
    return 5.68 * (2.0 * beam_radius_at_ground_m) ** (-1.0 / 3.0) * sec_z**3 * mu2


# --------------------------------------------------------------------------- focal-plane coupling


def _bessel_j1(x: np.ndarray) -> np.ndarray:
    """Bessel J1 (Abramowitz & Stegun 9.4.4 / 9.4.6), |error| < 1e-7."""
    x = np.asarray(x, dtype=float)
    ax = np.abs(x)
    out = np.empty_like(ax)
    small = ax < 3.0
    y = (ax[small] / 3.0) ** 2
    out[small] = ax[small] * (0.5 + y * (-0.56249985 + y * (0.21093573 + y * (-0.03954289 + y * (
        0.00443319 + y * (-0.00031761 + y * 0.00001109))))))
    big = ~small
    z = 3.0 / ax[big]
    f1 = 0.79788456 + z * (0.00000156 + z * (0.01659667 + z * (0.00017105 + z * (
        -0.00249511 + z * (0.00113653 - z * 0.00020033)))))
    t1 = ax[big] - 2.35619449 + z * (0.12499612 + z * (0.00005650 + z * (-0.00637879 + z * (
        0.00074348 + z * (0.00079824 - z * 0.00029166)))))
    out[big] = f1 * np.cos(t1) / np.sqrt(ax[big])
    return np.where(x < 0, -out, out)


def _telescope_otf(x: np.ndarray, obscuration: float = 0.0) -> np.ndarray:
    """Diffraction OTF of a circular pupil (``x = λf/D``), optional central obscuration."""
    def circ(u: np.ndarray) -> np.ndarray:
        u = np.clip(u, 0.0, 1.0)
        return (2.0 / math.pi) * (np.arccos(u) - u * np.sqrt(1.0 - u**2))

    if obscuration <= 0.0:
        return circ(x)
    # Annulus OTF via autocorrelation decomposition (O'Neill 1956)
    e = obscuration
    a = circ(x)
    b = e**2 * circ(x / e)
    # cross term: overlap of the full disc with the obscuration disc
    def overlap(u: np.ndarray) -> np.ndarray:
        # area of intersection of discs of radii 1 and e separated by 2u, normalised by π
        d = 2.0 * u
        out = np.zeros_like(d)
        inside = d <= 1.0 - e
        out[inside] = e**2
        part = (d > 1.0 - e) & (d < 1.0 + e)
        dd = d[part]
        c1 = np.clip((dd**2 + 1.0 - e**2) / (2.0 * dd), -1.0, 1.0)
        c2 = np.clip((dd**2 + e**2 - 1.0) / (2.0 * dd * e), -1.0, 1.0)
        area = (np.arccos(c1) + e**2 * np.arccos(c2)
                - 0.5 * np.sqrt(np.clip((-dd + 1 + e) * (dd + 1 - e) * (dd - 1 + e) * (dd + 1 + e), 0, None)))
        out[part] = area / math.pi
        return out
    return np.clip((a + b - 2.0 * overlap(x)) / (1.0 - e**2), 0.0, 1.0)


def encircled_energy(
    radius_rad: float,
    telescope_diameter_m: float,
    r0_m: float | None,
    wavelength_nm: float = 810.0,
    tilt_corrected: bool = True,
    residual_jitter_rad: float = 0.0,
    obscuration: float = 0.0,
    n_freq: int = 2048,
) -> float:
    """Fraction of the collected power inside a focal-plane circle of angular radius ``radius_rad``.

    ``EE(θ) = 2πθ ∫₀^{D/λ} T(f) J₁(2πθf) df`` with the system OTF
    ``T = T_tel · T_atm · T_jit`` (spatial frequency ``f`` in cycles/rad):

    * ``T_tel``: circular pupil, optionally centrally obscured;
    * ``T_atm``: Kolmogorov, short exposure if the tilt is tracked out,
      ``exp{−3.44 (λf/r0)^{5/3} [1 − (λf/D)^{1/3}]}``, otherwise long exposure
      without the bracket (Fried 1966);
    * ``T_jit = exp(−2π² σ² f²)``: residual Gaussian tracking jitter
      (σ per axis).

    ``r0_m=None`` means no turbulence (Airy pattern: EE(1.22 λ/D) = 0.838).
    ``n_freq`` is the minimum number of frequency samples. More are used
    automatically for large radii, so that the Bessel oscillations are resolved.
    """
    if radius_rad <= 0.0:
        return 0.0
    lam = wavelength_nm * 1e-9
    fc = telescope_diameter_m / lam
    # J1(2πθf) has θ·fc oscillations on [0, fc]; keep >= 64 samples per period
    n = int(min(max(n_freq, 64.0 * radius_rad * fc + 1.0), 4_000_000))
    f = np.linspace(0.0, fc, n)
    x = f / fc
    otf = _telescope_otf(x, obscuration)
    if r0_m is not None:
        if r0_m <= 0.0:
            return 0.0
        phase = 3.44 * (lam * f / r0_m) ** (5.0 / 3.0)
        if tilt_corrected:
            phase = phase * (1.0 - x ** (1.0 / 3.0))
        otf = otf * np.exp(-phase)
    if residual_jitter_rad > 0.0:
        otf = otf * np.exp(-2.0 * math.pi**2 * residual_jitter_rad**2 * f**2)
    integral = float(_trapezoid(otf * _bessel_j1(2.0 * math.pi * radius_rad * f), f))
    ee = 2.0 * math.pi * radius_rad * integral
    return float(min(max(ee, 0.0), 1.0))


def encircled_energy_array(
    radius_rad: float,
    telescope_diameter_m: float,
    r0_m: np.ndarray,
    wavelength_nm: float = 810.0,
    tilt_corrected: bool = True,
    residual_jitter_rad: float = 0.0,
    obscuration: float = 0.0,
    n_freq: int = 2048,
    chunk: int = 256,
) -> np.ndarray:
    """:func:`encircled_energy` for an array of Fried parameters (same grid, identical results).

    The pupil OTF, jitter OTF and Bessel kernel do not depend on ``r0``, so
    they are computed once and only the turbulence OTF is evaluated per
    element (in chunks of ``chunk`` rows). ``r0 <= 0`` gives 0.
    """
    r0 = np.asarray(r0_m, dtype=float)
    out = np.zeros(r0.shape)
    if radius_rad <= 0.0 or r0.size == 0:
        return out
    lam = wavelength_nm * 1e-9
    fc = telescope_diameter_m / lam
    n = int(min(max(n_freq, 64.0 * radius_rad * fc + 1.0), 4_000_000))
    f = np.linspace(0.0, fc, n)
    x = f / fc
    base = _telescope_otf(x, obscuration)
    if residual_jitter_rad > 0.0:
        base = base * np.exp(-2.0 * math.pi**2 * residual_jitter_rad**2 * f**2)
    kernel = base * _bessel_j1(2.0 * math.pi * radius_rad * f)
    shape = 3.44 * (lam * f) ** (5.0 / 3.0)
    if tilt_corrected:
        shape = shape * (1.0 - x ** (1.0 / 3.0))
    flat = r0.ravel()
    res = np.zeros(flat.size)
    valid = np.flatnonzero(flat > 0.0)
    rows = max(1, min(chunk, int(2.0e7 // max(n, 1))))
    for start in range(0, valid.size, rows):
        idx = valid[start:start + rows]
        otf = np.exp(-np.outer(flat[idx] ** (-5.0 / 3.0), shape)) * kernel
        res[idx] = 2.0 * math.pi * radius_rad * np.asarray(_trapezoid(otf, f, axis=1))
    return np.clip(res, 0.0, 1.0).reshape(r0.shape)


def field_stop_coupling(
    field_of_view_urad: float,
    telescope_diameter_m: float,
    r0_m: float | None,
    wavelength_nm: float = 810.0,
    tilt_corrected: bool = True,
    residual_jitter_urad: float = 0.0,
    obscuration: float = 0.0,
) -> float:
    """Coupling through a circular field stop (or multimode fibre core) of *full* angle ``field_of_view_urad``.

    Thin wrapper around :func:`encircled_energy` with radius = FOV/2.
    Example: a 1 m telescope at 810 nm with a 20 µrad field stop couples
    ≈92 % at zenith and ≈75 % at 20° elevation under HV-5/7 at sea level
    (tilt-corrected; ≈90 % and ≈65 % long-exposure).
    The loss is elevation-dependent and adds to Beer–Lambert extinction.
    """
    return encircled_energy(0.5 * field_of_view_urad * 1e-6, telescope_diameter_m, r0_m,
                            wavelength_nm, tilt_corrected, residual_jitter_urad * 1e-6, obscuration)


def _i0e(z: np.ndarray) -> np.ndarray:
    """Exponentially scaled modified Bessel ``I0(z) e^{−z}`` (z ≥ 0)."""
    z = np.asarray(z, dtype=float)
    out = np.empty_like(z)
    small = z < 500.0
    out[small] = np.i0(z[small]) * np.exp(-z[small])
    zb = z[~small]
    out[~small] = (1.0 + 1.0 / (8.0 * zb) + 9.0 / (128.0 * zb**2)) / np.sqrt(2.0 * math.pi * zb)
    return out


def smf_coupling_efficiency(
    telescope_diameter_m: float,
    r0_m: float | None,
    a: float = 1.121,
    n: int = 400,
) -> float:
    """Average single-mode-fibre coupling efficiency through Kolmogorov turbulence.

    Dikmelik & Davidson (2005), eq. 13 (unobstructed pupil, optimal mode
    match ``a = 1.121``):

    ``η = 8a² ∫₀¹∫₀¹ exp[−(a² + A_R/A_c)(x₁² + x₂²)] I₀(2 A_R x₁x₂ / A_c) x₁x₂ dx₁dx₂``

    with ``A_R/A_c = (D / 2ρ₀)²`` and the coherence radius ``ρ₀ = r0 / 2.1``.
    No turbulence gives 0.8145; ``D/r0 = 1, 2, 5`` give ≈0.42, 0.17, 0.032.
    """
    if r0_m is None:
        ratio = 0.0
    else:
        if r0_m <= 0.0:
            return 0.0
        ratio = (telescope_diameter_m * 2.1 / (2.0 * r0_m)) ** 2
    x = (np.arange(n) + 0.5) / n
    x1, x2 = np.meshgrid(x, x, indexing="ij")
    arg = 2.0 * ratio * x1 * x2
    integrand = (np.exp(-a**2 * (x1**2 + x2**2) - ratio * (x1 - x2) ** 2) * _i0e(arg) * x1 * x2)
    return float(8.0 * a**2 * integrand.sum() / n**2)
