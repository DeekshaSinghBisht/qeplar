"""Atmospheric channel model: attenuation, turbulence, geometry.

Implements the standard free-space optical link budget used in
satellite QKD literature (Vallone et al., Phys. Rev. Lett. 115, 040502
(2015); Bourgoin et al., New J. Phys. 15, 023006 (2013);
Villoresi et al., New J. Phys. 10, 033038 (2008)):

* Geometric (diffraction/divergence) loss
* Beer–Lambert atmospheric extinction
* Hufnagel–Valley turbulence profile → Fried parameter & scintillation

All functions are pure (no I/O) and vectorisation-friendly: scalar
inputs return floats, array inputs return arrays where sensible.
"""

from __future__ import annotations

import math

import numpy as np

# NumPy ≥ 2.0 renamed trapz → trapezoid; support both.
_trapezoid = getattr(np, "trapezoid", None) or np.trapz

# ---------------------------------------------------------------------------
# Airmass & extinction
# ---------------------------------------------------------------------------

def airmass(elevation_deg: float | np.ndarray) -> float | np.ndarray:
    """Relative optical airmass (plane-parallel approximation).

    ``AM = 1 / sin(elevation)``, clipped to a maximum of 38
    (elevation ≈ 1.5°) to avoid divergence at the horizon.
    """
    elev_rad = np.radians(np.asarray(elevation_deg, dtype=float))
    sin_el = np.sin(elev_rad)
    # Avoid division by zero / negative values below horizon
    sin_el = np.where(sin_el <= 0.0, np.nan, sin_el)
    am = 1.0 / sin_el
    am = np.minimum(am, 38.0)
    # Scalar in → scalar out
    if np.ndim(elevation_deg) == 0:
        return float(am)
    return am


#: Effective scale height (km) of the attenuating atmosphere (aerosol +
#: molecular). Optical depth at zenith is ``alpha * H``.
ATMOSPHERE_SCALE_HEIGHT_KM: float = 6.0


def beer_lambert_transmittance(
    slant_range_km: float | np.ndarray,
    elevation_deg: float | np.ndarray,
    extinction_per_km: float = 0.02,
    scale_height_km: float = ATMOSPHERE_SCALE_HEIGHT_KM,
) -> float | np.ndarray:
    """Atmospheric transmittance via the Beer–Lambert law.

    The attenuating atmosphere is modelled as an exponential layer with
    sea-level extinction coefficient ``alpha`` (per km) and scale height
    ``H``. Integrating ``alpha * exp(-h/H)`` along a slant path gives a
    zenith optical depth ``tau_0 = alpha * H`` and

    ``T_atm = exp(-alpha * min(L, H * AM))``

    where ``AM`` is the airmass and ``L`` the slant range (the ``min``
    only matters for paths that end inside the atmosphere). Below the
    horizon (elevation ≤ 0) transmittance is 0.

    With the defaults (clear night, alpha = 0.02 /km, H = 6 km) the
    zenith transmittance is ≈ 0.89, consistent with measured
    clear-sky values at 800 nm.
    """
    L = np.asarray(slant_range_km, dtype=float)
    am = np.asarray(airmass(elevation_deg), dtype=float)
    path_km = np.minimum(L, scale_height_km * am)
    t = np.exp(-extinction_per_km * path_km)
    t = np.where(np.asarray(elevation_deg, dtype=float) <= 0.0, 0.0, t)
    t = np.nan_to_num(np.clip(t, 0.0, 1.0), nan=0.0)
    if np.ndim(slant_range_km) == 0 and np.ndim(elevation_deg) == 0:
        return float(t)
    return t


# ---------------------------------------------------------------------------
# Geometric loss
# ---------------------------------------------------------------------------

def geometric_transmittance(
    slant_range_km: float | np.ndarray,
    telescope_diameter_m: float = 1.0,
    beam_divergence_urad: float = 10.0,
) -> float | np.ndarray:
    """Fraction of beam power collected by a circular aperture.

    Gaussian-beam approximation: spot radius at range ``L`` is
    ``w = theta * L`` (theta = 1/e^2 half-angle divergence, small-angle
    approx.). Collection efficiency for aperture radius ``a``:

    ``eta_geo = 1 - exp(-2 * (a / w)^2)``

    This reduces to ``2 (a/w)^2 = D^2 / (2 theta^2 L^2)`` in the
    far-field limit (``a << w``), the standard Gaussian-beam
    link-budget expression.
    """
    L_m = np.asarray(slant_range_km, dtype=float) * 1000.0
    theta = beam_divergence_urad * 1e-6
    a = telescope_diameter_m / 2.0
    w = theta * L_m
    w = np.where(w <= 0.0, np.inf, w)
    eta = 1.0 - np.exp(-2.0 * (a / w) ** 2)
    eta = np.clip(eta, 0.0, 1.0)
    if np.ndim(slant_range_km) == 0:
        return float(eta)
    return eta


def total_transmittance(
    slant_range_km: float | np.ndarray,
    elevation_deg: float | np.ndarray,
    telescope_diameter_m: float = 1.0,
    beam_divergence_urad: float = 10.0,
    system_efficiency: float = 0.5,
    extinction_per_km: float = 0.02,
) -> float | np.ndarray:
    """Total channel transmittance ``eta = eta_geo * eta_atm * eta_sys``."""
    eta_geo = np.asarray(
        geometric_transmittance(slant_range_km, telescope_diameter_m, beam_divergence_urad),
        dtype=float,
    )
    eta_atm = np.asarray(
        beer_lambert_transmittance(slant_range_km, elevation_deg, extinction_per_km),
        dtype=float,
    )
    eta = eta_geo * eta_atm * system_efficiency
    eta = np.clip(eta, 0.0, 1.0)
    if np.ndim(slant_range_km) == 0 and np.ndim(elevation_deg) == 0:
        return float(eta)
    return eta


def link_budget_db(
    slant_range_km: float,
    elevation_deg: float,
    telescope_diameter_m: float = 1.0,
    beam_divergence_urad: float = 10.0,
    system_efficiency: float = 0.5,
    extinction_per_km: float = 0.02,
) -> float:
    """Total link loss in dB (positive = loss)."""
    eta = total_transmittance(
        slant_range_km, elevation_deg, telescope_diameter_m,
        beam_divergence_urad, system_efficiency, extinction_per_km,
    )
    if eta <= 0.0:
        return float("inf")
    return -10.0 * math.log10(eta)


# ---------------------------------------------------------------------------
# Hufnagel–Valley turbulence
# ---------------------------------------------------------------------------

def hufnagel_valley_cn2(
    altitude_m: float | np.ndarray,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> float | np.ndarray:
    """Hufnagel–Valley refractive-index structure constant ``Cn²(h)``.

    ``Cn²(h) = 5.94e-53 (v/27)² h¹⁰ exp(-h/1000)
              + 2.7e-16 exp(-h/1500)
              + Cn²(0) exp(-h/100)``

    with ``h`` in metres. Standard HV parameters (v = 21 m/s).
    """
    h = np.asarray(altitude_m, dtype=float)
    h = np.maximum(h, 0.0)
    term1 = 5.94e-53 * (wind_rms_ms / 27.0) ** 2 * h**10 * np.exp(-h / 1000.0)
    term2 = 2.7e-16 * np.exp(-h / 1500.0)
    term3 = cn2_ground * np.exp(-h / 100.0)
    cn2 = term1 + term2 + term3
    if np.ndim(altitude_m) == 0:
        return float(cn2)
    return cn2


def _hv_integral_cn2(
    cn2_ground: float = 1.0e-14, wind_rms_ms: float = 21.0, h_max_m: float = 20000.0
) -> float:
    """Numerical integral of HV Cn² from 0 to ``h_max`` (m^(1/3))."""
    h = np.linspace(0.0, h_max_m, 2001)
    cn2 = hufnagel_valley_cn2(h, cn2_ground, wind_rms_ms)
    return float(_trapezoid(cn2, h))


# Pre-computed once at import (fast: 2001-point trapezoid)
_HV_INTEGRAL_DEFAULT = _hv_integral_cn2()


def fried_parameter(
    elevation_deg: float | np.ndarray,
    wavelength_nm: float = 810.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> float | np.ndarray:
    """Fried parameter ``r0`` (metres) for a slant path.

    ``r0 = [0.423 k² sec(ζ) ∫Cn² dh]^(-3/5)``

    where ``ζ`` is the zenith angle (90° − elevation) and ``k = 2π/λ``.
    At zenith, 810 nm, standard HV: r0 ≈ 0.15–0.25 m.
    """
    elev = np.asarray(elevation_deg, dtype=float)
    zenith_rad = np.radians(90.0 - elev)
    sec_z = 1.0 / np.maximum(np.cos(zenith_rad), 1e-3)
    k = 2.0 * math.pi / (wavelength_nm * 1e-9)
    if cn2_ground == 1.0e-14 and wind_rms_ms == 21.0:
        integral = _HV_INTEGRAL_DEFAULT
    else:
        integral = _hv_integral_cn2(cn2_ground, wind_rms_ms)
    r0 = (0.423 * k**2 * sec_z * integral) ** (-3.0 / 5.0)
    # Below horizon: no meaningful r0
    r0 = np.where(elev <= 0.0, 0.0, r0)
    if np.ndim(elevation_deg) == 0:
        return float(r0)
    return r0


def _hv_moment_56(
    cn2_ground: float = 1.0e-14, wind_rms_ms: float = 21.0, h_max_m: float = 30000.0
) -> float:
    """``∫ Cn²(h) h^(5/6) dh`` over the HV profile (m^(7/6)).

    Uses a log-spaced grid so the 100 m ground layer and the ~10 km
    tropopause bump are both resolved.
    """
    h = np.concatenate([[0.0], np.geomspace(0.01, h_max_m, 20000)])
    integrand = hufnagel_valley_cn2(h, cn2_ground, wind_rms_ms) * h ** (5.0 / 6.0)
    return float(_trapezoid(integrand, h))


_HV_MOMENT56_DEFAULT = _hv_moment_56()


def rytov_variance_downlink(
    elevation_deg: float | np.ndarray,
    wavelength_nm: float = 810.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> float | np.ndarray:
    """Plane-wave Rytov variance for a space-to-ground (downlink) path.

    ``σ_R² = 2.25 k^(7/6) sec^(11/6)(ζ) ∫ Cn²(h) h^(5/6) dh``

    (Andrews & Phillips 2005, ch. 12). The beam is effectively a plane
    wave when it reaches the turbulent layer, and only the lowest
    ~20 km contribute, so the result depends on elevation, not on the
    satellite's slant range. Zero below the horizon.
    """
    elev = np.asarray(elevation_deg, dtype=float)
    zenith_rad = np.radians(90.0 - elev)
    sec_z = 1.0 / np.maximum(np.cos(zenith_rad), 1e-3)
    k = 2.0 * math.pi / (wavelength_nm * 1e-9)
    if cn2_ground == 1.0e-14 and wind_rms_ms == 21.0:
        moment = _HV_MOMENT56_DEFAULT
    else:
        moment = _hv_moment_56(cn2_ground, wind_rms_ms)
    sigma_r2 = 2.25 * k ** (7.0 / 6.0) * sec_z ** (11.0 / 6.0) * moment
    sigma_r2 = np.where(elev <= 0.0, 0.0, sigma_r2)
    if np.ndim(elevation_deg) == 0:
        return float(sigma_r2)
    return sigma_r2


def scintillation_index(
    slant_range_km: float | np.ndarray,
    elevation_deg: float | np.ndarray,
    wavelength_nm: float = 810.0,
    cn2_ground: float = 1.0e-14,
    wind_rms_ms: float = 21.0,
) -> float | np.ndarray:
    """Point-receiver scintillation index ``σ_I²`` for a downlink.

    Weak-to-strong plane-wave expression (Andrews & Phillips 2005):

    ``σ_I² = exp[0.49σ_R² / (1 + 1.11σ_R^(12/5))^(7/6)
                + 0.51σ_R² / (1 + 0.69σ_R^(12/5))^(5/6)] − 1``

    with ``σ_R²`` from :func:`rytov_variance_downlink`. It reduces to
    ``σ_R²`` in weak turbulence and saturates smoothly in strong
    turbulence. This is the *point-receiver* value; aperture averaging
    in a large telescope reduces the fading of the collected power, so
    using it for key-rate fading is conservative.

    ``slant_range_km`` is accepted for API compatibility. For a
    downlink only the near-ground turbulence matters, so the slant
    range is used only to return 0 for degenerate (non-positive) paths.
    """
    sigma_r2 = np.asarray(
        rytov_variance_downlink(elevation_deg, wavelength_nm, cn2_ground, wind_rms_ms), dtype=float
    )
    sr = np.sqrt(sigma_r2)
    x = sr ** (12.0 / 5.0)
    ln_term = 0.49 * sigma_r2 / (1.0 + 1.11 * x) ** (7.0 / 6.0) + 0.51 * sigma_r2 / (
        1.0 + 0.69 * x
    ) ** (5.0 / 6.0)
    sigma_i2 = np.expm1(ln_term)
    L = np.asarray(slant_range_km, dtype=float)
    sigma_i2 = np.where(L <= 0.0, 0.0, sigma_i2)
    if np.ndim(slant_range_km) == 0 and np.ndim(elevation_deg) == 0:
        return float(sigma_i2)
    return sigma_i2
