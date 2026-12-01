"""Daytime and twilight sky radiance toward the satellite.

Two models for the scattered-sunlight background, both depending on where
the satellite is relative to the sun, not only on the solar elevation:

1. **CIE angular model** (:func:`cie_relative_radiance`,
   :func:`cie_sky_background_scale`). The CIE S 011/E:2003 *standard general
   sky* (Darula & Kittler 2002) gives the sky radiance in any direction
   relative to the zenith from a gradation function ``φ(Z)`` (horizon
   brightening) and a scattering indicatrix ``f(χ)`` (solar aureole and
   Rayleigh ``cos²χ`` term), where ``χ`` is the angle from the sun. The
   absolute level stays the solar-elevation curve of
   :func:`qeplar.solar.sky_background_scale`, interpreted as the zenith
   value, so this is the v0.6 model plus a measured angular distribution.

2. **Radiative transfer** (:func:`sky_radiance_rt`). This computes the
   absolute spectral radiance (W m⁻² sr⁻¹ nm⁻¹) by integrating the scattered
   sunlight along the line of sight through a spherical-shell atmosphere:

   * molecular (Rayleigh) and aerosol (Henyey–Greenstein) scattering with
     exponential profiles;
   * the extraterrestrial solar spectrum from a 5772 K blackbody scaled to
     the total solar irradiance;
   * sunlight attenuated along its own slant path to every scattering point,
     integrated numerically so that grazing (twilight) rays are handled;
   * the **Earth's shadow**: points that the sun cannot see contribute
     nothing, which gives civil and nautical twilight from the geometry with
     no fitted anchors;
   * extinction between the scattering point and the observer;
   * a first-order multiple-scattering correction ``1 + τ_s`` (the vertical
     scattering optical depth), off with ``multiple_scattering=False``.

   It is the single-scattering approximation of the radiative-transfer
   equation (Liou 2002, §3.4; Chandrasekhar 1960) with spherical geometry.
   Ground reflection and polarisation are neglected, and multiple
   scattering is approximate. These are good assumptions for clear skies
   in the near-infrared, where the scattering optical depth is ≲ 0.2.
   Turbid or cloudy skies need a full multiple-scattering solver
   (DISORT/libRadtran).

The radiance converts to the dimensionless *background scale* used by
:func:`qeplar.channel.background_photon_rate` through
:data:`NIGHT_SKY_RADIANCE_REF`, the reference clear-night radiance of
Qeplar's 1 kHz background reference.
"""

from __future__ import annotations

import math
from typing import Literal

import numpy as np
from pydantic import BaseModel, Field, field_validator

from qeplar.solar import sky_background_scale

#: Clear-night sky radiance (W m⁻² sr⁻¹ nm⁻¹) at ~800 nm that corresponds to
#: Qeplar's background scale 1 (1 kHz for a 1 m / 50 µrad / 1 nm receiver;
#: see :mod:`qeplar.models` and docs/physics.md §6).
NIGHT_SKY_RADIANCE_REF = 3.0e-7

_R_EARTH_KM = 6371.0
_H_PLANCK = 6.62607015e-34
_C_LIGHT = 2.99792458e8
_K_BOLTZ = 1.380649e-23
_T_SUN_K = 5772.0
_TSI_W_M2 = 1361.0
_SIGMA_SB = 5.670374419e-8

#: CIE S 011/E:2003 clear-sky types: (a, b, c, d, e).
CIE_SKY_TYPES: dict[int, tuple[float, float, float, float, float]] = {
    12: (-1.0, -0.32, 10.0, -3.0, 0.45),  # standard clear sky, low turbidity
    13: (-1.0, -0.32, 16.0, -3.0, 0.30),  # standard clear sky, polluted atmosphere
    14: (-1.0, -0.15, 16.0, -3.0, 0.30),  # cloudless turbid sky, broad solar corona
    15: (-1.0, -0.15, 24.0, -2.8, 0.15),  # white-blue turbid sky, broad solar corona
}


# ---------------------------------------------------------------------------
# Angles
# ---------------------------------------------------------------------------


def _unit_vectors(el_deg: np.ndarray, az_deg: np.ndarray) -> np.ndarray:
    """ENU unit vectors, shape ``(..., 3)``, from elevation and azimuth (from north, eastward)."""
    el, az = np.radians(el_deg), np.radians(az_deg)
    return np.stack([np.cos(el) * np.sin(az), np.cos(el) * np.cos(az), np.sin(el)], axis=-1)


def scattering_angle_deg(
    view_el_deg: float | np.ndarray,
    view_az_deg: float | np.ndarray,
    sun_el_deg: float | np.ndarray,
    sun_az_deg: float | np.ndarray,
) -> float | np.ndarray:
    """Angle between the line of sight and the sun (deg); 0 when looking at the sun."""
    u = _unit_vectors(np.asarray(view_el_deg, float), np.asarray(view_az_deg, float))
    s = _unit_vectors(np.asarray(sun_el_deg, float), np.asarray(sun_az_deg, float))
    out = np.degrees(np.arccos(np.clip(np.sum(u * s, axis=-1), -1.0, 1.0)))
    return float(out) if np.ndim(out) == 0 else out


# ---------------------------------------------------------------------------
# CIE standard general sky
# ---------------------------------------------------------------------------


def cie_relative_radiance(
    view_el_deg: float | np.ndarray,
    view_az_deg: float | np.ndarray,
    sun_el_deg: float | np.ndarray,
    sun_az_deg: float | np.ndarray,
    sky_type: int = 12,
) -> float | np.ndarray:
    """Sky radiance toward ``(view_el, view_az)`` relative to the zenith, CIE S 011/E:2003.

    ``L/L_z = f(χ) φ(Z) / (f(Z_s) φ(0))`` with
    ``φ(Z) = 1 + a exp(b / cos Z)`` and
    ``f(χ) = 1 + c [exp(d χ) − exp(d π/2)] + e cos² χ``,
    where ``Z`` is the view zenith angle, ``Z_s`` the solar zenith angle and
    ``χ`` the angle between the view direction and the sun. The model is
    defined for the sun above the horizon; the solar elevation is clamped
    to ≥ 0 and the view elevation to ≥ 0.5°.
    """
    if sky_type not in CIE_SKY_TYPES:
        raise ValueError(f"sky_type must be one of {sorted(CIE_SKY_TYPES)}")
    a, b, c, d, e = CIE_SKY_TYPES[sky_type]
    vel = np.maximum(np.asarray(view_el_deg, float), 0.5)
    sel = np.clip(np.asarray(sun_el_deg, float), 0.0, 90.0)
    z = np.radians(90.0 - vel)
    zs = np.radians(90.0 - sel)
    chi = np.radians(np.asarray(scattering_angle_deg(vel, view_az_deg, sel, sun_az_deg), float))

    def f(x: np.ndarray) -> np.ndarray:
        return 1.0 + c * (np.exp(d * x) - math.exp(d * math.pi / 2.0)) + e * np.cos(x) ** 2

    phi = 1.0 + a * np.exp(b / np.cos(z))
    phi0 = 1.0 + a * math.exp(b)
    out = f(chi) * phi / (f(zs) * phi0)
    return float(out) if np.ndim(out) == 0 else out


def cie_sky_background_scale(
    sun_el_deg: float | np.ndarray,
    sun_az_deg: float | np.ndarray,
    view_el_deg: float | np.ndarray,
    view_az_deg: float | np.ndarray,
    sky_type: int = 12,
) -> float | np.ndarray:
    """Background scale toward the satellite: the zenith level times the CIE angular factor.

    The zenith level is :func:`qeplar.solar.sky_background_scale` (solar
    elevation only). The angular factor :func:`cie_relative_radiance` applies
    fully for the sun above the horizon and fades out geometrically through
    civil twilight (sun at 0° → −6°), where the sky becomes nearly uniform
    on the scale that matters here. Night values are unchanged.
    """
    sun_el = np.asarray(sun_el_deg, float)
    base = np.asarray(sky_background_scale(sun_el), float)
    ratio = np.asarray(cie_relative_radiance(view_el_deg, view_az_deg, sun_el, sun_az_deg, sky_type), float)
    w = np.clip((sun_el + 6.0) / 6.0, 0.0, 1.0)
    out = base * ratio**w
    return float(out) if np.ndim(out) == 0 else out


# ---------------------------------------------------------------------------
# Radiative transfer
# ---------------------------------------------------------------------------


class SkyAtmosphere(BaseModel):
    """Clear-sky atmosphere for :func:`sky_radiance_rt`.

    Defaults describe a clear continental sky: 550 nm aerosol optical depth
    0.1 with Ångström exponent 1.3, 1.2 km aerosol scale height, single-
    scattering albedo 0.9 and asymmetry parameter 0.7 (d'Almeida et al.
    1991; Holben et al. 1998, AERONET climatology).
    """

    aerosol_optical_depth_550: float = Field(default=0.1, ge=0.0, le=5.0)
    angstrom_exponent: float = Field(default=1.3, ge=0.0, le=3.0)
    aerosol_scale_height_km: float = Field(default=1.2, gt=0.0, le=10.0)
    rayleigh_scale_height_km: float = Field(default=8.0, gt=0.0, le=15.0)
    single_scattering_albedo: float = Field(default=0.9, gt=0.0, le=1.0)
    asymmetry_parameter: float = Field(default=0.7, ge=0.0, lt=1.0)
    top_of_atmosphere_km: float = Field(default=100.0, ge=20.0, le=200.0)
    multiple_scattering: bool = Field(default=True, description="Apply the 1 + τ_s correction")
    n_los: int = Field(default=64, ge=8, le=1024, description="Quadrature points along the line of sight")
    n_sun: int = Field(default=32, ge=8, le=512, description="Quadrature points along each solar ray")
    surface_albedo: float | Literal["vegetation"] = Field(
        default=0.0,
        description="Lambertian ground albedo for the ground-reflection term (0 = off, the v0.7 behaviour), or "
                    "'vegetation' for a typical green-vegetation spectrum (see vegetation_albedo)",
    )

    @field_validator("surface_albedo")
    @classmethod
    def _albedo_range(cls, v: float | str) -> float | str:
        if isinstance(v, (int, float)) and not 0.0 <= float(v) <= 1.0:
            raise ValueError("surface_albedo must be in [0, 1] or 'vegetation'")
        return v

    def albedo_at(self, wavelength_nm: float) -> float:
        """Surface albedo at ``wavelength_nm``."""
        if self.surface_albedo == "vegetation":
            return float(vegetation_albedo(wavelength_nm))
        return float(self.surface_albedo)


def vegetation_albedo(wavelength_nm: float | np.ndarray) -> float | np.ndarray:
    """Typical green-vegetation Lambertian albedo with the red edge near 715 nm.

    About 0.05 in the red and 0.30 on the near-infrared plateau, joined by a
    logistic step of width 15 nm. These are generic values from vegetation
    reflectance spectra (for example the ASTER/ECOSTRESS spectral library;
    Baldridge et al. 2009), not fitted to any sky data.
    """
    w = np.asarray(wavelength_nm, dtype=float)
    a = 0.05 + 0.25 / (1.0 + np.exp(-(w - 715.0) / 15.0))
    return float(a) if a.ndim == 0 else a


def solar_spectral_irradiance(wavelength_nm: float | np.ndarray) -> float | np.ndarray:
    """Extraterrestrial solar spectral irradiance (W m⁻² nm⁻¹), 5772 K blackbody at 1361 W m⁻².

    About 1.1 W m⁻² nm⁻¹ at 810 nm, within ~5 % of the ASTM E-490 spectrum
    in the 700–900 nm band.
    """
    lam = np.asarray(wavelength_nm, float) * 1e-9
    b = 2.0 * _H_PLANCK * _C_LIGHT**2 / lam**5 / np.expm1(_H_PLANCK * _C_LIGHT / (lam * _K_BOLTZ * _T_SUN_K))
    e = _TSI_W_M2 * math.pi * b / (_SIGMA_SB * _T_SUN_K**4) * 1e-9
    return float(e) if np.ndim(e) == 0 else e


def rayleigh_optical_depth(wavelength_nm: float) -> float:
    """Sea-level vertical Rayleigh optical depth (Hansen & Travis 1974, Eq. 2.30 fit).

    ``τ_R = 0.008569 λ⁻⁴ (1 + 0.0113 λ⁻² + 0.00013 λ⁻⁴)``, λ in µm; 0.020 at 810 nm.
    """
    lam = wavelength_nm / 1000.0
    return 0.008569 * lam**-4 * (1.0 + 0.0113 * lam**-2 + 0.00013 * lam**-4)


def aerosol_optical_depth(wavelength_nm: float, aod_550: float = 0.1, angstrom: float = 1.3) -> float:
    """Ångström (1964) law ``τ_a(λ) = τ_a(550) (λ / 550 nm)^−α``."""
    return aod_550 * (wavelength_nm / 550.0) ** (-angstrom)


def rayleigh_phase(cos_theta: float | np.ndarray) -> float | np.ndarray:
    """Rayleigh phase function per steradian, ``3/(16π)(1 + cos²Θ)`` (integrates to 1 over 4π)."""
    return 3.0 / (16.0 * math.pi) * (1.0 + np.asarray(cos_theta) ** 2)


def henyey_greenstein(cos_theta: float | np.ndarray, g: float) -> float | np.ndarray:
    """Henyey–Greenstein (1941) phase function per steradian, ``(1−g²) / (4π (1+g²−2g cosΘ)^{3/2})``."""
    ct = np.asarray(cos_theta, float)
    return (1.0 - g * g) / (4.0 * math.pi * (1.0 + g * g - 2.0 * g * ct) ** 1.5)


def _ray_exit_distance(r0: np.ndarray, mu: np.ndarray, r_top: float) -> np.ndarray:
    """Distance from radius ``r0`` along direction cosine ``mu`` (to local vertical) to radius ``r_top``."""
    disc = np.maximum(r_top**2 - r0**2 * (1.0 - mu**2), 0.0)
    return -r0 * mu + np.sqrt(disc)


def sky_radiance_rt(
    view_el_deg: float | np.ndarray,
    view_az_deg: float | np.ndarray,
    sun_el_deg: float | np.ndarray,
    sun_az_deg: float | np.ndarray,
    wavelength_nm: float = 810.0,
    station_altitude_m: float = 0.0,
    atmosphere: SkyAtmosphere | None = None,
    chunk: int = 256,
) -> float | np.ndarray:
    """Clear-sky spectral radiance toward ``(view_el, view_az)`` in W m⁻² sr⁻¹ nm⁻¹.

    All angle arguments broadcast against each other (one value per time
    step, say). For each direction the radiance is

    ``L = F_λ ∫₀^{s_top} Σ_k β_k(h) ϖ_k P_k(Θ) · T_sun(p) · T_los(s) · V(p) ds``

    summed over molecules (``ϖ = 1``, Rayleigh phase) and aerosol
    (Henyey–Greenstein), where ``T_sun`` is the transmittance of the
    sunlight's slant path to the point ``p``, ``T_los`` the transmittance
    back to the observer and ``V`` the Earth-shadow visibility of the sun.
    The scattering angle ``Θ`` is the angle between the line of sight and
    the sun. The observer sits at ``station_altitude_m``, so a high site
    sees less air above it. See the module docstring for approximations.
    """
    atm = atmosphere or SkyAtmosphere()
    vel, vaz, sel, saz = np.broadcast_arrays(
        np.asarray(view_el_deg, float), np.asarray(view_az_deg, float),
        np.asarray(sun_el_deg, float), np.asarray(sun_az_deg, float),
    )
    shape = vel.shape
    vel, vaz, sel, saz = (x.ravel() for x in (vel, vaz, sel, saz))
    n = vel.size
    out = np.zeros(n)

    h0 = station_altitude_m / 1000.0
    r_e = _R_EARTH_KM
    r0 = r_e + h0
    r_top = r_e + atm.top_of_atmosphere_km
    hr, ha = atm.rayleigh_scale_height_km, atm.aerosol_scale_height_km
    beta_r0 = rayleigh_optical_depth(wavelength_nm) / hr  # sea-level extinction, km⁻¹
    beta_a0 = aerosol_optical_depth(wavelength_nm, atm.aerosol_optical_depth_550, atm.angstrom_exponent) / ha
    w_a, g = atm.single_scattering_albedo, atm.asymmetry_parameter
    f_sun = float(solar_spectral_irradiance(wavelength_nm))
    ms = 1.0
    if atm.multiple_scattering:
        tau_s = beta_r0 * hr * math.exp(-h0 / hr) + w_a * beta_a0 * ha * math.exp(-h0 / ha)
        ms = 1.0 + tau_s

    # Quadrature nodes on [0, 1], clustered near 0 (dense air close to the observer / ray start).
    x_los = (np.arange(atm.n_los) + 0.5) / atm.n_los
    q_los = x_los**3
    dq_los = 3.0 * x_los**2 / atm.n_los
    x_sun = (np.arange(atm.n_sun) + 0.5) / atm.n_sun
    q_sun = x_sun**3
    dq_sun = 3.0 * x_sun**2 / atm.n_sun

    def ext(h: np.ndarray) -> np.ndarray:
        return beta_r0 * np.exp(-h / hr) + beta_a0 * np.exp(-h / ha)

    # The sun is invisible from the whole atmosphere if it is far below the horizon.
    active = np.flatnonzero(sel > -25.0)
    for start in range(0, active.size, chunk):
        idx = active[start:start + chunk]
        u = _unit_vectors(np.maximum(vel[idx], 0.0), vaz[idx])  # (m, 3) line of sight
        s_hat = _unit_vectors(sel[idx], saz[idx])  # (m, 3) toward the sun
        cos_theta = np.sum(u * s_hat, axis=1)  # scattering-angle cosine
        s_top = _ray_exit_distance(np.full(idx.size, r0), u[:, 2], r_top)  # (m,)
        s = s_top[:, None] * q_los[None, :]  # (m, L)
        ds = s_top[:, None] * dq_los[None, :]
        # Scattering points in a frame with the observer at (0, 0, r0).
        p = s[..., None] * u[:, None, :]
        p[..., 2] += r0
        rp = np.linalg.norm(p, axis=-1)  # (m, L)
        hp = rp - r_e
        # Line-of-sight optical depth from the observer to each point (cumulative midpoint sum).
        e_los = ext(hp) * ds
        tau_los = np.cumsum(e_los, axis=1) - 0.5 * e_los
        # Solar ray from each point: direction cosine to the local vertical.
        mu_s = np.sum(p * s_hat[:, None, :], axis=-1) / rp
        # Earth shadow: does the ray towards the sun hit the solid Earth?
        closest = rp**2 * (1.0 - mu_s**2)
        shadow = (mu_s < 0.0) & (closest < r_e**2)
        t_top = _ray_exit_distance(rp, mu_s, r_top)  # (m, L)
        t = t_top[..., None] * q_sun  # (m, L, S)
        dt = t_top[..., None] * dq_sun
        # Radius along the solar ray: |p + t ŝ|² = rp² + 2 rp mu_s t + t².
        r_ray = np.sqrt(rp[..., None] ** 2 + 2.0 * rp[..., None] * mu_s[..., None] * t + t * t)
        tau_sun = np.sum(ext(r_ray - r_e) * dt, axis=-1)
        src = (beta_r0 * np.exp(-hp / hr) * np.asarray(rayleigh_phase(cos_theta))[:, None]
               + w_a * beta_a0 * np.exp(-hp / ha) * np.asarray(henyey_greenstein(cos_theta, g))[:, None])
        integrand = src * np.exp(-tau_sun - tau_los) * np.where(shadow, 0.0, 1.0)
        out[idx] = f_sun * ms * np.sum(integrand * ds, axis=1)
    albedo = atm.albedo_at(wavelength_nm)
    if albedo > 0.0:
        out += _ground_reflection(vel, sel, albedo, f_sun, beta_r0 * hr * math.exp(-h0 / hr),
                                  beta_a0 * ha * math.exp(-h0 / ha), w_a, g)
    res = out.reshape(shape)
    return float(res) if res.ndim == 0 else res


def _ground_reflection(view_el_deg: np.ndarray, sun_el_deg: np.ndarray, albedo: float, f_sun: float,
                       tau_r: float, tau_a: float, w_a: float, g: float) -> np.ndarray:
    """Sky radiance from sunlight reflected by a Lambertian ground and scattered once back down.

    The downwelling irradiance (plane-parallel, thin atmosphere) is
    ``E = μ₀ F [e^{−τ m₀} + Σ_k (1 − e^{−τ_k,s m₀}) (1 − b_k)]`` with
    hemispheric backscatter fractions ``b_R = ½`` and ``b_a ≈ (1 − g)/2``.
    The ground radiance ``L_g = A E/π`` is then scattered back into the line
    of sight, ``ΔL = L_g Σ_k b_k (1 − e^{−τ_k,s m_v})``, with a factor
    ``1/(1 − A s̄)`` for multiple ground–sky reflections, where ``s̄ ≈ Σ b_k τ_k,s``.
    """
    mu0 = np.sin(np.radians(sun_el_deg))
    lit = mu0 > 0.0
    m0 = 1.0 / np.maximum(mu0, 0.05)
    mv = 1.0 / np.maximum(np.sin(np.radians(np.maximum(view_el_deg, 0.0))), 0.05)
    taus = ((tau_r, 0.5), (w_a * tau_a, 0.5 * (1.0 - g)))
    tau_ext = tau_r + tau_a
    e_down = mu0 * f_sun * (np.exp(-tau_ext * m0) + sum((1.0 - np.exp(-t * m0)) * (1.0 - b) for t, b in taus))
    s_bar = sum(b * t for t, b in taus)
    l_g = albedo * np.where(lit, e_down, 0.0) / math.pi / (1.0 - albedo * s_bar)
    return np.asarray(l_g * sum(b * (1.0 - np.exp(-t * mv)) for t, b in taus))


def radiance_to_background_scale(radiance_w_m2_sr_nm: float | np.ndarray) -> float | np.ndarray:
    """Convert a sky radiance to Qeplar's background scale (clear night ≡ 1)."""
    out = np.asarray(radiance_w_m2_sr_nm, float) / NIGHT_SKY_RADIANCE_REF
    return float(out) if np.ndim(out) == 0 else out


def twilight_floor_scale(sun_el_deg: float | np.ndarray) -> float | np.ndarray:
    """Multiple-scattering twilight floor: excess of the empirical curve over night, faded out by +5°.

    Single scattering underestimates the twilight sky once the sun is more
    than ~6° below the horizon, where light scattered more than once from the
    sunlit horizon dominates (Rozenberg 1966; Ugolnikov 1999). This returns
    ``(S_emp(h☉) − 1)·φ(h☉)``, with ``S_emp`` from
    :func:`qeplar.solar.sky_background_scale` and ``φ`` = 1 below the
    horizon, falling linearly to 0 at +5°, so the radiative-transfer
    background is continuous at sunrise and sunset.
    """
    sel = np.asarray(sun_el_deg, float)
    fade = np.clip(1.0 - sel / 5.0, 0.0, 1.0)
    out = (np.asarray(sky_background_scale(sel), float) - 1.0) * fade
    return float(out) if np.ndim(out) == 0 else out


def rt_sky_background_scale(
    sun_el_deg: float | np.ndarray,
    sun_az_deg: float | np.ndarray,
    view_el_deg: float | np.ndarray,
    view_az_deg: float | np.ndarray,
    wavelength_nm: float = 810.0,
    station_altitude_m: float = 0.0,
    atmosphere: SkyAtmosphere | None = None,
    twilight_floor: bool = True,
) -> float | np.ndarray:
    """Background scale from radiative transfer.

    ``1`` (airglow + starlight) plus the scattered sunlight of
    :func:`sky_radiance_rt`. With ``twilight_floor`` (default) the scattered
    term is at least :func:`twilight_floor_scale`, which covers the
    multiple-scattering twilight that the single-scattering solution misses.
    """
    rad = sky_radiance_rt(view_el_deg, view_az_deg, sun_el_deg, sun_az_deg,
                          wavelength_nm, station_altitude_m, atmosphere)
    excess = np.asarray(radiance_to_background_scale(rad), float)
    if twilight_floor:
        excess = np.maximum(excess, np.asarray(twilight_floor_scale(sun_el_deg), float))
    out = 1.0 + excess
    return float(out) if np.ndim(out) == 0 else out
