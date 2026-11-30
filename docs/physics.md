# OrbitQ Physics Documentation

This document collects the mathematical models implemented in OrbitQ,
with literature citations. It is intended to make the library's physics
auditable — every equation below maps directly to a function in the code.

## 1. Orbital propagation and pass geometry

OrbitQ propagates TLE (Two-Line Element) data with the SGP4 analytical
theory [1]. The satellite state vector is obtained in the Earth-Centred
Inertial (ECI) frame, rotated to the Earth-Centred Earth-Fixed (ECEF)
frame using Greenwich Mean Sidereal Time (GMST, IAU 1982 formula), and
then projected into the ground station's local East-North-Up (ENU) frame.

From the ENU line-of-sight vector $(\rho_E, \rho_N, \rho_U)$:

- **Elevation:** $\theta = \arctan\!\big(\rho_U / \sqrt{\rho_E^2 + \rho_N^2}\big)$
- **Azimuth:** $\phi = \arctan2(\rho_E, \rho_N)$ (clockwise from North)
- **Slant range:** $L = \|\rho\|$
- **Range rate:** $\dot{L} = \mathbf{v}_{sat} \cdot \hat{\rho}$ (station is Earth-fixed)
- **Doppler shift:** $\Delta f = -(\dot{L}/c)\, f_0$, with $f_0 = c/\lambda$

Implemented in `src/orbitq/propagation.py` (`compute_pass_geometry`,
`simulate_pass`).

## 2. Geometric (diffraction / divergence) loss

For a Gaussian beam with $1/e^2$ half-angle divergence $\theta_{div}$ (radians),
the spot radius at slant range $L$ is $w = \theta_{div} L$ (small-angle
approximation). The fraction of power collected by a circular receiver
aperture of radius $a = D/2$ is

$$\eta_{geo} = 1 - \exp\!\left(-2 (a/w)^2\right),$$

which reduces to $2(a/w)^2 = D^2/(2\theta_{div}^2 L^2)$ in the far-field limit ($a \ll w$) —
the standard free-space link-budget expression used in satellite QKD
analyses [2, 3].

Implemented in `atmosphere.geometric_transmittance`.

## 3. Atmospheric extinction (Beer–Lambert)

The attenuating atmosphere is modelled as an exponential layer with
sea-level extinction coefficient $\alpha$ and effective scale height
$H \approx 6$ km. Integrating $\alpha e^{-h/H}$ along a slant path at
elevation $\theta$ gives

$$\eta_{atm} = \exp\!\big(-\alpha \,\min(L,\, H\cdot AM)\big)
\;\approx\; \exp(-\tau_0\, AM), \qquad \tau_0 = \alpha H,\quad AM = 1/\sin\theta,$$

where $AM$ is the plane-parallel airmass (clipped at 38). Only the few
kilometres of lower atmosphere attenuate — **not** the full slant range
to the satellite. Representative values at ~810 nm: clear night
$\alpha \approx 0.02$ km$^{-1}$ ($\eta_{atm}^{zenith} \approx 0.89$),
hazy $\approx 0.15$ km$^{-1}$ (≈ 0.41), cloudy $\approx 0.5$ km$^{-1}$
(≈ 0.05) [2, 4]. Below the horizon ($\theta \le 0$) transmittance is zero.

Implemented in `atmosphere.beer_lambert_transmittance` and
`atmosphere.airmass`.

## 4. Turbulence: Hufnagel–Valley model

The refractive-index structure constant follows the Hufnagel–Valley
profile [5]:

$$C_n^2(h) = 5.94\times10^{-53}\left(\tfrac{v}{27}\right)^2 h^{10} e^{-h/1000}
+ 2.7\times10^{-16} e^{-h/1500} + C_n^2(0)\, e^{-h/100},$$

with $h$ in metres, RMS wind $v = 21$ m/s and ground value
$C_n^2(0) = 10^{-14}$ m$^{-2/3}$ by default.

**Fried parameter** (coherence length) for a slant path at zenith angle
$\zeta = 90^\circ - \theta$ and wavenumber $k = 2\pi/\lambda$:

$$r_0 = \left[0.423\, k^2 \sec\zeta \int_0^\infty C_n^2(h)\, dh\right]^{-3/5}.$$

At zenith with the default profile, OrbitQ gives $r_0 \approx 5$–$6$ cm at
500 nm and $\approx 0.11$ m at 810 nm (via $r_0 \propto \lambda^{6/5}$), matching
the standard HV-5/7 benchmark of $\sim$5 cm at 0.5 µm [5, 6].

**Scintillation index (downlink).** For a space-to-ground link the
wave is effectively planar by the time it reaches the turbulent layer,
and only the lowest ~20 km contribute. The plane-wave Rytov variance
is [6]

$$\sigma_R^2 = 2.25\, k^{7/6} \sec^{11/6}\!\zeta \int_0^{\infty} C_n^2(h)\, h^{5/6}\, dh ,$$

which is independent of the satellite's slant range. The weak-to-strong
plane-wave expression [6]

$$\sigma_I^2 = \exp\!\left[\frac{0.49\,\sigma_R^2}{(1+1.11\,\sigma_R^{12/5})^{7/6}}
+ \frac{0.51\,\sigma_R^2}{(1+0.69\,\sigma_R^{12/5})^{5/6}}\right] - 1$$

reduces to $\sigma_R^2$ in weak turbulence and saturates smoothly in
strong turbulence. With the default HV profile at 810 nm,
$\sigma_I^2 \approx 0.12$ at zenith, $\approx 0.40$ at 30° and $\approx 1.1$
at 10° elevation. This is the *point-receiver* value: aperture averaging
in a metre-class telescope reduces the fading of the collected power,
so the fading analysis of §8b is conservative.

Implemented in `atmosphere.hufnagel_valley_cn2`, `fried_parameter`,
`rytov_variance_downlink`, `scintillation_index`.

## 5. Total transmittance

$$\eta(t) = \eta_{geo}(t) \;\eta_{atm}(t)\; \eta_{sys},$$

where $\eta_{sys}$ is the combined optical + detector efficiency
(default 0.5). Link loss in dB: $-10\log_{10}\eta$.

Implemented in `atmosphere.total_transmittance`, `link_budget_db`.

## 6. Background photon rate

The night-sky background count rate scales with aperture area,
field-of-view solid angle, filter bandwidth, and illumination:

$$R_{bg} = R_{ref} \cdot \left(\tfrac{D}{D_{ref}}\right)^2
\left(\tfrac{\Omega}{\Omega_{ref}}\right)^2
\left(\tfrac{\Delta\lambda}{\Delta\lambda_{ref}}\right)
\cdot S_{weather} + R_{dark},$$

with $R_{ref} = 10^3$ Hz at $D_{ref} = 1$ m, $\Omega_{ref} = (50\,\mu rad)^2$,
$\Delta\lambda_{ref} = 1$ nm, and $S_{weather} = 1$ (night) to $3\times10^4$
(day) [2, 4]. An optional elevation factor accounts for horizon brightening.

*Radiometric check.* A receiver of area $A$, field of view $\Omega$ and
bandwidth $\Delta\lambda$ collects $R = \eta_{sys} L_\lambda A \Omega \Delta\lambda / (hc/\lambda)$
photons/s from sky radiance $L_\lambda$. For $D = 1$ m, a 50 µrad full-angle FOV,
$\Delta\lambda = 1$ nm, $\eta_{sys} = 0.5$ and $\lambda = 810$ nm:

| Sky | $L_\lambda$ (W m⁻² sr⁻¹ nm⁻¹) | $R$ |
|---|---|---|
| OrbitQ night reference (conservative, mildly light-polluted) | $3\times10^{-7}$ | ≈ 0.9 kHz |
| Clear daytime sky, away from the sun | 0.01 – 0.03 | ≈ 3 – 9 × 10⁷ Hz |

This justifies $R_{ref} = 1$ kHz and a daytime factor $S_{day} = 3\times10^4$
(the conservative lower end).

Implemented in `channel.background_photon_rate`.

### 6b. Automatic illumination from the solar position

With `weather="auto"` OrbitQ computes the topocentric solar elevation
$\theta_\odot$ at every time step with the NOAA / Meeus low-precision
algorithm (~0.01° accuracy, no ephemeris download) [8], and replaces
$S_{weather}$ by a sky-brightness factor $S(\theta_\odot)$. $S$ is a
piecewise log-linear interpolation through the anchors

| $\theta_\odot$ | −18° | −15° | −12° | −9° | −6° | 0° | +10° |
|---|---|---|---|---|---|---|---|
| $S$ | 1 | 1.3 | 4 | 40 | 400 | 8000 | $3\times10^4$ |

The slope between −12° and −6° (≈0.33 dex/deg ≈ 0.8 mag/deg) follows the
≈1 mag/deg zenith twilight gradient measured by Patat et al. [9]. It is
slightly shallower because OrbitQ's night reference is itself brighter
than a pristine dark site. Transmittance uses clear-sky extinction.
Every result row records `sun_elevation_deg`, so the CLI can warn when
a fixed night-time profile is used while the sun is above −12°.

Implemented in `solar.sun_elevation_deg`, `solar.sky_background_scale`.



## 7. Quantum mapping: depolarizing error and QBER

Signal counts $S = R_{src}\,\eta$ compete with background counts
$B = R_{bg}$. A background count randomises the qubit, giving an
equivalent depolarizing probability

$$p_{err} = \frac{B}{S + B} + p_{intrinsic},$$

and a quantum bit error rate

$$QBER = p_{err}/2 + p_{intrinsic},$$

since a fully depolarized qubit is wrong half the time. This
first-order mapping is the standard link-level model for
decoy-state / BB84 satellite links [2, 3].

**Simulator conventions.** Qiskit's `depolarizing_error(p, 1)` is
$\rho \mapsto (1-p)\rho + p\,I/2$, identical to $p_{err}$; two-qubit gates
use the tensor product of two single-qubit channels. Stim's
`DEPOLARIZE1(p)` applies $X, Y, Z$ each with probability $p/3$, for which
full randomisation is $p = 3/4$; OrbitQ therefore emits
$p_{stim} = \tfrac{3}{4} p_{err}$.

Implemented in `channel.depolarizing_probability`, `qber_estimate`.

## 8. BB84 secret-key rate (Shor–Preskill)

The asymptotic BB84 key rate per second is [7]:

$$SKR = R_{src}\, \eta\, s \left[1 - f\, h_2(QBER) - h_2(QBER)\right],$$

with sifting factor $s = 1/2$, error-correction efficiency $f \approx 1.1$,
and binary entropy $h_2$. The rate is zero for $QBER \ge 11\%$
(the Shor–Preskill security threshold). OrbitQ integrates SKR over a
pass to give total key bits and the fraction of the pass with
positive key rate (`channel.pass_average_skr`).

### 8b. Fading-averaged key rate

Scintillation makes the instantaneous transmittance a random variable.
In weak turbulence it is log-normal with mean $\bar\eta$ and normalised
variance $\sigma_I^2$:

$$\ln\eta \sim \mathcal{N}(\mu, s^2),\qquad s^2 = \ln(1+\sigma_I^2),\qquad
\mu = \ln\bar\eta - s^2/2 .$$

OrbitQ evaluates

$$\langle SKR\rangle = \mathbb{E}_\eta\big[SKR(\eta)\big]$$

with 48-point Gauss–Hermite quadrature (`channel.bb84_secret_key_rate_fading`).
Because $SKR(\eta)$ is non-linear and is clipped at the QBER threshold,
$\langle SKR\rangle \neq SKR(\bar\eta)$: near threshold, bright fades
can produce key even when the mean link cannot [10]. This average
assumes **each transmittance realisation is processed separately**
(adaptive or post-selected processing with η monitoring). Processing
the whole block at once gives back $SKR(\bar\eta)$, because the detected
signal counts are linear in η. `orbitq benchmark --fading` reports both.

## 9. Pass prediction

`passes.find_passes` scans the interval on a coarse grid (30 s by default)
for sign changes of $E(t) - E_{mask}$. It then refines each acquisition
(AOS) and loss of signal (LOS) by bisection, and finds the time of closest
approach (TCA, maximum elevation) by golden-section search. All three are
found to within 0.1 s. The tests check that the elevation at AOS and LOS
equals the mask to within 0.05°, and that a 1 s brute-force scan finds the
same passes and peak elevations. A pass shorter than the coarse step can be
missed; for LEO with masks ≥ 10° this does not happen at 30 s.

Each window carries the highest solar elevation at AOS, TCA and LOS and the
corresponding sky class (§6b). `is_dark` means the sun stays below −12°
(nautical night), `is_astronomically_dark` below −18°. Windows cut by the
start or end of the search interval are flagged `truncated`. The CLI
`orbitq passes --dark-only` lists only the usable night passes, so you can
pick the start time for `orbitq simulate`.

## 10. Decoy-state BB84 with weak coherent pulses

Real satellite QKD sources are attenuated lasers, not single-photon
sources. §8 is the ideal-source upper bound. With Poissonian photon number
$n$ at mean $\lambda$, multi-photon pulses are open to photon-number
splitting, and the GLLP rate [12] keeps only the single-photon part:

$$R = s\,R_{pulse}\,\big\{Q_1[1-h_2(e_1)] - f\,Q_\mu h_2(E_\mu)\big\}.$$

The decoy method [11, 13] estimates $Q_1$ and $e_1$ by sending random
intensities $\mu$ (signal), $\nu<\mu$ (weak decoy) and vacuum. OrbitQ
simulates the expected observables

$$Q_\lambda = Y_0 + 1 - e^{-\eta\lambda},\qquad
E_\lambda Q_\lambda = \tfrac12 Y_0 + e_d\,(1-e^{-\eta\lambda})$$

and applies the vacuum + weak-decoy bounds of Ma et al. [11]:

$$Y_1 \ge Y_1^L = \frac{\mu}{\mu\nu-\nu^2}\Big[Q_\nu e^{\nu} - Q_\mu e^{\mu}\frac{\nu^2}{\mu^2}
 - \frac{\mu^2-\nu^2}{\mu^2}Y_0\Big],\qquad
e_1 \le \frac{E_\nu Q_\nu e^{\nu} - Y_0/2}{Y_1^L\,\nu},\qquad Q_1 = Y_1^L\mu e^{-\mu}.$$

The background yield per pulse is the Poisson probability of at least one
dark or background click in the detection gate,
$Y_0 = 1 - e^{-R_{bg}\tau_g}$, with $\tau_g = 1/R_{pulse}$ by default.

**Validation.** With the GYS fibre parameters of [11] ($\eta_{Bob}=4.5\%$,
$\alpha=0.21$ dB/km, $Y_0=1.7\times10^{-6}$, $e_d=3.3\%$, $f=1.22$,
$\mu=0.48$, $\nu=0.05$), OrbitQ's maximum distance is 140.6 km. The paper
reports 140.55 km (unit test). A property test checks $Y_1^L \le
\eta + Y_0 - \eta Y_0$ (the true value) over random $\eta, Y_0$.
`optimal_decoy_mu` grid-searches $\mu$ for a given link.
Functions: `decoy_bb84_parameters`, `decoy_bb84_key_rate`; CLI:
`orbitq benchmark --protocol decoy --mu 0.5 --nu 0.1`.

## 11. Entanglement distribution: BBM92 dual downlink

A satellite source emitting polarisation-entangled pairs at $R_{pair}$
sends one photon to each of two ground stations A and B, as in Micius
[3, 14]. BBM92 [15] distils a key from the coincidences. OrbitQ uses the
standard accidental-coincidence model (simplified from [16]):

$$C = R_{pair}\eta_A\eta_B,\qquad S_X = R_{pair}\eta_X + R_{bg,X},\qquad
A = S_A S_B\,\tau_c,$$

$$E = \frac{e_d C + A/2}{C + A},\qquad
R = s\,(C+A)\,\big[1 - (1+f)\,h_2(E)\big].$$

$A$ includes multi-pair emission ($R_{pair}^2\eta_A\eta_B\tau_c$), so the
QBER grows with the pair rate even without background. The rate scales as
$\eta_A\eta_B$, so the total loss is the *sum* of the two downlink losses
in dB. `join_dual_downlink` pairs the two stations' time series by
timestamp, and only steps where both see the satellite count. With a
total two-downlink loss of ≈67 dB, as in the 1120 km Micius experiment
[14], the model gives ≈1.2 coincidences/s, QBER ≈4 % (with $e_d = 3\%$,
500 Hz background per station) and an asymptotic key of ≈0.3 bit/s. The
experiment reports a finite-key rate of 0.12 bit/s, which is
consistent: finite-size effects reduce the rate further. Functions: `bbm92_parameters`,
`bbm92_key_rate`, `pass_protocol_stats(…, "bbm92", results_b=…)`; CLI:
`orbitq benchmark --protocol bbm92 -i a.csv --input-b b.csv`.

## 12. Replaying the pass inside Stim circuits

`exporters.inject_stim_schedule` puts the time-varying channel into any
Stim [17] circuit. After the $k$-th `TICK` it appends
`DEPOLARIZE1(¾·p_err[k // ticks_per_step])` on the chosen qubits. The ¾
factor is the same convention as §7. With `once_per_step=True` and
`ticks_per_step` equal to the ticks per QEC round, a constant schedule
yields exactly the same detector error model as Stim's built-in
`before_round_data_depolarization` (unit-tested for $d = 3, 5, 7$). A
real pass, with $p_{err}$ from 0.09 % at zenith to 1.9 % at the mask,
gives an inhomogeneous noise history that decoders such as PyMatching can
process directly (`examples/demo.py`).

## References

[1] D. S. Vallado, *Fundamentals of Astrodynamics and Applications*,
    4th ed., Microcosm Press, 2013. (SGP4 theory.)

[2] G. Vallone, D. Bacco, D. Dequal, et al., "Experimental satellite
    quantum communications," *Phys. Rev. Lett.* **115**, 040502 (2015).
    — Single-photon exchange with LEO satellites from Matera; link
    budget and background counts. See also J.-P. Bourgoin et al.,
    "A comprehensive design and performance analysis of low Earth orbit
    satellite quantum communication," *New J. Phys.* **15**, 023006 (2013).

[3] J. Yin, Y. Cao, Y.-H. Li, et al., "Satellite-based entanglement
    distribution over 1200 kilometers," *Science* **356**, 1140–1144
    (2017). — Micius satellite.

[4] P. Villoresi, T. Jennewein, F. Tamburini, et al., "Experimental
    verification of the feasibility of a quantum channel between
    space and Earth," *New J. Phys.* **10**, 033038 (2008).

[5] R. E. Hufnagel, "Variations of atmospheric turbulence," in *Digest
    of Technical Papers, Topical Meeting on Optical Propagation through
    Turbulence*, Optical Society of America (1974); G. C. Valley,
    "Isoplanatic degradation of tilt correction and short-term imaging
    systems," *Appl. Opt.* **19**, 574–577 (1980).

[6] L. C. Andrews & R. L. Phillips, *Laser Beam Propagation through
    Random Media*, 2nd ed., SPIE Press, 2005. (Fried parameter,
    scintillation.)

[7] P. W. Shor & J. Preskill, "Simple proof of security of the BB84
    quantum key distribution protocol," *Phys. Rev. Lett.* **85**,
    441–444 (2000).

[8] J. Meeus, *Astronomical Algorithms*, 2nd ed., Willmann-Bell, 1998
    (ch. 25, solar coordinates); NOAA Global Monitoring Laboratory
    solar-position calculator.

[9] F. Patat, O. S. Ugolnikov & O. V. Postylyakov, "UBVRI twilight sky
    brightness at ESO-Paranal," *Astron. Astrophys.* **455**, 385–393 (2006).

[10] D. Vasylyev, A. A. Semenov & W. Vogel, "Toward global quantum
    communication: beam wandering preserves nonclassicality,"
    *Phys. Rev. Lett.* **108**, 220501 (2012); D. Vasylyev, A. A. Semenov &
    W. Vogel, "Atmospheric quantum channels with weak and strong
    turbulence," *Phys. Rev. Lett.* **117**, 090501 (2016).

[11] X. Ma, B. Qi, Y. Zhao & H.-K. Lo, "Practical decoy state for quantum
     key distribution," *Phys. Rev. A* **72**, 012326 (2005).

[12] D. Gottesman, H.-K. Lo, N. Lütkenhaus & J. Preskill, "Security of
     quantum key distribution with imperfect devices," *Quantum Inf.
     Comput.* **4**, 325 (2004).

[13] H.-K. Lo, X. Ma & K. Chen, "Decoy state quantum key distribution,"
     *Phys. Rev. Lett.* **94**, 230504 (2005).

[14] J. Yin, Y.-H. Li, S.-K. Liao, et al., "Entanglement-based secure
     quantum cryptography over 1,120 kilometres," *Nature* **582**,
     501–505 (2020).

[15] C. H. Bennett, G. Brassard & N. D. Mermin, "Quantum cryptography
     without Bell's theorem," *Phys. Rev. Lett.* **68**, 557 (1992).

[16] X. Ma, C.-H. F. Fung & H.-K. Lo, "Quantum key distribution with
     entangled photon sources," *Phys. Rev. A* **76**, 012307 (2007).

[17] C. Gidney, "Stim: a fast stabilizer circuit simulator," *Quantum*
     **5**, 497 (2021).
