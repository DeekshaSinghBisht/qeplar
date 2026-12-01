# Qeplar Physics Documentation

This document collects the mathematical models implemented in Qeplar,
with literature citations. It is intended to make the library's physics
auditable — every equation below maps directly to a function in the code.

## 1. Orbital propagation and pass geometry

Qeplar propagates TLE (Two-Line Element) data with the SGP4 analytical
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

Implemented in `src/qeplar/propagation.py` (`compute_pass_geometry`,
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

At zenith with the default profile, Qeplar gives $r_0 \approx 5$–$6$ cm at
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
| Qeplar night reference (conservative, mildly light-polluted) | $3\times10^{-7}$ | ≈ 0.9 kHz |
| Clear daytime sky, away from the sun | 0.01 – 0.03 | ≈ 3 – 9 × 10⁷ Hz |

This justifies $R_{ref} = 1$ kHz and a daytime factor $S_{day} = 3\times10^4$
(the conservative lower end).

Implemented in `channel.background_photon_rate`.

### 6b. Automatic illumination from the solar position

With `weather="auto"` Qeplar computes the topocentric solar elevation
$\theta_\odot$ at every time step with the NOAA / Meeus low-precision
algorithm (~0.01° accuracy, no ephemeris download) [8], and replaces
$S_{weather}$ by a sky-brightness factor $S(\theta_\odot)$. $S$ is a
piecewise log-linear interpolation through the anchors

| $\theta_\odot$ | −18° | −15° | −12° | −9° | −6° | 0° | +10° |
|---|---|---|---|---|---|---|---|
| $S$ | 1 | 1.3 | 4 | 40 | 400 | 8000 | $3\times10^4$ |

The slope between −12° and −6° (≈0.33 dex/deg ≈ 0.8 mag/deg) follows the
≈1 mag/deg zenith twilight gradient measured by Patat et al. [9]. It is
slightly shallower because Qeplar's night reference is itself brighter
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
full randomisation is $p = 3/4$; Qeplar therefore emits
$p_{stim} = \tfrac{3}{4} p_{err}$.

Implemented in `channel.depolarizing_probability`, `qber_estimate`.

## 8. BB84 secret-key rate (Shor–Preskill)

The asymptotic BB84 key rate per second is [7]:

$$SKR = R_{src}\, \eta\, s \left[1 - f\, h_2(QBER) - h_2(QBER)\right],$$

with sifting factor $s = 1/2$, error-correction efficiency $f \approx 1.1$,
and binary entropy $h_2$. The rate is zero for $QBER \ge 11\%$
(the Shor–Preskill security threshold). Qeplar integrates SKR over a
pass to give total key bits and the fraction of the pass with
positive key rate (`channel.pass_average_skr`).

### 8b. Fading-averaged key rate

Scintillation makes the instantaneous transmittance a random variable.
In weak turbulence it is log-normal with mean $\bar\eta$ and normalised
variance $\sigma_I^2$:

$$\ln\eta \sim \mathcal{N}(\mu, s^2),\qquad s^2 = \ln(1+\sigma_I^2),\qquad
\mu = \ln\bar\eta - s^2/2 .$$

Qeplar evaluates

$$\langle SKR\rangle = \mathbb{E}_\eta\big[SKR(\eta)\big]$$

with 48-point Gauss–Hermite quadrature (`channel.bb84_secret_key_rate_fading`).
Because $SKR(\eta)$ is non-linear and is clipped at the QBER threshold,
$\langle SKR\rangle \neq SKR(\bar\eta)$: near threshold, bright fades
can produce key even when the mean link cannot [10]. This average
assumes **each transmittance realisation is processed separately**
(adaptive or post-selected processing with η monitoring). Processing
the whole block at once gives back $SKR(\bar\eta)$, because the detected
signal counts are linear in η. `qeplar benchmark --fading` reports both.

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
`qeplar passes --dark-only` lists only the usable night passes, so you can
pick the start time for `qeplar simulate`.

## 10. Decoy-state BB84 with weak coherent pulses

Real satellite QKD sources are attenuated lasers, not single-photon
sources. §8 is the ideal-source upper bound. With Poissonian photon number
$n$ at mean $\lambda$, multi-photon pulses are open to photon-number
splitting, and the GLLP rate [12] keeps only the single-photon part:

$$R = s\,R_{pulse}\,\big\{Q_1[1-h_2(e_1)] - f\,Q_\mu h_2(E_\mu)\big\}.$$

The decoy method [11, 13] estimates $Q_1$ and $e_1$ by sending random
intensities $\mu$ (signal), $\nu<\mu$ (weak decoy) and vacuum. Qeplar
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
$\mu=0.48$, $\nu=0.05$), Qeplar's maximum distance is 140.6 km. The paper
reports 140.55 km (unit test). A property test checks $Y_1^L \le
\eta + Y_0 - \eta Y_0$ (the true value) over random $\eta, Y_0$.
`optimal_decoy_mu` grid-searches $\mu$ for a given link.
Functions: `decoy_bb84_parameters`, `decoy_bb84_key_rate`; CLI:
`qeplar benchmark --protocol decoy --mu 0.5 --nu 0.1`.

## 11. Entanglement distribution: BBM92 dual downlink

A satellite source emitting polarisation-entangled pairs at $R_{pair}$
sends one photon to each of two ground stations A and B, as in Micius
[3, 14]. BBM92 [15] distils a key from the coincidences. Qeplar uses the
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
`qeplar benchmark --protocol bbm92 -i a.csv --input-b b.csv`.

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

## 13. Station altitude, pointing jitter and aperture averaging (v0.3)

**Station altitude.** The aerosol/molecular layer is exponential with scale
height $H = 6$ km. A station at altitude $h_s$ lies above part of it, so the
zenith optical depth becomes $\tau = \alpha H e^{-h_s/H}$ and
$\eta_{\rm atm} = \exp[-\tau\,X(\theta)]$. Hawaii (3000 m) therefore sees
$e^{-0.5} = 61\%$ of the sea-level optical depth.

**Pointing jitter.** A Gaussian beam with $1/e^2$ half-angle $\theta$ and an
isotropic Gaussian pointing error of RMS $\sigma$ per axis has mean on-axis
power reduced by

$$
L_{\rm p} = \frac{\theta^2}{\theta^2 + 4\sigma^2}
$$

(`pointing_loss_factor`). Micius' 1.2 µrad tracking with its 7.1 µrad beam
gives $L_{\rm p} = 0.90$ (0.5 dB).

**Aperture averaging.** A receiver of diameter $D$ larger than the
irradiance coherence length averages out the scintillation. For a downlink
the relevant length scale is set by the turbulence height, not by the
slant range. Using the full $L$ in the horizontal-path formula predicts
almost no averaging, which is wrong. Qeplar uses the Yura & McKinley [20]
form (Andrews & Phillips [6], ch. 12):

$$
A = \left[1 + 1.1\left(\frac{D^2}{\lambda\,h_0\sec\zeta}\right)^{7/6}\right]^{-1},
\qquad
h_0 = \left[\frac{\int C_n^2(h)\,h^2\,dh}{\int C_n^2(h)\,h^{5/6}\,dh}\right]^{6/7}.
$$

The HV-5/7 profile gives $h_0 = 8.2$ km. The $h^2$ weight favours the
tropopause layer. At 810 nm a 1 m telescope has $A = 2.6\times10^{-3}$ at
zenith and $2.0\times10^{-2}$ at 10° elevation. With a 10 cm telescope,
$A = 0.36$ and $0.81$. By default `simulate_pass` reports the
*power* scintillation index $\sigma_P^2 = A\,\sigma_I^2$. That is the
quantity that drives fading of the collected signal and the input that
`bb84_secret_key_rate_fading` should use. Pass `aperture_averaging=False`
to get the point-receiver $\sigma_I^2$.

## 14. Moonlight

In `AUTO` weather the background scale is
$S = S_\odot(\theta_\odot) + B_{\rm moon}/B_{\rm dark}$.

- **Moon position.** A low-precision lunar ephemeris (Meeus [8], ch. 47,
  main terms) with topocentric parallax. Compared with JPL DE421 at three
  stations over two months it agrees to within 0.25° in position and
  0.01 in illuminated fraction.
- **Scattered moonlight.** Computed from Krisciunas & Schaefer [21]: the
  phase-dependent lunar brightness, Rayleigh + Mie scattering functions
  of the moon–target separation $\rho$, and extinction along both paths,
  all relative to a 21.6 mag arcsec⁻² dark sky.
- **Wavelength.** KS91 is a V-band model. At wavelength $\lambda$ the
  ratio is multiplied by $(\lambda/550\,{\rm nm})^{-4}$. This reproduces
  the measured full-moon contrast at CTIO [22]: the moon adds 4.2× the
  dark sky in V and 0.9× in I, a ratio of 0.21, while the power law gives
  0.22.
- **Result.** At night the moon can raise the background by a factor
  of 2–5 in the NIR. In daylight it is negligible next to $S_\odot$.

## 15. Finite-key decoy BB84 (Lim et al. 2014)

The asymptotic rates in §8 and §10 assume infinitely many signals. A real
pass sends $\sim10^{10}$ pulses and gets $\sim10^6$ detections. Qeplar
implements the one-decoy-plus-vacuum finite-key bound of Lim et al. [18]
(`qeplar.finite_key`). Alice sends intensities $\mu_1 > \mu_2 > \mu_3$ with
probabilities $p_k$. The key comes from the X basis and the Z basis
estimates the phase error. Hoeffding bounds give

$$
n^\pm_{X,k} = \frac{e^{\mu_k}}{p_k}\left[n_{X,k} \pm \sqrt{\tfrac{n_X}{2}\ln\tfrac{21}{\varepsilon_{\rm sec}}}\right]
$$

and lower bounds on the vacuum ($s_{X,0}$) and single-photon ($s_{X,1}$)
events. The Z basis gives an upper bound on the single-photon errors,
$v_{Z,1}$. The phase error is
$\phi_X \le v_{Z,1}/s_{Z,1} + \gamma(\varepsilon_{\rm sec}, \cdot)$
(random sampling without replacement). The key length is

$$
\ell = s_{X,0} + s_{X,1}\,[1 - h(\phi_X)] - \lambda_{\rm EC}
- 6\log_2\frac{21}{\varepsilon_{\rm sec}} - \log_2\frac{2}{\varepsilon_{\rm cor}},
\qquad \lambda_{\rm EC} = f_{\rm EC}\, n_X\, h(E_X).
$$

`pass_finite_key` treats the whole pass as one block. Every time step
contributes $R\,\Delta t$ pulses with its own $\eta(t)$ and background
yield $Y_0 = 1 - e^{-R_{\rm bg}\tau_{\rm gate}}$. Short or lossy passes may
give *no* key even when the asymptotic rate is positive.

*Check.* With the paper's fibre model (η_Bob = 10 %, $p_{dc} = 6\times10^{-7}$,
4 % afterpulsing, $e_{\rm mis} = 0.5\%$, 0.2 dB/km), Qeplar's parameter
optimisation gives:

- **Maximum distance:** 125 km for $n_X = 10^4$ (paper: ≈135 km). Our
  optimiser is a simple Nelder–Mead continuation, so this value is a
  lower bound.
- **Larger blocks:** $n_X = 10^5$ reaches 152 km.
- **Rate ratio:** at 100 km the ratio of rates for $n_X = 10^9$ and
  $n_X = 10^7$ is 1.80 (paper: ≈1.75).

## 16. Validation against Micius (Liao et al. 2017)

`qeplar validate micius` reproduces the 19 Dec 2016 decoy-BB84 pass from
Micius to Xinglong [19]. Since v0.4 the orbit is **not fitted**: it comes
from the last Space-Track element set published before the pass (epoch
2016-12-19 13:39 UTC, NORAD 41731). The package ships it in
`qeplar/data/historical_tles.json`, and `scripts/fetch_historical_tles.py`
regenerates it [23]. Propagated with SGP4, this element set gives a peak
elevation of 47.82° and a minimum range of 645.35 km. Extended Data
Table 2 of [19] lists 47.79° and 645.08 km.

The published link parameters are used as they are:

- 848.6 nm, 100 MHz;
- μ = 0.8/0.1/0 with probabilities 50/25/25 %;
- 1 m receiver;
- 8 % optics × detector efficiency;
- 1.2 µrad tracking;
- 100 Hz total dark counts;
- 2 ns gate;
- e_d = 1/281 from the 280:1 polarisation contrast.

The beam half-angle is set to 7.41 µrad so that the diffraction loss at
1200 km equals the quoted 22 dB.

| Quantity | Measured [19] | Qeplar (no fit) | Qeplar (1-parameter fit) |
|---|---|---|---|
| Window ≤ 1200 km | 273 s | 272 s | 272 s |
| Peak elevation / min. range | 47.79° / 645.08 km | 47.82° / 645.35 km | same |
| Detections | 3.55 M | 9.79 M | 3.55 M (fitted) |
| Sifted bits | 1.67 M | 4.89 M | 1.78 M |
| Sifted rate @ 645 km | ≈12 kbit/s | 29 kbit/s | 12.8 kbit/s |
| Sifted rate @ 1200 km | ≈1 kbit/s | 7.3 kbit/s | 1.28 kbit/s |
| QBER | 1.1 % | 0.74 % | 1.41 % |
| Secure key (ε = 10⁻⁹) | 300,939 | 694,000 | 153,000 (Lim, X basis) / 507,000 (asymptotic) |

The single fitted parameter is the extinction coefficient
($\alpha = 0.1385$ km⁻¹, zenith transmittance 0.49). It lumps aerosol
loss together with every loss Qeplar does not model, such as
turbulence-induced coupling loss and residual pointing.

- **Fitted loss.** The lumped loss is 3.6 dB at 645 km and 8.0 dB at
  1200 km. The paper reports 3–8 dB of atmosphere plus turbulence loss at
  1200 km, and up to 3 dB of pointing loss.
- **Predictions.** With that one number fixed by the *total*, the *shape*
  is a prediction. The 645 km rate matches within 7 % and the 1200 km
  rate within 28 %, while the clear-night default is optimistic by 2.8×.
- **QBER.** The QBER is 0.3 points high when Qeplar's own sky model is
  used. The model includes moonlight: the moon was 64 % illuminated and
  22° up, and the KS91 V-band model is scaled to the NIR.
  `micius_2016_comparison(background="measured")` substitutes the
  measured background yield (Y₀ = 5.89×10⁻⁷ per sifted pulse, ED Table 4)
  and gives 0.81 %. The remaining 0.3 points must therefore come from
  optical error above the 1/281 polarisation-contrast floor.
- **Secure key from the model.** Our Lim bound is 0.51× the published
  key and the asymptotic value is 1.7×.
- **Secure key from the measured statistics.**
  `micius_measured_key_check()` feeds the *measured* decoy statistics of
  ED Table 4 into Qeplar's estimators
  (`decoy_key_rate_from_observed`, `lim2014_key_length`). It gives
  Y₁ᴸ = 1.37×10⁻⁴, e₁ᵁ = 0.06 % and a key of 163,000 bits (Lim, half the
  sifted events used for testing) up to 498,000 bits (asymptotic GLLP).
  The published 300,939 bits lies between the two bounds. The gap is
  therefore a property of the finite-key proof, not of the channel model.

## 17. Second experiment: SOCRATES/SOTA → NICT Koganei (Takenaka et al. 2017)

`qeplar validate sota` checks the geometry, clock Doppler and link-budget
conventions against the first quantum-limited downlink from a 50 kg
microsatellite [24]. The 5.9 kg SOTA terminal flew on SOCRATES (NORAD
39768). It sent polarisation-modulated 800 nm pulses at 10 MHz (Tx2: H,
Tx3: −45°) to the 1 m telescope at NICT Koganei, Tokyo, on 5 Aug 2016,
22:58–23:00 JST. The element set used has epoch 2016-08-05 00:53 UTC,
13 h before the pass. The station is ILRS KGNI (35.7103° N, 139.4881° E,
123.5 m).

| Quantity | Published [24] | Qeplar |
|---|---|---|
| Closest approach | 22:59:41.2 JST | 22:59:41.3 JST (+0.1 s) |
| Minimum range | 744 km | 744.6 km |
| Range at 22:59:00 JST (link-budget epoch) | 802 km | 802.4 km |
| 10 MHz clock offset at 22:59:00 | +96.5 Hz (measured) | +89.7 Hz (Doppler only) |
| Clock drift at 22:59:00 | −2.25 Hz/s (measured) | −1.91 Hz/s |
| Space loss, Tx2 (970 µrad FWHM) | −57.8 dB | −57.8 dB |
| Space loss, Tx3 (880 µrad FWHM) | −56.9 dB | −57.0 dB |

**Clock Doppler.** `clock_doppler(sat, station, t, f)` returns
$\Delta f = -f\,\dot r / c$ and its time derivative by central difference.
The measured offset also contains the free-running oscillator's own
offset, which is unknown at the few-Hz level. A 1 s fit window also
averages the drift. The 7 Hz and 0.34 Hz/s residuals are within these
limits. Horizon to horizon the shift spans ±230 Hz, consistent with the ±200 Hz
the authors predicted for the tracked part of the pass.

**Space-loss convention.** Table 1 of [24] uses a uniform cone whose full
angle equals the FWHM divergence: $L = D^2/(\theta_{\rm FWHM} R)^2$.
Qeplar assumes a Gaussian beam. Its far-field on-axis collection
efficiency for the same FWHM is $2D^2/(w^2R^2)$ with
$w = \theta_{\rm FWHM}/\sqrt{2\ln 2}$, i.e. $\ln 2\,D^2/(\theta_{\rm FWHM}R)^2$.
This is 1.59 dB lower. Qeplar reports both, so that published budgets
can be compared like for like.

**Count rates are not compared.** The paper attributes most of the
received-signal variation to non-optimal fine alignment and coarse-
tracking instability. Its quantum bit error rate is below 5 % only within
a 12 s window. There is no well-defined channel transmittance against
which to test Qeplar's atmosphere model.

## 18. Micius campaign: 23 orbits out of sample

Extended Data Table 2 of [19] lists 23 Micius–Xinglong orbits
(Sep 2016 – May 2017): date, peak elevation, minimum range, peak and mean
sifted rate, and QBER. `qeplar validate micius-campaign` runs the
following procedure for every row:

1. Load the Space-Track element set published before that night.
2. Find the night passes (sun below −12°).
3. Accept a pass if the peak elevation agrees within 2° and the minimum
   range within 5 km.
4. Predict the sifted-rate profile with the extinction fitted on
   19 Dec 2016 only and Qeplar's moon-aware sky model.

**Geometry.** 12 of the 23 rows match.

- **Close matches.** For 11 of them the published geometry is
  reproduced to 0.30 km and 0.03°. The median range error is 0.17 km.
- **08/03/2017.** This row matches to 2.0 km and 1.3°.
- **Date conventions.** The passes culminate around 16 UTC, just after
  local midnight in Beijing. Seven matched rows are dated in Beijing time
  and five in UTC, so the search covers both dates.
- **Unmatched rows.** The other 11 rows have no Xinglong night pass with
  the printed elevation and range within ±1 day (nor within ±6 days
  using the nearest element sets). The likely causes are misprints, or
  passes received at another station. They are
  reported, not hidden.

**Rates (out of sample).** On the 11 matched nights other than the fitted
one, the model over-predicts the peak sifted rate. The median
model/measured ratio is 1.75, with a geometric scatter of ×1.44, and
two-thirds of the nights fall within a factor 2. Two observations follow:

- The measured rates are not monotonic in range. 06/01/2017 at 513 km
  reached 11.1 kbit/s, less than 19/12/2016 at 645 km.
- The night-to-night variation in atmosphere and alignment is therefore
  about ×2. A single-night calibration cannot remove it.
- The model/measured ratio is only weakly correlated with range
  (r = 0.27 in log–log), so the residual is mostly not a missing
  range- or elevation-dependent term.

The 19 Dec night was among the better ones. A campaign-median
extinction would remove the bias but not the scatter.

## 19. Receiver-side turbulence: coupling loss, tilt and beam wander (v0.5)

The terms in §§2–5 describe how much light reaches the pupil. Turbulence
also decides how much of that light reaches the detector. The module
`qeplar.turbulence` covers four effects, and `simulate_pass` exposes the
coupling loss as `receiver_coupling="none" | "field_stop" | "smf"`. The
default is `"none"`, so earlier results do not change.

**Site-referenced Fried parameter.** `fried_parameter_site` integrates the
Hufnagel–Valley profile from the station altitude upwards. The free-atmosphere
terms are functions of altitude above sea level, and the 100 m surface layer
follows the local ground. At sea level the result equals §4. At Delingha
(3153 m) and 810 nm it gives r0 = 0.130 m at zenith instead of 0.111 m.

**Field stop / multimode fibre** [25]. The focal-plane encircled energy is

$$
\mathrm{EE}(\theta) = 2\pi\theta\int_0^{D/\lambda} T_\mathrm{tel}(f)\,T_\mathrm{atm}(f)\,
T_\mathrm{jit}(f)\,J_1(2\pi\theta f)\,df,
$$

The factors are:

- $T_\mathrm{tel}$ is the (optionally obscured) circular-pupil OTF.
- $T_\mathrm{atm} = \exp\{-3.44(\lambda f/r_0)^{5/3}[1-(\lambda f/D)^{1/3}]\}$
  is the short-exposure (tilt-tracked) Kolmogorov OTF. Without the bracket
  it is the long-exposure OTF.
- $T_\mathrm{jit} = \exp(-2\pi^2\sigma^2 f^2)$ is the residual tracking
  jitter.

Checks:

- Airy limit: EE(1.22 λ/D) = 0.838.
- 1 m telescope at 810 nm with a 20 µrad full-angle field stop under
  HV-5/7 at sea level: coupling 0.92 at zenith and 0.75 at 20°. With a
  50 µrad stop the values are 0.98 and 0.96.

**Single-mode fibre** [26]. Dikmelik & Davidson's double integral, with the
optimal mode match a = 1.121 and ρ0 = r0/2.1, gives 0.8145 without
turbulence and 0.42, 0.17, 0.032 for D/r0 = 1, 2, 5. Without adaptive
optics this is prohibitive for metre-class telescopes. That is why fibre-coupled
satellite receivers use adaptive optics or small sub-apertures.

**Tilt** [27]. One-axis gradient-tilt (G-tilt) variance is
$\sigma^2 = 0.170\,(D/r_0)^{5/3}(\lambda/D)^2$, i.e. 2.3 µrad rms for
D = 1 m and r0 = 0.1 m. This is the load on the receiver's fine-tracking loop.

**Beam wander.**

- **Uplink.** The turbulence sits at the transmitter, which gives metres of
  wander at LEO ([6], eq. 12.48). For example, 45°, 500 km and a 15 cm
  beam waist give 3.8 m rms.
- **Downlink.** The beam is already metres wide when it reaches the
  atmosphere, and the lever arm is only ~10 km. A geometric-optics estimate
  gives about 1 cm rms for a 5 m spot, i.e. negligible. The function
  `beam_wander_downlink_m2` exists so that this need not be taken on faith.

**Does coupling loss explain the Micius campaign gap?** No.
`micius_campaign_turbulence_sensitivity()` adds field-stop coupling,
refits the extinction on 19 Dec 2016 (`micius_fit_extinction`) and
re-predicts the 11 out-of-sample nights of §18:

| Field stop (full angle) | refit α (km⁻¹) | median peak ratio | scatter | r(range, log ratio) |
|---|---|---|---|---|
| none                     | 0.1385 | 1.746 | ×1.443 | 0.29 |
| 50 µrad                  | 0.1356 | 1.747 | ×1.443 | 0.29 |
| 30 µrad                  | 0.1302 | 1.744 | ×1.435 | 0.29 |
| 20 µrad                  | 0.1221 | 1.742 | ×1.431 | 0.28 |
| 15 µrad                  | 0.1111 | 1.739 | ×1.428 | 0.26 |

A smaller stop moves part of the fitted "extinction" into a physical
coupling loss and slightly reduces the range correlation. The median and
scatter barely move.

The reason is the calibration night. 19 Dec 2016 has the **lowest**
model/measured ratio of all 12 matched nights (0.91). It was the best
night relative to any smooth elevation model, so every other night looks
worse. The 1.75× is therefore night-to-night variation (weather,
alignment, detector condition), not missing elevation-dependent physics.
A campaign-median calibration removes the bias. Only per-night data (for
example seeing monitors) could remove the scatter.

## 20. Third experiment: Micius entanglement downlinks (Yin et al. 2017, 2020)

`qeplar validate yin2020` compares Qeplar with the published attenuation
and count data of the Micius entanglement source [3, 14]:

- 810 nm, ~10 µrad divergence, 5.9 M pairs/s.
- Receivers: Delingha (3153 m, 1.2 m telescope), Nanshan (2028 m, 1.2 m)
  and Lijiang (3233 m, 1.8 m).

All three checks share the same physics: diffraction, Beer–Lambert with the
default clear-night 0.02 km⁻¹ referenced to site altitude, and real
Space-Track TLEs. There is **one** fitted constant per hardware generation,
the system offset.

**(a) Single-link attenuation vs range (ED Fig. 3 of [14]).** The six
Delingha nights of Extended Data Fig. 1 in each epoch are located from TLEs.
The rule is the highest night pass after 15 UTC. Its minimum range
reproduces the first data point of each night (e.g. 2016-12-12: 492 km,
88.1°; 2018-09-15: 550 km, 61.0°). Model points above 10° and below
1600 km are pooled and fitted linearly in range, as in the paper:

| Range | 2016 meas. | 2016 model | 2018 meas. | 2018 model |
|---|---|---|---|---|
| 600 km  | 31.63 | 31.66 | 28.63 | 28.94 |
| 800 km  | 33.56 | 33.61 | 30.94 | 30.88 |
| 1000 km | 35.96 | 35.57 | 32.97 | 32.81 |
| 1200 km | 37.21 | 37.52 | 34.84 | 34.75 |
| rms | | 0.25 dB | | 0.18 dB |
| slope (dB/100 km) | 0.93 | 0.98 | 1.04 | 0.97 |

- **Offsets.** The fitted offsets are 13.75 dB (2016) and 10.96 dB
  (2018). These are hardware losses: transmitter optics (~3 dB), receiver
  optics and detectors.
- **Upgrade.** The model's geometry-only change between epochs is −0.05 dB.
  The measured 2.75 dB improvement therefore lands entirely in the offset,
  as the paper states (receiver upgrade).
- **Shape.** The range dependence is a genuine prediction, and it holds to
  5 % in slope.
- **Xinglong α.** The lumped Xinglong extinction (α = 0.1385, §16) gives
  a slope of 1.64 dB/100 km here and an rms of 1.4 dB. Part of that fitted
  "extinction" at Xinglong is therefore an elevation-independent loss.
- **Field-stop coupling.** Adding it (20 µrad) steepens the slope to
  1.11 dB/100 km. That is still acceptable for 2018 (0.20 dB rms) but
  worse for 2016 (0.43 dB). With 50 µrad nothing changes.

**(b) Two-link attenuation (Fig. 2 of [14]).** Fig. 2 has no date. The
Micius ground track repeats, so the Delingha–Nanshan geometry of Fig. 2a
recurs every ~3 weeks. 2018-11-29 18:10:50 UTC matches the digitised ranges
to 10 km rms (Nanshan minimum 612 km, Delingha 855 km). With the 2018
offset applied to both links:

| | start | minimum | end |
|---|---|---|---|
| Fig. 2b (digitised, ±1 dB) | 71.0 dB | 57.0 dB (t ≈ 145 s) | 69.5 dB |
| Qeplar | 70.1 dB | 61.1 dB (t = 122 s) | 72.9 dB |

The start agrees to 1 dB, but the measured trace is deeper. The minimum is
4 dB lower than the sum of two typical single links, and the swing is
14 dB rather than 9 dB. Possible reasons:

- that pass had better-than-typical seeing or alignment near culmination;
- the Nanshan station performed better than Delingha.

Qeplar does not reproduce this.

**(c) Coincidence rate, Yin et al. 2017 [3].** The paper gives the
Delingha–Lijiang pass only through its ranges (545–1680 km and
560–1700 km), its duration (~275 s) and its start time (~01:30 Beijing).
A search of every Delingha–Lijiang night pass from Sep 2016 to Jun 2017
finds the best match on **2016-11-25 at 17:37 UTC**. Both minimum ranges
agree to 1 km; the next-best candidate is 12 km off:

- 277 s with both stations above 10°;
- ranges 546–1681 km and 561–1698 km, summed 1602–2403 km
  (published 1600–2400 km).

With the 2016 offset on both links (no parameter fitted to the 2017
paper) and 5.9 M pairs/s:

- the predicted two-link attenuation spans 64.1–70.7 dB (published 64–82 dB);
- the mean coincidence rate is **1.69 Hz vs 1.1 Hz measured**, ×1.53.

This is the same size and sign as the Micius QKD campaign median (×1.75,
§18). The model is systematically optimistic by ~2 dB on a typical night,
and the published 82 dB maximum shows low-elevation losses that the
clear-sky model misses.


## 21. Finite-key BBM92 (Tomamichel et al. 2012) and the Yin 2020 key (v0.6)

An entanglement-based protocol needs no decoy states. Its finite-size
penalty comes only from estimating the phase error out of a finite sample.
`qeplar.finite_key` uses the composable bound of Tomamichel, Lim, Gisin &
Renner [28], Eq. (2), which holds against coherent attacks:

$$\ell = n\,[1 - h(Q + \mu)] - \mathrm{leak_{EC}}
        - \log_2\frac{2}{\varepsilon_{\rm sec}^2\,\varepsilon_{\rm cor}},\qquad
  \mu = \sqrt{\frac{n+k}{nk}\,\frac{k+1}{k}\,\ln\frac{2}{\varepsilon_{\rm sec}}}$$

Here $n$ is the number of raw-key events and $k$ the number of test events
whose error rate $Q$ bounds the phase error. Error correction leaks
$\mathrm{leak_{EC}} = f_{\rm EC}\,n\,h(Q_{\rm key})$. The bound assumes
fair sampling (basis-independent detection efficiency), which Yin et al.
enforce with filtering and detector monitoring [14].

Three entry points:

- `bbm92_finite_key_length(n_key, n_test, errors_test, ...)` implements the
  original TLGR protocol: one key basis plus a disclosed test basis.
- `bbm92_symmetric_finite_key(n_sifted, errors, ...)` uses both bases as
  key. Each half is a TLGR block whose phase error is sampled from the
  other basis's bit errors, which error correction reveals anyway. Each
  block gets ε/2, so by composability the total key is
  (ε_sec + ε_cor)-secure. The Micius analyses use this structure.
- `bbm92_pass_finite_key(results_a, results_b, ...)` integrates the
  coincidences of two simulated passes (§11) into one block. The CLI
  equivalent is `qeplar benchmark --protocol bbm92 --finite-key`.

**Check against Yin et al. 2020 [14].** The paper reports 6,208 sifted
events in 3,100 s at QBER 4.5 %, which gave 372 secure bits (0.12 bit/s).
Its ED Fig. 4 puts the zero-key threshold at ≈6.0 % for that block. Applying
`bbm92_symmetric_finite_key` to the same numbers gives:

| f_EC | ε = 1e-10 | ε = 1e-9 | threshold (ε = 1e-9) |
|---|---|---|---|
| 1.00 | 268 bits | **375 bits** | 5.4 % |
| 1.05 | 186 | 293 | 5.2 % |
| 1.10 | 103 | 210 | 5.0 % |
| 1.16 | 5 | 112 | 4.8 % |

- The published key is reproduced only at the optimistic corner
  (f_EC → 1, ε = 1e-9). Every other setting gives less. Qeplar's bound is
  therefore at least as conservative as the published analysis, whose exact
  ε and leakage the paper does not state.
- Finite size dominates. The asymptotic key for the same data is 2,921 bits,
  eight times the finite key.
- The single-key-basis TLGR variant gives 150 bits (f = 1, ε = 1e-10), so
  using both bases matters at this block size.
- At the published N, no (f, ε) pair reproduces the low-QBER end of ED
  Fig. 4. The figure gives 0.58 bit/s at Q → 0, but the bound gives
  0.9 bit/s. The paper's analysis must contain extra terms it does not
  describe, so Qeplar does not fit that curve.

**Forward prediction.** The model coincidence rate of the Fig. 2 pass
(2018 offset, 5.9 M pairs/s) is 2.25 Hz. Over 3,100 s that gives 3,495
sifted events, ×0.56 of the published count (−2.5 dB). Too few events
remain to give any key at 4.5 % QBER. The sign and size match the
Fig. 2b trace, whose measured attenuation lies 3–4 dB below the model at
mid-pass (§20b): the 2018 two-link passes did better than two typical
single links. This is the opposite sign to the 2017 coincidence rate (§20c).
Taken together, the model's uncertainty for an *individual* entanglement
experiment is about ±2.5 dB in two-link loss. Near the finite-key
threshold, that alone decides whether a key exists.

## 22. Sun-angle sky background: CIE standard skies and radiative transfer (v0.7)

Up to v0.6 the `AUTO` background depended on the solar elevation only
(§6b). In daylight, though, the sky toward a satellite 20° from the sun is
an order of magnitude brighter than the sky opposite it, and the horizon
is brighter than the zenith. `simulate_pass(..., weather=AUTO, sky_model=...)`
now offers two direction-dependent models (`qeplar.skyradiance`):

**CIE standard general sky** (`sky_model="cie"`). CIE S 011/E:2003 [29, 30]
gives the radiance relative to the zenith as

$$\frac{L(Z,\chi)}{L_z}=\frac{f(\chi)\,\varphi(Z)}{f(Z_\odot)\,\varphi(0)},\quad
\varphi(Z)=1+a\,e^{b/\cos Z},\quad f(\chi)=1+c\,[e^{d\chi}-e^{d\pi/2}]+e\cos^2\chi ,$$

where *Z* is the view zenith angle, *Z*☉ the solar zenith angle and χ the
angle between the line of sight and the sun. Qeplar ships the clear-sky
types 12–15. Type 12 (default) is *a, b, c, d, e* = −1, −0.32, 10, −3, 0.45.
The absolute level stays the elevation curve of §6b, read as the zenith
value. The angular factor fades out over civil twilight (0° → −6°), so
night values are unchanged.

**Radiative transfer** (`sky_model="radiative_transfer"`). This computes the
absolute spectral radiance from first principles:

$$L_\lambda(\hat u)=F_\lambda\int_0^{s_{\rm top}}\Big[\beta_R(h)\,P_R(\Theta)+\varpi_a\beta_a(h)\,P_{HG}(\Theta)\Big]
\,T_\odot(\mathbf p)\,T_{\rm los}(s)\,V(\mathbf p)\,\mathrm ds\;\times(1+\tau_s),$$

with these ingredients:
- **Solar spectrum.** *F*λ is the extraterrestrial irradiance (5772 K blackbody scaled to 1361 W m⁻²;
  1.12 W m⁻² nm⁻¹ at 810 nm).
- **Molecules.** Rayleigh optical depth from Hansen & Travis [31] (0.020 at 810 nm), with an
  8 km scale height and the phase function *P_R* = 3(1+cos²Θ)/16π.
- **Aerosols.** Ångström law [33] with τ_a(550) = 0.1 and α = 1.3 by default, a 1.2 km scale
  height, single-scattering albedo 0.9 and a Henyey–Greenstein phase function with *g* = 0.7 [32].
- **Geometry.** A spherical-shell atmosphere. *T*☉ is integrated numerically along each solar ray,
  so grazing rays are handled. *V* = 0 inside the Earth's geometric shadow, so twilight
  follows from geometry with no fitted anchors.
- **Multiple scattering.** A first-order correction 1 + τ_s (τ_s is the vertical scattering
  optical depth) [34].

This is the single-scattering solution of the radiative-transfer equation.
It is accurate for clear near-IR skies, where τ_s ≲ 0.2. Turbid or cloudy
skies need DISORT or libRadtran.

Checks (tests in `tests/test_skyradiance.py`):

| Check | Result |
|---|---|
| Optically thin Rayleigh limit vs the analytic *F P(Θ) τ* | agrees to 0.06 % |
| Zenith radiance, sun at 30°, 810 nm | 5.0 mW m⁻² sr⁻¹ nm⁻¹ (scale 1.7×10⁴; the §6 anchor is 3×10⁴) |
| Sun-angle contrast (view 30°, sun 25°) | 10–20× brighter toward the sun than away from it |
| Zenith radiance, sun 0° → −6° (Earth shadow only) | falls ×130 |

Below about −6° single scattering falls off faster than the observed
twilight sky, which is dominated by multiple scattering from the sunlit
horizon [35, 36]. Qeplar therefore uses the larger of the RT value and the
empirical twilight curve of §6b below the horizon (`twilight_floor=True`).
This floor fades out linearly between 0° and +5° solar elevation, so the
background is continuous at sunrise and sunset. Moonlight (§14) is added
in every model.

Example: the ISS daylight pass over Matera (2024-01-01 15:07 UTC, sun at
+2° to +4°) with a 10 µrad / 0.1 nm daylight receiver. The background
spans 4.4–5.0×10⁴ Hz with the uniform model, 4.6×10⁴–1.8×10⁵ Hz with CIE
and 2.1×10⁴–1.3×10⁵ Hz with RT. The decoy key is 5.9, 4.9 and 10.6 Mbit
respectively. The direction matters by a factor of about 2 even with the
sun this low.

## 23. Detector dead time, saturation and afterpulsing (v0.7)

Each station of a passive BB84/BBM92 analyser has *n* = 4 detectors.
With incident rate *R* (signal plus background), each detector sees
*r* = *R*/*n*. The registered fraction follows the standard counter models
[37, 38]:

* non-paralyzable (active quenching, time tagger): ε = 1/(1 + *r*τ). The
  registered rate saturates at *n*/τ.
* paralyzable (passive quenching): ε = exp(−*r*τ). The registered rate peaks
  at *r* = 1/τ and then falls (blinding).

In `bbm92_parameters(..., dead_time_s, n_detectors, paralyzable,
afterpulse_prob)` the true coincidences become ε_A ε_B *C* and the singles
ε_X *S_X*. The accidentals are built from the registered singles, so they
scale the same way: dead time leaves the QBER unchanged and lowers the
rate. Afterpulses (probability *p_ap* per registered click) are
uncorrelated with the partner station, so they multiply the singles by
1 + *p_ap* and raise the accidentals and the QBER. The same arguments go
to `bbm92_key_rate`, `bbm92_pass_finite_key` and `qeplar benchmark
--protocol bbm92 --dead-time NS --paralyzable --afterpulse P`.

Example: η_A = η_B = 10⁻², a 0.5 ns coincidence window and 1 kHz background.

| Detectors | Optimal pair rate | Peak key (b/s) | Live fraction |
|---|---|---|---|
| ideal | 2.4×10⁸ Hz | 4.9×10³ | 1 |
| Si SPAD, τ = 50 ns | 2.3×10⁸ Hz | 4.7×10³ | 0.97 |
| τ = 1 µs, non-paralyzable | 1.4×10⁸ Hz | 2.3×10³ | 0.74 |
| InGaAs, τ = 10 µs, non-paralyzable | 3.2×10⁷ Hz | 430 | 0.55 |
| InGaAs, τ = 10 µs, paralyzable | 1.9×10⁷ Hz | 335 | 0.63 |

Fast silicon detectors barely matter for satellite links, whose loss keeps
the count rates low. Gated or long-dead-time detectors (1550 nm InGaAs)
cut the optimal source brightness by an order of magnitude. In daylight,
a 50 ns detector is 89 % live at 10⁷ Hz of background and 44 % at 10⁸ Hz.

## 24. Constellation and multi-station campaign planning (v0.7)

`qeplar.constellation` plans a campaign for many satellites, many stations
and many days.

1. **Contacts.** Each satellite is propagated once on a 30 s grid with a
   single SGP4 array call. The Earth-fixed ephemeris is shared by all
   stations, and rise and set times are refined as in §9. Every pass is
   simulated (§1–§14) and gets its asymptotic decoy or BB84 key, or its
   finite-key length (§15) with the pass as one block. `dark_only=True`
   keeps passes with the sun below −12° throughout.
2. **Scheduling.** A station tracks one satellite at a time and needs
   `setup_time_s` (default 60 s) between contacts. If each satellite can
   serve several stations at once, the problem splits per station into
   **weighted interval scheduling**. Dynamic programming solves it exactly in
   O(*n* log *n*) [40], and the tests check it against brute force. With
   `satellite_exclusive=True` (one optical terminal per satellite) the
   problem couples stations, so it is NP-hard in general. Qeplar then uses
   the greedy highest-key-first rule.
3. **Accumulation.** It reports key per UTC day per station or satellite,
   totals, and the cumulative key.

`walker_constellation(t, p, f, i, h, epoch)` generates Walker-delta
constellations [39] as synthetic TLEs with valid checksums.
`sun_synchronous_inclination_deg(h)` gives the J2 sun-synchronous
inclination (97.40° at 500 km) [41].

Example (`qeplar plan --walker 6/3/1@500 --stations
matera,graz,xinglong,bhubaneswar --days 3`, from 2025-03-10 12:00 UTC):
the 6 satellites have 78 dark contacts at ≥ 20°, of which 60 are
scheduled, for 5.4×10⁸ bits of asymptotic decoy key. Allowing several
terminals per satellite raises this to 7.1×10⁸ bits. Matera and Graz
(570 km apart) share most passes, so a single terminal forces the choice.
The whole plan takes 0.7 s.

## 25. Vectorised engine and performance (v0.7)

`simulate_pass` now evaluates every time step at once:
- SGP4 runs as a single `Satrec.sgp4_array` call;
- the GMST rotation, the ENU projection, the atmosphere, the sun and moon
  ephemerides and the sky background are array expressions;
- the field-stop encircled energy shares one frequency grid across all
  steps;
- the Hufnagel–Valley moments are cached.

Outputs match v0.6 to < 10⁻⁷ relative. The only difference is that time is
handled as a single floating-point Julian-date array.

| 1 h at 1 s (3,601 steps) | v0.6 | v0.7 | speed-up |
|---|---|---|---|
| clear night | 0.85 s | 0.031 s | 27× |
| clear night, field-stop coupling | 1.39 s | 0.053 s | 26× |
| `AUTO` (sun, moon) | 0.95 s | 0.034 s | 28× |
| `AUTO`, field-stop coupling | 1.55 s | 0.067 s | 23× |
| `find_passes`, 3 days | 0.53 s | 0.07 s | 8× |

What remains is mostly building the Pydantic `PassResult` rows. The test
suite runs in 13 s with 545 tests, against 33 s with 477 tests in v0.6.

## 26. Cloud climatology and cloud-aware planning (v0.8)

Every link model in Qeplar assumes a cloud-free line of sight. Real campaigns
are limited first by clouds. `qeplar.clouds` ships 10 years (2014–2023) of
hourly ERA5 total cloud cover [42] for all 14 built-in stations, obtained
from the Open-Meteo archive API [43] (`scripts/fetch_cloud_climatology.py`).
The data are reduced to two statistics per station and month:

* a histogram of **night-time** cover (sun below −12°) in ten 10 % bins, which
  gives $P_{clear}(m) = P(\text{cover} \le c)$, with $c = 20\,\%$ by default;
* night-to-night transition counts of clear nights, defined as a median
  night-hour cover of at most $c$. These counts define a two-state Markov chain
  with $p_{cc} = P(\text{clear}_{d+1}\mid\text{clear}_d)$ and
  $p_{xc} = P(\text{clear}_{d+1}\mid\text{cloudy}_d)$, which reproduces the
  multi-day persistence of weather systems.

`plan_campaign(cloud_model=...)` either multiplies every contact's key by
$P_{clear}$ of its month (`"expected"`), or draws one Markov realisation of
clear and cloudy nights per station and sets the key to zero on cloudy nights
(`"sample"`). Nights run from local noon to noon. Scheduling happens *after*
weighting, so satellites are reassigned to stations that are likely to be
clear.

| Station | $P_{clear}$ January | $P_{clear}$ July |
|---|---|---|
| Matera | 0.34 | 0.85 |
| Graz | 0.19 | 0.32 |
| Xinglong | 0.68 | 0.29 |
| Bhubaneswar | 0.71 | 0.02 (monsoon) |
| Ngari | 0.53 | 0.26 |
| Delingha | 0.46 | 0.43 |

ERA5 cloud fraction is a ~31 km grid-box average, so $P_{clear}$ estimates a
*cloud-free line of sight* only to first order, and slightly optimistically.
Cirrus that is optically thin in the visible may still add a few dB of loss.

Example (Walker 6/3/1 at 500 km, Matera, Graz, Xinglong, Bhubaneswar, 3 days
from 1 July 2025): 2.97×10⁸ bits without clouds and 1.04×10⁸ bits expected
with clouds. Matera's share *rises* from 6.3×10⁷ to 7.1×10⁷ bits, because
contacts that went to monsoon-season Bhubaneswar are reassigned to it.

## 27. Exact scheduling and trusted-relay keys (v0.8)

**Exact scheduling.** A contact $j$ (satellite $s_j$, station $g_j$, interval
$[a_j, b_j]$, key $K_j$) conflicts with another if they share a station and
overlap once padded by the set-up time, or share a satellite (one terminal)
and overlap. The best schedule solves

$$\max_x \sum_j K_j x_j \quad\text{s.t.}\quad \sum_{j\in C} x_j \le 1\ \ \forall C \in \mathcal{C},\qquad x_j\in\{0,1\}.$$

Each resource (a station or a satellite) gives an *interval graph*. Its
maximal cliques are exactly the sets of intervals that contain some interval's
start point, so the constraint set $\mathcal{C}$ has at most two rows per
contact, and the formulation is exact and tight [40]. The MILP is solved with
SciPy's HiGHS interface. `method="auto"` uses it for up to 3000 contacts and
otherwise falls back to the greedy heuristic of §24. Tests compare it with
brute-force enumeration and with the greedy schedule. On a constructed case
(one satellite, a 10-bit contact overlapping two 6-bit contacts) greedy gets 10
bits and exact gets 12. On realistic Walker campaigns, greedy was already
optimal in every case tried: 6/3/1 (78 contacts) and 24/6/1 (302 contacts),
both 3 days. The MILP certifies this in 3–11 ms.

**Trusted relay.** Micius connected Xinglong and Graz by acting as a trusted
node [44]. It established key $K_A$ with station A and $K_B$ with B on separate
passes, then broadcast $K_A \oplus K_B$. `trusted_relay_key` replays every
satellite's contacts in time order. Key with each station accumulates in an
on-board buffer (optionally capped at `satellite_memory_bits`), and the
matched amount $\min(K_A, K_B)$ is released as shared A–B key. The function
returns the relayed total, its time series and the unmatched buffer contents.

## 28. CHSH Bell tests (v0.8)

For a two-qubit state with white noise (a Werner state) of visibility $V$, the
CHSH parameter [45] at optimal analyser angles is $S = 2\sqrt{2}\,V$. Local
realism requires $S \le 2$, and quantum mechanics allows up to $2\sqrt{2}$.
Accidental coincidences and multi-pair emission are white noise, so
$V = 1 - 2Q$, with $Q$ the coincidence-weighted QBER from the BBM92 model
(§11). A source of state fidelity $F$ to $|\Phi^+\rangle$ has
$V = (4F - 1)/3$. The statistical error from $N$ coincidences, split evenly over
the four setting pairs, is $\sigma_S = 4\sqrt{(1 - E^2)/N}$ with
$E = S/(2\sqrt{2})$. `chsh_pass` evaluates this over a dual-downlink pass.

Validation (`qeplar validate bell`; [3], [14]): from the published fidelity
0.869, $S = 2.334$ against the measured 2.37 ± 0.09. From the published
QBER of 4.5 %, $S = 2.574$ against 2.56 ± 0.07. A forward model of the
2017 Delingha–Lijiang pass (two-link loss from §20, 5.9 M pairs/s, 2.5 ns,
500–2000 cps background) gives $S = 2.70$–2.77 from accidentals alone, and
**2.37–2.43** once the on-board source fidelity of 0.907 is included. No
parameter is fitted.

## 29. Monte Carlo uncertainty bands (v0.8)

`monte_carlo_key` re-simulates a pass for $N$ independent draws of:

* the aerosol extinction (log-normal, $\sigma_{\ln} = 0.3$);
* the ground turbulence $C_n^2(0)$ (log-normal, $\sigma_{\ln} = 0.7$, i.e. ×2);
* extra pointing jitter (half-normal, 1 µrad, added in quadrature);
* a residual model offset on $\eta$ (normal, 2.5 dB). This is the per-link
  scatter left after the Micius validations (§15, §19).

The draws are constant within a pass, so they represent the night-to-night
spread. Within-pass scintillation is already part of the per-step channel. The
result reports the nominal key, the median, a central 90 % interval,
$P(\text{key} = 0)$ and Spearman rank correlations between each input and the
key. For the Matera example in the [tutorial](tutorial.md), the model offset
dominates ($\rho = -0.99$). Calibrating hardware losses is therefore worth more
than refining the atmosphere. `lognormal_interval` gives the analytic interval
of a pure log-normal, which serves as a check.

## 30. Spectral extinction, 1550 nm and detectors (v0.8)

The weather profiles define extinction at 810 nm. With
`spectral_extinction=True`, the zenith optical depth
$\tau_0 = \alpha H$ is split into Rayleigh and aerosol parts.
$\tau_R(810\,\text{nm}) = 0.0186$ [46] and scales as $\lambda^{-4.08}$. The
aerosol part is the remainder and scales as $\lambda^{-\alpha_{Å}}$ [33]
($\alpha_{Å} = 1.3$):

$$\alpha(\lambda) = \frac{\tau_R(810)\,(810/\lambda)^{4.08} + (\tau_0 - \tau_R(810))\,(810/\lambda)^{\alpha_Å}}{H}.$$

The clear-night profile (0.020 km⁻¹ at 810 nm) becomes 0.0129 km⁻¹ at
1064 nm and 0.0075 km⁻¹ at 1550 nm. Molecular absorption bands are not
modelled, so wavelengths should lie in the windows (780–860, 1030–1070,
1540–1570 nm). `DETECTOR_PRESETS` gives typical efficiency, dark count rate and
dead time for Si SPADs, InGaAs SPADs (gated and free-running) and SNSPDs
[47]–[49].

**Surface albedo and the AERONET check.** The radiative-transfer sky (§22)
gains a Lambertian ground-reflection term. A ground of albedo $A$, lit by the
downwelling irradiance $E_\downarrow$, has radiance
$L_g = A E_\downarrow / [\pi (1 - A\bar{s})]$. This radiance is scattered once
along the line of sight, and $\bar{s}$ is the spherical albedo of the
atmosphere. `surface_albedo="vegetation"` uses a generic red-edge spectrum
(0.05 in the red, 0.30 in the near-infrared, edge at 715 nm [52]). The model
is compared with 24 cloud-screened AERONET almucantar scans [50], [51] at GSFC
(11 June 2019). The only inputs are the measured AOD(500 nm) and the 440/870 nm
Ångström exponent. With albedo 0, the median model/measured ratio is
0.95/0.90/0.85 at 675/870/1020 nm. With vegetation albedo it is 0.97/0.99/0.93,
with an rms of 0.16–0.24 dex, and 91–92 % of points lie within ×2. The aureole
(scattering angle < 20°) is over-predicted by ×1.35–1.54, because a single
Henyey–Greenstein phase function [32] cannot reproduce the forward peak. The
default albedo stays 0, which slightly *under*-predicts daytime background.

## 31. Uplinks (v0.8)

In an uplink, the turbulence sits next to the transmitter, so it broadens and
steers the beam over the whole path. The long-term beam radius at range $L$ is
[53], [6]:

$$W_{LT}^2 = (\theta L)^2 + 2\left(\frac{2L}{k\rho_0}\right)^2,\qquad \rho_0 = r_0/2.1,$$

Here $\theta$ is the transmitter's $1/e^2$ half-angle and $r_0$ the slant-path
Fried parameter at the site (§19). The satellite aperture of radius $a$
collects $1 - \exp(-2a^2/W_{LT}^2)$. Residual pointing loss, Beer–Lambert
extinction and the system efficiency multiply this.

Validation against Ren et al. [54] (Ngari, 5047 m, 780 nm, 130 mm
transmitter with a measured 14 µrad divergence, 0.3 m receiver, 3 µrad
jitter, 9 dB antenna and coupling budget): the model gives 52.43 dB at
1400 km / 14.5° and 40.95 dB at 500 km / 76°, against the measured 52 and
41 dB (rms 0.30 dB). Nothing is fitted. Without turbulence the values would
be 49.9 and 40.3 dB. `simulate_uplink_arrays` returns a `PassArrays`, so all
protocol and export functions work unchanged.

## 32. Inter-satellite links (v0.8)

In vacuum the link is limited only by diffraction and pointing:
$\eta = [1 - \exp(-2a^2/(\theta L)^2)]\,\theta^2/(\theta^2 + 4\sigma^2)\,\eta_{sys}$.
For a diffraction-limited transmitter of diameter $D_t$ (a Gaussian truncated at
the optimum $w_0 = 0.892\,D_t/2$ [55]), the far-field collection is
$0.8145\,(\pi D_t D_r / 4\lambda L)^2$. At 1000 km with two 10 cm apertures at
810 nm this is $\eta = 7.66\times10^{-5}$ (41.2 dB). `isl_geometry` propagates
both TLEs and flags the link as blocked when the straight segment between the
satellites passes below `min_grazing_altitude_km` (100 km by default). In a
Walker plane with 12 satellites at 550 km, neighbours 3585 km apart always
see each other, and with 20 cm apertures they share 2.2×10⁶ bits per orbit.
With 6 satellites per plane, neighbours are blocked by the Earth.

## 33. Continuous-variable QKD (v0.8)

GG02 [56]–[58]: Alice sends Gaussian-modulated coherent states with variance
$V_A$ (shot-noise units). Bob detects them by homodyne or heterodyne detection
against a local oscillator, with efficiency $\eta$ and electronic noise
$v_{el}$, both trusted. The asymptotic key per symbol under collective attacks
with reverse reconciliation is $K = \beta I_{AB} - \chi_{BE}$, where:

* $V = V_A + 1$;
* $\chi_{line} = 1/T - 1 + \xi$;
* $\chi_{hom} = (1 + v_{el})/\eta - 1$ and $\chi_{het} = (2 - \eta + 2v_{el})/\eta$;
* $I_{AB}^{hom} = \tfrac12\log_2[(V + \chi_{tot})/(1 + \chi_{tot})]$.

$\chi_{BE}$ comes from the symplectic eigenvalues of the entanglement-based
covariance matrix. A test checks it against direct numerical diagonalisation.
Atmospheric fading adds excess noise
$\xi_{fad} = V_A\,\mathrm{Var}(\sqrt{T})/\langle\sqrt{T}\rangle^2 = V_A(e^{s^2/4} - 1)$
for log-normal fading with $s^2 = \ln(1 + \sigma_I^2)$ [59]. The local oscillator
selects one spatial, spectral and temporal mode, so daylight background is
negligible. The signal must, however, be coupled into a single-mode fibre
(`receiver_coupling="smf"`). Rates are compared with the PLOB repeaterless
bound $-\log_2(1 - T)$ [60]. With ideal parameters the key reaches about 0.49×
PLOB.

Example (ISS over Matera in daylight, 1550 nm, spectral extinction, SMF
coupling, 100 MBaud, $V_A = 4$, $\xi = 0.01$): 1.9×10⁶ bits, positive in 91 %
of steps, against a PLOB bound of 1.0×10⁷ bits (`qeplar benchmark --protocol cv`).

## 34. Data interfaces (v0.8)

`simulate_pass_arrays` returns a `PassArrays`: one NumPy array per quantity,
plus `to_dict()`, `to_dataframe()` and `to_results()`. It skips building the
per-step Pydantic rows, so it runs about 8× faster than `simulate_pass`
(4 ms against 33 ms for 3601 steps; `benchmarks/run_benchmarks.py`).
Scenario files (TOML, YAML or JSON; `docs/scenarios.md`) describe complete runs
of the `simulate`, `uplink`, `plan` and `isl` kinds, with paths resolved
relative to the file. CI runs the benchmark suite and fails on a slow-down of
more than 3×.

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

[18] C. C. W. Lim, M. Curty, N. Walenta, F. Xu & H. Zbinden, "Concise
security bounds for practical decoy-state quantum key distribution,"
*Phys. Rev. A* **89**, 022307 (2014). doi:10.1103/PhysRevA.89.022307

[19] S.-K. Liao, W.-Q. Cai, W.-Y. Liu, et al., "Satellite-to-ground quantum
key distribution," *Nature* **549**, 43–47 (2017). doi:10.1038/nature23655

[20] H. T. Yura & W. G. McKinley, "Aperture averaging of scintillation for
space-to-ground optical communication applications," *Appl. Opt.* **22**,
1608–1609 (1983). doi:10.1364/AO.22.001608

[21] K. Krisciunas & B. E. Schaefer, "A model of the brightness of
moonlight," *Publ. Astron. Soc. Pac.* **103**, 1033–1039 (1991).
doi:10.1086/132921

[22] A. Walker, "Sky brightness at Cerro Tololo," *NOAO Newsletter* **10**,
16 (1987); tabulated in NOAO Newsletter **37** (1994).

[23] 18th Space Defense Squadron (US Space Force), Space-Track.org
general-perturbations element sets, accessed via the public mirror
huggingface.co/datasets/oxzoid/space-track-tle-history.

[24] H. Takenaka, A. Carrasco-Casado, M. Fujiwara, M. Kitamura, M. Sasaki &
M. Toyoshima, "Satellite-to-ground quantum-limited communication using a
50-kg-class microsatellite," *Nature Photonics* **11**, 502–508 (2017).
doi:10.1038/nphoton.2017.107

[25] D. L. Fried, "Optical resolution through a randomly inhomogeneous
     medium for very long and very short exposures," *J. Opt. Soc. Am.*
     **56**, 1372–1379 (1966).

[26] C. Dikmelik & F. M. Davidson, "Fiber-coupling efficiency for
     free-space optical communication through atmospheric turbulence,"
     *Appl. Opt.* **44**, 4946–4952 (2005).

[27] G. A. Tyler, "Bandwidth considerations for tracking through
     turbulence," *J. Opt. Soc. Am. A* **11**, 358–367 (1994).

[28] M. Tomamichel, C. C. W. Lim, N. Gisin & R. Renner, "Tight finite-key
     analysis for quantum cryptography," *Nat. Commun.* **3**, 634 (2012).

[29] CIE S 011/E:2003 (ISO 15469:2004), *Spatial distribution of daylight —
     CIE standard general sky*, Commission Internationale de l'Éclairage,
     Vienna (2003).

[30] S. Darula & R. Kittler, "CIE general sky standard defining luminance
     distributions," *Proc. eSim 2002*, Montréal (2002).

[31] J. E. Hansen & L. D. Travis, "Light scattering in planetary
     atmospheres," *Space Sci. Rev.* **16**, 527–610 (1974).

[32] L. G. Henyey & J. L. Greenstein, "Diffuse radiation in the Galaxy,"
     *Astrophys. J.* **93**, 70–83 (1941).

[33] A. Ångström, "The parameters of atmospheric turbidity," *Tellus* **16**,
     64–75 (1964).

[34] K. N. Liou, *An Introduction to Atmospheric Radiation*, 2nd ed.,
     Academic Press (2002).

[35] G. V. Rozenberg, *Twilight: A Study in Atmospheric Optics*, Plenum
     Press, New York (1966).

[36] O. S. Ugolnikov, "Twilight sky photometry and polarimetry: the problem
     of multiple scattering at the twilight time," *Cosmic Research* **37**,
     159–166 (1999).

[37] G. F. Knoll, *Radiation Detection and Measurement*, 4th ed., Wiley
     (2010), ch. 4 (dead-time models).

[38] J. W. Müller, "Dead-time problems," *Nucl. Instrum. Methods* **112**,
     47–57 (1973).

[39] J. G. Walker, "Satellite constellations," *J. Br. Interplanet. Soc.*
     **37**, 559–571 (1984).

[40] J. Kleinberg & É. Tardos, *Algorithm Design*, Addison-Wesley (2006),
     §6.1 (weighted interval scheduling).

[41] D. A. Vallado, *Fundamentals of Astrodynamics and Applications*, 4th
     ed., Microcosm Press (2013).

[42] H. Hersbach, B. Bell, P. Berrisford, et al., "The ERA5 global
     reanalysis," *Q. J. R. Meteorol. Soc.* **146**, 1999–2049 (2020).
     doi:10.1002/qj.3803

[43] Open-Meteo historical weather API (ERA5 archive), https://open-meteo.com
     (data retrieved 2026).

[44] S.-K. Liao, W.-Q. Cai, J. Handsteiner, et al., "Satellite-relayed
     intercontinental quantum network," *Phys. Rev. Lett.* **120**, 030501
     (2018).

[45] J. F. Clauser, M. A. Horne, A. Shimony & R. A. Holt, "Proposed experiment
     to test local hidden-variable theories," *Phys. Rev. Lett.* **23**,
     880–884 (1969).

[46] A. Bucholtz, "Rayleigh-scattering calculations for the terrestrial
     atmosphere," *Appl. Opt.* **34**, 2765–2773 (1995).

[47] R. H. Hadfield, "Single-photon detectors for optical quantum information
     applications," *Nat. Photonics* **3**, 696–705 (2009).

[48] J. Zhang, M. A. Itzler, H. Zbinden & J.-W. Pan, "Advances in InGaAs/InP
     single-photon detector systems for quantum communication," *Light Sci.
     Appl.* **4**, e286 (2015).

[49] D. V. Reddy, R. R. Nerem, S. W. Nam, R. P. Mirin & V. B. Verma,
     "Superconducting nanowire single-photon detectors with 98 % system
     detection efficiency at 1550 nm," *Optica* **7**, 1649–1653 (2020).

[50] B. N. Holben, T. F. Eck, I. Slutsker, et al., "AERONET — a federated
     instrument network and data archive for aerosol characterization,"
     *Remote Sens. Environ.* **66**, 1–16 (1998).

[51] D. M. Giles, A. Sinyuk, M. G. Sorokin, et al., "Advancements in the
     Aerosol Robotic Network (AERONET) Version 3 database," *Atmos. Meas.
     Tech.* **12**, 169–209 (2019).

[52] A. M. Baldridge, S. J. Hook, C. I. Grove & G. Rivera, "The ASTER spectral
     library version 2.0," *Remote Sens. Environ.* **113**, 711–715 (2009).

[53] H. T. Yura, "Short-term average optical-beam spread in a turbulent
     medium," *J. Opt. Soc. Am.* **63**, 567–572 (1973).

[54] J.-G. Ren, P. Xu, H.-L. Yong, et al., "Ground-to-satellite quantum
     teleportation," *Nature* **549**, 70–73 (2017); uplink transmitter and
     point-ahead details in arXiv:1912.06317.

[55] B. J. Klein & J. J. Degnan, "Optical antenna gain. 1: Transmitting
     antennas," *Appl. Opt.* **13**, 2134–2141 (1974).

[56] J. Lodewyck, M. Bloch, R. García-Patrón, et al., "Quantum key
     distribution over 25 km with an all-fiber continuous-variable system,"
     *Phys. Rev. A* **76**, 042305 (2007).

[57] S. Fossier, E. Diamanti, T. Debuisschert, R. Tualle-Brouri & P. Grangier,
     "Improvement of continuous-variable quantum key distribution systems by
     using optical preamplifiers," *J. Phys. B* **42**, 114014 (2009).

[58] F. Laudenbach, C. Pacher, C.-H. F. Fung, et al., "Continuous-variable
     quantum key distribution with Gaussian modulation — the theory of
     practical implementations," *Adv. Quantum Technol.* **1**, 1800011 (2018).

[59] D. Dequal, L. Trigo Vidarte, V. Roman Rodriguez, et al., "Feasibility of
     satellite-to-ground continuous-variable quantum key distribution,"
     *npj Quantum Inf.* **7**, 3 (2021).

[60] S. Pirandola, R. Laurenza, C. Ottaviani & L. Banchi, "Fundamental limits
     of repeaterless quantum communications," *Nat. Commun.* **8**, 15043
     (2017).
