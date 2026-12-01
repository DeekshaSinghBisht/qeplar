# Validation

OrbitQ is checked against **six published experiments and one public data
set**, using the satellites' real orbits: the last Space-Track element set
published before each event, bundled in `orbitq/data/historical_tles.json`.
No orbit is fitted. Each check is one command and is also a test in the suite,
so a change that breaks agreement fails CI.

!!! note "What is fitted"
    The Micius QKD check fits one extinction coefficient to the measured detection
    total. The entanglement checks fit one hardware-loss constant per hardware
    generation. The **Bell, uplink and AERONET checks fit nothing**: they are
    forward predictions from published hardware parameters.

## Summary

| Command | Experiment | Key result |
|---|---|---|
| `validate micius` | Micius → Xinglong decoy BB84, 19 Dec 2016 (Liao et al., *Nature* 549, 43, 2017) | Pass geometry to 0.3 km; QBER 1.41 % vs 1.1 %; the measured decoy statistics give 163 k ≤ **300,939** ≤ 498 k bits |
| `validate micius-campaign` | 23 orbits of Liao et al. ED Table 2 | 12 matched; out-of-sample peak rate median ×1.75, scatter ×1.44 |
| `validate sota` | SOCRATES/SOTA → NICT (Takenaka et al., *Nat. Photon.* 11, 502, 2017) | Closest approach +0.1 s; range 744.6 vs 744 km; space loss within 0.1 dB |
| `validate yin2020` | Micius entanglement (Yin et al., *Science* 356, 1140, 2017; *Nature* 582, 501, 2020) | Range dependence rms 0.25 / 0.18 dB; finite key 375 vs 372 bits |
| `validate bell` | CHSH tests of Yin et al. 2017 and 2020 | $S$ = 2.334 vs 2.37 ± 0.09 (−0.4σ); 2.574 vs 2.56 ± 0.07 (+0.2σ) |
| `validate uplink` | Ngari → Micius uplink (Ren et al., *Nature* 549, 70, 2017) | 52.43 vs 52 dB at 1400 km; 40.95 vs 41 dB at 500 km; rms **0.30 dB** |
| `validate aeronet` | AERONET almucantars, NASA GSFC, 11 Jun 2019 | Median radiance ratio 0.93–0.99 at 675–1020 nm; 91–92 % within ×2 |

## Bell tests (v0.8)

For a Werner state of visibility $V$, the optimal CHSH value is
$S = 2\sqrt{2}\,V$. The visibility comes either from the published QBER
($V = 1 - 2Q$) or from the published state fidelity
($V = (4F - 1)/3$). The forward model then propagates the 2017
Delingha–Lijiang pass through both links. It uses the 5.9 M pairs/s source,
the 2.5 ns coincidence window and 500–2000 counts/s of background per
station:

| Background | Accidental fraction | $S$ (accidentals only) | $S$ (with source fidelity 0.907) |
|---|---|---|---|
| 500 cps | 2.1 % | 2.77 | 2.43 |
| 2000 cps | 4.4 % | 2.70 | 2.37 |

The measured 2.37 ± 0.09 is reproduced once the on-board source fidelity is
included. Accidental coincidences alone would allow $S \approx 2.7$.

## Uplink (v0.8)

Ren et al. measured 41–52 dB of loss for the uplink from Ngari (5047 m) to
Micius at 780 nm. OrbitQ takes their 130 mm transmitter's locally measured
14 µrad divergence, 3 µrad pointing jitter, the 0.3 m satellite receiver and
their 9 dB antenna, coupling and detection loss. It adds Hufnagel–Valley
turbulence at the site altitude, which gives a short-term beam spread (Yura
1973; Andrews & Phillips 2005 §12). Without turbulence the model gives
49.9 / 40.3 dB. With turbulence it gives **52.4 / 41.0 dB**, against the
measured 52 / 41 dB. Turbulence accounts for most of the 1400 km excess, where
$r_0$ drops to 5.5 cm.

## Daytime sky radiance against AERONET (v0.8)

The radiative-transfer sky (§22 of the physics notes) is compared with 24
cloud-screened AERONET almucantar scans at Goddard (GSFC) on 11 June 2019. The
only inputs are the measured AOD at 500 nm and the 440/870 nm Ångström exponent.
The data file is rebuilt with `scripts/fetch_aeronet_sky.py`.

| λ (nm) | Surface albedo | Median model/measured | rms (dex) | Within ×2 |
|---|---|---|---|---|
| 675 | 0 | 0.95 | 0.166 | 92 % |
| 870 | 0 | 0.90 | 0.222 | 92 % |
| 1020 | 0 | 0.85 | 0.266 | 91 % |
| 675 | vegetation | 0.97 | 0.160 | 92 % |
| 870 | vegetation | 0.99 | 0.193 | 92 % |
| 1020 | vegetation | 0.93 | 0.237 | 91 % |

The near-sun aureole (scattering angle < 20°) is over-predicted by ×1.35–1.54.
This is the expected limit of a single Henyey–Greenstein phase function. The
default albedo stays at 0, which is conservative for daytime QKD because it
slightly *under*-predicts the background.

## Micius and SOTA (v0.4–v0.6)

See the README section *Validation against real experiments* and physics.md
§16–21 for the full tables: the 23-orbit campaign, the measured decoy
statistics, SOTA clock Doppler, and the BBM92 finite-key reconstruction of Yin
et al. (2020).

## Known gaps

* Absolute count rates come out about 1.5–1.75× optimistic out of sample for
  both Micius payloads, which is consistent with unpublished hardware losses.
  Use `monte_carlo_key` to carry this as a ±2.5 dB model-offset uncertainty.
* 11 of the 23 Micius campaign rows match no Xinglong night pass in the
  Space-Track elements.
* The AERONET comparison covers one clean-sky day at one site. Turbid and
  cloudy skies are outside the model's scope.
