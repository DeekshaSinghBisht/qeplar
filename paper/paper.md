---
title: 'OrbitQ: from satellite orbits to quantum-channel noise models'
tags:
  - Python
  - quantum key distribution
  - satellite communication
  - astrodynamics
  - free-space optics
authors:
  - name: OrbitQ Contributors
    affiliation: 1
affiliations:
  - name: Independent
    index: 1
date: 30 November 2026
bibliography: paper.bib
---

# Summary

OrbitQ is a Python library and command-line tool that turns a satellite's
two-line element set (TLE), a ground station and an atmospheric profile into
the time series a quantum-information scientist needs. For each time step it
reports the channel transmittance $\eta(t)$, the background photon rate and
the resulting depolarising probability. These go through secret-key models
(BB84, decoy-state BB84 [@ma2005] including the finite-key bound of
@lim2014, and entanglement-based BBM92 with the finite-key bound of
@tomamichel2012). They can also be exported as a
Qiskit Aer noise model [@qiskit2024] or as a time-resolved Stim noise
schedule [@gidney2021]. Propagation uses SGP4 [@vallado2006]. The channel
model includes the following physics:

- diffraction-limited Gaussian beams with pointing jitter;
- Beer–Lambert extinction corrected for station altitude;
- Hufnagel–Valley turbulence with aperture-averaged scintillation
  [@andrews2005];
- solar and lunar sky background driven by computed ephemerides, with the
  daylight sky toward the satellite given by CIE standard skies or by a
  single-scattering radiative-transfer model with the Earth's shadow;
- detector dead time, saturation and afterpulsing for entanglement links.

A constellation planner predicts every contact of many satellites over many
stations. It weights each contact by ERA5 cloud statistics [@hersbach2020],
schedules a conflict-free set exactly (a 0–1 program over interval-graph
cliques) and accumulates direct and trusted-relay [@liao2018] key over days.
Version 0.8 also adds the following:

- CHSH Bell-test predictions [@chsh1969];
- uplinks with turbulence-broadened beams [@yura1973];
- inter-satellite links;
- Gaussian-modulated CV-QKD at 1550 nm with fading excess noise
  [@laudenbach2018; @dequal2021], compared with the PLOB bound [@pirandola2017];
- Monte Carlo uncertainty bands;
- NumPy/pandas output and reproducible TOML/YAML scenario files.

The engine is vectorised: a one-hour pass at 1 s steps takes about 4 ms.

# Statement of need

Satellite QKD has moved from demonstration [@liao2017; @yin2020] to mission
planning, but its two halves are usually studied separately [@sidhu2021].

- **Link budgets.** Groups such as @bourgoin2013 compute link budgets in
  bespoke scripts, which rarely produce the noise objects that quantum
  software stacks consume.
- **Quantum simulators.** Qiskit and Stim, in turn, offer no notion of
  orbital geometry.

OrbitQ connects the two with a single typed API (Pydantic models, NumPy
arrays) and a CLI (`orbitq simulate | passes | plan | run | uplink | isl | export | benchmark | validate`), so a
pass over a real station can be replayed inside a quantum circuit in a few
lines. It is aimed at the following users:

- researchers sizing ground segments;
- protocol designers who need realistic, time-varying noise;
- educators.

# Validation against real orbits

Every validation uses the historical Space-Track element set published
before the event. No orbit is fitted. The library ships these element sets
and a script to regenerate them.

- **Micius → Xinglong, 19 Dec 2016 [@liao2017].** The peak elevation and
  minimum range agree with the published values to 0.03° and 0.27 km. One
  fitted parameter, a lumped extinction calibrated on the total detection
  count, gives the following:
  - the sifted rate is *predicted* at 645 km (+7 %) and 1200 km (+28 %);
  - the QBER is 1.41 % against 1.1 % measured;
  - fed with the measured decoy statistics, OrbitQ's finite-key and
    asymptotic estimators bracket the published key (163 k ≤ 300,939 ≤
    498 k bits).
- **Micius campaign, 23 orbits.** Twelve rows of the published table match a
  real-TLE night pass, eleven of them to ≤0.3 km. Applied out of sample to
  the other nights, the single-night calibration over-predicts the peak
  sifted rate by a median factor of 1.75, with ×1.44 scatter. Night-to-night
  atmospheric variation of this size is a property of the data, and OrbitQ
  makes it visible. Adding turbulence-induced field-stop coupling loss
  (Kolmogorov OTF, site-referenced $r_0$) and refitting changes the median
  only from 1.75 to 1.74. The calibration night was simply the best of the
  twelve.
- **Micius entanglement downlinks [@yin2017; @yin2020].** These use a
  different payload and stations (Delingha, Nanshan, Lijiang):
  - with one hardware offset per epoch, the Delingha single-link attenuation
    from 600 to 1200 km is reproduced to 0.25 dB (2016) and 0.18 dB (2018) rms;
  - the 2017 Delingha–Lijiang pass is identified from its published ranges
    alone;
  - its coincidence rate is predicted out of sample as 1.69 Hz, against
    1.1 Hz measured;
  - with the published 6,208 sifted events at 4.5 % QBER, the composable
    BBM92 finite-key bound [@tomamichel2012] gives 375 secure bits
    ($f_{EC}=1$, $\varepsilon=10^{-9}$), against 372 published, and less
    for any realistic error-correction efficiency.
- **Forward checks with no fitted parameter (v0.8).**
  - From the published state fidelity and QBER, the CHSH values of the
    Micius Bell tests come out as $S = 2.334$ and $2.574$, against
    $2.37 \pm 0.09$ and $2.56 \pm 0.07$ measured.
  - The Ngari → Micius uplink loss [@ren2017] is predicted as 52.4 dB at
    1400 km and 41.0 dB at 500 km, against 52 and 41 dB measured.
  - The daytime sky model matches 24 AERONET almucantar scans [@holben1998]
    with a median model/measured radiance ratio of 0.93–0.99 at 675–1020 nm.
- **SOCRATES/SOTA → NICT Koganei, 5 Aug 2016 [@takenaka2017].** This is an
  independent satellite, station and team:
  - closest approach agrees to 0.1 s and range to 0.6 km;
  - the predicted Doppler shift of the 10 MHz clock (+89.7 Hz, −1.91 Hz/s)
    is close to the measured offset (+96.5 Hz, −2.25 Hz/s, which includes
    the oscillator's own error);
  - the published space-loss figures are reproduced to 0.1 dB.

The software is further checked against Skyfield and JPL DE421 ephemerides,
the decoy-state benchmark of @ma2005, the finite-key scaling of @lim2014,
the closed form of the BBM92 bound [@tomamichel2012],
and statistical tests of the Qiskit and Stim exports against closed-form
predictions. In total there are 642 automated tests (93 % branch
coverage) on Python 3.10–3.13, and a benchmark job guards performance.

# Limitations

- **Background.** The radiative-transfer sky uses single scattering with a
  first-order multiple-scattering correction. Deep twilight falls back to an
  empirical curve, and polarisation is not modelled. Cloud statistics are
  ERA5 grid-box averages, so they give only a first-order estimate of a
  cloud-free line of sight.
- **Scheduling.** The schedule is exact up to 3000 contacts; above that a
  greedy heuristic is used.
- **CV-QKD and uplinks.** CV-QKD rates are asymptotic. Uplinks have no
  adaptive-optics pre-compensation.
- **Atmosphere.** The clear-sky default is optimistic by about 3× until
  `extinction_per_km` is calibrated for a site.
- **Beam effects.** Adaptive optics and polarisation-reference drift are not
  modelled. Receiver coupling loss needs the (rarely published) field stop.
- **Absolute rates.** After calibration, out-of-sample rates are about 2 dB
  optimistic for both Micius payloads.

# Acknowledgements

Orbital elements: 18th Space Defense Squadron via Space-Track.org.

# References
