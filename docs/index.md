# Qeplar

**Space-quantum channel simulation: from TLE orbital data to quantum noise models.**

![coverage](badges/coverage.svg)

Qeplar links astrodynamics and quantum information theory. You give it a
satellite Two-Line Element (TLE) set, a ground station and the weather. It
returns a time-dependent quantum channel: transmittance $\eta(t)$, background
photon rate and an equivalent depolarizing error. You can export these as a CSV
time series, a Qiskit Aer `NoiseModel` or a Stim noise schedule, or turn them
straight into secret-key estimates.

```mermaid
flowchart LR
  TLE["TLE / Walker spec"] --> P["SGP4 propagation"]
  GS["Ground station"] --> P
  P --> G["Geometry: elevation, range"]
  W["Weather, ERA5 clouds, sun"] --> A["Atmosphere: Beer–Lambert, HV turbulence, sky radiance"]
  G --> A --> Q["η(t), R_bg, p_err"]
  Q --> CSV["CSV / arrays"] & QK["Qiskit Aer"] & ST["Stim"]
  Q --> K["Key: BB84, decoy, BBM92, CHSH, CV-QKD; finite-key; Monte Carlo"]
  K --> PL["Campaign planner: MILP schedule, trusted relay"]
```

## What it covers

| Area | Models |
|---|---|
| Orbits | SGP4, pass prediction, solar illumination, Walker constellations, historical Space-Track TLEs |
| Links | Downlink, **uplink** (turbulence-broadened beam), **inter-satellite** links |
| Atmosphere | Beer–Lambert with **spectral extinction (780–1550 nm)**, Hufnagel–Valley $C_n^2$, Fried parameter, scintillation and fading, receiver coupling |
| Sky background | Night sky and moonlight, CIE standard skies, single-scattering radiative transfer with surface albedo |
| Clouds | **ERA5 cloud climatology** (2014–2023) for 14 stations, Open-Meteo fetchers |
| Protocols | BB84, decoy BB84 (asymptotic and Lim 2014 finite-key), BBM92 (Tomamichel 2012 finite-key), **CHSH**, **GG02 CV-QKD** (homodyne/heterodyne, PLOB bound) |
| Planning | Multi-satellite × multi-station campaigns, **exact MILP** or greedy scheduling, **trusted-relay** keys |
| Uncertainty | **Monte Carlo** over extinction, $C_n^2$, pointing and model offset, with sensitivity ranks |
| Outputs | CSV, **NumPy arrays and pandas DataFrames**, Qiskit Aer, Stim, **TOML/YAML scenarios** |

Items in bold are new in v0.8.

## Validated against real experiments

Qeplar is checked against published measurements using the satellites'
historical Space-Track orbits. Details are on the [Validation](validation.md) page.

| Experiment | Quantity | Measured | Qeplar |
|---|---|---|---|
| Micius → Xinglong (Liao 2017) | QBER | 1.1 % | 1.41 % |
| Micius entanglement (Yin 2017) | CHSH $S$ | 2.37 ± 0.09 | 2.33 |
| Micius entanglement (Yin 2020) | CHSH $S$ | 2.56 ± 0.07 | 2.57 |
| Ngari → Micius uplink (Ren 2017) | loss at 1400 / 500 km | 52 / 41 dB | 52.4 / 41.0 dB |
| AERONET GSFC sky (2019-06-11) | median radiance ratio, 675–1020 nm | 1 | 0.93–0.99 |

## Where next

* [Getting started](getting-started.md): installation and your first pass in five lines.
* [Tutorial](tutorial.md): from one pass to a cloud-aware constellation plan.
* [Scenario files](scenarios.md): reproducible runs with `qeplar run file.toml`.
* [Command line](cli.md): every command.
* [Physics and references](physics.md): every equation, with citations.
* <a href="api/">API reference</a>: generated with pdoc, one page per module.
