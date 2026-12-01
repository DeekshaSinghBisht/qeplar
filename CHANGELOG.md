# Changelog

## 0.8.3 — 2026-12-01

### Fixed
These fixes come from the first CI run on GitHub, which installs the newest dependencies.
- **NumPy 2.4+ removed `np.trapz`.** mypy failed on the fallback name. The integrator is now
  imported as `numpy.trapezoid`, falling back to `numpy.trapz` only on NumPy < 2.0. Runtime
  behaviour was already correct.
- **NumPy 2.2 shape-typed stubs:** a mypy assignment error in `simulate_pass_arrays` (Python
  3.10 job) is fixed with an explicit `np.ndarray` annotation.
- **GitHub Actions:** updated to the Node 24 releases (checkout v7, setup-python v7,
  upload-artifact v7, download-artifact v8, upload-pages-artifact v5, deploy-pages v5). This
  removes the Node 20 deprecation warnings. The Pages deploy job now also requests
  `actions: read`.
- Checked locally against the CI matrix (fresh, latest dependencies): ruff and mypy are clean
  on Python 3.10–3.13 with NumPy 2.2–2.5. Tests: 638 passed, 4 skipped (optional extras that
  CI does not install). The benchmark, docs and build/smoke jobs also pass.

## 0.8.2 — 2026-12-01

### Changed
- **Author:** Deeksha Singh Bisht is now named as the author in `CITATION.cff`, the `pyproject.toml`
  metadata, the paper (`paper/qeplar.tex`, `paper/qeplar.pdf`) and the JOSS draft
  (`paper/paper.md`). These replace "Qeplar Contributors". There are no code changes.

## 0.8.1 — 2026-11-30

### Changed
- **The project is renamed from OrbitQ to Qeplar**, because another GitHub project already
  uses the name OrbitQ. Qeplar combines Kepler (orbits) and Q (quantum). Nothing else
  changes: the physics, numbers and data are the same as 0.8.0.
  - Distribution: `pip install qeplar`. Import: `import qeplar`. Command: `qeplar`.
  - Paper source: `paper/qeplar.tex`.
  - Repository: `github.com/DeekshaSinghBisht/qeplar`. Docs:
    `deekshasinghbisht.github.io/qeplar`.
  - Migration: replace `orbitq` with `qeplar` in imports and shell scripts. Entries below this
    one use the new name, but tags v0.1.0–v0.8.0 were released as OrbitQ.

## 0.8.0 — 2026-11-30

### Added
- **Cloud statistics in the planner** (`qeplar.clouds`):
  - 10 years (2014–2023) of hourly ERA5 total cloud cover (Hersbach et al. 2020, via the
    Open-Meteo archive) for all 14 built-in stations, in `data/cloud_climatology.json`. For each
    month it stores night-time cover histograms and two-state Markov clear-night transitions.
  - `CloudClimatology` (`clear_probability`, `sample_clear_nights`), `cloud_climatology`,
    `climatology_from_hourly`, `fetch_cloud_climatology` (any site), `night_of`.
  - `plan_campaign(cloud_model="none" | "expected" | "sample")`, `apply_cloud_model`, and
    `qeplar plan --clouds --seed`. Script: `scripts/fetch_cloud_climatology.py`.
- **Exact scheduler.**
  - `schedule_contacts(method="auto" | "exact" | "greedy")`: a mixed-integer program with
    interval-graph maximal-clique constraints (tight and exact), solved by SciPy HiGHS.
  - `auto` uses the exact solver for up to 3000 contacts. CLI: `--schedule`.
  - Tested against brute-force enumeration.
- **Trusted-relay keys**: `trusted_relay_key`, `CampaignPlan.relay_key` and `qeplar plan --relay A,B`.
  Satellites act as XOR trusted nodes with an optional on-board key buffer (Liao et al., PRL 2018).
- **CHSH Bell tests**: `chsh_from_qber`, `presets.werner_visibility_from_fidelity`, `chsh_statistical_error`,
  `chsh_pass`, `presets.yin_chsh_check` and `qeplar validate bell`. With no fitted parameters,
  S = 2.334 vs 2.37 ± 0.09 (2017) and 2.574 vs 2.56 ± 0.07 (2020).
- **Monte Carlo uncertainty** (`qeplar.uncertainty`):
  - `UncertaintySpec`, `monte_carlo_key` (median, 90 % interval, P(no key), Spearman
    sensitivities), `pass_key_from_arrays`, `lognormal_interval`.
  - CLI: `qeplar simulate --monte-carlo N --seed S`.
- **AERONET sky check.** `presets.aeronet_sky_comparison` and `qeplar validate aeronet` compare
  the RT sky with 24 GSFC almucantar scans (11 Jun 2019). The data file is reproduced
  byte-for-byte by `scripts/fetch_aeronet_sky.py`.
- **Surface albedo** for the RT sky: `SkyAtmosphere(surface_albedo=...)`, `vegetation_albedo`.
- **Uplinks** (`qeplar.links`):
  - Long-term turbulent beam spread, `uplink_transmittance`, `simulate_uplink_arrays`.
  - CLI: `qeplar uplink`, and `qeplar validate uplink` against Ren et al. (Nature 2017):
    52.43 / 40.95 dB vs 52 / 41 dB.
  - New built-in station: Ngari, 5047 m.
- **Inter-satellite links**: `isl_transmittance`, `isl_geometry` (Earth/atmosphere blockage),
  `simulate_isl`, `diffraction_limited_divergence_urad`, and `qeplar isl`.
- **1550 nm**:
  - `extinction_at_wavelength` (Rayleigh λ⁻⁴·⁰⁸ plus aerosol Ångström);
    `simulate_pass(spectral_extinction=True)` and `qeplar simulate --spectral`.
  - `DETECTOR_PRESETS` / `detector_preset`: Si SPAD, InGaAs SPAD (gated and free-running), SNSPD.
- **CV-QKD** (`qeplar.cvqkd`):
  - GG02 homodyne/heterodyne with trusted detector noise and a symplectic Holevo bound (checked
    numerically): `cv_key_rate`, `holevo_bound`, `mutual_information`, `optimal_modulation`.
  - Fading excess noise (Dequal 2021), `plob_bound`, `cv_pass_key`.
  - CLI: `qeplar benchmark --protocol cv`.
- **Array and DataFrame output**: `simulate_pass_arrays` → `PassArrays` (`to_dict`,
  `to_dataframe`, `to_results`, `from_results`). It is about 8× faster than building Pydantic rows.
- **Scenario files** (`qeplar.scenario`, `qeplar run`):
  - TOML/YAML/JSON, kinds `simulate`, `uplink`, `plan` and `isl`; paths are relative to the file.
  - Five examples in `examples/scenarios/`. Documented in `docs/scenarios.md`.
- `walker_from_spec("T/P/F@ALT[:INC]")`.
- **Documentation and project hygiene**:
  - MkDocs Material user guide (`mkdocs.yml`: home, getting started, tutorial, scenarios, CLI,
    validation, physics), built in strict mode in CI and deployed together with the pdoc API
    under `/api/`.
  - physics.md §26–34 with 19 new references (60 in total).
  - Notebook 07.
  - Coverage XML, `scripts/coverage_badge.py` and a README badge.
  - CI benchmark job (`benchmarks/run_benchmarks.py`, which fails on a > 3× slow-down against
    `benchmarks/baseline.json`).

### Changed
- New extras: `optimize` (SciPy, for the exact scheduler), `yaml` (PyYAML) and `docs` (now with
  mkdocs and mkdocs-material). `tomli` is a dependency on Python 3.10.
- 642 tests (545 in 0.7.0) with 93 % branch coverage.

## 0.7.0 — 2026-11-30

### Added
- **Constellation and multi-station campaign planner** (`qeplar.constellation`, `qeplar plan`):
  - `predict_contacts` finds every pass of every satellite over every station, sharing one SGP4
    ephemeris per satellite. It simulates each pass and computes its key (asymptotic BB84 or decoy,
    or finite-key decoy).
  - `schedule_contacts` builds a conflict-free schedule: one satellite per station at a time,
    setup time between contacts, optional one terminal per satellite. Weighted interval scheduling
    is exact (DP); with satellite exclusivity it uses greedy highest-key-first.
  - `plan_campaign` / `CampaignPlan` give key per day, per station, per satellite and cumulative.
    `write_contacts_csv` writes the contact list.
  - TLE tools: `parse_tle_catalog`, `load_tle_catalog`, `make_tle` (valid checksums),
    `walker_constellation` (Walker-delta i:t/p/f), `sun_synchronous_inclination_deg`.
  - The `qeplar plan` CLI takes `--tle` catalogs or `--walker T/P/F@ALT[:INC]`, with `--include-day`,
    `--sky-model`, `--setup-time`, `--single-terminal/--multi-terminal` and `--output`.
- **Sun-angle sky background** (`qeplar.skyradiance`, `simulate_pass(sky_model=...)`, `--sky-model`):
  - `cie`: CIE S 011/E:2003 standard clear skies, types 12–15 (`cie_relative_radiance`,
    `cie_sky_background_scale`).
  - `radiative_transfer`: absolute single-scattering sky radiance in a spherical atmosphere with
    Rayleigh and Henyey–Greenstein aerosol scattering, numerically integrated solar slant paths,
    Earth shadow (twilight from geometry), a 1 + τ_s multiple-scattering correction and a
    multiple-scattering twilight floor (`sky_radiance_rt`, `rt_sky_background_scale`,
    `SkyAtmosphere`, `solar_spectral_irradiance`).
  - New `SimulationConfig` fields: `sky_model`, `cie_sky_type`, `aerosol_optical_depth_550`.
- **Detector dead time, saturation and afterpulsing for BBM92**:
  - `detector_live_fraction` (non-paralyzable and paralyzable models);
  - `dead_time_s`, `n_detectors`, `paralyzable` and `afterpulse_prob` arguments on
    `bbm92_parameters`, `bbm92_key_rate` and `bbm92_pass_finite_key`;
  - `qeplar benchmark --dead-time/--paralyzable/--afterpulse`.
- Array APIs: `pass_geometry_array`, `propagation.time_grid`/`satellite_ecef_array`/`topocentric_array`,
  `sun_position_jd`, `moon_position_jd`, `turbulence.encircled_energy_array`,
  `passes.coarse_elevations`/`windows_from_scan`. `fried_parameter_site` accepts arrays.
- physics.md §22–§25 and references [29]–[41]. Notebook 06. 67 new tests (545 total).

### Changed
- **Vectorised engine.** `simulate_pass` evaluates every step at once (one `sgp4_array` call, array
  atmosphere, sun and moon, shared encircled-energy grid, cached HV moments). It is 23–28× faster
  (1 h at 1 s: 0.85–1.55 s → 0.03–0.07 s), with outputs matching v0.6 to < 10⁻⁷. The `find_passes`
  coarse scan is vectorised too (8× faster, identical windows). The test suite takes 13 s instead of 33 s.

### Fixed
- The API reference no longer shows `= PydanticUndefined` for required model fields
  (pdoc ≤ 16 copies `FieldInfo.default`). `default_factory` fields show `<factory>`. A
  regression test covers this.

## 0.6.0 — 2026-11-30

### Added
- **Finite-key BBM92** (Tomamichel, Lim, Gisin & Renner, Nat. Commun. 3, 634, 2012), secure
  against coherent attacks:
  - `bbm92_finite_key_length(n_key, n_test, errors_test, errors_key=None, eps_sec, eps_cor, f_ec)`
    for one key basis plus a disclosed test basis;
  - `bbm92_symmetric_finite_key(n_sifted, errors, ...)` for both bases as key, each phase error
    sampled from the other basis, with ε/2 per block (composable);
  - `bbm92_pass_finite_key(results_a, results_b, ...)` for a whole dual-downlink pass
    (symmetric by default, or with `p_key_basis=` for an asymmetric split);
  - the `BBM92FiniteKeyResult` model.
- `qeplar benchmark --protocol bbm92 --finite-key` (the option was decoy-only before).
- `presets.YIN_2020_FINITE_KEY` and `presets.yin2020_finite_key_check()`. The finite-key table
  is now part of `qeplar validate yin2020`. With the published 6,208 sifted events at 4.5 % QBER,
  Qeplar gives 375 bits (f_EC = 1, ε = 10⁻⁹) vs 372 published, and 103–293 bits for
  f_EC = 1.05–1.1. The zero-key threshold is 5.0–5.4 % vs ≈6.0 %.
- **Generated API reference**: `scripts/build_api_docs.py` (pdoc, one page per module, search),
  the `docs` extra, a CI `docs` job, and GitHub Pages deployment from `main`. The package
  docstring is now a landing page with a runnable quickstart and a module map.
- physics.md §21 and reference [28]. 32 new tests (477 total).

### Findings
- Forward prediction for Yin 2020: the Fig. 2 pass coincidence rate (2.25 Hz) gives 3,495 sifted
  events in 3,100 s, ×0.56 of the published count. That is too few for a key at 4.5 % QBER. It has
  the opposite sign to the 2017 coincidence rate (×1.53), which puts the model uncertainty for a
  single entanglement experiment at about ±2.5 dB of two-link loss.

## 0.5.0 — 2026-11-30

### Added
- **Third real experiment: the Micius entanglement downlinks** (Yin et al., Science 356,
  1140, 2017; Nature 582, 501, 2020). `qeplar validate yin2020` and these `presets` functions:
  `yin2020_single_link_comparison`, `yin2020_two_link_check`, `yin2017_coincidence_check`
  and `yin2020_delingha_passes`.
  - The 12 Delingha nights of ED Fig. 1 are located from Space-Track TLEs.
  - The range dependence of the single-link attenuation (ED Fig. 3) is reproduced to
    0.25 dB (2016) and 0.18 dB (2018) rms, with only one hardware offset per epoch.
  - The 2.75 dB 2016→2018 improvement is recovered as hardware: the model's geometry
    change is −0.05 dB.
  - The 2017 Delingha–Lijiang pass is identified from its published ranges alone
    (2016-11-25, both ranges within 1 km, 277 s).
  - Predicted coincidence rate: 1.69 Hz vs 1.1 Hz measured (×1.53, out of sample).
  - Fig. 2 two-link trace: 70.1/61.1/72.9 dB vs 71/57/69.5 dB.
  - New built-in stations `delingha`, `nanshan` and `lijiang`; 16 more historical element sets.
- **Receiver-side turbulence** (`qeplar.turbulence`):
  - Kolmogorov encircled energy through a field stop: short or long exposure, central
    obscuration, residual tracking jitter (Fried 1966).
  - Single-mode-fibre coupling (Dikmelik & Davidson 2005).
  - G-tilt variance (Tyler 1994).
  - Uplink and downlink beam wander.
  - Site-referenced Hufnagel–Valley r0.
- `simulate_pass(receiver_coupling="none"|"field_stop"|"smf", rx_tracking_jitter_urad=...,
  cn2_ground=..., wind_rms_ms=...)`. `PassResult.coupling_efficiency` and the CSV column
  `coupling_efficiency` are new; older CSVs still load.
- CLI options `simulate --receiver-coupling --fov --rx-jitter`.
- `presets.micius_fit_extinction` and `micius_campaign_turbulence_sensitivity`.
  `micius_campaign_comparison` takes `receiver_coupling` and `field_of_view_urad`.
- physics.md §19 (receiver turbulence) and §20 (Yin validation); references [25]–[27].
- 77 new tests (445 total).

### Changed
- The Fried parameter is now referenced to the station altitude. Sea-level stations are
  unchanged, and all existing validation numbers are unchanged.

### Findings
- **Field-stop coupling does not explain the 1.75× Micius campaign gap.** With a 20 µrad
  stop and a refitted extinction the median goes from 1.746 to 1.742 and the scatter from
  ×1.443 to ×1.431. The calibration night (19 Dec 2016) has the lowest model/measured ratio
  of all 12 matched nights, so the gap is a calibration-night effect.
- The lumped Xinglong extinction (0.1385 /km) is strongly disfavoured at Delingha:
  1.64 vs ~1.0 dB per 100 km. Much of it is an elevation-independent loss.

## 0.4.0 — 2026-11-30

### Added
- **Second real-orbit experiment: SOCRATES/SOTA → NICT Koganei** (Takenaka et al.,
  Nat. Photon. 11, 502, 2017). `qeplar validate sota` and `presets.sota_2016_comparison`:
  - closest approach within 0.1 s of the published 22:59:41.2 JST;
  - minimum range 744.6 km (published 744) and range at the link-budget epoch 802.4 km (802);
  - 10 MHz clock Doppler +89.7 Hz (measured +96.5 Hz, including the oscillator offset)
    and drift −1.91 Hz/s (measured −2.25);
  - Table 1 space loss reproduced to 0.1 dB, with the paper's top-hat convention
    reported alongside Qeplar's Gaussian convention.
  - New built-in station `koganei`.
- **Micius 23-orbit campaign** (Liao et al. 2017, Extended Data Table 2).
  `qeplar validate micius-campaign`, `presets.micius_campaign_comparison`,
  `campaign_summary`, `MICIUS_CAMPAIGN`:
  - 12/23 orbits match a real-TLE night pass, 11 of them to ≤0.30 km and ≤0.03°;
  - out-of-sample peak sifted rates have a median ratio of 1.75 with ×1.44 scatter;
  - the 11 unmatched rows are reported.
- **Historical orbital elements as package data** (`qeplar/data/historical_tles.json`,
  `presets.historical_tle`). These are the last Space-Track element sets before each
  event, regenerated by `scripts/fetch_historical_tles.py` from a public mirror.
- **`clock_doppler(sat, station, t, f)`:** first-order Doppler shift and drift of any
  downlinked tone (clock recovery, RF beacons).
- **Decoy analysis of measured data:** `decoy_bounds_from_observed` and
  `decoy_key_rate_from_observed`. `presets.micius_measured_key_check` feeds Micius'
  measured statistics (ED Table 4) through Qeplar's estimators: 163 k (finite-key)
  ≤ 300,939 published ≤ 498 k (asymptotic).
- `micius_2016_comparison(background="measured")` uses the published background yield
  instead of the sky model, which separates background error from optical error.
- Notebook `05_real_orbit_validation_sota_and_micius_campaign.ipynb`.
- physics.md §§16–18 and references [23]–[24].
- `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, and a JOSS-style `paper/paper.md` + `paper/paper.bib`.
- 51 new tests (368 total), including CLI tests for every `simulate` physics option.
  The suite is verified on Python 3.10 and 3.13.

### Changed
- **The Micius orbit is real, not reconstructed.** `micius_2016_tle()` now returns the
  Space-Track element set with epoch 2016-12-19 13:39 UTC. Culmination is 16:52:13 UTC
  (the old reconstruction gave 16:43:56) and geometry matches ED Table 2 to 0.27 km.
- The fitted Micius extinction was re-fitted on the real orbit:
  `MICIUS_2016_FITTED_EXTINCTION` = 0.1385 /km (was 0.1429). The fitted-model QBER is
  1.41 % (was 1.60 %; measured 1.1 %).
- `decoy_bb84_parameters` now delegates to `decoy_bounds_from_observed`. Its results
  are unchanged.
- CI lints `scripts/`, `docs/examples/` and `paper/`. The wheel smoke test runs
  `qeplar validate sota` and `qeplar validate micius`, so a missing package-data
  file fails the build.

## 0.3.0 — 2026-11-30

### Added
- **Validation against measured data:** `qeplar validate micius` and
  `qeplar.presets` (`micius_2016_tle`, `micius_2016_comparison`, ...) re-simulate the
  19 Dec 2016 Micius → Xinglong decoy-BB84 pass (Liao et al., Nature 2017) using
  the published link parameters. With one fitted parameter (extinction, matched to
  the detection total), the sifted rates at 645 km and 1200 km match to 6 % and
  27 %. The unfitted clear-sky default over-predicts by 2.8×. New built-in
  station `xinglong`.
- **Finite-key decoy BB84** (`qeplar.finite_key`; Lim et al., PRA 89, 022307, 2014):
  `lim2014_key_length`, `decoy_expected_counts`, `decoy_finite_key`, `pass_finite_key`
  (the whole pass as one block). CLI: `benchmark --protocol decoy --finite-key
  --eps-sec --gate-window`. Reproduces Lim's rate ratio of 1.80 vs 1.75.
- **Aperture averaging** (Yura & McKinley 1983): `aperture_averaging_factor`,
  `turbulence_scale_height` (h0 = 8.2 km for HV-5/7). `simulate_pass` now reports
  the power scintillation index A·σ_I² (opt out with `aperture_averaging=False` /
  `--point-receiver`).
- **Pointing jitter:** `pointing_loss_factor`, `SimulationConfig.pointing_jitter_urad`,
  `--pointing-jitter`.
- **Station altitude:** extinction optical depth is scaled by exp(−h_s/H).
- **Moonlight:** `moon_position` (within 0.25° of DE421), `moonlight_sky_ratio`
  (Krisciunas & Schaefer 1991, λ⁻⁴-scaled to the NIR) and `night_sky_background_scale`,
  used automatically with `--weather auto` (`--no-moon` to disable).
- `simulate --extinction` to calibrate site losses.
- physics.md §§13–16 and 5 new references (22 total). Paper updated with the
  Micius table. 317 tests (was 245).

### Changed
- Station altitude now enters every simulation, so link losses at elevated sites
  are slightly lower: Matera, 530 m, gives 8.69e7 instead of 8.55e7 key bits on
  the example pass.
- The `scintillation_index` CSV column is aperture-averaged by default, which
  lowers it by 10–400× for a 1 m telescope.

## 0.2.0 — 2026-11-30

### Added
- `qeplar.passes.find_passes` and the CLI command `qeplar passes`: AOS / TCA / LOS
  to 0.1 s (bisection + golden section), solar illumination per pass,
  `--dark-only`, CSV output and a ready-to-run `simulate` command line.
- Decoy-state BB84 with weak coherent pulses (vacuum + weak decoy, GLLP;
  Ma et al. 2005): `decoy_bb84_parameters`, `decoy_bb84_key_rate`,
  `optimal_decoy_mu`, `background_yield_per_pulse`. Reproduces the
  140.55 km GYS benchmark (140.6 km).
- BBM92 entanglement-based dual downlink with accidental and multi-pair
  coincidences: `bbm92_parameters`, `bbm92_key_rate`, `join_dual_downlink`.
- `pass_protocol_stats` and `qeplar benchmark --protocol bb84|decoy|bbm92`
  (with `--input-b`, `--mu`, `--nu`, `--intrinsic-error`, `--coincidence-window`).
- `inject_stim_schedule`: replays the per-step channel noise inside any
  Stim circuit (e.g. QEC memories). It is DEM-identical to Stim's
  `before_round_data_depolarization` for constant noise.
- `pymatching` added to the `stim` extra; `examples/demo.py` decodes a
  repetition-code memory over a real pass.
- physics.md §§9–12 with 7 new references (17 total).
- Tutorial notebook `03_protocols_passes_and_qec.ipynb`; notebooks 01–02 re-executed.
- 245 tests (was 173).

### Changed
- `benchmark --protocol` now accepts `decoy` and `bbm92`; `--fading` stays BB84-only.
- Example outputs regenerated (`noise_model.json` replaces `ibm_noise_model.json`).


## 0.1.0 — 2026-11-30

Initial release.

- SGP4 TLE propagation with topocentric pass geometry (elevation, azimuth,
  slant range, Doppler).
- Atmospheric channel: geometric loss, Beer–Lambert extinction,
  Hufnagel–Valley turbulence (Fried parameter, scintillation).
- Quantum mapping: transmittance, background rate, depolarizing
  probability, QBER, BB84 secret-key rate (Shor–Preskill).
- Exporters: CSV, Qiskit NoiseModel JSON, Stim schedule.
- CLI: `qeplar simulate / export / benchmark / stations`.
- Solar position (NOAA/Meeus) and `--weather auto` with a twilight-aware
  sky background; `sun_elevation_deg` CSV column; daylight warning in the CLI.
- Downlink plane-wave Rytov variance with weak-to-strong scintillation.
- Log-normal fading-averaged BB84 key rate (`benchmark --fading`).
- 173 unit, property and integration tests (live Qiskit Aer and Stim);
  ruff + mypy clean; physics documentation with 10 references.
