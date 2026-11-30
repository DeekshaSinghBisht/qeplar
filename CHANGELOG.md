# Changelog

## 0.3.0 — 2026-11-30

### Added
- **Validation against measured data:** `orbitq validate micius` and
  `orbitq.presets` (`micius_2016_tle`, `micius_2016_comparison`, ...) re-simulate the
  19 Dec 2016 Micius → Xinglong decoy-BB84 pass (Liao et al., Nature 2017) using
  the published link parameters. With one fitted parameter (extinction, matched to
  the detection total), the sifted rates at 645 km and 1200 km match to 6 % and
  27 %. The unfitted clear-sky default over-predicts by 2.8×. New built-in
  station `xinglong`.
- **Finite-key decoy BB84** (`orbitq.finite_key`; Lim et al., PRA 89, 022307, 2014):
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
- `orbitq.passes.find_passes` and the CLI command `orbitq passes`: AOS / TCA / LOS
  to 0.1 s (bisection + golden section), solar illumination per pass,
  `--dark-only`, CSV output and a ready-to-run `simulate` command line.
- Decoy-state BB84 with weak coherent pulses (vacuum + weak decoy, GLLP;
  Ma et al. 2005): `decoy_bb84_parameters`, `decoy_bb84_key_rate`,
  `optimal_decoy_mu`, `background_yield_per_pulse`. Reproduces the
  140.55 km GYS benchmark (140.6 km).
- BBM92 entanglement-based dual downlink with accidental and multi-pair
  coincidences: `bbm92_parameters`, `bbm92_key_rate`, `join_dual_downlink`.
- `pass_protocol_stats` and `orbitq benchmark --protocol bb84|decoy|bbm92`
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
- CLI: `orbitq simulate / export / benchmark / stations`.
- Solar position (NOAA/Meeus) and `--weather auto` with a twilight-aware
  sky background; `sun_elevation_deg` CSV column; daylight warning in the CLI.
- Downlink plane-wave Rytov variance with weak-to-strong scintillation.
- Log-normal fading-averaged BB84 key rate (`benchmark --fading`).
- 173 unit, property and integration tests (live Qiskit Aer and Stim);
  ruff + mypy clean; physics documentation with 10 references.
