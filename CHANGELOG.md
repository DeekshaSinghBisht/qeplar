# Changelog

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
