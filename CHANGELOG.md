# Changelog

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
- 170 unit, property and integration tests (live Qiskit Aer and Stim);
  ruff + mypy clean; physics documentation with 10 references.
