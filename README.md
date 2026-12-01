# Qeplar

**Space-quantum channel simulation — from TLE orbital data to quantum noise models.**

[![CI](https://github.com/DeekshaSinghBisht/qeplar/actions/workflows/ci.yml/badge.svg)](https://github.com/DeekshaSinghBisht/qeplar/actions/workflows/ci.yml)
![coverage](docs/badges/coverage.svg)
[![docs](https://img.shields.io/badge/docs-mkdocs-blue)](https://deekshasinghbisht.github.io/qeplar/)
![python](https://img.shields.io/badge/python-3.10%E2%80%933.13-blue)
![license](https://img.shields.io/badge/license-MIT-green)

Qeplar bridges astrodynamics and quantum information theory. Give it a satellite
Two-Line Element (TLE) set and a ground station, and it returns a rigorous,
time-dependent quantum channel model: transmittance $\eta(t)$, background photon
rate, and equivalent depolarizing error — ready to drop into Qiskit Aer or Stim
simulations of satellite QKD / entanglement-distribution protocols.

## Why Qeplar?

Researchers designing space-QKD networks need to map orbital mechanics
(satellite position, elevation, slant range) to quantum channel parameters
(photon transmittance, atmospheric turbulence, background noise). Today every
team writes custom, fragile scripts for this. Qeplar is the standard,
tested, pip-installable tool for the job.

## Installation

```bash
pip install qeplar
# with Qiskit / Stim support:
pip install "qeplar[qiskit,stim]"
# development:
pip install -e ".[dev]"
```

Requires Python 3.10+.

## Documentation

* **User guide** (MkDocs Material): [getting started](docs/getting-started.md),
  [tutorial](docs/tutorial.md), [scenario files](docs/scenarios.md), [CLI](docs/cli.md) and
  [validation](docs/validation.md). Run `mkdocs serve` locally. CI builds it in strict mode and
  publishes it with the API reference under `/api/` to GitHub Pages.
* **API reference** (generated with pdoc, one page per module and full-text search):
  `python scripts/build_api_docs.py`, then open `docs/api/index.html`.
* **Physics and validation:** [`docs/physics.md`](docs/physics.md) has the equations,
  approximations and 60 references.
* **Tutorials:** the 7 notebooks in [`docs/examples/`](docs/examples).

## New in v0.8

| Feature | API / CLI |
|---|---|
| ERA5 cloud climatology (2014–2023) for every built-in station; cloud-weighted or Markov-sampled campaigns | `cloud_climatology`, `plan_campaign(cloud_model=...)`, `qeplar plan --clouds expected` |
| Exact MILP scheduler (interval-graph clique formulation, SciPy HiGHS) | `schedule_contacts(method="exact")`, `--schedule exact` |
| Trusted-relay (XOR) keys between stations, Micius-style | `trusted_relay_key`, `CampaignPlan.relay_key`, `--relay graz,xinglong` |
| CHSH Bell tests: $S = 2.33$ / $2.57$ vs measured $2.37 \pm 0.09$ / $2.56 \pm 0.07$ | `chsh_pass`, `qeplar validate bell` |
| Monte Carlo uncertainty bands and sensitivity ranks | `monte_carlo_key`, `qeplar simulate --monte-carlo 200` |
| Daytime sky checked against AERONET (median ratio 0.93–0.99, 675–1020 nm) and a surface-albedo term | `aeronet_sky_comparison`, `qeplar validate aeronet` |
| Uplinks (turbulence-broadened beam): 52.4 / 41.0 dB vs measured 52 / 41 dB (Ren et al. 2017) | `simulate_uplink_arrays`, `qeplar uplink`, `qeplar validate uplink` |
| Inter-satellite links with Earth-blockage geometry | `simulate_isl`, `qeplar isl` |
| 1550 nm: spectral extinction, InGaAs/SNSPD detector presets | `spectral_extinction=True`, `--spectral`, `detector_preset` |
| CV-QKD (GG02, homodyne/heterodyne, fading excess noise, PLOB bound) | `cv_pass_key`, `qeplar benchmark --protocol cv` |
| NumPy arrays and pandas DataFrames | `simulate_pass_arrays` → `PassArrays.to_dataframe()` |
| Reproducible TOML/YAML/JSON scenarios | `qeplar run examples/scenarios/campaign.yaml` |
| Coverage badge, CI benchmarks (fail at > 3× slow-down), MkDocs site | `benchmarks/`, `mkdocs.yml` |

## Quickstart (CLI)

```bash
# 0. Find passes (AOS / TCA / LOS) and which of them are dark
qeplar passes --tle iss.tle --station canberra --start 2024-01-01T00:00:00Z --days 3 --dark-only

# 1. Simulate a 10-minute pass of the ISS over Matera
#    (examples/iss.tle; this start time catches an 89°-elevation overhead pass)
qeplar simulate --tle iss.tle --station matera --duration 600 \
    --start 2024-01-01T15:07:00Z --output pass_data.csv

# 2. Export the pass as a Qiskit NoiseModel
qeplar export --input pass_data.csv --format qiskit --output noise_model.json

# 3. Estimate the BB84 secret-key rate (only steps within 500 km slant range)
qeplar benchmark --protocol bb84 --input pass_data.csv --distance 500

# Stim schedule instead of Qiskit
qeplar export --input pass_data.csv --format stim --output schedule.stim

# 4. Compare against the measured Micius satellite QKD pass (Liao et al. 2017)
qeplar validate micius

# 5. Plan a 3-day campaign: 6-satellite Walker constellation × 4 stations
qeplar plan --walker 6/3/1@500 --stations matera,graz,xinglong,bhubaneswar \
    --days 3 --start 2025-03-10T12:00:00Z --output campaign.csv

# 6. The same, with ERA5 clouds, the exact scheduler and a trusted relay (v0.8)
qeplar plan --walker 6/3/1@500 --stations matera,graz,xinglong,bhubaneswar \
    --days 3 --start 2025-07-01T12:00:00Z --clouds expected --schedule exact --relay graz,xinglong

# 7. Reproducible scenario files (TOML / YAML / JSON)
qeplar run examples/scenarios/cv_1550_daylight.toml
```

### Constellations and campaign planning (v0.7)

`qeplar plan` takes a multi-satellite TLE file (`--tle catalog.tle`, 2- or 3-line
format) or a synthetic Walker-delta constellation (`--walker T/P/F@ALT[:INC]`,
sun-synchronous if the inclination is omitted). It finds every dark pass over every
station, simulates each one, and computes its key (`--protocol decoy | bb84 |
decoy_finite`). It then schedules a conflict-free set:
- each station tracks one satellite at a time, with `--setup-time` between contacts;
- each satellite has one terminal (`--single-terminal`, the default).

The output is the key per day per station and a CSV of all contacts with a
`scheduled` flag. The example above gives 60 of 78 contacts scheduled, 5.4 × 10⁸ bits,
in 0.7 s. The Python API (`plan_campaign`, `predict_contacts`, `schedule_contacts`)
also returns per-satellite and cumulative totals. With several terminals per
satellite the per-station schedule is provably optimal (weighted interval
scheduling). See `docs/physics.md` §24.

### Protocols: ideal BB84, decoy-state BB84, BBM92

`benchmark` handles three key-distribution protocols:

```bash
# Ideal single-photon BB84 (upper bound; default)
qeplar benchmark -i pass_data.csv --protocol bb84
# Weak-coherent-pulse decoy BB84 (Ma et al. 2005), as flown on Micius
qeplar benchmark -i pass_data.csv --protocol decoy --mu 0.5 --nu 0.1 --intrinsic-error 0.01
# Finite-key decoy BB84 for the whole pass as one block (Lim et al. 2014)
qeplar benchmark -i pass_data.csv --protocol decoy --mu 0.5 --nu 0.1 --finite-key --eps-sec 1e-9 --gate-window 1e-9
# Entanglement-based BBM92: satellite pair source feeding two stations at once
qeplar simulate --tle iss.tle --station graz --duration 600 --start 2024-01-01T15:07:00Z -o graz.csv
qeplar benchmark -i pass_data.csv --input-b graz.csv --protocol bbm92
```

On the Matera overhead pass with `clear_night` (a what-if; see below), the
results are about 8.7 × 10⁷ key bits for ideal BB84 and 1.9 × 10⁷ for decoy BB84
($e_d$ = 1 %), asymptotically. Treated as one finite block (ε_sec = 10⁻⁹), decoy BB84
still gives 5.3 × 10⁶ bits. BBM92 to Matera and Graz together gives about 10⁴ bits, because the
two downlink losses add in dB. The decoy implementation reproduces the
140.6 km maximum distance of Ma et al.'s GYS benchmark (the paper reports
140.55 km).

`simulate` keeps only above-horizon steps by default (`--min-elevation 0`);
use `--min-elevation 10` for a typical operational mask or `-90` to keep everything.

### Day, night and the real sun

`--weather` takes `clear_night` (default), `clear_day`, `clear_twilight`, `cloudy`,
`hazy` or **`auto`**. With `auto`, Qeplar computes the true solar elevation at each
step and scales the sky background from dark night through twilight to full
daylight. Every CSV row includes `sun_elevation_deg`. If you pick a night-time
profile while the sun is actually above −12°, `simulate` prints a warning.

> **Note on the example pass.** Every ISS pass over Matera in early January 2024
> happens in daylight or twilight (the 15:13 UTC pass has the sun at +3°). The
> `clear_night` numbers below are therefore a *what-if* link budget for the same
> geometry in darkness. With `--weather auto` the daytime background drives the
> QBER above 11% and the block-processed key rate goes to zero.

### Sky background toward the satellite (v0.7)

With `--weather auto`, `--sky-model` sets the daylight sky toward the satellite:
- `uniform` (default): solar elevation only;
- `cie`: CIE S 011 standard clear sky, brighter near the sun and the horizon;
- `radiative_transfer`: absolute single-scattering radiance in a spherical
  atmosphere with the Earth's shadow, Rayleigh and aerosol scattering
  (`--aod` sets the 550 nm aerosol optical depth).

The background now depends on the sun–satellite angle: 10–20× brighter
toward the sun in daylight. See `docs/physics.md` §22.

### Detector dead time and saturation (v0.7)

`qeplar benchmark --protocol bbm92 --dead-time 50 [--paralyzable] [--afterpulse 0.01]`
(and the matching Python arguments) models each station's 4-detector receiver. Dead
time limits the registered rate (non-paralyzable) or blinds the detectors
(paralyzable). Afterpulses add to the accidentals. With 10 µs InGaAs detectors
the best pair rate falls from 2.4 × 10⁸ to 3 × 10⁷ Hz and the peak key falls ×11
(§23).

### Turbulence fading

`qeplar benchmark --fading` also reports the BB84 key rate averaged over
log-normal scintillation (downlink Rytov variance from the HV profile, reduced by
aperture averaging over the telescope: the CSV `scintillation_index` is the
power scintillation index $A\sigma_I^2$ unless `aperture_averaging=False`). That
figure assumes each fading realisation is processed separately; the plain
figure assumes block processing. See `docs/physics.md` §8b.

Sample outputs (generated by the commands above) live in `examples/`.

### Example: ISS overhead pass over Matera (clear night, 1 m telescope)

| Elevation | Slant range | Link loss | p_err | BB84 SKR |
|---|---|---|---|---|
| 10° | 1490 km | 32.2 dB | 1.81 % | 25 kHz |
| 28° | 809 km | 25.2 dB | 0.36 % | 145 kHz |
| 89° | 418 km | 19.0 dB | 0.09 % | 623 kHz |

`pass_data.csv` columns:
`time_utc, elevation_deg, azimuth_deg, slant_range_km, doppler_khz, transmittance_eta, background_rate_hz, depolarizing_prob, fried_parameter_m, scintillation_index, geometric_transmittance, atmospheric_transmittance`

Built-in stations: `matera, tsinghua, vienna, graz, delhi, bhubaneswar, canberra, hawaii, xinglong`
(run `qeplar stations` to list them).

## Quickstart (Python)

```python
from qeplar import GroundStation, simulate_pass, write_pass_csv
from qeplar.propagation import load_tle_file

line1, line2 = load_tle_file("iss.tle")
station = GroundStation(name="Matera", latitude_deg=40.65, longitude_deg=16.70)

results = simulate_pass(
    tle_lines=(line1, line2),
    station=station,
    duration_s=600,
    step_s=10,
)
write_pass_csv(results, "pass_data.csv")
print(results[0].transmittance_eta)  # quantum channel transmittance
```

Pass prediction and protocol comparison:

```python
from datetime import datetime, timezone
from qeplar import find_passes, pass_protocol_stats

for p in find_passes((line1, line2), station, datetime(2024, 1, 1, tzinfo=timezone.utc), duration_s=86400):
    print(p.tca_utc, f"{p.max_elevation_deg:.1f}°", p.illumination, "dark" if p.is_dark else "")

pass_protocol_stats(results, "decoy", mu=0.5, nu=0.1)["total_key_bits"]
```

Campaign planning for a constellation:

```python
from qeplar import plan_campaign, get_builtin_station, sun_synchronous_inclination_deg, walker_constellation

start = datetime(2025, 3, 10, 12, tzinfo=timezone.utc)
sats = walker_constellation(6, 3, 1, sun_synchronous_inclination_deg(500), 500, start)
stations = [get_builtin_station(n) for n in ("matera", "graz", "xinglong")]
plan = plan_campaign(sats, stations, start, days=3, min_elevation_deg=20, protocol="decoy")
print(plan.total_key_bits, plan.key_by_station, plan.daily())
```

Export to Qiskit / Stim:

```python
from qeplar import export_qiskit_noise_model, export_stim_schedule

export_qiskit_noise_model(results, path="noise_model.json")
export_stim_schedule(results, path="schedule.stim")
```

Replay the pass inside your own Stim experiment. Here each 10 s step is one
round of a repetition-code memory, and the data qubits are depolarized with the
link's $p_{err}$ that round:

```python
import stim
from qeplar import inject_stim_schedule

memory = stim.Circuit.generated("repetition_code:memory", distance=5, rounds=len(results))
noisy = inject_stim_schedule(memory, results, qubits=[0, 2, 4, 6, 8],
                             ticks_per_step=3, once_per_step=True)
# decode with PyMatching: see examples/demo.py (d=3: 1.6e-3, d=5: 4e-5 logical error)
```

## Physics summary

| Layer | Model |
|---|---|
| Propagation | SGP4 (TLE) → ECI → ECEF → topocentric ENU (elevation, azimuth, slant range, Doppler) |
| Geometric loss | Gaussian beam, $\eta_{geo} = 1 - e^{-2(a/w)^2}$, $w = \theta L$ |
| Atmosphere | Beer–Lambert extinction through an exponential layer, $\eta_{atm} = e^{-\alpha H \cdot AM}$ ($H \approx 6$ km) |
| Turbulence | Hufnagel–Valley $C_n^2(h)$ → Fried parameter $r_0$; downlink Rytov variance → scintillation $\sigma_I^2$ (weak-to-strong); aperture averaging (Yura & McKinley) → power scintillation $A\sigma_I^2$ |
| Pointing / site | Gaussian pointing jitter loss $\theta^2/(\theta^2+4\sigma^2)$; extinction reduced by station altitude |
| Illumination | NOAA/Meeus solar position + lunar ephemeris → twilight and moonlight (Krisciunas & Schaefer) sky background (`--weather auto`) |
| Quantum map | $p_{err} = R_{bg}/(R_{src}\eta + R_{bg})$, QBER $= p/2$, BB84 SKR (Shor–Preskill), optional log-normal fading average |
| Protocols | Ideal BB84; vacuum + weak decoy BB84 (GLLP, Ma et al. 2005); BBM92 dual downlink with accidental coincidences |
| Finite key | Decoy BB84 finite-key length of a whole pass (Lim et al. 2014, ε_sec / ε_cor) |
| Passes | Coarse scan + bisection (AOS/LOS) + golden section (TCA), 0.1 s; solar illumination per pass |
| Sky radiance | CIE S 011 standard clear skies; spherical single-scattering radiative transfer (Rayleigh + Henyey–Greenstein aerosol, Earth shadow) |
| Detectors | Non-paralyzable / paralyzable dead time, saturation, afterpulsing (BBM92) |
| Campaigns | Multi-satellite × multi-station contact prediction, conflict-free scheduling (weighted interval DP / greedy), daily key accumulation, Walker constellations |
| Engine | Fully vectorised: one SGP4 array call per pass, ~25× faster than v0.6 with identical outputs; `PassArrays` output |
| Clouds | ERA5 night-time cloud-cover histograms + two-state Markov persistence per station and month |
| Scheduling | Exact MILP (interval-graph cliques) or greedy; trusted-relay XOR keys |
| Bell / CV | CHSH $S = 2\sqrt2(1-2Q)$; GG02 CV-QKD with symplectic Holevo bound and fading excess noise |
| Uplink / ISL | Long-term beam spread $W_{LT}^2 = (\theta L)^2 + 2(2L/k\rho_0)^2$; vacuum diffraction with Earth blockage |
| Uncertainty | Monte Carlo over extinction, $C_n^2$, pointing and a 2.5 dB model offset |

Full derivations and citations: [`docs/physics.md`](docs/physics.md).

## Simulator conventions

* **Qiskit:** `depolarizing_error(p_err, 1)` on 1-qubit gates; 2-qubit gates get
  the tensor product of two 1-qubit channels. Works with `qiskit_aer` (and the
  legacy `qiskit.providers.aer` path).
* **Stim:** `DEPOLARIZE1(0.75 * p_err) q` + `TICK` per time step. Stim's
  `p = 3/4` is full randomisation, so this matches Qeplar's `p_err` exactly.
  The output parses with `stim.Circuit(...)`. `inject_stim_schedule` inserts
  the schedule into existing circuits. With a constant schedule its
  detector error model is identical to Stim's `before_round_data_depolarization`
  (unit-tested).

## Tutorials

* `docs/examples/01_simulating_a_leo_pass.ipynb`: link budget across one pass
* `docs/examples/02_comparing_ground_stations.ipynb`: station and weather comparison
* `docs/examples/03_protocols_passes_and_qec.ipynb`: dark-pass planning, decoy BB84 and BBM92, and a decoded QEC memory over a pass
* `docs/examples/04_validation_finite_key_and_night_sky.ipynb`: Micius validation, finite-key block sizes, aperture averaging and moonlight
* `docs/examples/05_real_orbit_validation_sota_and_micius_campaign.ipynb`: SOCRATES/SOTA clock Doppler, the 23-orbit Micius campaign, and the measured decoy statistics
* `docs/examples/06_constellations_sky_radiance_and_detectors.ipynb`: campaign planning with a Walker constellation, sun-angle sky models, and BBM92 detector saturation
* `docs/examples/07_clouds_uncertainty_cv_and_links.ipynb`: ERA5 clouds, exact scheduling and relay keys, Monte Carlo bands, CHSH, CV-QKD at 1550 nm, uplinks and inter-satellite links
* `examples/scenarios/`: five ready-to-run scenario files (`qeplar run ...`)
* `examples/demo.py`: a script that runs every step from TLE to the exports

## Validation against real experiments (historical Space-Track orbits)

Since v0.4 every validation run uses the **real orbit**: the last Space-Track element
set published before the event. The element sets ship in `qeplar/data/historical_tles.json`
and are rebuilt by `scripts/fetch_historical_tles.py`. No orbit is fitted.

```bash
qeplar validate micius           # Micius → Xinglong, 19 Dec 2016 (Liao et al., Nature 2017)
qeplar validate micius-campaign  # all 23 orbits of Liao et al. Extended Data Table 2
qeplar validate sota             # SOCRATES/SOTA → NICT Koganei, 5 Aug 2016 (Takenaka et al., Nat. Photon. 2017)
qeplar validate yin2020          # Micius entanglement downlinks (Yin et al., Science 2017 & Nature 2020)
qeplar validate bell             # CHSH S of Yin et al. 2017 / 2020 (v0.8)
qeplar validate uplink           # Ngari → Micius uplink loss (Ren et al., Nature 2017) (v0.8)
qeplar validate aeronet          # daytime sky radiance vs AERONET almucantars (v0.8)
```

**v0.8 forward checks (nothing fitted).** CHSH: $S$ = 2.334 vs 2.37 ± 0.09 (2017) and 2.574 vs
2.56 ± 0.07 (2020). A forward model of the 2017 pass gives 2.37–2.43. Uplink: 52.43 / 40.95 dB vs
52 / 41 dB at 1400 / 500 km (rms 0.30 dB). AERONET GSFC, 24 scans: median model/measured
radiance 0.97 / 0.99 / 0.93 at 675 / 870 / 1020 nm with a vegetation albedo, 91–92 % within ×2.
See [`docs/validation.md`](docs/validation.md).

**Micius, 19 Dec 2016.** The link parameters are taken as published. One fitted parameter
(the extinction, which lumps unmodelled losses) is matched to the measured detection total:

| Quantity | Measured | Qeplar, no fit | Qeplar, 1-parameter fit |
|---|---|---|---|
| Peak elevation / min. range | 47.79° / 645.08 km | 47.82° / 645.35 km | same |
| Detections (273 s) | 3.55 M | 9.79 M | 3.55 M *(fitted)* |
| Sifted rate @ 645 km | ≈12 kbit/s | 29 kbit/s | 12.8 kbit/s |
| Sifted rate @ 1200 km | ≈1 kbit/s | 7.3 kbit/s | 1.28 kbit/s |
| QBER | 1.1 % | 0.74 % | 1.41 % |
| Secure key (ε = 10⁻⁹) | 300,939 bits | 694 k | 153 k (Lim finite-key) / 507 k (asymptotic) |

Feeding the *measured* decoy statistics (Extended Data Table 4) into Qeplar's estimators
gives 163 k (finite-key) to 498 k (asymptotic) bits, which brackets the published 300,939.

**SOCRATES/SOTA, 5 Aug 2016.** This is a second satellite, a second ground station
and a second team:

| Quantity | Published | Qeplar |
|---|---|---|
| Closest approach | 22:59:41.2 JST | +0.1 s |
| Minimum range | 744 km | 744.6 km |
| Range at link-budget epoch | 802 km | 802.4 km |
| 10 MHz clock Doppler / drift | +96.5 Hz / −2.25 Hz/s (measured) | +89.7 Hz / −1.91 Hz/s |
| Space loss Tx2 / Tx3 | −57.8 / −56.9 dB | −57.8 / −57.0 dB |

**Micius campaign (23 orbits).** 12 rows match a real-TLE night pass:

- 11 of them to ≤0.30 km and ≤0.03° (median 0.17 km); 08/03/2017 matches to 2 km.
- Peak sifted rates, predicted out of sample with the single-night fit, have a median
  model/measured ratio of 1.75 with ×1.44 scatter. Night-to-night weather is a real effect.
- 11 rows match no Xinglong night pass. This is documented, not hidden.

**Micius entanglement downlinks (Yin et al. 2017, 2020).** This is a different payload,
different stations (Delingha 3153 m, Nanshan, Lijiang) and different data. One constant per
hardware generation (the system loss) is fitted. Everything else is predicted:

| Check | Published | Qeplar |
|---|---|---|
| Delingha attenuation 600→1200 km, 2016 / 2018 (ED Fig. 3) | +5.58 / +6.21 dB | +5.86 / +5.81 dB (rms 0.25 / 0.18 dB) |
| 2016→2018 upgrade | 2.75 dB | geometry change −0.05 dB, so all hardware ✓ |
| Delingha–Lijiang pass found from ranges alone (2017) | 545–1680 / 560–1700 km, ~275 s | 546–1681 / 561–1698 km, 277 s (2016-11-25) |
| Two-link attenuation, 2017 pass (min) | 64 dB | 64.1 dB |
| Coincidence rate, 2017 pass | 1.1 Hz | 1.69 Hz (×1.53) |
| Two-link attenuation, Fig. 2 pass (start / min / end) | 71 / 57 / 69.5 dB | 70.1 / 61.1 / 72.9 dB |
| Finite key from the published 6,208 sifted events, QBER 4.5 % (v0.6) | 372 bits | 375 bits (f_EC = 1, ε = 10⁻⁹); 103–293 bits for f_EC = 1.05–1.1 |
| Zero-key QBER threshold at that block size | ≈6.0 % | 5.0–5.4 % |

The range dependence holds to a few tenths of a dB. Absolute rates come out ~2 dB optimistic,
the same sign and size as the Micius QKD campaign. The Fig. 2 minimum is 4 dB deeper than
Qeplar predicts.

**Finite-key BBM92 (v0.6).** `qeplar.finite_key` implements the composable bound of
Tomamichel et al. (Nat. Commun. 2012), in two forms: single key basis, or both bases with
cross-sampled phase error (`bbm92_symmetric_finite_key`). The CLI has
`qeplar benchmark --protocol bbm92 --input-b B.csv --finite-key`. On Yin et al.'s published data
it reproduces the 372-bit key only at the optimistic corner, and gives less everywhere else, so it
is never more optimistic than the paper. A forward prediction from the Fig. 2 pass gives ×0.56 of
the published sifted count. That is too few events for a key, which shows how strongly the
finite-key regime amplifies a 2.5 dB modelling uncertainty.

**Turbulence coupling (v0.5).** `simulate_pass(receiver_coupling="field_stop" | "smf")`
adds focal-plane coupling loss from the Kolmogorov OTF (elevation-dependent, site-referenced
r0). `qeplar.turbulence` also provides tilt and beam wander. Re-running the Micius campaign
with a 20 µrad field stop and a refitted extinction changes the median ratio from 1.75 to 1.74
and the scatter from ×1.44 to ×1.43. The gap is therefore **not** missing elevation physics. The
calibration night (19 Dec) was simply the best of the 12 nights relative to the model.

Details are in [`docs/physics.md` §16–21](docs/physics.md).

## Validation & software paper

`paper/qeplar.pdf` is a 5-page software paper (IEEE conference format) describing
the models, validation and case studies. Every figure and number in it is
regenerated by `python paper/make_figures.py` (needs the `[all]` extra), and
the LaTeX source compiles with `tectonic paper/qeplar.tex`.

| Check | Result |
|---|---|
| Geometry vs Skyfield 1.55 | elevation 0.0004°, azimuth 0.017°, range 2.5 m, range rate 4 cm/s |
| Solar elevation vs JPL DE421 | 0.005° |
| Stim / Qiskit Aer exports vs closed form | ≤ 2.0σ / ≤ 0.7σ (10⁵ shots per point) |
| Fried parameter, 500 nm zenith | 6.2 cm (HV-5/7 benchmark ≈ 5 cm) |
| Decoy BB84, GYS benchmark (Ma et al. 2005) | max distance 140.6 km (paper: 140.55 km) |
| Finite-key decoy BB84 (Lim et al. 2014 fibre model) | n_X = 10⁴: key to ≥125 km (paper ≈135 km); R(10⁹)/R(10⁷) at 100 km = 1.80 (paper ≈1.75) |
| Moon ephemeris vs JPL DE421 | position ≤ 0.25°, illuminated fraction ≤ 0.01 |
| Micius 2016 pass and 23-orbit campaign (Liao et al. 2017) | see tables above |
| SOCRATES/SOTA pass (Takenaka et al. 2017) | TCA +0.1 s, range 0.6 km, clock Doppler 7 Hz |
| Micius entanglement (Yin et al. 2017, 2020) | single-link shape 0.18–0.25 dB rms; 2017 coincidence rate ×1.53 |
| BBM92, Micius-like 67 dB dual downlink | 1.2 coincidences/s, QBER 4 %, 0.3 bit/s asymptotic (experiment: 0.12 bit/s finite-key) |
| Finite-key BBM92 vs Yin et al. 2020 | 375 vs 372 secure bits at f_EC = 1, ε = 10⁻⁹; never above the published value |
| Pass predictor vs 1 s brute-force scan | same passes, peak elevation within 0.05° |
| CHSH vs Yin et al. 2017 / 2020 (v0.8) | S = 2.334 / 2.574 vs 2.37 ± 0.09 / 2.56 ± 0.07 (−0.4σ / +0.2σ) |
| Uplink vs Ren et al. 2017 (v0.8) | 52.43 / 40.95 dB vs 52 / 41 dB, rms 0.30 dB, no fit |
| RT sky vs AERONET GSFC almucantars (v0.8) | median ratio 0.93–0.99, rms 0.16–0.24 dex, 91–92 % within ×2 |
| GG02 Holevo bound vs numerical covariance-matrix diagonalisation (v0.8) | agreement to 10⁻⁹ |
| MILP scheduler vs brute-force enumeration (v0.8) | identical optimum on 6 random instances |
| AERONET data file vs `scripts/fetch_aeronet_sky.py` | identical |

## Known limitations

* The radiative-transfer sky is single-scattering with a first-order
  multiple-scattering correction. Deep twilight (sun below −6°) falls back to the
  empirical curve. Ground albedo is optional (v0.8), and there is no polarisation. Turbid or
  cloudy skies need DISORT or libRadtran. Moonlight uses a V-band model (KS91)
  scaled by λ⁻⁴.
* The exact scheduler (MILP) needs SciPy and is used up to 3000 contacts. Larger problems fall
  back to the greedy heuristic, which is not guaranteed optimal. Cloud statistics are ERA5
  grid-box (~31 km) averages, so `P(clear)` is a first-order estimate of cloud-free line of sight.
* CV-QKD rates are asymptotic (collective attacks). The uplink model uses the long-term beam
  spread with no adaptive-optics pre-compensation. Inter-satellite links ignore stray light
  from the sun and Earth.
* Default clear-sky losses are optimistic: against Micius they overpredict
  counts by about 3× until `extinction_per_km` is calibrated. Receiver
  coupling loss is available (`receiver_coupling=`), but it is off by default
  because the field stops of real receivers are rarely published.
* Finite-key analysis covers decoy BB84 (Lim et al. 2014) and BBM92 (Tomamichel et al.
  2012), with one block per pass. Ideal single-photon BB84 rates are asymptotic. The BBM92
  model assumes the source is in the satellite. Dead time (§23) is a per-station
  mean-field model with no timing correlations. Its finite-key
  bound assumes fair sampling and does not reproduce the low-QBER end of Yin et al.'s
  ED Fig. 4, whose extra terms are not published.
* SGP4 accuracy degrades over days to weeks away from the TLE epoch, so use fresh
  TLEs from CelesTrak.
* A one-night calibration does not transfer perfectly. Across 11 further Micius nights
  the peak rate is over-predicted by a median 1.75× with ×1.44 scatter. 11 of 23
  campaign rows match no Xinglong night pass in the Space-Track elements.
* Count rates are validated against two Micius payloads (QKD and entanglement) with a
  fitted hardware offset. Both come out ~1.5–1.75× optimistic out of sample. For SOTA
  only geometry, Doppler and the link-budget convention are compared, because tracking
  instability dominated its received power.

## Project layout

```text
src/qeplar/
├── cli.py          # Typer CLI (simulate / passes / plan / run / uplink / isl / export / benchmark / validate / stations)
├── models.py       # Pydantic models (Station, Config, PassResult)
├── propagation.py  # SGP4 orbital math + pass geometry
├── atmosphere.py   # Turbulence & attenuation models
├── turbulence.py   # Receiver coupling (field stop / SMF), tilt, beam wander, site r0
├── channel.py      # Quantum mapping (eta, p_err) + BB84 / decoy / BBM92 key rates, dead time
├── constellation.py # Multi-satellite × multi-station planning, scheduling, Walker TLEs
├── exporters.py    # CSV / Qiskit / Stim export + Stim circuit injection
├── finite_key.py   # Finite-key decoy BB84 (Lim 2014) + BBM92 (Tomamichel 2012)
├── passes.py       # Pass prediction (AOS / TCA / LOS, illumination)
├── presets.py      # Published experiments: Micius QKD (+campaign), Micius entanglement, SOTA
├── solar.py        # Sun & moon position, twilight + moonlight sky background
├── skyradiance.py  # CIE standard skies + radiative-transfer sky radiance (+ surface albedo)
├── clouds.py       # ERA5 cloud climatology, clear-night Markov sampling (v0.8)
├── links.py        # Uplinks and inter-satellite links (v0.8)
├── cvqkd.py        # GG02 continuous-variable QKD, PLOB bound (v0.8)
├── uncertainty.py  # Monte Carlo key uncertainty (v0.8)
├── scenario.py     # TOML / YAML / JSON scenario runner (v0.8)
└── data/           # Space-Track TLEs, ERA5 cloud climatology, AERONET sky scans
scripts/fetch_historical_tles.py   # Rebuilds data/historical_tles.json from the public archive
scripts/fetch_cloud_climatology.py # Rebuilds data/cloud_climatology.json (Open-Meteo ERA5)
scripts/fetch_aeronet_sky.py       # Rebuilds the AERONET data file (byte-identical)
scripts/build_api_docs.py          # Generates the pdoc API reference into docs/api/
scripts/coverage_badge.py          # coverage.xml → docs/badges/coverage.svg
benchmarks/run_benchmarks.py       # Performance suite; CI fails on a > 3× regression
examples/scenarios/                # Ready-to-run scenario files
tests/              # 642 unit, property, validation & integration tests, 93 % branch coverage (Python 3.10–3.13)
docs/               # MkDocs user guide, physics.md (60 references), notebooks
paper/              # IEEE-style software paper (qeplar.tex/pdf) + JOSS-style paper.md
```

## Testing

```bash
pip install -e ".[dev]"
pytest                                   # 642 tests, ~30 s, 93 % branch coverage
python benchmarks/run_benchmarks.py --check benchmarks/baseline.json
```

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Every physical model needs a reference and a
test against a published number. New validation experiments must use historical
orbital elements, not fitted orbits.

## Citation

If you use Qeplar in your research, please cite the repository / release DOI
and the physics references in `docs/physics.md` (Vallone et al. 2015;
Villoresi et al. 2008; Shor & Preskill 2000).

## License

MIT — see [LICENSE](LICENSE).
