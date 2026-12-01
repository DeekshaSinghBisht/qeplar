# Tutorial: from one pass to a cloud-aware constellation

This walk-through uses the Python API. Every number shown was produced by the
code on this page with Qeplar 0.8.1. The [notebooks](#notebooks) cover each
topic in more depth.

```python
from datetime import datetime, timezone
import numpy as np
import qeplar as oq

tle = ("1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
       "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10")
matera = oq.get_builtin_station("matera")
t0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
```

## 1. One pass as arrays

```python
arr = oq.simulate_pass_arrays(tle, matera, duration_s=600, step_s=5,
                              start_time_utc=t0, min_elevation_deg=10)
df = arr.to_dataframe()
df[["elevation_deg", "slant_range_km", "transmittance_eta", "depolarizing_prob"]].iloc[::20]
```

| step | elevation (°) | range (km) | η | $p_{err}$ |
|---:|---:|---:|---:|---:|
| 0 | 10.2 | 1477 | 0.0006 | 0.0175 |
| 20 | 27.6 | 820 | 0.0029 | 0.0038 |
| 40 | 88.9 | 418 | 0.0126 | 0.0009 |
| 60 | 26.9 | 833 | 0.0028 | 0.0039 |

The vectorised engine needs about 4 ms for a 3601-step pass (see
`benchmarks/run_benchmarks.py`). `PassArrays.to_dict()` returns plain NumPy
arrays, and `to_results()` returns the row objects that the CSV, Qiskit and Stim
exporters take.

## 2. Secret key, with uncertainty

```python
oq.pass_key_from_arrays(arr, "decoy")          # 2.48e7 bits (asymptotic decoy BB84)
oq.pass_key_from_arrays(arr, "decoy_finite")   # 5.06e6 bits (Lim et al. 2014, ε = 1e-9)

u = oq.monte_carlo_key(tle, matera, n_samples=200, rng=1, duration_s=600, step_s=5,
                       start_time_utc=t0, min_elevation_deg=10)
print(u.summary())
# key = 2.48e+07 bits (nominal), median 2.71e+07, 90% range 8.51e+06–7.24e+07; P(no key) = 0%
u.sensitivity()
# {'extinction_per_km': 0.01, 'cn2_ground': -0.07, 'pointing_jitter_urad': 0.02, 'model_offset_db': -0.99}
```

The Monte Carlo draws haze (log-normal extinction), ground $C_n^2$, pointing
jitter and a ±2.5 dB model-offset term from an `UncertaintySpec`. The rank
correlations show that, for this pass, the model offset dominates. That offset
stands for unknown hardware losses, which is why calibrating against a real
measurement (the [Validation](validation.md) page) matters more than refining
the atmosphere.

## 3. Daylight, 1550 nm and CV-QKD

```python
a = oq.simulate_pass_arrays(tle, matera, duration_s=600, step_s=5, start_time_utc=t0,
                            wavelength_nm=1550, spectral_extinction=True,
                            receiver_coupling="smf", min_elevation_deg=10)
oq.cv_pass_key(a)["total_key_bits"]            # 1.9e6 bits, GG02 homodyne, daylight
```

`spectral_extinction=True` scales the weather profile's 810 nm extinction to the
chosen wavelength: 0.020 km⁻¹ at 810 nm becomes 0.0075 km⁻¹ at 1550 nm. CV-QKD
uses a local oscillator, which acts as a narrow spatial, spectral and temporal
filter, so it is almost immune to daylight background. It does need
single-mode coupling, which is why `receiver_coupling="smf"` is set. For
discrete-variable protocols, `oq.detector_preset("snspd")`, `"ingaas_spad"` and
`"ingaas_free_running"` give matching 1550 nm detector parameters (`"si_spad"` for 810 nm).

## 4. A constellation campaign with real cloud statistics

```python
ep = datetime(2025, 7, 1, 12, tzinfo=timezone.utc)
sats = oq.walker_from_spec("6/3/1@500", ep)      # T/P/F@altitude[:inclination], SSO by default
stations = [oq.get_builtin_station(n) for n in ("matera", "graz", "xinglong", "bhubaneswar")]

clear = oq.plan_campaign(sats, stations, ep, days=3)                      # 2.97e8 bits
cloudy = oq.plan_campaign(sats, stations, ep, days=3, cloud_model="expected")  # 1.04e8 bits
cloudy.key_by_station
# {'Matera': 7.1e7, 'Xinglong': 2.8e7, 'Graz': 2.4e6, 'Bhubaneswar': 2.1e6}
oq.cloud_climatology("bhubaneswar").clear_probability(7)   # 0.02 in July (monsoon), 0.71 in January
```

Cloud statistics come from ERA5 reanalysis (2014–2023, through Open-Meteo),
bundled for all built-in stations. `cloud_model="expected"` weights each contact
by the probability of a clear night in that month. `"sample"` draws one random
weather realisation. The scheduler (exact MILP when SciPy is installed,
otherwise greedy) reallocates satellites accordingly: Matera's key goes *up* in
July, because satellites that were scheduled over monsoon-season Bhubaneswar now
go there instead.

```python
cloudy.relay_key("Graz", "Xinglong")["total_bits"]   # 2.4e6-bit Graz–Xinglong key via a trusted satellite
```

## 5. Uplinks and inter-satellite links

```python
oq.micius_uplink_check()["rms_db"]    # 0.30 dB against Ren et al. (2017), nothing fitted
up = oq.simulate_uplink_arrays(oq.historical_tle("micius_2016-12-19"), oq.get_builtin_station("ngari"),
                               start_time_utc=datetime(2016, 12, 19, 18, 26, tzinfo=timezone.utc),
                               duration_s=400, divergence_urad=14, rx_diameter_m=0.3)
-10 * np.log10(up.transmittance_eta.max())   # 45.3 dB best loss in the 18:26 UTC pass (33° peak)
s = oq.walker_from_spec("12/1/0@550:53", ep)  # 12 satellites in one plane, 30° apart
isl = oq.simulate_isl(s[0].tle, s[1].tle, ep, tx_diameter_m=0.2, rx_diameter_m=0.2)
isl["visible_fraction"], isl["total_key_bits"]   # (1.0, 2.1e6 bits per 90-minute orbit)
```

Uplinks are limited by turbulence at the *start* of the path: the beam is
broadened and wanders by several times its diffraction limit. Inter-satellite
links have no atmosphere, but the line of sight must clear the Earth plus a
100 km grazing-height margin.

## 6. Export to Qiskit and Stim

```python
results = arr.to_results()
oq.export_qiskit_noise_model(results, path="noise_model.json")   # Aer NoiseModel (depolarizing)
oq.export_stim_schedule(results, path="schedule.stim")           # one DEPOLARIZE1 layer per step
```

## Notebooks

The notebooks live in [`docs/examples/`](https://github.com/DeekshaSinghBisht/qeplar/tree/main/docs/examples)
and run in CI:

1. `01_simulating_a_leo_pass`: the link budget across one pass.
2. `02_comparing_ground_stations`: stations and weather.
3. `03_protocols_passes_and_qec`: dark-pass planning, decoy BB84, BBM92 and a decoded QEC memory.
4. `04_validation_finite_key_and_night_sky`: Micius, finite-key block sizes and moonlight.
5. `05_real_orbit_validation_sota_and_micius_campaign`: SOTA Doppler and the 23-orbit campaign.
6. `06_constellations_sky_radiance_and_detectors`: planning, sky models and detector saturation.
7. `07_clouds_uncertainty_cv_and_links`: ERA5 clouds, Monte Carlo, CHSH, CV-QKD, uplinks and ISLs.
