# Command line

`qeplar --help` lists the commands, and `qeplar COMMAND --help` lists every
option of one command. This page gives an overview with typical invocations.

| Command | Purpose |
|---|---|
| `stations` | List the 14 built-in ground stations |
| `passes` | Predict passes (rise, culmination, set) with solar illumination |
| `simulate` | Downlink pass → CSV of $\eta(t)$, $R_{bg}$, $p_{err}$; optional Monte Carlo |
| `uplink` | Ground → satellite pass (turbulence-broadened beam) |
| `isl` | Inter-satellite link: visibility, loss and key |
| `benchmark` | Key from a pass CSV: BB84, decoy, BBM92 (finite-key, dead time), CV-QKD |
| `export` | Pass CSV → Qiskit Aer `NoiseModel` JSON or Stim schedule |
| `plan` | Constellation campaign: contacts, schedule, clouds, trusted relay |
| `run` | Run a [scenario file](scenarios.md) |
| `validate` | Compare with published experiments (see [Validation](validation.md)) |

## Downlink and keys

```bash
qeplar simulate -t examples/iss.tle -s matera --start 2024-01-01T15:07:00Z \
    --duration 600 --step 5 -o pass.csv --monte-carlo 200 --seed 1
qeplar benchmark -i pass.csv --protocol decoy --finite-key --eps-sec 1e-10
qeplar benchmark -i pass.csv --protocol bb84 --fading
```

Daylight at 1550 nm, with spectral extinction, a radiative-transfer sky and CV-QKD:

```bash
qeplar simulate -t examples/iss.tle -s matera --start 2024-01-01T15:07:00Z --duration 600 --step 5 \
    --wavelength 1550 --spectral --weather auto --sky-model radiative_transfer \
    --receiver-coupling smf --min-elevation 10 -o cv.csv
qeplar benchmark -i cv.csv --protocol cv --cv-va 4 --cv-xi 0.01      # 1.9e6 bits; PLOB 1.0e7
```

Entanglement distribution to two stations (BBM92, detector saturation):

```bash
qeplar simulate -t micius.tle -s delingha --start ... -o a.csv
qeplar simulate -t micius.tle -s lijiang  --start ... -o b.csv
qeplar benchmark -i a.csv --input-b b.csv --protocol bbm92 --finite-key --dead-time 50
```

## Uplinks and inter-satellite links

```bash
qeplar uplink -t micius.tle -s ngari --start 2016-12-19T18:26:00Z --duration 400 \
    --divergence 14 --rx-diameter 0.3 --pointing-jitter 3 -o up.csv
qeplar isl --tle-a a.tle --tle-b b.tle --start 2025-03-10T12:00:00Z --duration 5700 --aperture 0.2
```

## Campaign planning

```bash
qeplar plan --walker 6/3/1@500 --stations matera,graz,xinglong,bhubaneswar \
    --start 2025-07-01T12:00:00Z --days 3 \
    --clouds expected --schedule exact --relay graz,xinglong -o contacts.csv
```

* `--walker T/P/F@ALT[:INC]` builds a synthetic Walker-delta constellation
  (sun-synchronous inclination if `INC` is omitted). `--tle catalog.tle` loads
  real satellites instead.
* `--clouds none|expected|sample` sets the ERA5 cloud weighting. `--seed`
  fixes the `sample` draw.
* `--schedule auto|exact|greedy`: `exact` solves a MILP (SciPy HiGHS). `auto`
  uses it for up to 3000 contacts and falls back to greedy above that.
* `--single-terminal/--multi-terminal` sets whether a satellite can serve one
  station at a time or several.

## Validation

```bash
qeplar validate micius            # Liao et al. 2017, decoy BB84
qeplar validate micius-campaign   # all 23 orbits of ED Table 2
qeplar validate sota              # Takenaka et al. 2017
qeplar validate yin2020           # entanglement downlinks, BBM92 finite-key
qeplar validate bell              # CHSH S of Yin 2017 / 2020
qeplar validate uplink            # Ren et al. 2017 uplink loss
qeplar validate aeronet           # daytime sky radiance vs AERONET
```
