# Scenario files

A scenario file describes a complete, reproducible run: satellite, station,
simulation settings, protocol and outputs. Run it with

```bash
orbitq run examples/scenarios/matera_pass.toml          # rich table
orbitq run examples/scenarios/campaign.yaml --json      # machine-readable summary
```

or from Python, with `orbitq.run_scenario("file.toml")`. That function also
accepts an already-parsed `dict`. The file formats are TOML (recommended),
YAML (needs `pip install "orbitq[yaml]"`) and JSON. Relative paths (TLE files
and outputs) are resolved against the scenario file's directory, not the
current directory.

## Common tables

| Table | Key | Meaning |
|---|---|---|
| `[scenario]` | `kind` | `simulate` (downlink, default), `uplink`, `plan` or `isl` |
| | `name` | Free text shown in the summary |
| `[satellite]` | `tle_file` | Path to a TLE file (2 or 3 lines) |
| | `tle` | Two-element list, or a string containing both lines |
| | `historical` | Bundled Space-Track TLE: `micius_2016-12-19` (any Micius campaign night), `socrates_2016-08-05` |
| `[station]` | `name` | Built-in station (`orbitq stations`) |
| | `latitude_deg`, `longitude_deg`, `altitude_m`, … | A custom `GroundStation` (all fields) |
| `[output]` | `csv` | Per-step CSV (simulate/uplink) or contact list (plan) |
| | `json` | The run summary as JSON |

## `kind = "simulate"` and `kind = "uplink"`

Every key in `[simulation]` is passed to `simulate_pass_arrays` (downlink) or
`simulate_uplink_arrays` (uplink), so any keyword argument of those functions
can be used. The exceptions are `start`, which takes an ISO 8601 string, and
`weather`, which takes a profile name. The most useful keys are:

| Key | Example | Notes |
|---|---|---|
| `start` | `"2024-01-01T15:07:00Z"` | UTC if no offset is given |
| `duration_s`, `step_s` | `600`, `5` | |
| `weather` | `"clear_night"`, `"auto"` | `auto` uses the true sun and moon |
| `wavelength_nm` | `1550` | |
| `spectral_extinction` | `true` | Scales extinction from 810 nm |
| `sky_model` | `"radiative_transfer"` | With `weather = "auto"` |
| `sky_atmosphere` | `{aerosol_optical_depth_550 = 0.1, surface_albedo = "vegetation"}` | |
| `receiver_coupling` | `"smf"` | Needed for CV-QKD |
| `min_elevation_deg` | `10` | |
| `divergence_urad`, `rx_diameter_m`, `pointing_jitter_urad` | `14`, `0.3`, `3` | Uplink transmitter and satellite receiver |
| `source_rate_hz`, `background_rate_hz` | `1e9`, `100` | Uplink source and satellite detector |

`[protocol]`:

| Key | Values |
|---|---|
| `name` | `bb84`, `decoy` (default), `decoy_finite`, `cv` |
| `monte_carlo`, `seed` | Number of Monte Carlo samples (simulate only) and the RNG seed |
| other keys | Passed to the key function, e.g. `mu`, `nu`, `intrinsic_error`. For `cv`: `v_a`, `xi`, `beta`, `detection`, `symbol_rate_hz` |

The file `examples/scenarios/matera_pass.toml`:

```toml
[scenario]
kind = "simulate"
name = "ISS over Matera, decoy BB84 with uncertainty"

[satellite]
tle_file = "iss.tle"

[station]
name = "matera"

[simulation]
start = "2024-01-01T15:07:00Z"
duration_s = 600
step_s = 5
weather = "clear_night"
min_elevation_deg = 10

[protocol]
name = "decoy"
monte_carlo = 100
seed = 1

[output]
csv = "out/matera_pass.csv"
json = "out/matera_pass.json"
```

Result: 2.48e7 bits; Monte Carlo median 2.5e7 bits, 90 % range 9.8e6–5.7e7 bits.

## `kind = "plan"`

```yaml
scenario:
  kind: plan
  name: Walker 6/3/1 over Europe and Asia
constellation:
  walker: "6/3/1@500"          # T/P/F@altitude_km[:inclination_deg]; SSO if omitted
  # tle_file: catalog.tle      # alternatively, a multi-satellite TLE catalog
  start: "2025-03-10T12:00:00Z"
  stations: [matera, graz, xinglong, bhubaneswar]
planning:                      # keyword arguments of plan_campaign()
  days: 3
  cloud_model: expected        # none | expected | sample (ERA5 climatology)
  schedule_method: exact       # auto | exact (MILP, needs SciPy) | greedy
  relay: [graz, xinglong]      # also report the trusted-relay key between two stations
output:
  csv: out/campaign_contacts.csv
  json: out/campaign.json
```

Result: 78 contacts, 60 scheduled, 2.72e8 bits; Graz–Xinglong relay key 1.9e7 bits.

## `kind = "isl"`

```toml
[scenario]
kind = "isl"

[satellites.a]
tle = ["1 90001U ...", "2 90001 ..."]

[satellites.b]
tle = ["1 90002U ...", "2 90002 ..."]

[link]                         # keyword arguments of simulate_isl()
start = "2025-03-10T12:00:00Z"
duration_s = 5700
step_s = 30
tx_diameter_m = 0.2
rx_diameter_m = 0.2
```

See `examples/scenarios/isl_walker.toml` for a complete file. Result: line of
sight clear 100 % of the time, 3582–3589 km, 43.7 dB, 2.2e6 bits per orbit.

## Bundled examples

| File | Kind | What it shows |
|---|---|---|
| `matera_pass.toml` | simulate | Decoy BB84 with Monte Carlo bands |
| `cv_1550_daylight.toml` | simulate | GG02 CV-QKD at 1550 nm in daylight, radiative-transfer sky |
| `uplink_ngari.toml` | uplink | Micius-like uplink from Ngari, 5047 m (Ren et al. 2017) |
| `campaign.yaml` | plan | Walker constellation, ERA5 clouds, MILP schedule, trusted relay |
| `isl_walker.toml` | isl | Intra-plane inter-satellite link |
