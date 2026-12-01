# Getting started

## Installation

```bash
pip install qeplar                        # core: numpy, sgp4, pydantic, typer, rich
pip install "qeplar[qiskit,stim]"         # Qiskit Aer and Stim exporters
pip install "qeplar[optimize,yaml]"       # exact MILP scheduler (SciPy) and YAML scenarios
pip install "qeplar[all]"                 # everything
```

Qeplar needs Python 3.10 or newer. TOML scenarios use the standard-library
`tomllib`, or `tomli` on Python 3.10, which is installed automatically.

For development:

```bash
git clone https://github.com/DeekshaSinghBisht/qeplar && cd qeplar
pip install -e ".[all,dev,docs]"
pytest                       # 642 tests, about 30 s
mkdocs serve                 # this site, at http://127.0.0.1:8000
python scripts/build_api_docs.py   # API reference → docs/api/
```

## Your first pass (Python)

```python
from datetime import datetime, timezone
import qeplar as oq

tle = ("1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
       "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10")
matera = oq.get_builtin_station("matera")

arr = oq.simulate_pass_arrays(tle, matera, duration_s=600, step_s=5,
                              start_time_utc=datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc),
                              min_elevation_deg=10)
print(arr.elevation_deg.max(), arr.transmittance_eta.max())   # 88.9°, 0.0126
print(oq.pass_key_from_arrays(arr, "decoy"))                  # ≈ 2.5e7 bits
df = arr.to_dataframe()                                       # pandas, if installed
```

`simulate_pass_arrays` returns a `PassArrays` object, which holds one NumPy array
per quantity. `simulate_pass` returns the same data as a list of `PassResult` rows,
which is what the CSV, Qiskit and Stim exporters take. `arr.to_results()` converts
between the two.

## Your first pass (command line)

```bash
qeplar stations                                   # built-in ground stations
qeplar passes --tle examples/iss.tle --station matera --start 2024-01-01T00:00:00Z
qeplar simulate --tle examples/iss.tle --station matera --start 2024-01-01T15:07:00Z \
                --duration 600 --output pass.csv --monte-carlo 200 --seed 1
qeplar benchmark --input pass.csv --protocol decoy --finite-key
qeplar export --input pass.csv --format qiskit --output noise_model.json
```

Or describe the whole run in a file and run it:

```bash
qeplar run examples/scenarios/matera_pass.toml
```

See [Scenario files](scenarios.md).
