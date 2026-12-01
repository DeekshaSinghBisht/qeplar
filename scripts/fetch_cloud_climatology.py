#!/usr/bin/env python
"""Build ``src/orbitq/data/cloud_climatology.json`` from ERA5 total cloud cover.

Usage::

    python scripts/fetch_cloud_climatology.py              # all built-in stations, 2014-2023
    python scripts/fetch_cloud_climatology.py --years 2019 2023

Hourly ERA5 reanalysis total cloud cover (Hersbach et al. 2020) is read
through the free Open-Meteo archive API (https://open-meteo.com, CC BY 4.0).
For every station and calendar month the script stores:

* ``hist``: counts of *night* hours (sun below −12°) in ten 10 % cloud-cover
  bins (the last bin includes 100 %);
* ``markov``: night-to-night persistence of "clear" nights, with a night
  counted clear when the median night-hour cloud cover is ≤ 20 %, as
  ``[n_clear_after_clear, n_after_clear, n_clear_after_cloudy, n_after_cloudy]``.

The computation itself lives in :func:`orbitq.clouds.climatology_from_hourly`.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from orbitq.clouds import climatology_from_hourly, fetch_hourly_cloud_cover
from orbitq.models import list_builtin_stations


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--years", nargs=2, type=int, default=(2014, 2023))
    ap.add_argument("-o", "--output", type=Path, default=ROOT / "src" / "orbitq" / "data" / "cloud_climatology.json")
    args = ap.parse_args()
    y0, y1 = args.years
    out: dict = {
        "_source": "ERA5 hourly total cloud cover (Hersbach et al. 2020, QJRMS 146, 1999) via the "
                   "Open-Meteo archive API (CC BY 4.0)",
        "_period": f"{y0}-01-01/{y1}-12-31",
        "_bins_percent": [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100],
        "_clear_night_threshold_percent": 20.0,
        "stations": {},
    }
    for st in list_builtin_stations():
        times, cover = fetch_hourly_cloud_cover(st.latitude_deg, st.longitude_deg, f"{y0}-01-01", f"{y1}-12-31")
        clim = climatology_from_hourly(times, cover, st.latitude_deg, st.longitude_deg)
        out["stations"][st.name.lower()] = {"latitude_deg": st.latitude_deg, "longitude_deg": st.longitude_deg,
                                            **clim}
        p = [sum(h[:2]) / max(sum(h), 1) for h in clim["hist"]]
        print(f"{st.name:12s} night P(cover<=20%) by month: " + " ".join(f"{x:.2f}" for x in p))
        time.sleep(1.0)
    args.output.write_text(json.dumps(out, separators=(",", ":")))
    print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
