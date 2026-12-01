"""Rebuild ``src/qeplar/data/historical_tles.json`` from the public Space-Track archive.

The element sets come from Space-Track.org (18th Space Defense Squadron) via
the public Hugging Face mirror ``oxzoid/space-track-tle-history``, which
stores one Parquet file per year with SGP4 mean elements. For each
validation event we keep the last element set with an epoch *before* the
event, which is what an operator would have used.

Usage::

    pip install pyarrow
    python scripts/fetch_historical_tles.py --cache ~/.cache/qeplar-tle

The yearly files are about 350–400 MB each and are streamed row group by row group.
"""

from __future__ import annotations

import argparse
import json
import math
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

MIRROR = "https://huggingface.co/datasets/oxzoid/space-track-tle-history/resolve/main/data/tle_{year}.parquet"
OUT = Path(__file__).resolve().parents[1] / "src" / "qeplar" / "data" / "historical_tles.json"

# (key, NORAD id, international designator, UTC instant the TLE must precede)
EVENTS: list[tuple[str, int, str, datetime]] = [
    ("socrates_2016-08-05", 39768, "14029C", datetime(2016, 8, 5, 13, 58, tzinfo=timezone.utc)),
]
# Micius nights in Liao et al. 2017, Extended Data Table 2 (UTC date of the ~16-17 UTC pass)
MICIUS_NIGHTS = [
    "2016-09-23", "2016-09-28", "2016-10-08", "2016-10-09", "2016-11-30", "2016-12-19",
    "2017-01-03", "2017-01-06", "2017-01-12", "2017-02-13", "2017-02-14", "2017-02-21",
    "2017-03-08", "2017-03-11", "2017-04-20", "2017-04-26", "2017-05-07", "2017-05-11",
    "2017-05-13", "2017-05-16", "2017-05-18", "2017-05-20", "2017-05-22",
]
# Micius-Delingha nights in Yin et al. 2020, Extended Data Figs. 1-2 (~17-18 UTC passes)
YIN_NIGHTS = [
    "2016-12-07", "2016-12-09", "2016-12-12", "2016-12-13", "2016-12-17", "2016-12-22",
    "2018-09-06", "2018-09-10", "2018-09-11", "2018-09-15", "2018-09-17", "2018-10-06",
    "2018-10-22", "2019-04-14",
    "2016-11-25",  # Delingha-Lijiang pass matching Yin et al. 2017 ranges
    "2018-11-29",  # representative Delingha-Nanshan double-downlink geometry (Fig. 2a)
]
for d in MICIUS_NIGHTS + YIN_NIGHTS:
    t = datetime.fromisoformat(d).replace(tzinfo=timezone.utc) + timedelta(hours=15)
    EVENTS.append((f"micius_{d}", 41731, "16051A", t))


def _download(year: int, cache: Path) -> Path:
    path = cache / f"tle_{year}.parquet"
    if not path.exists():
        cache.mkdir(parents=True, exist_ok=True)
        print(f"downloading {year} ...")
        urllib.request.urlretrieve(MIRROR.format(year=year), path)
    return path


def _select(path: Path, norad_ids: set[int]) -> list[dict]:
    import pyarrow.compute as pc
    import pyarrow.parquet as pq

    pf = pq.ParquetFile(path)
    rows: list[dict] = []
    for i in range(pf.num_row_groups):
        t = pf.read_row_group(i)
        mask = pc.is_in(t["norad_id"], value_set=__import__("pyarrow").array(sorted(norad_ids), "int32"))
        rows.extend(t.filter(mask).to_pylist())
    return rows


def _to_tle(row: dict, intl: str) -> tuple[str, str]:
    from sgp4.api import WGS72, Satrec
    from sgp4.exporter import export_tle

    sat = Satrec()
    days = (row["epoch"] - datetime(1949, 12, 31, tzinfo=timezone.utc)).total_seconds() / 86400.0
    sat.sgp4init(
        WGS72, "i", row["norad_id"], days, row["bstar"], 0.0, 0.0, row["eccentricity"],
        math.radians(row["arg_perigee"]), math.radians(row["inclination"]),
        math.radians(row["mean_anomaly"]), row["mean_motion"] * 2 * math.pi / 1440.0,
        math.radians(row["raan"]),
    )
    sat.intldesg = intl
    line1, line2 = export_tle(sat)
    # export_tle leaves the first-derivative field empty; restore it for completeness
    ndot = row["mean_motion_dot"]
    field = f"{ndot:+.8f}".replace("+0.", " .").replace("-0.", "-.")
    line1 = line1[:33] + field + line1[43:]
    from sgp4.io import compute_checksum

    return line1[:68] + str(compute_checksum(line1)), line2


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--cache", type=Path, default=Path.home() / ".cache" / "qeplar-tle")
    args = ap.parse_args()
    years = sorted({t.year for *_, t in EVENTS})
    ids = {n for _, n, _, _ in EVENTS}
    rows = [r for y in years for r in _select(_download(y, args.cache), ids)]
    rows.sort(key=lambda r: r["epoch"])
    out = {
        "_source": "Space-Track.org (18 SDS, USSF) via huggingface.co/datasets/oxzoid/space-track-tle-history",
        "_note": "Last element set before each event. Regenerate with scripts/fetch_historical_tles.py.",
    }
    for key, norad, intl, t in EVENTS:
        prior = [r for r in rows if r["norad_id"] == norad and r["epoch"] <= t]
        r = prior[-1]
        l1, l2 = _to_tle(r, intl)
        out[key] = {"norad_id": norad, "epoch_utc": r["epoch"].isoformat(), "line1": l1, "line2": l2}
    OUT.write_text(json.dumps(out, indent=1) + "\n")
    print(f"wrote {len(EVENTS)} element sets -> {OUT}")


if __name__ == "__main__":
    main()
