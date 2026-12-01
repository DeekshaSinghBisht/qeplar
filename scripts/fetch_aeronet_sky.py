#!/usr/bin/env python
"""Rebuild ``src/qeplar/data/aeronet_gsfc_2019-06-11.json`` from the AERONET V3 web service.

Usage::

    python scripts/fetch_aeronet_sky.py                       # GSFC, 2019-06-11
    python scripts/fetch_aeronet_sky.py -o /tmp/check.json    # verify without overwriting

Two requests (both public, no login):

* raw almucantar sky radiances, Level 1.5 (``print_web_data_raw_sky_v3``,
  ``ALM15=1``): radiance in µW cm⁻² sr⁻¹ nm⁻¹ and the scattering angle at
  each of the 77 almucantar azimuths;
* direct-sun aerosol optical depth, Level 1.5 (``print_web_data_v3``,
  ``AOD15=1``): AODs at 440, 500 and 870 nm, interpolated linearly in time
  to each sky scan; the Ångström exponent is the two-point 440/870 nm value.
  Only the 675, 870 and 1020 nm almucantars are kept.

The service returns CSV wrapped in HTML; lines are split on ``<br>``. Missing
radiances are empty strings and become ``null``. The service rejects
requests without a browser-like User-Agent.

References: Holben et al., Remote Sens. Environ. 66, 1 (1998);
Giles et al., Atmos. Meas. Tech. 12, 169 (2019).
"""

from __future__ import annotations

import argparse
import json
import urllib.request
from datetime import datetime, timedelta, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BASE = "https://aeronet.gsfc.nasa.gov/cgi-bin/"
UA = {"User-Agent": "Mozilla/5.0 (Qeplar data script)"}
N_AZ = 77  # almucantar azimuths in the V3 raw-sky product
# Near-infrared/red channels only: 440/500/380 nm are dominated by Rayleigh scattering and
# 1640 nm by water vapour, neither of which is relevant to the 780–1550 nm QKD bands.
WL_MIN, WL_MAX = 600.0, 1100.0


def _get(url: str) -> list[str]:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=120) as r:
        text = r.read().decode("utf-8", "replace")
    return [ln.strip() for ln in text.replace("<br>", "\n").splitlines() if ln.strip()]


def _span(day: datetime, after: int = 0) -> str:
    a, b = day - timedelta(days=1), day + timedelta(days=after)
    return f"year={a.year}&month={a.month}&day={a.day}&year2={b.year}&month2={b.month}&day2={b.day}"


def _time(date: str, hms: str) -> datetime:
    return datetime.strptime(f"{date} {hms}", "%d:%m:%Y %H:%M:%S").replace(tzinfo=timezone.utc)


def fetch(site: str, day: datetime) -> dict:
    sky = _get(f"{BASE}print_web_data_raw_sky_v3?site={site}&{_span(day)}&ALM15=1&AVG=10")
    header = next(ln for ln in sky if ln.startswith("AERONET_Site"))
    rows = [ln.split(",") for ln in sky if ln.startswith(f"{site},")]
    cols = header.split(",")
    azimuths = [float(c) for c in cols[11:11 + N_AZ]]

    # One extra day so that evening scans (after 00 UTC at western sites) are bracketed.
    aod_lines = _get(f"{BASE}print_web_data_v3?site={site}&{_span(day, after=1)}&AOD15=1&AVG=10")
    ah = next(ln for ln in aod_lines if ln.startswith("AERONET_Site")).split(",")
    i_d, i_t = ah.index("Date(dd:mm:yyyy)"), ah.index("Time(hh:mm:ss)")
    i500, i440, i870 = ah.index("AOD_500nm"), ah.index("AOD_440nm"), ah.index("AOD_870nm")
    t_aod, aod, aod440, aod870 = [], [], [], []
    for ln in aod_lines:
        f = ln.split(",")
        if not ln.startswith(f"{site},") or min(float(f[i]) for i in (i500, i440, i870)) <= 0:
            continue
        t_aod.append(_time(f[i_d], f[i_t]).timestamp())
        aod.append(float(f[i500]))
        aod440.append(float(f[i440]))
        aod870.append(float(f[i870]))
    if not t_aod:
        raise SystemExit("no valid AOD records for that day")

    def num(x: str) -> float | None:
        x = x.strip()
        return None if not x or float(x) < -900 else float(x)

    c = {name: i for i, name in enumerate(cols[:11])}

    scans = []
    first = rows[0]
    for f in rows:
        t = _time(f[c["Date(dd:mm:yyyy)"]], f[c["Time(hh:mm:ss)"]])
        wl = round(1000.0 * float(f[c["Exact_Wavelength(um)"]]), 1)
        if t.date() != day.date() or f[c["Sky_Scan_Type"]] != "Almucantar" or not WL_MIN <= wl <= WL_MAX:
            continue
        ts = t.timestamp()
        scans.append({
            "time_utc": t.strftime("%Y-%m-%dT%H:%M:%SZ"),
            "wavelength_nm": wl,
            "solar_zenith_deg": round(float(f[c["Solar_Zenith_Angle(Degrees)"]]), 4),
            "aod_500": round(float(np.interp(ts, t_aod, aod)), 4),
            # two-point Ångström exponent from the interpolated 440 and 870 nm AODs
            "angstrom_440_870": round(float(np.log(np.interp(ts, t_aod, aod440) / np.interp(ts, t_aod, aod870))
                                            / np.log(870.0 / 440.0)), 3),
            "radiance_uW_cm2_sr_nm": [num(x) for x in f[11:11 + N_AZ]],
            # right branch only (the V3 file signs left-branch angles negative); the comparison
            # takes each |azimuth| once after the branch-symmetry cloud screen
            "scattering_angle_deg": [None if v is None or v < 0 else round(v, 3)
                                     for v in (num(x) for x in f[11 + N_AZ:11 + 2 * N_AZ])],
        })
    return {"site": site, "latitude_deg": float(first[c["Latitude(Degrees)"]]),
            "longitude_deg": float(first[c["Longitude(Degrees)"]]), "elevation_m": float(first[c["Elevation(m)"]]), "azimuth_deg": azimuths, "scans": scans}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--site", default="GSFC")
    ap.add_argument("--date", default="2019-06-11")
    ap.add_argument("-o", "--output", type=Path)
    a = ap.parse_args()
    day = datetime.fromisoformat(a.date).replace(tzinfo=timezone.utc)
    out = a.output or ROOT / "src" / "qeplar" / "data" / f"aeronet_{a.site.lower()}_{a.date}.json"
    d = fetch(a.site, day)
    out.write_text(json.dumps(d, separators=(",", ":")) + "\n", encoding="utf-8")
    print(f"{len(d['scans'])} almucantar scans → {out}")


if __name__ == "__main__":
    main()
