#!/usr/bin/env python
"""Qeplar performance benchmarks (run in CI to catch slow-downs).

Usage::

    python benchmarks/run_benchmarks.py                       # print a table
    python benchmarks/run_benchmarks.py -o bench.json         # also save JSON
    python benchmarks/run_benchmarks.py --check benchmarks/baseline.json --tolerance 3

Each benchmark reports the best of ``--repeat`` wall-clock runs, which is
robust to noisy CI machines. ``--check`` fails (exit code 1) if any
benchmark is more than ``tolerance`` times slower than the baseline. The
tolerance is generous because hosted CI runners vary by about 2×. With
``--markdown`` a table is appended to ``$GITHUB_STEP_SUMMARY`` when that
variable is set.
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import sys
import time
from collections.abc import Callable
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import numpy as np

import qeplar
from qeplar import (
    cv_key_rate,
    find_passes,
    get_builtin_station,
    monte_carlo_key,
    plan_campaign,
    schedule_contacts,
    simulate_pass,
    simulate_pass_arrays,
    sky_radiance_rt,
    walker_constellation,
)

L1 = "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000"
L2 = "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10"
T0 = datetime(2024, 1, 1, 14, 37, tzinfo=timezone.utc)
MATERA = get_builtin_station("matera")
EPOCH = datetime(2025, 3, 10, 12, tzinfo=timezone.utc)
SATS = walker_constellation(6, 3, 1, 97.4, 500.0, EPOCH)
STATIONS = [get_builtin_station(n) for n in ("matera", "graz", "xinglong", "bhubaneswar")]
_PLAN = plan_campaign(SATS, STATIONS, EPOCH, days=1.0)


def _bench_cases() -> dict[str, Callable[[], object]]:
    return {
        "simulate_pass_arrays (3601 steps)": lambda: simulate_pass_arrays(
            (L1, L2), MATERA, duration_s=3600, step_s=1, start_time_utc=T0, min_elevation_deg=-90),
        "simulate_pass (3601 rows)": lambda: simulate_pass(
            (L1, L2), MATERA, duration_s=3600, step_s=1, start_time_utc=T0, min_elevation_deg=-90),
        "find_passes (1 day)": lambda: find_passes((L1, L2), MATERA, T0, 86400.0),
        "plan_campaign (6 sats × 4 stations × 1 day)": lambda: plan_campaign(SATS, STATIONS, EPOCH, days=1.0),
        "schedule_contacts exact (MILP)": lambda: schedule_contacts(_PLAN.contacts, method="exact"),
        "monte_carlo_key (50 samples)": lambda: monte_carlo_key(
            (L1, L2), MATERA, n_samples=50, rng=0, duration_s=600, step_s=10,
            start_time_utc=datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc), min_elevation_deg=10),
        "sky_radiance_rt (1000 directions)": lambda: sky_radiance_rt(
            np.linspace(5, 85, 1000), np.linspace(0, 360, 1000), 30.0, 120.0),
        "cv_key_rate (10^5 transmittances)": lambda: cv_key_rate(np.geomspace(1e-6, 0.5, 100_000)),
    }


def run(repeat: int) -> dict[str, float]:
    out: dict[str, float] = {}
    for name, fn in _bench_cases().items():
        fn()  # warm-up (imports, caches)
        best = float("inf")
        for _ in range(repeat):
            t = time.perf_counter()
            fn()
            best = min(best, time.perf_counter() - t)
        out[name] = best
    return out


def table(results: dict[str, float], baseline: dict[str, float] | None) -> str:
    lines = ["| Benchmark | Time (ms) | Baseline (ms) | Ratio |", "|---|---:|---:|---:|"]
    for k, v in results.items():
        b = (baseline or {}).get(k)
        lines.append(f"| {k} | {v * 1e3:.1f} | {'' if b is None else f'{b * 1e3:.1f}'} | "
                     f"{'' if b is None else f'{v / b:.2f}'} |")
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--repeat", type=int, default=5)
    ap.add_argument("-o", "--output", type=Path)
    ap.add_argument("--check", type=Path, help="Baseline JSON to compare against")
    ap.add_argument("--tolerance", type=float, default=3.0)
    ap.add_argument("--markdown", action="store_true", help="Append a table to $GITHUB_STEP_SUMMARY")
    args = ap.parse_args()

    res = run(args.repeat)
    baseline = json.loads(args.check.read_text())["results"] if args.check else None
    md = table(res, baseline)
    print(md)
    if args.output:
        args.output.write_text(json.dumps({
            "qeplar": qeplar.__version__, "python": platform.python_version(), "machine": platform.machine(),
            "date": datetime.now(timezone.utc).isoformat(timespec="seconds"), "results": res,
        }, indent=2))
    if args.markdown and os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as fh:
            fh.write("## Qeplar benchmarks\n\n" + md + "\n")
    if baseline:
        slow = {k: v / baseline[k] for k, v in res.items() if k in baseline and v > args.tolerance * baseline[k]}
        if slow:
            print(f"\nREGRESSION (> {args.tolerance:.1f}× baseline): "
                  + ", ".join(f"{k} {r:.1f}×" for k, r in slow.items()), file=sys.stderr)
            return 1
        print(f"\nAll benchmarks within {args.tolerance:g}× of the baseline.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
