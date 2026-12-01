"""Reproducible runs from TOML or YAML scenario files (``qeplar run scenario.toml``).

A scenario fully describes a run (satellite, station, physics settings,
protocol and outputs), so a study can be shared and re-run as a single
text file. TOML is read with the standard-library ``tomllib`` (``tomli`` on
Python 3.10); YAML needs ``pyyaml`` (``pip install qeplar[yaml]``).

Kinds
-----
``simulate``
    One downlink pass. ``[simulation]`` holds keyword arguments of
    :func:`qeplar.propagation.simulate_pass_arrays`. ``[protocol]`` sets the key
    protocol (``bb84``/``decoy``/``decoy_finite``) or ``cv`` (GG02).
    ``monte_carlo = N`` adds uncertainty bands.
``uplink``
    Ground → satellite pass (:func:`qeplar.links.simulate_uplink_arrays`).
``plan``
    Constellation campaign (:func:`qeplar.constellation.plan_campaign`).
``isl``
    Inter-satellite link (:func:`qeplar.links.simulate_isl`).

Example::

    [scenario]
    kind = "simulate"
    name = "ISS over Matera"

    [satellite]
    tle = ["1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000",
           "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10"]

    [station]
    name = "matera"

    [simulation]
    start = "2024-01-01T15:07:00Z"
    duration_s = 600
    step_s = 5
    weather = "clear_night"

    [protocol]
    name = "decoy"
    monte_carlo = 200

    [output]
    csv = "matera_pass.csv"

Relative paths (TLE files, outputs) are resolved against the scenario file's directory.
"""

from __future__ import annotations

import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

from qeplar.models import GroundStation, WeatherProfile, get_builtin_station

KINDS = ("simulate", "uplink", "plan", "isl")


def _load_toml(text: str) -> dict[str, Any]:
    if sys.version_info >= (3, 11):
        import tomllib
    else:  # pragma: no cover - exercised on Python 3.10 only
        import tomli as tomllib
    return dict(tomllib.loads(text))


def load_scenario(path: str | Path) -> dict[str, Any]:
    """Parse a ``.toml``, ``.yaml``/``.yml`` or ``.json`` scenario file into a dict (with ``_base_dir``)."""
    path = Path(path)
    text = path.read_text(encoding="utf-8")
    suffix = path.suffix.lower()
    if suffix == ".toml":
        data = _load_toml(text)
    elif suffix in (".yaml", ".yml"):
        try:
            import yaml
        except ImportError as exc:  # pragma: no cover - optional dependency
            raise ImportError("YAML scenarios need pyyaml: pip install 'qeplar[yaml]'") from exc
        data = yaml.safe_load(text) or {}
    elif suffix == ".json":
        data = json.loads(text)
    else:
        raise ValueError(f"unsupported scenario format {suffix!r} (use .toml, .yaml or .json)")
    if not isinstance(data, dict):
        raise TypeError("a scenario must be a mapping at the top level")
    data["_base_dir"] = str(path.resolve().parent)
    return data


def _parse_time(value: Any) -> datetime:
    if isinstance(value, datetime):
        dt = value
    else:
        s = str(value).strip().replace("Z", "+00:00")
        dt = datetime.fromisoformat(s)
    return dt if dt.tzinfo else dt.replace(tzinfo=timezone.utc)


def _station(spec: Any) -> GroundStation:
    if isinstance(spec, str):
        return get_builtin_station(spec)
    if not isinstance(spec, dict):
        raise TypeError("station must be a name or a table")
    if set(spec) == {"name"}:
        return get_builtin_station(spec["name"])
    return GroundStation(**spec)


def _tle(spec: dict[str, Any], base: Path) -> tuple[str, str]:
    from qeplar.propagation import load_tle_file

    if "tle" in spec:
        lines = spec["tle"]
        if isinstance(lines, str):
            from qeplar.propagation import parse_tle

            return parse_tle(lines)
        return str(lines[0]), str(lines[1])
    if "tle_file" in spec:
        return load_tle_file(base / spec["tle_file"])
    if "historical" in spec:
        from qeplar.presets import historical_tle

        return historical_tle(spec["historical"])
    raise ValueError("satellite needs 'tle', 'tle_file' or 'historical'")


def _sim_kwargs(sim: dict[str, Any]) -> dict[str, Any]:
    kw = dict(sim)
    if "start" in kw:
        kw["start_time_utc"] = _parse_time(kw.pop("start"))
    if "weather" in kw:
        kw["weather"] = WeatherProfile(kw["weather"])
    if "sky_atmosphere" in kw and isinstance(kw["sky_atmosphere"], dict):
        from qeplar.skyradiance import SkyAtmosphere

        kw["sky_atmosphere"] = SkyAtmosphere(**kw["sky_atmosphere"])
    return kw


def _write_outputs(out: dict[str, Any], base: Path, arrays: Any = None, plan: Any = None,
                   summary: dict[str, Any] | None = None) -> list[str]:
    written = []
    if arrays is not None and "csv" in out:
        from qeplar.exporters import write_pass_csv

        p = write_pass_csv(arrays.to_results(), base / out["csv"])
        written.append(str(p))
    if plan is not None and "csv" in out:
        from qeplar.constellation import write_contacts_csv

        written.append(str(write_contacts_csv(plan, base / out["csv"])))
    if summary is not None and "json" in out:
        p = base / out["json"]
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
        written.append(str(p))
    return written


def run_scenario(scenario: str | Path | dict[str, Any]) -> dict[str, Any]:
    """Run a scenario (path or already-parsed dict) and return a JSON-serialisable summary.

    The summary always has ``kind`` and ``name`` plus kind-specific results, and
    ``outputs`` lists the files written.
    """
    data = load_scenario(scenario) if isinstance(scenario, (str, Path)) else dict(scenario)
    base = Path(data.get("_base_dir", "."))
    meta = data.get("scenario", {})
    kind = meta.get("kind", "simulate")
    if kind not in KINDS:
        raise ValueError(f"unknown scenario kind {kind!r}; available: {', '.join(KINDS)}")
    name = meta.get("name", kind)
    out = data.get("output", {})
    proto = data.get("protocol", {})
    summary: dict[str, Any] = {"kind": kind, "name": name}

    if kind in ("simulate", "uplink"):
        tle = _tle(data.get("satellite", {}), base)
        st = _station(data.get("station", "matera"))
        kw = _sim_kwargs(data.get("simulation", {}))
        if kind == "simulate":
            from qeplar.propagation import simulate_pass_arrays

            arr = simulate_pass_arrays(tle, st, **kw)
        else:
            from qeplar.links import simulate_uplink_arrays

            arr = simulate_uplink_arrays(tle, st, **kw)
        summary.update(station=st.name, steps=len(arr))
        if len(arr):
            summary.update(max_elevation_deg=float(arr.elevation_deg.max()),
                           min_loss_db=float(-10 * math.log10(max(float(arr.transmittance_eta.max()), 1e-300))))
        pname = proto.get("name", "decoy")
        pkw = {k: v for k, v in proto.items() if k not in ("name", "monte_carlo", "seed")}
        if pname == "cv":
            from qeplar.cvqkd import cv_pass_key

            r = cv_pass_key(arr, **pkw)
            summary.update(protocol="cv", key_bits=r["total_key_bits"], positive_fraction=r["positive_fraction"])
        else:
            from qeplar.uncertainty import pass_key_from_arrays

            src = float(kw.get("source_rate_hz", 1.0e8))
            summary.update(protocol=pname, key_bits=pass_key_from_arrays(arr, pname, src, **pkw))
        n_mc = int(proto.get("monte_carlo", 0))
        if n_mc and kind == "simulate" and pname != "cv":
            from qeplar.uncertainty import monte_carlo_key

            u = monte_carlo_key(tle, st, n_samples=n_mc, protocol=pname, rng=proto.get("seed"),
                                protocol_kwargs=pkw, **kw)
            lo, hi = u.interval_bits
            summary.update(monte_carlo={"samples": n_mc, "median_bits": u.median_bits, "p05_bits": lo,
                                        "p95_bits": hi, "zero_key_probability": u.zero_key_probability,
                                        "text": u.summary()})
        summary["outputs"] = _write_outputs(out, base, arrays=arr, summary=None)
    elif kind == "plan":
        from qeplar.constellation import load_tle_catalog, plan_campaign, walker_from_spec

        c = data.get("constellation", {})
        start = _parse_time(c.get("start", datetime.now(timezone.utc).isoformat()))
        if "walker" in c:
            sats = walker_from_spec(c["walker"], start)
        elif "tle_file" in c:
            sats = load_tle_catalog(base / c["tle_file"])
        else:
            raise ValueError("constellation needs 'walker' or 'tle_file'")
        stations = [_station(s) for s in c.get("stations", ["matera", "graz"])]
        pkw = dict(data.get("planning", {}))
        relay = pkw.pop("relay", None)
        plan = plan_campaign(sats, stations, start, **pkw)
        summary.update(satellites=len(sats), stations=[s.name for s in stations], contacts=len(plan.contacts),
                       scheduled=len(plan.scheduled), total_key_bits=plan.total_key_bits,
                       key_by_station=plan.key_by_station)
        if relay:
            a, b = (get_builtin_station(x).name for x in relay)
            summary["relay_key_bits"] = plan.relay_key(a, b)["total_bits"]
        summary["outputs"] = _write_outputs(out, base, plan=plan)
    else:  # isl
        from qeplar.links import simulate_isl

        sats = data.get("satellites", {})
        ta, tb = _tle(sats.get("a", {}), base), _tle(sats.get("b", {}), base)
        kw = dict(data.get("link", {}))
        start = _parse_time(kw.pop("start"))
        r = simulate_isl(ta, tb, start, **kw)
        vis = np.asarray(r["visible"], dtype=bool)
        rng_km, loss_db = np.asarray(r["range_km"]), np.asarray(r["loss_db"])
        summary.update(visible_fraction=r["visible_fraction"], total_key_bits=r["total_key_bits"],
                       min_range_km=float(rng_km.min()), max_range_km=float(rng_km.max()),
                       min_loss_db=float(loss_db[vis].min()) if vis.any() else None)
        summary["outputs"] = []
    if "json" in out:
        summary["outputs"] += _write_outputs(out, base, summary=summary)
    return summary
