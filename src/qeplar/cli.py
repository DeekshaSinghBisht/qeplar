"""Qeplar command-line interface (Typer).

Commands
--------
simulate   TLE + station → time-series CSV of quantum channel params
export     pass CSV → Qiskit NoiseModel JSON / Stim schedule
benchmark  pass CSV → BB84 secret-key-rate estimate
stations   list built-in ground stations
passes     visibility windows with solar illumination
plan       constellation × station campaign schedule with accumulated key
validate   compare against published experiments
"""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any

import typer
from rich.console import Console
from rich.table import Table

from qeplar import __version__
from qeplar.channel import (
    bb84_secret_key_rate,
    decoy_bb84_key_rate,
    pass_average_skr,
    pass_protocol_stats,
)
from qeplar.exporters import (
    export_qiskit_noise_model,
    export_stim_schedule,
    load_pass_csv,
    write_pass_csv,
)
from qeplar.finite_key import bbm92_pass_finite_key, pass_finite_key
from qeplar.models import (
    PassResult,
    WeatherProfile,
    get_builtin_station,
    list_builtin_stations,
)
from qeplar.passes import find_passes
from qeplar.propagation import load_tle_file, simulate_pass
from qeplar.skyradiance import SkyAtmosphere

app = typer.Typer(
    name="qeplar",
    help="Qeplar — space-quantum channel simulation (TLE → quantum noise model).",
    add_completion=False,
)
console = Console()


def _parse_start(value: str | None) -> datetime:
    if value is None:
        return datetime.now(timezone.utc)
    v = value.strip().replace("Z", "+00:00")
    try:
        dt = datetime.fromisoformat(v)
    except ValueError:
        raise typer.BadParameter(
            f"Invalid --start time {value!r}. Use ISO 8601, e.g. 2026-01-01T12:00:00Z"
        )
    if dt.tzinfo is None:
        dt = dt.replace(tzinfo=timezone.utc)
    return dt


@app.callback(invoke_without_command=True)
def main(ctx: typer.Context, version: bool = typer.Option(False, "--version", "-V")):
    """Qeplar CLI."""
    if version:
        typer.echo(f"qeplar {__version__}")
        raise typer.Exit()
    if ctx.invoked_subcommand is None:
        typer.echo(ctx.get_help())


@app.command()
def stations():
    """List built-in ground stations."""
    table = Table(title="Qeplar built-in ground stations")
    table.add_column("Name")
    table.add_column("Latitude (°)")
    table.add_column("Longitude (°)")
    table.add_column("Altitude (m)")
    for s in list_builtin_stations():
        table.add_row(s.name, f"{s.latitude_deg:.2f}", f"{s.longitude_deg:.2f}", f"{s.altitude_m:.0f}")
    console.print(table)


@app.command()
def passes(
    tle: str = typer.Option(..., "--tle", "-t", help="Path to TLE file"),
    station: str = typer.Option("matera", "--station", "-s", help="Built-in station name"),
    start: str | None = typer.Option(None, "--start", help="Search start, ISO 8601 (default: now)"),
    days: float = typer.Option(1.0, "--days", min=0.001, max=30.0, help="Search length in days"),
    min_elevation: float = typer.Option(10.0, "--min-elevation", min=0.0, max=89.0, help="Elevation mask (deg)"),
    dark_only: bool = typer.Option(False, "--dark-only", help="Only passes with the sun below −12° throughout"),
    output: str | None = typer.Option(None, "--output", "-o", help="Optional CSV of the pass list"),
):
    """Predict passes (rise, culmination, set) with solar illumination."""
    try:
        sta = get_builtin_station(station)
    except KeyError as exc:
        raise typer.BadParameter(str(exc)) from exc
    if not Path(tle).exists():
        raise typer.BadParameter(f"TLE file not found: {tle}")
    lines = load_tle_file(tle)
    start_dt = _parse_start(start)
    found = find_passes(lines, sta, start_dt, duration_s=days * 86400.0, min_elevation_deg=min_elevation)
    shown = [p for p in found if p.is_dark] if dark_only else found
    title = f"{sta.name}: {len(shown)} {'dark ' if dark_only else ''}passes ≥ {min_elevation:g}° in {days:g} day(s)"
    table = Table(title=title)
    for col in ("#", "AOS (UTC)", "TCA", "LOS", "Max el.", "Dur.", "Sun", "Sky"):
        table.add_column(col)
    for i, p in enumerate(shown, 1):
        short = {"astronomical": "astro", "nautical": "naut."}.get(p.illumination, p.illumination)
        sky = short + ("*" if p.truncated else "")
        style = "green" if p.is_dark else ("yellow" if p.sun_elevation_max_deg < 0 else "dim")
        table.add_row(
            str(i), p.aos_utc.strftime("%m-%d %H:%M:%S"), p.tca_utc.strftime("%H:%M:%S"),
            p.los_utc.strftime("%H:%M:%S"), f"{p.max_elevation_deg:.1f}°", f"{p.duration_s:.0f} s",
            f"{p.sun_elevation_max_deg:+.1f}°", f"[{style}]{sky}[/{style}]",
        )
    console.print(table)
    n_dark = sum(p.is_dark for p in found)
    console.print(f"{n_dark} of {len(found)} passes are dark (sun < −12°). * = clipped by the search window.")
    if shown:
        best = max(shown, key=lambda p: (p.is_dark, p.max_elevation_deg))
        t0 = (best.aos_utc - timedelta(seconds=30)).strftime("%Y-%m-%dT%H:%M:%SZ")
        console.print(
            f"Simulate the best pass: qeplar simulate --tle {tle} --station {station} "
            f"--start {t0} --duration {best.duration_s + 60:.0f} --weather auto --output pass.csv"
        )
    if output:
        import csv

        out = Path(output)
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["aos_utc", "tca_utc", "los_utc", "max_elevation_deg", "duration_s",
                        "min_range_km", "sun_elevation_max_deg", "illumination", "is_dark", "truncated"])
            for p in shown:
                w.writerow([p.aos_utc.isoformat(), p.tca_utc.isoformat(), p.los_utc.isoformat(),
                            f"{p.max_elevation_deg:.3f}", f"{p.duration_s:.1f}", f"{p.min_range_km:.3f}",
                            f"{p.sun_elevation_max_deg:.3f}", p.illumination, p.is_dark, p.truncated])
        console.print(f"[green]Wrote {len(shown)} passes → {output}[/green]")


@app.command()
def plan(
    tle: str | None = typer.Option(None, "--tle", "-t", help="Multi-satellite TLE file (2- or 3-line format)"),
    walker: str | None = typer.Option(
        None, "--walker",
        help="Synthetic Walker-delta constellation T/P/F@ALT_KM[:INC_DEG] (sun-synchronous if INC omitted), "
             "e.g. 12/3/1@500",
    ),
    stations_opt: str = typer.Option("matera,graz", "--stations", "-s", help="Comma-separated built-in stations"),
    start: str | None = typer.Option(None, "--start", help="Campaign start, ISO 8601 (default: now)"),
    days: float = typer.Option(1.0, "--days", min=0.01, max=60.0, help="Campaign length in days"),
    min_elevation: float = typer.Option(20.0, "--min-elevation", min=0.0, max=89.0, help="Elevation mask (deg)"),
    protocol: str = typer.Option("decoy", "--protocol", "-p", help="bb84 | decoy | decoy_finite"),
    include_day: bool = typer.Option(
        False, "--include-day", help="Also plan non-dark passes (uses --weather auto backgrounds)",
    ),
    sky_model: str = typer.Option("uniform", "--sky-model", help="With --include-day: uniform | cie | radiative_transfer"),
    setup_time: float = typer.Option(60.0, "--setup-time", min=0.0, help="Minimum gap between contacts at a station (s)"),
    shared_terminal: bool = typer.Option(
        True, "--single-terminal/--multi-terminal",
        help="A satellite serves one station at a time (default) or several",
    ),
    telescope_diameter: float = typer.Option(1.0, "--telescope-diameter", help="Receiver diameter in m"),
    step: float = typer.Option(5.0, "--step", min=0.5, help="Per-pass simulation step (s)"),
    output: str | None = typer.Option(None, "--output", "-o", help="CSV of all contacts with a 'scheduled' flag"),
    clouds: str = typer.Option(
        "none", "--clouds",
        help="Cloud model from bundled ERA5 statistics: none | expected (× monthly clear-night probability) | "
             "sample (one random weather realisation)",
    ),
    seed: int | None = typer.Option(None, "--seed", help="Random seed for --clouds sample"),
    schedule: str = typer.Option("auto", "--schedule", help="Scheduler: auto | exact (MILP, needs scipy) | greedy"),
    relay: str | None = typer.Option(
        None, "--relay", help="Also report trusted-relay key between two stations, e.g. --relay graz,xinglong",
    ),
):
    """Plan a QKD campaign: satellites × stations × days → schedule and accumulated key."""
    from qeplar.constellation import (
        load_tle_catalog,
        plan_campaign,
        sun_synchronous_inclination_deg,
        walker_constellation,
        write_contacts_csv,
    )

    if (tle is None) == (walker is None):
        raise typer.BadParameter("give exactly one of --tle or --walker")
    if protocol not in ("bb84", "decoy", "decoy_finite"):
        raise typer.BadParameter(f"Invalid --protocol {protocol!r}. Valid: bb84, decoy, decoy_finite")
    if sky_model not in ("uniform", "cie", "radiative_transfer"):
        raise typer.BadParameter(f"Invalid --sky-model {sky_model!r}")
    if clouds not in ("none", "expected", "sample"):
        raise typer.BadParameter(f"Invalid --clouds {clouds!r}. Valid: none, expected, sample")
    if schedule not in ("auto", "exact", "greedy"):
        raise typer.BadParameter(f"Invalid --schedule {schedule!r}. Valid: auto, exact, greedy")
    try:
        stas = [get_builtin_station(n) for n in stations_opt.split(",") if n.strip()]
    except KeyError as exc:
        raise typer.BadParameter(str(exc)) from exc
    if not stas:
        raise typer.BadParameter("--stations is empty")
    start_dt = _parse_start(start)
    if tle is not None:
        if not Path(tle).exists():
            raise typer.BadParameter(f"TLE file not found: {tle}")
        sats = load_tle_catalog(tle)
    else:
        try:
            tpf, _, rest = walker.partition("@")  # type: ignore[union-attr]
            t_s, p_s, f_s = tpf.split("/")
            alt_s, _, inc_s = rest.partition(":")
            alt = float(alt_s)
            inc = float(inc_s) if inc_s else sun_synchronous_inclination_deg(alt)
            sats = walker_constellation(int(t_s), int(p_s), int(f_s), inc, alt, start_dt)
        except ValueError as exc:
            raise typer.BadParameter(f"Invalid --walker {walker!r}: {exc}") from exc
    sim_kwargs: dict = {"telescope_diameter_m": telescope_diameter}
    if include_day:
        sim_kwargs.update(weather=WeatherProfile.AUTO, sky_model=sky_model)
    result = plan_campaign(
        sats, stas, start_dt, days=days, setup_time_s=setup_time, satellite_exclusive=shared_terminal,
        min_elevation_deg=min_elevation, dark_only=not include_day, protocol=protocol,
        step_s=step, schedule_method=schedule, cloud_model=clouds, rng=seed,  # type: ignore[arg-type]
        **sim_kwargs,
    )
    console.print(
        f"[bold]{len(sats)} satellite(s) × {len(stas)} station(s) × {days:g} day(s)[/bold]: "
        f"{len(result.contacts)} {'dark ' if not include_day else ''}contacts ≥ {min_elevation:g}°, "
        f"{len(result.scheduled)} scheduled"
    )
    daily = result.daily("station")
    names = [s.name for s in stas]
    table = Table(title=f"Scheduled key per day ({protocol}, bits)")
    table.add_column("Day (UTC)")
    for n in names:
        table.add_column(n, justify="right")
    table.add_column("Total", justify="right")
    for d, row in daily.items():
        table.add_row(d.isoformat(), *[f"{row.get(n, 0.0):.3g}" for n in names], f"{sum(row.values()):.3g}")
    totals = result.key_by_station
    table.add_row("[bold]All[/bold]", *[f"[bold]{totals.get(n, 0.0):.3g}[/bold]" for n in names],
                  f"[bold]{result.total_key_bits:.3g}[/bold]")
    console.print(table)
    if result.scheduled:
        top = sorted(result.key_by_satellite.items(), key=lambda kv: -kv[1])[:5]
        console.print("Top satellites: " + ", ".join(f"{k} {v:.3g}" for k, v in top))
    dropped = len([c for c in result.contacts if c.key_bits > 0]) - len(result.scheduled)
    if dropped > 0:
        console.print(f"{dropped} contact(s) with key dropped by station/terminal conflicts.")
    if clouds == "expected":
        console.print("Keys are climatological expectations: clear-sky key × P(night cloud cover ≤ 20 %) "
                      "from ERA5 2014–2023.")
    elif clouds == "sample":
        cloudy = len([c for c in result.contacts if c.clear_probability == 0.0])
        console.print(f"One weather realisation (seed {seed}): {cloudy} of {len(result.contacts)} contacts clouded out.")
    if relay:
        pair = [x.strip().lower() for x in relay.split(",")]
        by_lower = {n.lower(): n for n in names}
        if len(pair) != 2 or any(x not in by_lower for x in pair):
            raise typer.BadParameter("--relay needs two of the planned --stations, e.g. --relay graz,xinglong")
        rk = result.relay_key(by_lower[pair[0]], by_lower[pair[1]])
        console.print(f"Trusted-relay key {by_lower[pair[0]]} ↔ {by_lower[pair[1]]}: "
                      f"[bold]{rk['total_bits']:.3g} bits[/bold] (satellites as trusted nodes, K_A ⊕ K_B broadcast)")
    if output:
        write_contacts_csv(result, output)
        console.print(f"[green]Wrote {len(result.contacts)} contacts → {output}[/green]")


@app.command()
def run(
    scenario: str = typer.Argument(..., help="Scenario file (.toml, .yaml/.yml or .json)"),
    json_out: bool = typer.Option(False, "--json", help="Print the summary as JSON"),
):
    """Run a reproducible scenario file (simulate | uplink | plan | isl); see docs/scenarios.md."""
    import json as _json

    from qeplar.scenario import run_scenario

    if not Path(scenario).exists():
        raise typer.BadParameter(f"scenario file not found: {scenario}")
    try:
        summary = run_scenario(scenario)
    except ImportError as exc:
        console.print(str(exc), style="red", markup=False)
        raise typer.Exit(code=2) from exc
    except (ValueError, KeyError, TypeError) as exc:
        raise typer.BadParameter(f"invalid scenario: {exc}") from exc
    if json_out:
        typer.echo(_json.dumps(summary, indent=2, default=str))
        return
    table = Table(title=f"Scenario: {summary['name']} ({summary['kind']})")
    table.add_column("Quantity")
    table.add_column("Value", justify="right")
    for k, v in summary.items():
        if k in ("name", "kind", "outputs", "monte_carlo"):
            continue
        if isinstance(v, float):
            v = f"{v:.4g}"
        elif isinstance(v, dict):
            v = ", ".join(f"{kk} {vv:.3g}" if isinstance(vv, float) else f"{kk} {vv}" for kk, vv in v.items())
        table.add_row(k.replace("_", " "), str(v))
    console.print(table)
    if "monte_carlo" in summary:
        console.print(f"[bold]Monte Carlo:[/bold] {summary['monte_carlo']['text']}")
    for f in summary.get("outputs", []):
        console.print(f"[green]Wrote {f}[/green]")


@app.command()
def uplink(
    tle: str = typer.Option(..., "--tle", "-t", help="Path to TLE file"),
    station: str = typer.Option("ngari", "--station", "-s", help="Built-in transmitting station"),
    start: str | None = typer.Option(None, "--start", help="Start time ISO 8601 (default: now)"),
    duration: float = typer.Option(600.0, "--duration", help="Duration in seconds"),
    step: float = typer.Option(5.0, "--step", help="Time step in seconds"),
    divergence: float = typer.Option(14.0, "--divergence", help="Transmit beam divergence, 1/e² half-angle µrad"),
    rx_diameter: float = typer.Option(0.3, "--rx-diameter", help="Satellite receiver diameter in m"),
    wavelength: float = typer.Option(780.0, "--wavelength", help="Wavelength in nm"),
    pointing_jitter: float = typer.Option(3.0, "--pointing-jitter", min=0.0, help="Ground pointing error µrad"),
    output: str | None = typer.Option(None, "--output", "-o", help="Output CSV path"),
):
    """Simulate a ground → satellite uplink pass (turbulence-broadened beam)."""
    from qeplar.links import simulate_uplink_arrays

    try:
        sta = get_builtin_station(station)
    except KeyError as exc:
        raise typer.BadParameter(str(exc)) from exc
    if not Path(tle).exists():
        raise typer.BadParameter(f"TLE file not found: {tle}")
    arr = simulate_uplink_arrays(load_tle_file(tle), sta, duration_s=duration, step_s=step,
                                 start_time_utc=_parse_start(start), wavelength_nm=wavelength,
                                 divergence_urad=divergence, rx_diameter_m=rx_diameter,
                                 pointing_jitter_urad=pointing_jitter)
    if len(arr) == 0:
        console.print("[yellow]No steps above the elevation mask.[/yellow]")
        raise typer.Exit(code=1)
    import numpy as np

    loss = -10.0 * np.log10(np.maximum(arr.transmittance_eta, 1e-300))
    console.print(f"Uplink {sta.name} → satellite: {len(arr)} steps, max elevation {arr.elevation_deg.max():.1f}°, "
                  f"loss {loss.min():.1f}–{loss.max():.1f} dB (range {arr.slant_range_km.min():.0f}–"
                  f"{arr.slant_range_km.max():.0f} km)")
    if output:
        write_pass_csv(arr.to_results(), output)
        console.print(f"[green]Wrote {len(arr)} steps → {output}[/green]")


@app.command()
def isl(
    tle_a: str = typer.Option(..., "--tle-a", help="TLE file of satellite A"),
    tle_b: str = typer.Option(..., "--tle-b", help="TLE file of satellite B"),
    start: str | None = typer.Option(None, "--start", help="Start time ISO 8601 (default: now)"),
    duration: float = typer.Option(5400.0, "--duration", help="Duration in seconds"),
    step: float = typer.Option(10.0, "--step", help="Time step in seconds"),
    aperture: float = typer.Option(0.1, "--aperture", help="Transmit and receive aperture diameter in m"),
    wavelength: float = typer.Option(810.0, "--wavelength", help="Wavelength in nm"),
    pointing_jitter: float = typer.Option(0.5, "--pointing-jitter", min=0.0, help="RMS pointing error µrad"),
):
    """Inter-satellite QKD link: visibility, loss and decoy-BB84 key between two satellites."""
    from qeplar.links import simulate_isl

    for f in (tle_a, tle_b):
        if not Path(f).exists():
            raise typer.BadParameter(f"TLE file not found: {f}")
    r = simulate_isl(load_tle_file(tle_a), load_tle_file(tle_b), _parse_start(start), duration, step,
                     tx_diameter_m=aperture, rx_diameter_m=aperture, wavelength_nm=wavelength,
                     pointing_jitter_urad=pointing_jitter)
    vis = r["visible"]
    console.print(f"Range {r['range_km'].min():.0f}–{r['range_km'].max():.0f} km, line of sight clear "
                  f"{r['visible_fraction']:.0%} of the time")
    if vis.any():
        console.print(f"Loss {r['loss_db'][vis].min():.1f}–{r['loss_db'][vis].max():.1f} dB; "
                      f"key {r['total_key_bits']:.3g} bits in {duration:g} s")


@app.command()
def simulate(
    tle: str = typer.Option(..., "--tle", "-t", help="Path to TLE file"),
    station: str = typer.Option("matera", "--station", "-s", help="Built-in station name (see `qeplar stations`)"),
    duration: float = typer.Option(600.0, "--duration", help="Simulation duration in seconds"),
    step: float = typer.Option(10.0, "--step", help="Time step in seconds"),
    start: str | None = typer.Option(None, "--start", help="Start time ISO 8601 (default: now)"),
    output: str = typer.Option("pass_data.csv", "--output", "-o", help="Output CSV path"),
    wavelength: float = typer.Option(810.0, "--wavelength", help="Wavelength in nm"),
    weather: str = typer.Option("clear_night", "--weather", help="clear_night|clear_day|clear_twilight|cloudy|hazy|auto (auto = clear sky, illumination from true sun position)"),
    telescope_diameter: float = typer.Option(1.0, "--telescope-diameter", help="Receiver diameter in m"),
    beam_divergence: float = typer.Option(10.0, "--beam-divergence", help="Beam divergence in µrad"),
    system_efficiency: float = typer.Option(0.5, "--system-efficiency", help="System efficiency 0–1"),
    min_elevation: float = typer.Option(
        0.0, "--min-elevation", min=-90.0, max=90.0,
        help="Drop steps below this elevation in deg (default: horizon; use -90 to keep all)",
    ),
    pointing_jitter: float = typer.Option(
        0.0, "--pointing-jitter", min=0.0, help="RMS pointing error per axis in µrad",
    ),
    extinction: float | None = typer.Option(
        None, "--extinction", min=0.0, help="Override zenith extinction coefficient (per km)",
    ),
    no_moon: bool = typer.Option(False, "--no-moon", help="Ignore moonlight in --weather auto"),
    point_receiver: bool = typer.Option(
        False, "--point-receiver", help="Report point-receiver scintillation (no aperture averaging)",
    ),
    receiver_coupling: str = typer.Option(
        "none", "--receiver-coupling",
        help="Turbulence coupling loss after the pupil: none | field_stop | smf",
    ),
    field_of_view: float = typer.Option(
        50.0, "--fov", min=0.1, help="Receiver field of view / field stop, full angle in µrad",
    ),
    rx_jitter: float = typer.Option(
        0.0, "--rx-jitter", min=0.0, help="Residual receiver tracking jitter per axis in µrad (field_stop)",
    ),
    sky_model: str = typer.Option(
        "uniform", "--sky-model",
        help="Sky background with --weather auto: uniform | cie (sun-angle) | radiative_transfer",
    ),
    aod: float = typer.Option(
        0.1, "--aod", min=0.0, max=5.0, help="Aerosol optical depth at 550 nm (--sky-model radiative_transfer)",
    ),
    monte_carlo: int = typer.Option(
        0, "--monte-carlo", min=0, max=100000,
        help="Also run N Monte Carlo samples (haze, turbulence, pointing, ±2.5 dB model error) and report the "
             "90% range of the decoy-BB84 pass key",
    ),
    seed: int | None = typer.Option(None, "--seed", help="Random seed for --monte-carlo"),
    spectral: bool = typer.Option(
        False, "--spectral",
        help="Scale the weather extinction from 810 nm to --wavelength (aerosol Ångström + Rayleigh λ⁻⁴)",
    ),
):
    """Simulate a satellite pass → CSV of quantum channel parameters."""
    try:
        sta = get_builtin_station(station)
    except KeyError as exc:
        raise typer.BadParameter(str(exc))
    try:
        w = WeatherProfile(weather)
    except ValueError:
        valid = ", ".join(p.value for p in WeatherProfile)
        raise typer.BadParameter(f"Invalid --weather {weather!r}. Valid: {valid}")
    if receiver_coupling not in ("none", "field_stop", "smf"):
        raise typer.BadParameter(
            f"Invalid --receiver-coupling {receiver_coupling!r}. Valid: none, field_stop, smf")
    if sky_model not in ("uniform", "cie", "radiative_transfer"):
        raise typer.BadParameter(f"Invalid --sky-model {sky_model!r}. Valid: uniform, cie, radiative_transfer")
    if sky_model != "uniform" and w != WeatherProfile.AUTO:
        raise typer.BadParameter("--sky-model cie/radiative_transfer needs --weather auto")
    if not Path(tle).exists():
        raise typer.BadParameter(f"TLE file not found: {tle}")
    line1, line2 = load_tle_file(tle)
    start_dt = _parse_start(start)
    common: dict[str, Any] = {
        "duration_s": duration,
        "step_s": step,
        "start_time_utc": start_dt,
        "wavelength_nm": wavelength,
        "telescope_diameter_m": telescope_diameter,
        "beam_divergence_urad": beam_divergence,
        "system_efficiency": system_efficiency,
        "weather": w,
        "extinction_per_km": extinction,
        "min_elevation_deg": min_elevation,
        "pointing_jitter_urad": pointing_jitter,
        "include_moon": not no_moon,
        "aperture_averaging": not point_receiver,
        "field_of_view_urad": field_of_view,
        "receiver_coupling": receiver_coupling,
        "rx_tracking_jitter_urad": rx_jitter,
        "sky_model": sky_model,
        "sky_atmosphere": SkyAtmosphere(aerosol_optical_depth_550=aod),
        "spectral_extinction": spectral,
    }
    results = simulate_pass(tle_lines=(line1, line2), station=sta, **common)
    if not results:
        console.print("[yellow]No steps in range (check TLE epoch / station / min-elevation).[/yellow]")
        # Still write header-only CSV so downstream tools don't crash
        write_pass_csv([], output)
        raise typer.Exit(code=1)
    write_pass_csv(results, output)
    etas = [r.transmittance_eta for r in results]
    console.print(f"[green]Wrote {len(results)} steps → {output}[/green]")
    console.print(
        f"Station: {sta.name}  Weather: {w.value}  "
        f"η range: [{min(etas):.3g}, {max(etas):.3g}]  "
        f"max elevation: {max(r.elevation_deg for r in results):.1f}°"
    )
    if monte_carlo:
        from qeplar.uncertainty import monte_carlo_key

        unc = monte_carlo_key((line1, line2), sta, n_samples=max(monte_carlo, 2), rng=seed, **common)
        console.print(f"[bold]Monte Carlo ({max(monte_carlo, 2)} samples, decoy BB84):[/bold] {unc.summary()}")
        sens = sorted(unc.sensitivity().items(), key=lambda kv: -abs(kv[1]))
        console.print("Rank correlation with key: " + ", ".join(f"{k} {v:+.2f}" for k, v in sens))
    if receiver_coupling != "none":
        cs = [r.coupling_efficiency for r in results]
        console.print(f"Receiver coupling ({receiver_coupling}): {min(cs):.3f} to {max(cs):.3f}")
    sun = [r.sun_elevation_deg for r in results if r.sun_elevation_deg is not None]
    if sun:
        lit = sum(1 for x in sun if x > -12.0) / len(sun)
        console.print(f"Sun elevation during pass: {min(sun):.1f}° to {max(sun):.1f}°")
        if w in (WeatherProfile.CLEAR_NIGHT, WeatherProfile.CLOUDY, WeatherProfile.HAZY) and lit > 0:
            console.print(
                f"[yellow]Warning: the sun is above −12° for {lit:.0%} of steps, but the "
                f"'{w.value}' profile assumes a dark sky. Use --weather auto for the "
                "real illumination.[/yellow]"
            )


@app.command()
def export(
    input_csv: str = typer.Option(..., "--input", "-i", help="Input pass CSV"),
    format: str = typer.Option("qiskit", "--format", "-f", help="qiskit|stim|csv"),
    output: str = typer.Option("noise_model.json", "--output", "-o", help="Output path"),
    summary_stat: str = typer.Option("mean", "--summary-stat", help="mean|max|median (Qiskit aggregation)"),
    num_qubits: int = typer.Option(1, "--num-qubits", help="Qubits for Stim schedule"),
):
    """Export a pass CSV to Qiskit NoiseModel JSON or a Stim schedule."""
    if not Path(input_csv).exists():
        raise typer.BadParameter(f"Input CSV not found: {input_csv}")
    results = load_pass_csv(input_csv)
    fmt = format.lower()
    if fmt == "qiskit":
        export_qiskit_noise_model(results, path=output, summary_stat=summary_stat)
        console.print(f"[green]Wrote Qiskit NoiseModel → {output}[/green]")
    elif fmt == "stim":
        export_stim_schedule(results, path=output, num_qubits=num_qubits)
        console.print(f"[green]Wrote Stim schedule → {output}[/green]")
    elif fmt == "csv":
        write_pass_csv(results, output)
        console.print(f"[green]Wrote CSV → {output}[/green]")
    else:
        raise typer.BadParameter(f"Unknown --format {format!r}. Use qiskit|stim|csv")


@app.command()
def benchmark(
    input_csv: str = typer.Option(..., "--input", "-i", help="Input pass CSV (station A for bbm92)"),
    protocol: str = typer.Option(
        "bb84", "--protocol",
        help="bb84 (ideal single photons) | decoy (weak-coherent-pulse decoy BB84) | bbm92 (dual downlink) "
             "| cv (GG02 continuous-variable QKD; simulate with --receiver-coupling smf)",
    ),
    input_b: str | None = typer.Option(
        None, "--input-b", help="Second station's pass CSV (bbm92 only; same start and step as --input)",
    ),
    source_rate: float | None = typer.Option(
        None, "--source-rate", min=0.0,
        help="Photon/pulse rate in Hz (default 1e8); pair rate for bbm92 (default 5.9e6)",
    ),
    distance: float | None = typer.Option(
        None, "--distance", "-d", min=0.0,
        help="Maximum usable slant range in km; steps farther away are excluded",
    ),
    fading: bool = typer.Option(
        False, "--fading",
        help="Also report the SKR averaged over log-normal scintillation (bb84 only; per-realisation processing)",
    ),
    mu: float = typer.Option(0.5, "--mu", min=0.0, help="Decoy: signal mean photon number"),
    nu: float = typer.Option(0.1, "--nu", min=0.0, help="Decoy: weak-decoy mean photon number"),
    intrinsic_error: float = typer.Option(
        0.0, "--intrinsic-error", min=0.0, max=0.5, help="Optical misalignment error e_d",
    ),
    coincidence_window: float = typer.Option(
        2.5e-9, "--coincidence-window", min=0.0, help="BBM92: coincidence window in s",
    ),
    finite_key: bool = typer.Option(
        False, "--finite-key",
        help="Finite-key length of the whole pass: decoy (Lim et al. 2014, intensities μ/ν/0) "
             "or bbm92 (Tomamichel et al. 2012)",
    ),
    eps_sec: float = typer.Option(
        1e-9, "--eps-sec", min=1e-30, max=0.5, help="Finite-key secrecy parameter ε_sec",
    ),
    gate_window: float | None = typer.Option(
        None, "--gate-window", min=0.0, help="Detector gate in s for finite-key background (default 1/rate)",
    ),
    dead_time: float = typer.Option(
        0.0, "--dead-time", min=0.0, help="BBM92: detector dead time in ns (saturation; 0 = ideal)",
    ),
    paralyzable: bool = typer.Option(False, "--paralyzable", help="BBM92: paralyzable dead-time model"),
    afterpulse: float = typer.Option(0.0, "--afterpulse", min=0.0, max=0.99, help="BBM92: afterpulse probability"),
    cv_va: float = typer.Option(4.0, "--cv-va", min=0.0, help="CV: modulation variance V_A (shot-noise units)"),
    cv_xi: float = typer.Option(0.01, "--cv-xi", min=0.0, help="CV: excess noise at the channel input (SNU)"),
    cv_detection: str = typer.Option("homodyne", "--cv-detection", help="CV: homodyne | heterodyne"),
    cv_beta: float = typer.Option(0.95, "--cv-beta", min=0.0, max=1.0, help="CV: reconciliation efficiency β"),
    cv_symbol_rate: float = typer.Option(1e8, "--cv-symbol-rate", min=0.0, help="CV: symbol rate in Hz"),
):
    """Estimate the secret-key rate over a pass CSV (BB84, decoy BB84, BBM92 or CV-QKD)."""
    proto = protocol.lower()
    if proto not in ("bb84", "decoy", "bbm92", "cv"):
        raise typer.BadParameter(f"Unsupported protocol {protocol!r} (bb84 | decoy | bbm92 | cv)")
    if proto == "cv":
        _benchmark_cv(input_csv, distance, cv_va, cv_xi, cv_detection, cv_beta, cv_symbol_rate)
        return
    if fading and proto != "bb84":
        raise typer.BadParameter("--fading is only implemented for --protocol bb84")
    if proto == "decoy" and not 0.0 < nu < mu:
        raise typer.BadParameter("decoy intensities must satisfy 0 < nu < mu")
    if finite_key and proto == "bb84":
        raise typer.BadParameter("--finite-key is implemented for --protocol decoy and bbm92")
    if proto == "bbm92" and input_b is None:
        raise typer.BadParameter("--protocol bbm92 needs --input-b (second station's CSV)")
    for path in (input_csv, input_b):
        if path is not None and not Path(path).exists():
            raise typer.BadParameter(f"Input CSV not found: {path}")
    rate = source_rate if source_rate is not None else (5.9e6 if proto == "bbm92" else 1.0e8)

    results = load_pass_csv(input_csv)
    results_b = load_pass_csv(input_b) if input_b else None
    if distance is not None:
        n_all = len(results)
        results = [r for r in results if r.slant_range_km <= distance]
        if results_b is not None:
            results_b = [r for r in results_b if r.slant_range_km <= distance]
        console.print(f"Slant range ≤ {distance:g} km: {len(results)}/{n_all} steps usable")
        if not results:
            console.print("[yellow]No steps within the distance limit — SKR is zero.[/yellow]")
            raise typer.Exit(code=0)

    kwargs: dict[str, float] = {"intrinsic_error": intrinsic_error}
    if proto == "decoy":
        kwargs.update(mu=mu, nu=nu)
    det: dict = {}
    if proto == "bbm92":
        kwargs["coincidence_window_s"] = coincidence_window
        det = {"dead_time_s": dead_time * 1e-9, "paralyzable": paralyzable, "afterpulse_prob": afterpulse}
        kwargs.update(det)
    elif dead_time > 0 or afterpulse > 0 or paralyzable:
        raise typer.BadParameter("--dead-time/--paralyzable/--afterpulse apply to --protocol bbm92")
    stats = pass_protocol_stats(results, proto, rate, results_b=results_b, **kwargs)
    if proto == "bbm92":
        console.print(f"Common visibility: {stats['n_steps']} steps (A: {len(results)}, B: {len(results_b or [])})")

    labels = {"bb84": "BB84 (single photons)", "decoy": f"Decoy BB84 (μ={mu:g}, ν={nu:g})",
              "bbm92": "BBM92 dual downlink"}
    table = Table(title=f"{labels[proto]} benchmark ({stats['n_steps']} steps)")
    table.add_column("Metric")
    table.add_column("Value")
    table.add_row("Mean SKR (Hz)", f"{stats['mean_skr_hz']:.4g}")
    table.add_row("Max SKR (Hz)", f"{stats['max_skr_hz']:.4g}")
    table.add_row("Total key bits (pass)", f"{stats['total_key_bits']:.4g}")
    table.add_row("Fraction with SKR > 0", f"{stats['positive_fraction']:.2%}")
    if fading:
        fstats = pass_average_skr(results, source_rate_hz=rate, fading=True)
        table.add_row("Mean SKR, fading-averaged (Hz)", f"{fstats['mean_skr_hz']:.4g}")
        table.add_row("Total key bits, fading-averaged", f"{fstats['total_key_bits']:.4g}")
    if finite_key and proto == "bbm92":
        fb = bbm92_pass_finite_key(results, results_b or [], pair_rate_hz=rate,
                                   coincidence_window_s=coincidence_window,
                                   intrinsic_error=intrinsic_error, eps_sec=eps_sec, eps_cor=eps_sec, **det)
        table.add_row(f"Finite-key bits (ε_sec=ε_cor={eps_sec:g})", f"{fb.key_length_bits:.4g}")
        table.add_row("Sifted events", f"{fb.n_sifted:.4g}")
        table.add_row("QBER / phase-error bound", f"{fb.qber_test:.3%} / {fb.phase_error_bound:.3%}")
    elif finite_key:
        fk = pass_finite_key(results, pulse_rate_hz=rate, mu=(mu, nu, 0.0), intrinsic_error=intrinsic_error,
                             eps_sec=eps_sec, gate_window_s=gate_window)
        table.add_row(f"Finite-key bits (ε_sec={eps_sec:g})", f"{fk.key_length_bits:.4g}")
        table.add_row("Finite-key X-basis QBER", f"{fk.qber_x:.3%}")
        table.add_row("Finite-key phase error bound", f"{fk.phase_error_x:.3%}")
    console.print(table)
    if fading:
        console.print(
            "[dim]Fading-averaged SKR assumes each transmittance realisation is processed "
            "separately (needs η monitoring); the plain SKR is block processing.[/dim]"
        )
    if proto in ("bb84", "decoy"):
        def step_rate(r: PassResult) -> float:
            if proto == "decoy":
                return decoy_bb84_key_rate(r.transmittance_eta, rate, r.background_rate_hz,
                                           mu=mu, nu=nu, intrinsic_error=intrinsic_error)
            return float(bb84_secret_key_rate(r.transmittance_eta, rate, r.background_rate_hz,
                                              intrinsic_error=intrinsic_error))
        best = max(results, key=step_rate)
        console.print(
            f"Best step: {best.time_utc.isoformat()}  η={best.transmittance_eta:.3g}  "
            f"elev={best.elevation_deg:.1f}°  R_bg={best.background_rate_hz:.3g} Hz"
        )


def _benchmark_cv(input_csv: str, distance: float | None, v_a: float, xi: float, detection: str,
                  beta: float, symbol_rate: float) -> None:
    import numpy as np

    from qeplar.cvqkd import cv_pass_key, plob_bound
    from qeplar.propagation import PassArrays

    if detection not in ("homodyne", "heterodyne"):
        raise typer.BadParameter("--cv-detection must be homodyne or heterodyne")
    if not Path(input_csv).exists():
        raise typer.BadParameter(f"Input CSV not found: {input_csv}")
    results = load_pass_csv(input_csv)
    if distance is not None:
        results = [r for r in results if r.slant_range_km <= distance]
    if len(results) < 2:
        console.print("[yellow]Fewer than two usable steps — CV key is zero.[/yellow]")
        raise typer.Exit(code=0)
    arr = PassArrays.from_results(results)
    r = cv_pass_key(arr, v_a=v_a, xi=xi, beta=beta, detection=detection,  # type: ignore[arg-type]
                    symbol_rate_hz=symbol_rate)
    plob = float(np.sum(plob_bound(np.asarray(arr.transmittance_eta)) * symbol_rate) * arr.step_s)
    table = Table(title=f"GG02 CV-QKD ({detection}) over {len(results)} steps")
    table.add_column("Quantity")
    table.add_column("Value", justify="right")
    table.add_row("Mean transmittance", f"{float(np.mean(arr.transmittance_eta)):.3g}")
    table.add_row("V_A / ξ / β", f"{v_a:g} / {xi:g} / {beta:g}")
    table.add_row("Steps with positive key", f"{r['positive_fraction']:.0%}")
    table.add_row("Mean SKR (bit/s)", f"{r['mean_skr_hz']:.4g}")
    table.add_row("Total key bits (asymptotic)", f"{r['total_key_bits']:.4g}")
    table.add_row("PLOB bound over the pass (bits)", f"{plob:.4g}")
    console.print(table)
    console.print("[dim]Asymptotic, collective attacks; the pass transmittance includes the detector "
                  "efficiency (treated as untrusted). Fading excess noise from the scintillation index "
                  "is included.[/dim]")


VALIDATION_EXPERIMENTS = ("micius", "micius-campaign", "sota", "yin2020", "bell", "aeronet", "uplink")


@app.command()
def validate(
    experiment: str = typer.Argument(
        "micius", help="Published experiment: micius | micius-campaign | sota | yin2020 | bell | aeronet | uplink"
    ),
    fitted: bool = typer.Option(
        True, "--fitted/--no-fit",
        help="Micius: use the one-parameter extinction fit (default) or the clear-night default",
    ),
):
    """Compare Qeplar with published satellite experiments, using historical Space-Track TLEs.

    \b
    micius           Micius → Xinglong decoy BB84, 19 Dec 2016 (Liao et al., Nature 2017)
    micius-campaign  All 23 Micius orbits of Extended Data Table 2 (out-of-sample rates)
    sota             SOCRATES/SOTA → NICT Koganei, 5 Aug 2016 (Takenaka et al., Nat. Photon. 2017)
    yin2020          Micius entanglement downlinks to Delingha/Nanshan/Lijiang (Yin et al. 2017, 2020)
    bell             CHSH Bell tests of Yin et al. 2017 (S = 2.37) and 2020 (S = 2.56)
    aeronet          Daytime sky radiance vs AERONET almucantar scans (NASA GSFC, 11 Jun 2019)
    uplink           Ngari → Micius uplink loss, 41–52 dB (Ren et al., Nature 2017)
    """
    exp = experiment.lower()
    if exp == "micius":
        _validate_micius(fitted)
    elif exp == "micius-campaign":
        _validate_micius_campaign(fitted)
    elif exp == "sota":
        _validate_sota()
    elif exp == "yin2020":
        _validate_yin2020()
    elif exp == "bell":
        _validate_bell()
    elif exp == "aeronet":
        _validate_aeronet()
    elif exp == "uplink":
        _validate_uplink()
    else:
        raise typer.BadParameter(
            f"Unknown experiment {experiment!r} (available: {', '.join(VALIDATION_EXPERIMENTS)})"
        )


def _validate_uplink() -> None:
    from qeplar.links import MICIUS_UPLINK, micius_uplink_check

    r = micius_uplink_check()
    m = MICIUS_UPLINK
    t = Table(title="Ngari → Micius uplink (Ren et al., Nature 549, 70, 2017)")
    for col in ("Range (km)", "Elevation (°)", "Measured (dB)", "Published budget (dB)", "Qeplar (dB)",
                "No turbulence (dB)", "Beam radius (m)", "r0 (cm)"):
        t.add_column(col, justify="right")
    for row in r["rows"]:
        t.add_row(f"{row['range_km']:.0f}", f"{row['elevation_deg']:.1f}", f"{row['measured_db']:.1f}",
                  f"{row['published_budget_db']:.1f}", f"{row['model_db']:.2f}",
                  f"{row['model_no_turbulence_db']:.2f}", f"{row['beam_radius_m']:.1f}", f"{100 * row['r0_m']:.1f}")
    console.print(t)
    console.print(f"rms model − measured = {r['rms_db']:.2f} dB. Inputs: {m['divergence_urad']:g} µrad divergence "
                  f"(measured locally), {m['pointing_jitter_urad']:g} µrad jitter, {m['rx_diameter_m']:g} m receiver, "
                  f"{m['system_loss_db']:g} dB antenna + coupling + detection (published budget), clear-night "
                  "extinction and HV turbulence at 5047 m. Nothing is fitted to the measured loss.")


def _validate_bell() -> None:
    from qeplar.presets import yin_chsh_check

    r = yin_chsh_check()
    t = Table(title="CHSH Bell tests on Micius entanglement distribution (Yin et al. 2017, 2020)")
    for col in ("Data set", "Published input", "S measured", "S = 2√2 V", "Deviation"):
        t.add_column(col, justify="right")
    for ep, v in r["consistency"].items():
        t.add_row(ep, v["input"], f"{v['measured_chsh']:.2f} ± {v['measured_err']:.2f}",
                  f"{v['predicted_chsh']:.3f}", f"{v['deviation_sigma']:+.2f} σ")
    console.print(t)
    c17 = r["consistency"]["2017"]
    console.print(f"2017: the statistical error expected from 1167 trials is ±{c17['predicted_err']:.3f} "
                  f"(published ±0.09); the on-board source fidelity 0.907 caps S at {c17['source_limit_chsh']:.2f}.")
    f = Table(title=f"2017 Delingha–Lijiang pass, forward model ({r['window_s']:.0f} s with both ≥ 10°)")
    for col in ("Background / station", "Accidental fraction", "QBER (accidentals)", "S upper bound",
                "S forward (source F)", "Implied e_d"):
        f.add_column(col, justify="right")
    for v in r["forward_2017"].values():
        f.add_row(f"{v['background_hz']:.0f} cps", f"{v['accidental_fraction']:.1%}", f"{v['qber_accidental']:.2%}",
                  f"{v['chsh_upper_bound']:.2f}", f"{v['chsh_forward']:.2f}", f"{v['implied_intrinsic_error']:.1%}")
    console.print(f)
    console.print("Accidentals from the modelled two-link loss alone allow S ≈ 2.7. Adding the source error "
                  "from the published on-board fidelity (0.907) predicts S = 2.37–2.43 against the measured "
                  "2.37 ± 0.09. No parameter is fitted to the Bell data.")


def _validate_aeronet() -> None:
    from qeplar.presets import aeronet_sky_comparison

    t = Table(title="Sky radiance: radiative transfer model vs AERONET almucantars, GSFC 2019-06-11")
    for col in ("λ (nm)", "Albedo", "Points", "Median ratio", "rms (dex)", "Within ×2",
                "Θ 6–20°", "20–60°", "60–100°", "100–180°"):
        t.add_column(col, justify="right")
    for alb in (0.0, "vegetation"):
        r = aeronet_sky_comparison(alb)
        for wl, v in r["by_wavelength"].items():
            b = v["bands"]
            t.add_row(f"{wl:.0f}", str(alb), str(v["n"]), f"{v['median_ratio']:.2f}", f"{v['rms_dex']:.3f}",
                      f"{v['within_factor_2']:.0%}", *(f"{b.get(k, float('nan')):.2f}"
                                                        for k in ("6-20", "20-60", "60-100", "100-180")))
    console.print(t)
    console.print(f"{r['n_clear_scans']} of {r['n_scans']} scans pass the AERONET symmetry cloud screen. "
                  "Inputs are only the measured AOD and Ångström exponent. The aureole (Θ < 20°) is "
                  "over-predicted by the single Henyey–Greenstein phase function.")


def _ratio_table(title: str) -> Table:
    table = Table(title=title)
    table.add_column("Quantity")
    table.add_column("Measured", justify="right")
    table.add_column("Qeplar", justify="right")
    table.add_column("Ratio", justify="right")
    return table


def _validate_micius(fitted: bool) -> None:
    from qeplar.presets import (
        MICIUS_2016_FITTED_EXTINCTION,
        MICIUS_2016_MEASURED,
        micius_2016_comparison,
        micius_measured_key_check,
    )

    alpha = MICIUS_2016_FITTED_EXTINCTION if fitted else None
    c = micius_2016_comparison(extinction_per_km=alpha)
    m = MICIUS_2016_MEASURED
    table = _ratio_table("Micius → Xinglong, 19 Dec 2016 (Liao et al., Nature 549, 43, 2017)")
    rows = [
        ("Window ≤ 1200 km (s)", m["duration_s"], c["window_s"], "{:.0f}"),
        ("Peak elevation (°)", m["max_elevation_deg"], c["max_elevation_deg"], "{:.2f}"),
        ("Minimum range (km)", m["min_range_km"], c["min_range_km"], "{:.1f}"),
        ("Diffraction loss @1200 km (dB) *", m["diffraction_loss_1200km_db"], c["geometric_loss_1200km_db"], "{:.1f}"),
        ("Detections" + (" *" if fitted else ""), m["detections"], c["detections"], "{:.3g}"),
        ("Sifted bits", m["sifted_bits"], c["sifted_bits"], "{:.3g}"),
        ("Sifted rate @645 km (bit/s)", m["sifted_rate_at_645km_bps"], c["sifted_rate_645_bps"], "{:.3g}"),
        ("Sifted rate @1200 km (bit/s)", m["sifted_rate_at_1200km_bps"], c["sifted_rate_1200_bps"], "{:.3g}"),
        ("QBER", m["mean_qber"], c["qber"], "{:.2%}"),
        ("Secure key (bits, ε=1e-9)", m["secure_bits"], c["finite_key_bits"], "{:.3g}"),
    ]
    for name, meas, model, fmt in rows:
        table.add_row(name, fmt.format(meas), fmt.format(model), f"{model / meas:.2f}")
    console.print(table)
    k = micius_measured_key_check()
    console.print(
        f"Measured decoy statistics (ED Table 4) → Qeplar estimators: finite-key "
        f"{k['finite_key_bits']:,.0f} ≤ published {k['published_key_bits']:,.0f} ≤ asymptotic "
        f"{k['asymptotic_key_bits']:,.0f} bits"
    )
    ext = (f"fitted α = {alpha:.4f} /km to the detection total" if alpha
           else "clear-night default (no fitted parameter)")
    console.print(
        f"[dim]Rows marked * are calibrations, not predictions. Extinction: {ext}. "
        "Orbit: Space-Track TLE, epoch 2016-12-19 13:39 UTC. Secure key: Lim et al. (2014), "
        f"X basis only; asymptotic GLLP gives {c['asymptotic_key_bits']:.3g} bits.[/dim]"
    )


def _validate_micius_campaign(fitted: bool) -> None:
    from qeplar.presets import (
        MICIUS_2016_FITTED_EXTINCTION,
        campaign_summary,
        micius_campaign_comparison,
    )

    rows = micius_campaign_comparison(MICIUS_2016_FITTED_EXTINCTION if fitted else None)
    table = Table(title="Micius campaign, Liao et al. 2017 Extended Data Table 2 (23 orbits)")
    for col in ("Date", "El° pub/model", "Range km pub/model", "Peak kbps pub/model",
                "Mean kbps pub/model"):
        table.add_column(col, justify="right")
    for r in rows:
        if r["matched"]:
            table.add_row(
                r["date"], f"{r['max_elevation_deg']:.2f} / {r['model_max_elevation_deg']:.2f}",
                f"{r['min_range_km']:.1f} / {r['model_min_range_km']:.1f}",
                f"{r['peak_sifted_kbps']:.1f} / {r['model_peak_sifted_kbps']:.1f}",
                f"{r['mean_sifted_kbps']:.1f} / {r['model_mean_sifted_kbps']:.1f}",
            )
        else:
            table.add_row(r["date"], f"{r['max_elevation_deg']:.2f} / —",
                          f"{r['min_range_km']:.1f} / —", f"{r['peak_sifted_kbps']:.1f} / —",
                          f"{r['mean_sifted_kbps']:.1f} / —", style="dim")
    console.print(table)
    s = campaign_summary(rows)
    console.print(
        f"Geometry: {s['n_matched']:.0f}/{s['n_rows']:.0f} orbits matched to a real-TLE night pass "
        f"(median |Δrange| {s['median_abs_range_err_km']:.2f} km, max {s['max_abs_range_err_km']:.1f} km, "
        f"max |Δel| {s['max_abs_elevation_err_deg']:.2f}°).\n"
        f"Peak rate (out of sample): median model/measured {s['median_peak_ratio']:.2f}, "
        f"scatter ×{s['peak_ratio_scatter_factor']:.2f}, "
        f"{s['fraction_within_factor_2']:.0%} within a factor 2."
    )
    console.print(
        "[dim]Unmatched rows have no Xinglong night pass with the published elevation and range "
        "in the Space-Track elements for that date (±1 day). Possible causes: misprints, or "
        "another receiving site. Rates use the 19 Dec fit, so night-to-night weather "
        "and alignment changes appear as scatter.[/dim]"
    )


def _validate_sota() -> None:
    from qeplar.presets import SOTA_2016_MEASURED, sota_2016_comparison

    c = sota_2016_comparison()
    m = SOTA_2016_MEASURED
    table = _ratio_table("SOCRATES/SOTA → NICT Koganei, 5 Aug 2016 (Takenaka et al., Nat. Photon. 11, 502, 2017)")
    rows = [
        ("Minimum range (km)", m["min_range_km"], c["min_range_km"], "{:.1f}"),
        ("Range @22:59:00 JST (km)", m["range_at_225900_km"], c["range_at_225900_km"], "{:.1f}"),
        ("Clock Doppler @22:59:00 (Hz)", m["clock_doppler_hz_225900"], c["clock_doppler_hz"], "{:+.1f}"),
        ("Clock drift @22:59:00 (Hz/s)", m["clock_drift_hz_s_225900"], c["clock_drift_hz_s"], "{:+.2f}"),
        ("Space loss Tx2 (dB)", m["coupling_loss_db"]["Tx2"], c["coupling_loss_tophat_db_Tx2"], "{:.1f}"),
        ("Space loss Tx3 (dB)", m["coupling_loss_db"]["Tx3"], c["coupling_loss_tophat_db_Tx3"], "{:.1f}"),
    ]
    for name, meas, model, fmt in rows:
        table.add_row(name, fmt.format(meas), fmt.format(model), f"{model / meas:.2f}")
    console.print(table)
    console.print(
        f"Closest approach: Qeplar − published = {c['tca_offset_s']:+.1f} s "
        f"(peak elevation {c['max_elevation_deg']:.1f}°). Gaussian-beam space loss "
        f"(Qeplar default): Tx2 {c['coupling_loss_gaussian_db_Tx2']:.1f} dB, "
        f"Tx3 {c['coupling_loss_gaussian_db_Tx3']:.1f} dB."
    )
    console.print(
        "[dim]Orbit: Space-Track TLE for NORAD 39768, epoch 2016-08-05 00:53 UTC, so ~13 h of "
        "propagation. The measured Doppler includes the SOTA oscillator offset; drift is "
        "measured over a 1 s window. Space loss uses the paper's convention (uniform cone, "
        "full angle = FWHM). Count rates are not compared because tracking dominated them.[/dim]"
    )


def _validate_yin2020() -> None:
    from qeplar.presets import (
        yin2017_coincidence_check,
        yin2020_single_link_comparison,
        yin2020_two_link_check,
    )

    s = yin2020_single_link_comparison()
    table = Table(title="Micius → Delingha single-link attenuation (Yin et al., Nature 582, 501, 2020, ED Fig. 3)")
    table.add_column("Range (km)", justify="right")
    for ep in ("previous", "current"):
        table.add_column(f"{ep} meas/model (dB)", justify="right")
    for i, x in enumerate(s["current"]["range_km"]):
        table.add_row(f"{x:.0f}", *(f"{s[ep]['measured_db'][i]:.2f} / {s[ep]['model_db'][i]:.2f}"
                                     for ep in ("previous", "current")))
    table.add_row("rms (dB)", *(f"{s[ep]['rms_db']:.2f}" for ep in ("previous", "current")), style="bold")
    table.add_row("slope dB/100 km", *(f"{s[ep]['measured_slope_db_per_100km']:.2f} / "
                                      f"{s[ep]['model_slope_db_per_100km']:.2f}"
                                      for ep in ("previous", "current")))
    table.add_row("offset (dB) *", *(f"{s[ep]['offset_db']:.2f}" for ep in ("previous", "current")))
    console.print(table)
    imp = s["improvement"]
    console.print(
        f"Upgrade 2016 → 2018: measured {imp['measured_mean_db']:.2f} dB; geometry/atmosphere "
        f"change in the model {imp['model_geometry_db']:+.2f} dB, so the improvement is hardware "
        "(as the paper states)."
    )
    t = yin2020_two_link_check()
    tl = _ratio_table("Delingha–Nanshan two-link attenuation, Fig. 2 geometry (out of sample)")
    for name, key, fmt in (("Start of 287 s window (dB)", "start_db", "{:.1f}"),
                           ("Minimum (dB)", "min_db", "{:.1f}"),
                           ("End of window (dB)", "end_db", "{:.1f}"),
                           ("Time of minimum (s)", "t_min_s", "{:.0f}")):
        meas, model = t[f"measured_{key}"], t[f"model_{key}"]
        tl.add_row(name, fmt.format(meas), fmt.format(model), f"{model / meas:.2f}")
    console.print(tl)
    c = yin2017_coincidence_check()
    tc = _ratio_table("Delingha–Lijiang entanglement pass (Yin et al., Science 356, 1140, 2017), 2016-11-25")
    rows = [
        ("Window, both ≥ 10° (s)", 275.0, c["window_s"], "{:.0f}"),
        ("Delingha range min (km)", 545.0, c["delingha_min_range_km"], "{:.0f}"),
        ("Delingha range max (km)", 1680.0, c["delingha_max_range_km"], "{:.0f}"),
        ("Lijiang range min (km)", 560.0, c["lijiang_min_range_km"], "{:.0f}"),
        ("Lijiang range max (km)", 1700.0, c["lijiang_max_range_km"], "{:.0f}"),
        ("Two-link attenuation min (dB)", c["measured_min_attenuation_db"], c["model_min_attenuation_db"], "{:.1f}"),
        ("Two-link attenuation max (dB)", c["measured_max_attenuation_db"], c["model_max_attenuation_db"], "{:.1f}"),
        ("Coincidence rate (Hz)", c["measured_coincidence_rate_hz"], c["model_coincidence_rate_hz"], "{:.2f}"),
    ]
    for name, meas, model, fmt in rows:
        tc.add_row(name, fmt.format(meas), fmt.format(model), f"{model / meas:.2f}")
    console.print(tc)
    from qeplar.presets import yin2020_finite_key_check

    fk = yin2020_finite_key_check()
    pub = fk["published"]
    tf = Table(title=(f"BBM92 finite key: {pub['n_sifted']:,.0f} sifted events, QBER {pub['qber']:.1%}, "
                      f"{pub['duration_s']:,.0f} s (Yin et al. 2020)"))
    for col in ("analysis", "f_EC", "ε_sec = ε_cor", "secure bits", "model/published", "zero-key QBER"):
        tf.add_column(col, justify="right")
    tf.add_row("published", "—", "—", f"{pub['secure_bits']:.0f}", "1.00", f"≈{pub['threshold_qber']:.1%}",
               style="bold")
    for r in fk["grid"]:
        tf.add_row("Qeplar (symmetric TLGR)", f"{r['f_ec']:.2f}", f"{r['eps']:.0e}", f"{r['secure_bits']:.0f}",
                   f"{r['ratio']:.2f}", f"{r['threshold_qber']:.1%}")
    console.print(tf)
    console.print(
        f"Single-key-basis TLGR (f=1.0, ε=1e-10): {fk['tlgr_single_basis_bits']:.0f} bits; asymptotic "
        f"(no finite-size terms): {fk['asymptotic_bits']:.0f} bits. Forward prediction: the Fig. 2 pass gives "
        f"{fk['model_coincidence_hz']:.2f} coincidences/s, so {fk['model_n_sifted']:,.0f} sifted events in 3,100 s "
        f"(×{fk['model_n_ratio']:.2f} of published) and {fk['model_secure_bits']:.0f} secure bits."
    )
    console.print(
        "[dim]* One constant per epoch (hardware loss) is fitted to ED Fig. 3. Everything else is "
        "predicted: the range dependence (clear-night extinction, no fit), the two-link trace (2018 "
        "offset on both links) and the 2017 coincidence rate (2016 offset, 5.9 M pairs/s). Orbits: "
        "Space-Track TLEs. Fig. 2 carries no date, so a pass with the same geometry is used "
        "(it recurs every ~3 weeks). The 2017 pass is identified from its published ranges alone.[/dim]"
    )


if __name__ == "__main__":
    app()
