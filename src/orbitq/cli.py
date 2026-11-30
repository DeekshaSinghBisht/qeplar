"""OrbitQ command-line interface (Typer).

Commands
--------
simulate   TLE + station → time-series CSV of quantum channel params
export     pass CSV → Qiskit NoiseModel JSON / Stim schedule
benchmark  pass CSV → BB84 secret-key-rate estimate
stations   list built-in ground stations
"""

from __future__ import annotations

from datetime import datetime, timezone
from pathlib import Path

import typer
from rich.console import Console
from rich.table import Table

from orbitq import __version__
from orbitq.channel import bb84_secret_key_rate, pass_average_skr
from orbitq.exporters import (
    export_qiskit_noise_model,
    export_stim_schedule,
    load_pass_csv,
    write_pass_csv,
)
from orbitq.models import (
    WeatherProfile,
    get_builtin_station,
    list_builtin_stations,
)
from orbitq.propagation import load_tle_file, simulate_pass

app = typer.Typer(
    name="orbitq",
    help="OrbitQ — space-quantum channel simulation (TLE → quantum noise model).",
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
    """OrbitQ CLI."""
    if version:
        typer.echo(f"orbitq {__version__}")
        raise typer.Exit()
    if ctx.invoked_subcommand is None:
        typer.echo(ctx.get_help())


@app.command()
def stations():
    """List built-in ground stations."""
    table = Table(title="OrbitQ built-in ground stations")
    table.add_column("Name")
    table.add_column("Latitude (°)")
    table.add_column("Longitude (°)")
    table.add_column("Altitude (m)")
    for s in list_builtin_stations():
        table.add_row(s.name, f"{s.latitude_deg:.2f}", f"{s.longitude_deg:.2f}", f"{s.altitude_m:.0f}")
    console.print(table)


@app.command()
def simulate(
    tle: str = typer.Option(..., "--tle", "-t", help="Path to TLE file"),
    station: str = typer.Option("matera", "--station", "-s", help="Built-in station name (see `orbitq stations`)"),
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
    if not Path(tle).exists():
        raise typer.BadParameter(f"TLE file not found: {tle}")
    line1, line2 = load_tle_file(tle)
    start_dt = _parse_start(start)
    results = simulate_pass(
        tle_lines=(line1, line2),
        station=sta,
        duration_s=duration,
        step_s=step,
        start_time_utc=start_dt,
        wavelength_nm=wavelength,
        telescope_diameter_m=telescope_diameter,
        beam_divergence_urad=beam_divergence,
        system_efficiency=system_efficiency,
        weather=w,
        min_elevation_deg=min_elevation,
    )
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
    input_csv: str = typer.Option(..., "--input", "-i", help="Input pass CSV"),
    protocol: str = typer.Option("bb84", "--protocol", help="Protocol (only bb84 supported)"),
    source_rate: float = typer.Option(1.0e8, "--source-rate", help="Source rate in Hz"),
    distance: float | None = typer.Option(
        None, "--distance", "-d", min=0.0,
        help="Maximum usable slant range in km; steps farther away are excluded",
    ),
    fading: bool = typer.Option(
        False, "--fading",
        help="Also report the SKR averaged over log-normal scintillation (per-realisation processing)",
    ),
):
    """Estimate BB84 secret-key rate over a pass CSV."""
    if protocol.lower() != "bb84":
        raise typer.BadParameter(f"Unsupported protocol {protocol!r} (only 'bb84' for now)")
    if not Path(input_csv).exists():
        raise typer.BadParameter(f"Input CSV not found: {input_csv}")
    results = load_pass_csv(input_csv)
    if distance is not None:
        n_all = len(results)
        results = [r for r in results if r.slant_range_km <= distance]
        console.print(f"Slant range ≤ {distance:g} km: {len(results)}/{n_all} steps usable")
        if not results:
            console.print("[yellow]No steps within the distance limit — SKR is zero.[/yellow]")
            raise typer.Exit(code=0)
    stats = pass_average_skr(results, source_rate_hz=source_rate)
    table = Table(title=f"BB84 benchmark ({len(results)} steps)")
    table.add_column("Metric")
    table.add_column("Value")
    table.add_row("Mean SKR (Hz)", f"{stats['mean_skr_hz']:.4g}")
    table.add_row("Max SKR (Hz)", f"{stats['max_skr_hz']:.4g}")
    table.add_row("Total key bits (pass)", f"{stats['total_key_bits']:.4g}")
    table.add_row("Fraction with SKR > 0", f"{stats['positive_fraction']:.2%}")
    if fading:
        fstats = pass_average_skr(results, source_rate_hz=source_rate, fading=True)
        table.add_row("Mean SKR, fading-averaged (Hz)", f"{fstats['mean_skr_hz']:.4g}")
        table.add_row("Total key bits, fading-averaged", f"{fstats['total_key_bits']:.4g}")
    console.print(table)
    if fading:
        console.print(
            "[dim]Fading-averaged SKR assumes each transmittance realisation is processed "
            "separately (needs η monitoring); the plain SKR is block processing.[/dim]"
        )
    # Also show per-step SKR for the best step
    best = max(results, key=lambda r: bb84_secret_key_rate(r.transmittance_eta, source_rate, r.background_rate_hz))
    console.print(
        f"Best step: {best.time_utc.isoformat()}  η={best.transmittance_eta:.3g}  "
        f"elev={best.elevation_deg:.1f}°  R_bg={best.background_rate_hz:.3g} Hz"
    )


if __name__ == "__main__":
    app()
