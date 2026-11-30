"""Tests for the Typer CLI."""

from typer.testing import CliRunner

from orbitq.cli import app

runner = CliRunner()


def test_help():
    result = runner.invoke(app, ["--help"])
    assert result.exit_code == 0
    assert "simulate" in result.output
    assert "export" in result.output
    assert "benchmark" in result.output


def test_version():
    result = runner.invoke(app, ["--version"])
    assert result.exit_code == 0
    assert "orbitq" in result.output.lower()


def test_stations():
    result = runner.invoke(app, ["stations"])
    assert result.exit_code == 0
    assert "Matera" in result.output


def test_simulate_missing_tle():
    result = runner.invoke(app, ["simulate", "--tle", "/nonexistent.tle"])
    assert result.exit_code != 0


def test_simulate_bad_station(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    result = runner.invoke(app, ["simulate", "--tle", str(tle), "--station", "atlantis"])
    assert result.exit_code != 0


def test_simulate_bad_weather(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    result = runner.invoke(
        app, ["simulate", "--tle", str(tle), "--station", "matera", "--weather", "stormy"]
    )
    assert result.exit_code != 0


def test_end_to_end(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    csv_path = tmp_path / "pass.csv"
    r1 = runner.invoke(
        app,
        [
            "simulate", "--tle", str(tle), "--station", "matera",
            "--duration", "120", "--step", "60",
            "--start", "2024-01-01T15:10:00Z",
            "--output", str(csv_path),
        ],
    )
    assert r1.exit_code == 0, r1.output
    assert csv_path.exists()

    json_path = tmp_path / "noise.json"
    r2 = runner.invoke(app, ["export", "--input", str(csv_path), "--format", "qiskit", "--output", str(json_path)])
    assert r2.exit_code == 0, r2.output
    assert json_path.exists()

    stim_path = tmp_path / "sched.stim"
    r3 = runner.invoke(app, ["export", "--input", str(csv_path), "--format", "stim", "--output", str(stim_path)])
    assert r3.exit_code == 0, r3.output
    assert "DEPOLARIZE1" in stim_path.read_text()

    r4 = runner.invoke(app, ["benchmark", "--input", str(csv_path), "--protocol", "bb84"])
    assert r4.exit_code == 0, r4.output
    assert "SKR" in r4.output


def test_benchmark_bad_protocol(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    csv_path = tmp_path / "pass.csv"
    runner.invoke(
        app,
        ["simulate", "--tle", str(tle), "--duration", "60", "--step", "60",
         "--start", "2024-01-01T15:10:00Z", "--output", str(csv_path)],
    )
    result = runner.invoke(app, ["benchmark", "--input", str(csv_path), "--protocol", "e91"])
    assert result.exit_code != 0


def test_benchmark_distance_filter(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    csv_path = tmp_path / "pass.csv"
    r = runner.invoke(
        app,
        ["simulate", "--tle", str(tle), "--station", "matera", "--duration", "600",
         "--step", "10", "--start", "2024-01-01T15:07:00Z", "--output", str(csv_path)],
    )
    assert r.exit_code == 0, r.output
    r_all = runner.invoke(app, ["benchmark", "--input", str(csv_path)])
    r_500 = runner.invoke(app, ["benchmark", "--input", str(csv_path), "--distance", "500"])
    assert r_all.exit_code == 0 and r_500.exit_code == 0, r_500.output
    assert "usable" in r_500.output
    r_tiny = runner.invoke(app, ["benchmark", "--input", str(csv_path), "--distance", "1"])
    assert r_tiny.exit_code == 0
    assert "0/" in r_tiny.output


def test_simulate_default_drops_below_horizon(tmp_path, iss_tle_text):
    from orbitq.exporters import load_pass_csv

    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    csv_path = tmp_path / "pass.csv"
    r = runner.invoke(
        app,
        ["simulate", "--tle", str(tle), "--duration", "600", "--step", "10",
         "--start", "2024-01-01T15:07:00Z", "--output", str(csv_path)],
    )
    assert r.exit_code == 0, r.output
    rows = load_pass_csv(csv_path)
    assert rows and all(row.elevation_deg >= 0.0 for row in rows)


def test_simulate_warns_about_daylight(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    r = runner.invoke(
        app,
        ["simulate", "--tle", str(tle), "--duration", "300", "--step", "30",
         "--start", "2024-01-01T15:10:00Z", "--output", str(tmp_path / "p.csv")],
    )
    assert r.exit_code == 0, r.output
    assert "Warning" in r.output and "auto" in r.output
    r2 = runner.invoke(
        app,
        ["simulate", "--tle", str(tle), "--duration", "300", "--step", "30", "--weather", "auto",
         "--start", "2024-01-01T15:10:00Z", "--output", str(tmp_path / "p2.csv")],
    )
    assert r2.exit_code == 0, r2.output
    assert "Warning" not in r2.output


def test_benchmark_fading(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    csv_path = tmp_path / "p.csv"
    runner.invoke(app, ["simulate", "--tle", str(tle), "--duration", "300", "--step", "30",
                        "--start", "2024-01-01T15:10:00Z", "--output", str(csv_path)])
    r = runner.invoke(app, ["benchmark", "--input", str(csv_path), "--fading"])
    assert r.exit_code == 0, r.output
    assert "fading-averaged" in r.output
