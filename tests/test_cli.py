"""Tests for the Typer CLI."""

from typer.testing import CliRunner

from qeplar.cli import app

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
    assert "qeplar" in result.output.lower()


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
    from qeplar.exporters import load_pass_csv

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


# ---------------------------------------------------------------- passes / protocols


def test_passes_command(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    out = tmp_path / "passes.csv"
    result = runner.invoke(app, ["passes", "--tle", str(tle), "--station", "canberra",
                                 "--start", "2024-01-01T00:00:00Z", "--days", "1", "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert "dark" in result.output
    assert "qeplar simulate" in result.output
    lines = out.read_text().splitlines()
    assert lines[0].startswith("aos_utc,tca_utc,los_utc")
    assert len(lines) > 2


def test_passes_dark_only(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    out = tmp_path / "dark.csv"
    result = runner.invoke(app, ["passes", "--tle", str(tle), "--station", "matera",
                                 "--start", "2024-01-01T00:00:00Z", "--dark-only", "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert len(out.read_text().splitlines()) == 1  # header only: no dark Matera passes in early January


def test_passes_bad_station(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    result = runner.invoke(app, ["passes", "--tle", str(tle), "--station", "atlantis"])
    assert result.exit_code != 0


def _two_station_csvs(tmp_path, iss_tle_text):
    tle = tmp_path / "iss.tle"
    tle.write_text(iss_tle_text)
    paths = []
    for station in ("matera", "graz"):
        out = tmp_path / f"{station}.csv"
        r = runner.invoke(app, ["simulate", "--tle", str(tle), "--station", station,
                                "--start", "2024-01-01T15:07:00Z", "--duration", "720",
                                "--weather", "clear_night", "--output", str(out)])
        assert r.exit_code == 0, r.output
        paths.append(str(out))
    return paths


def test_benchmark_decoy(tmp_path, iss_tle_text):
    a, _ = _two_station_csvs(tmp_path, iss_tle_text)
    result = runner.invoke(app, ["benchmark", "-i", a, "--protocol", "decoy", "--mu", "0.6", "--nu", "0.05"])
    assert result.exit_code == 0, result.output
    assert "Decoy BB84" in result.output


def test_benchmark_decoy_bad_intensities(tmp_path, iss_tle_text):
    a, _ = _two_station_csvs(tmp_path, iss_tle_text)
    result = runner.invoke(app, ["benchmark", "-i", a, "--protocol", "decoy", "--mu", "0.1", "--nu", "0.2"])
    assert result.exit_code != 0


def test_benchmark_bbm92(tmp_path, iss_tle_text):
    a, b = _two_station_csvs(tmp_path, iss_tle_text)
    result = runner.invoke(app, ["benchmark", "-i", a, "--input-b", b, "--protocol", "bbm92"])
    assert result.exit_code == 0, result.output
    assert "BBM92" in result.output
    assert "Common visibility" in result.output


def test_benchmark_bbm92_needs_second_csv(tmp_path, iss_tle_text):
    a, _ = _two_station_csvs(tmp_path, iss_tle_text)
    result = runner.invoke(app, ["benchmark", "-i", a, "--protocol", "bbm92"])
    assert result.exit_code != 0


def test_benchmark_fading_only_bb84(tmp_path, iss_tle_text):
    a, _ = _two_station_csvs(tmp_path, iss_tle_text)
    result = runner.invoke(app, ["benchmark", "-i", a, "--protocol", "decoy", "--fading"])
    assert result.exit_code != 0
