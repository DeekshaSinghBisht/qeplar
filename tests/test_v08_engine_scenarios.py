"""v0.8: PassArrays, spectral extinction, detector presets and scenario files."""

from __future__ import annotations

import itertools
import json
import sys
from datetime import datetime, timezone

import numpy as np
import pytest
from typer.testing import CliRunner

from orbitq import (
    DETECTOR_PRESETS,
    PassArrays,
    detector_preset,
    extinction_at_wavelength,
    get_builtin_station,
    load_scenario,
    run_scenario,
    simulate_pass,
    simulate_pass_arrays,
    walker_from_spec,
)
from orbitq.cli import app

L1 = "1 25544U 98067A   24001.50000000  .00016717  00000-0  10270-3 0  9000"
L2 = "2 25544  51.6400 208.9163 0006703  69.9862  25.2906 15.49560532    10"
T0 = datetime(2024, 1, 1, 15, 7, tzinfo=timezone.utc)
MATERA = get_builtin_station("matera")


@pytest.fixture(scope="module")
def arrays() -> PassArrays:
    return simulate_pass_arrays((L1, L2), MATERA, duration_s=600, step_s=10, start_time_utc=T0, min_elevation_deg=10)


class TestPassArrays:
    def test_matches_list_output(self, arrays: PassArrays) -> None:
        res = simulate_pass((L1, L2), MATERA, duration_s=600, step_s=10, start_time_utc=T0, min_elevation_deg=10)
        assert len(res) == len(arrays) > 10
        np.testing.assert_allclose([r.transmittance_eta for r in res], arrays.transmittance_eta, rtol=1e-12)
        np.testing.assert_allclose([r.elevation_deg for r in res], arrays.elevation_deg, rtol=1e-12)
        assert [r.time_utc for r in res] == list(arrays.times)

    def test_round_trip(self, arrays: PassArrays) -> None:
        back = PassArrays.from_results(arrays.to_results())
        np.testing.assert_allclose(back.background_rate_hz, arrays.background_rate_hz)
        assert back.times == arrays.times
        assert back.step_s == pytest.approx(10.0)

    def test_to_dict_and_dataframe(self, arrays: PassArrays) -> None:
        d = arrays.to_dict()
        assert "transmittance_eta" in d and len(d["transmittance_eta"]) == len(arrays)
        pd = pytest.importorskip("pandas")
        df = arrays.to_dataframe()
        assert isinstance(df, pd.DataFrame)
        assert len(df) == len(arrays)
        np.testing.assert_allclose(df["elevation_deg"].to_numpy(), arrays.elevation_deg)

    def test_empty(self) -> None:
        e = PassArrays.empty(T0)
        assert len(e) == 0
        assert e.to_results() == []


class TestWavelength:
    def test_identity_at_810(self) -> None:
        assert extinction_at_wavelength(0.02, 810.0) == pytest.approx(0.02)

    @pytest.mark.parametrize("ext", [0.02, 0.03, 0.15])
    def test_monotonic(self, ext: float) -> None:
        vals = [extinction_at_wavelength(ext, w) for w in (650, 810, 1064, 1550)]
        assert all(a > b for a, b in itertools.pairwise(vals))
        assert vals[-1] / vals[1] == pytest.approx((810 / 1550) ** 1.3, rel=0.25)

    def test_invalid(self) -> None:
        with pytest.raises(ValueError):
            extinction_at_wavelength(0.02, 0.0)

    def test_default_off_reproduces(self) -> None:
        a = simulate_pass_arrays((L1, L2), MATERA, duration_s=200, step_s=20, start_time_utc=T0, wavelength_nm=1550)
        b = simulate_pass_arrays((L1, L2), MATERA, duration_s=200, step_s=20, start_time_utc=T0, wavelength_nm=1550,
                                 spectral_extinction=False)
        np.testing.assert_array_equal(a.transmittance_eta, b.transmittance_eta)

    def test_spectral_extinction_improves_1550(self) -> None:
        kw = {"duration_s": 300, "step_s": 20, "start_time_utc": T0, "wavelength_nm": 1550.0}
        a = simulate_pass_arrays((L1, L2), MATERA, **kw)
        b = simulate_pass_arrays((L1, L2), MATERA, spectral_extinction=True, **kw)
        assert np.all(b.atmospheric_transmittance >= a.atmospheric_transmittance)
        assert np.any(b.atmospheric_transmittance > a.atmospheric_transmittance)

    def test_detector_presets(self) -> None:
        assert set(DETECTOR_PRESETS) >= {"si_spad", "ingaas_spad", "snspd"}
        d = detector_preset("SNSPD")
        d["efficiency"] = 0.0  # a copy
        assert DETECTOR_PRESETS["snspd"]["efficiency"] == pytest.approx(0.85)
        with pytest.raises(KeyError):
            detector_preset("pmt")


SIM_TOML = f"""
[scenario]
kind = "simulate"
name = "test pass"

[satellite]
tle = ["{L1}", "{L2}"]

[station]
name = "matera"

[simulation]
start = "2024-01-01T15:07:00Z"
duration_s = 300
step_s = 10
weather = "clear_night"

[protocol]
name = "decoy"

[output]
csv = "out/pass.csv"
json = "out/summary.json"
"""


class TestScenario:
    def test_toml_simulate(self, tmp_path) -> None:
        f = tmp_path / "s.toml"
        f.write_text(SIM_TOML)
        s = run_scenario(f)
        assert s["kind"] == "simulate" and s["steps"] > 0
        assert s["key_bits"] > 0
        assert (tmp_path / "out" / "pass.csv").exists()
        saved = json.loads((tmp_path / "out" / "summary.json").read_text())
        assert saved["key_bits"] == pytest.approx(s["key_bits"])

    def test_matches_direct_call(self, tmp_path) -> None:
        from orbitq.uncertainty import pass_key_from_arrays

        f = tmp_path / "s.toml"
        f.write_text(SIM_TOML)
        s = run_scenario(f)
        arr = simulate_pass_arrays((L1, L2), MATERA, duration_s=300, step_s=10, start_time_utc=T0)
        assert s["key_bits"] == pytest.approx(pass_key_from_arrays(arr, "decoy"))

    def test_json_and_dict(self, tmp_path) -> None:
        data = load_scenario(_write(tmp_path / "s.toml", SIM_TOML))
        data.pop("output")
        (tmp_path / "s.json").write_text(json.dumps(data))
        a = run_scenario(tmp_path / "s.json")
        b = run_scenario(data)
        assert a["key_bits"] == pytest.approx(b["key_bits"])

    def test_yaml_plan(self, tmp_path) -> None:
        pytest.importorskip("yaml")
        f = tmp_path / "p.yaml"
        f.write_text("scenario: {kind: plan, name: t}\n"
                     "constellation: {walker: '4/2/1@550', start: '2025-03-10T12:00:00Z', stations: [matera, graz]}\n"
                     "planning: {days: 0.5, relay: [matera, graz]}\n")
        s = run_scenario(f)
        assert s["satellites"] == 4 and s["scheduled"] <= s["contacts"]
        assert 0.0 <= s["relay_key_bits"] <= s["total_key_bits"]

    def test_cv_protocol(self, tmp_path) -> None:
        f = tmp_path / "cv.toml"
        f.write_text(SIM_TOML.replace('name = "decoy"', 'name = "cv"\nv_a = 4.0'))
        s = run_scenario(f)
        assert s["protocol"] == "cv" and s["key_bits"] >= 0 and 0 <= s["positive_fraction"] <= 1

    def test_bad_kind_and_format(self, tmp_path) -> None:
        with pytest.raises(ValueError, match="kind"):
            run_scenario({"scenario": {"kind": "teleport"}})
        f = tmp_path / "s.ini"
        f.write_text("x")
        with pytest.raises(ValueError, match="format"):
            load_scenario(f)

    def test_cli_run(self, tmp_path) -> None:
        f = tmp_path / "s.toml"
        f.write_text(SIM_TOML)
        r = CliRunner().invoke(app, ["run", str(f), "--json"])
        assert r.exit_code == 0, r.output
        assert json.loads(r.output)["kind"] == "simulate"
        r = CliRunner().invoke(app, ["run", str(tmp_path / "missing.toml")])
        assert r.exit_code != 0

    @pytest.mark.parametrize("name", ["matera_pass.toml", "campaign.yaml", "uplink_ngari.toml",
                                      "cv_1550_daylight.toml"])
    def test_bundled_examples_parse(self, name: str) -> None:
        from pathlib import Path

        if name.endswith(".yaml"):
            pytest.importorskip("yaml")
        p = Path(__file__).resolve().parents[1] / "examples" / "scenarios" / name
        d = load_scenario(p)
        assert d["scenario"]["kind"] in ("simulate", "plan", "uplink")


def _write(p, text):
    p.write_text(text)
    return p


def test_walker_from_spec() -> None:
    sats = walker_from_spec("6/3/1@500", T0)
    assert len(sats) == 6
    sats = walker_from_spec("4/2/0@550:53", T0)
    assert len(sats) == 4
    with pytest.raises(ValueError, match="Walker"):
        walker_from_spec("bad", T0)


def test_tomli_available_on_old_python() -> None:
    if sys.version_info < (3, 11):
        import tomli  # noqa: F401


class TestScenarioKinds:
    def test_uplink_and_isl(self, tmp_path) -> None:
        up = run_scenario({
            "scenario": {"kind": "uplink"}, "satellite": {"historical": "micius_2016-12-19"},
            "station": "ngari", "simulation": {"start": "2016-12-19T18:26:00Z", "duration_s": 300, "step_s": 20,
                                               "source_rate_hz": 1e9, "background_rate_hz": 100},
            "protocol": {"name": "bb84"},
        })
        assert up["steps"] > 0 and 40 < up["min_loss_db"] < 55
        sats = walker_from_spec("12/1/0@550:53", T0)
        isl = run_scenario({
            "scenario": {"kind": "isl"},
            "satellites": {"a": {"tle": list(sats[0].tle)}, "b": {"tle": list(sats[1].tle)}},
            "link": {"start": "2024-01-01T15:07:00Z", "duration_s": 300, "step_s": 30, "tx_diameter_m": 0.2,
                     "rx_diameter_m": 0.2},
            "output": {"json": str(tmp_path / "isl.json")},
        })
        assert isl["visible_fraction"] == 1.0 and isl["total_key_bits"] > 0
        assert (tmp_path / "isl.json").exists()

    def test_station_table_and_tle_file(self, tmp_path) -> None:
        (tmp_path / "s.tle").write_text(f"ISS\n{L1}\n{L2}\n")
        s = run_scenario({
            "_base_dir": str(tmp_path), "scenario": {"kind": "simulate"}, "satellite": {"tle_file": "s.tle"},
            "station": {"name": "Custom", "latitude_deg": 40.6486, "longitude_deg": 16.7046, "altitude_m": 537.0},
            "simulation": {"start": "2024-01-01T15:07:00", "duration_s": 300, "step_s": 20},
            "protocol": {"name": "decoy", "monte_carlo": 5, "seed": 2},
        })
        assert s["station"] == "Custom" and s["monte_carlo"]["samples"] == 5
        with pytest.raises(ValueError, match="satellite"):
            run_scenario({"scenario": {"kind": "simulate"}, "satellite": {}})
        with pytest.raises(TypeError):
            run_scenario({"scenario": {"kind": "simulate"}, "satellite": {"tle": [L1, L2]}, "station": 3})
        with pytest.raises(ValueError, match="constellation"):
            run_scenario({"scenario": {"kind": "plan"}, "constellation": {"start": "2025-01-01T00:00:00Z"}})


class TestNewCommands:
    def test_uplink_and_isl_cli(self, tmp_path) -> None:
        from orbitq.presets import historical_tle

        l1, l2 = historical_tle("micius_2016-12-19")
        f = tmp_path / "m.tle"
        f.write_text(f"MICIUS\n{l1}\n{l2}\n")
        r = CliRunner().invoke(app, ["uplink", "-t", str(f), "--start", "2016-12-19T18:26:00", "--duration", "300",
                                     "--step", "20", "-o", str(tmp_path / "u.csv")])
        assert r.exit_code == 0, r.output
        assert "Uplink Ngari" in r.output and (tmp_path / "u.csv").exists()
        sats = walker_from_spec("12/1/0@550:53", T0)
        fa, fb = tmp_path / "a.tle", tmp_path / "b.tle"
        fa.write_text("A\n" + "\n".join(sats[0].tle) + "\n")
        fb.write_text("B\n" + "\n".join(sats[1].tle) + "\n")
        r = CliRunner().invoke(app, ["isl", "--tle-a", str(fa), "--tle-b", str(fb), "--start",
                                     "2024-01-01T15:07:00", "--duration", "300", "--aperture", "0.2"])
        assert r.exit_code == 0, r.output
        assert "line of sight clear 100%" in r.output

    def test_plan_clouds_relay_cli(self) -> None:
        r = CliRunner().invoke(app, ["plan", "--walker", "4/2/1@550", "--stations", "matera,graz", "--start",
                                     "2025-03-10T12:00:00", "--days", "0.5", "--clouds", "expected",
                                     "--relay", "matera,graz", "--schedule", "greedy"])
        assert r.exit_code == 0, r.output
        assert "Trusted-relay key" in r.output and "climatological" in r.output
        r = CliRunner().invoke(app, ["plan", "--walker", "4/2/1@550", "--clouds", "rain"])
        assert r.exit_code != 0


class TestCliExtras:
    """validate uplink, simulate --spectral, benchmark --protocol cv, and the helper scripts."""

    def test_validate_uplink(self) -> None:
        r = CliRunner().invoke(app, ["validate", "uplink"])
        assert r.exit_code == 0, r.output
        assert "Ren et al." in r.output and "rms model − measured = 0.30 dB" in r.output

    def test_spectral_simulate_and_cv_benchmark(self, tmp_path) -> None:
        tle = tmp_path / "iss.tle"
        tle.write_text(f"ISS\n{L1}\n{L2}\n")
        out = tmp_path / "cv.csv"
        base = ["simulate", "-t", str(tle), "--start", "2024-01-01T15:07:00Z", "--duration", "600", "--step", "10",
                "--wavelength", "1550", "--min-elevation", "10", "--receiver-coupling", "smf"]
        r = CliRunner().invoke(app, [*base, "-o", str(tmp_path / "plain.csv")])
        assert r.exit_code == 0, r.output
        r = CliRunner().invoke(app, [*base, "--spectral", "-o", str(out)])
        assert r.exit_code == 0, r.output
        from orbitq import load_pass_csv

        plain, spec = load_pass_csv(tmp_path / "plain.csv"), load_pass_csv(out)
        # less extinction at 1550 nm than the 810 nm reference
        assert all(b.transmittance_eta > a.transmittance_eta for a, b in zip(plain, spec))
        r = CliRunner().invoke(app, ["benchmark", "-i", str(out), "--protocol", "cv"])
        assert r.exit_code == 0, r.output
        assert "GG02 CV-QKD (homodyne)" in r.output and "PLOB bound" in r.output
        r = CliRunner().invoke(app, ["benchmark", "-i", str(out), "--protocol", "cv", "--cv-detection", "x"])
        assert r.exit_code != 0
        r = CliRunner().invoke(app, ["benchmark", "-i", str(out), "--protocol", "cv", "--distance", "1"])
        assert r.exit_code == 0 and "CV key is zero" in r.output

    def test_coverage_badge_script(self, tmp_path) -> None:
        import importlib.util
        from pathlib import Path

        script = Path(__file__).resolve().parents[1] / "scripts" / "coverage_badge.py"
        spec = importlib.util.spec_from_file_location("coverage_badge", script)
        assert spec is not None and spec.loader is not None
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        assert mod.colour(96) == "#4c1" and mod.colour(10) == "#e05d44"
        xml = tmp_path / "coverage.xml"
        xml.write_text('<coverage line-rate="0.9" branch-rate="0.8" lines-valid="100" lines-covered="90" '
                       'branches-valid="50" branches-covered="40"></coverage>')
        argv = sys.argv
        try:
            sys.argv = ["coverage_badge.py", str(xml), "-o", str(tmp_path / "b")]
            mod.main()
        finally:
            sys.argv = argv
        data = json.loads((tmp_path / "b" / "coverage.json").read_text())
        assert data["message"] == "87%"  # (90 + 40) / 150
        assert "coverage: 87%" in (tmp_path / "b" / "coverage.svg").read_text()


def test_run_reports_missing_yaml_cleanly(tmp_path, monkeypatch) -> None:
    import builtins

    real_import = builtins.__import__

    def fake_import(name, *args, **kwargs):  # type: ignore[no-untyped-def]
        if name == "yaml":
            raise ImportError("no yaml")
        return real_import(name, *args, **kwargs)

    f = tmp_path / "s.yaml"
    f.write_text("scenario:\n  kind: plan\n")
    monkeypatch.setattr(builtins, "__import__", fake_import)
    r = CliRunner().invoke(app, ["run", str(f)])
    assert r.exit_code == 2
    assert "orbitq[yaml]" in r.output
