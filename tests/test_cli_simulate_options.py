"""Each physics option of ``qeplar simulate`` must reach the CSV in the expected direction."""

import csv

import pytest
from typer.testing import CliRunner

from qeplar.cli import app
from qeplar.presets import micius_2016_tle

BASE = ["--station", "xinglong", "--start", "2016-12-19T16:50:00Z", "--duration", "240",
        "--step", "30", "--min-elevation", "20"]


@pytest.fixture(scope="module")
def tle_file(tmp_path_factory):
    p = tmp_path_factory.mktemp("tle") / "micius.tle"
    p.write_text("MICIUS\n" + "\n".join(micius_2016_tle()) + "\n")
    return p


def _run(tle_file, tmp_path, name, *extra):
    out = tmp_path / f"{name}.csv"
    res = CliRunner().invoke(app, ["simulate", "--tle", str(tle_file), "-o", str(out), *BASE, *extra])
    assert res.exit_code == 0, res.output
    with out.open() as fh:
        rows = list(csv.DictReader(fh))
    assert rows, "no rows written"
    return rows


def _col(rows, key):
    return [float(r[key]) for r in rows]


@pytest.fixture(scope="module")
def baseline(tle_file, tmp_path_factory):
    return _run(tle_file, tmp_path_factory.mktemp("b"), "base", "--weather", "auto")


def test_pointing_jitter_reduces_eta(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "jit", "--weather", "auto", "--pointing-jitter", "3")
    assert all(a < b for a, b in zip(_col(rows, "transmittance_eta"), _col(baseline, "transmittance_eta")))


def test_extinction_override(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "ext", "--weather", "auto", "--extinction", "0.3")
    assert all(a < b for a, b in zip(_col(rows, "atmospheric_transmittance"),
                                      _col(baseline, "atmospheric_transmittance")))
    assert _col(rows, "geometric_transmittance") == pytest.approx(_col(baseline, "geometric_transmittance"))


def test_no_moon_lowers_background(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "nomoon", "--weather", "auto", "--no-moon")
    assert all(a < b for a, b in zip(_col(rows, "background_rate_hz"), _col(baseline, "background_rate_hz")))


def test_point_receiver_raises_scintillation(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "pt", "--weather", "auto", "--point-receiver")
    assert all(a > b for a, b in zip(_col(rows, "scintillation_index"), _col(baseline, "scintillation_index")))


def test_bigger_telescope_collects_more(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "tel", "--weather", "auto", "--telescope-diameter", "1.5")
    ratio = [a / b for a, b in zip(_col(rows, "geometric_transmittance"),
                                   _col(baseline, "geometric_transmittance"))]
    assert all(1.5 < r < 2.3 for r in ratio)  # ~D² in the far field


def test_system_efficiency_linear(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "eff", "--weather", "auto", "--system-efficiency", "0.25")
    for a, b in zip(_col(rows, "transmittance_eta"), _col(baseline, "transmittance_eta")):
        assert a == pytest.approx(0.5 * b, rel=1e-9)


def test_wavelength_changes_doppler(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "wl", "--weather", "auto", "--wavelength", "1550")
    for a, b in zip(_col(rows, "doppler_khz"), _col(baseline, "doppler_khz")):
        assert a == pytest.approx(b * 810 / 1550, rel=1e-6)


def test_min_elevation_filters(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "el", "--weather", "auto", "--min-elevation", "40")
    assert 0 < len(rows) < len(baseline)
    assert min(_col(rows, "elevation_deg")) >= 40


def test_negative_jitter_rejected(tle_file, tmp_path):
    res = CliRunner().invoke(app, ["simulate", "--tle", str(tle_file), "-o", str(tmp_path / "x.csv"),
                                   *BASE, "--pointing-jitter", "-1"])
    assert res.exit_code != 0


def test_unknown_station_rejected(tle_file, tmp_path):
    res = CliRunner().invoke(app, ["simulate", "--tle", str(tle_file), "-o", str(tmp_path / "x.csv"),
                                   "--station", "atlantis"])
    assert res.exit_code != 0


def test_field_stop_coupling_reaches_csv(tle_file, tmp_path, baseline):
    rows = _run(tle_file, tmp_path, "fs", "--weather", "auto", "--receiver-coupling", "field_stop",
                "--fov", "20")
    c = _col(rows, "coupling_efficiency")
    assert all(0.5 < x < 1.0 for x in c)
    assert _col(rows, "transmittance_eta") == pytest.approx(
        [b * x for b, x in zip(_col(baseline, "transmittance_eta"), c)], rel=1e-6)
    assert all(x == 1.0 for x in _col(baseline, "coupling_efficiency"))


def test_rx_jitter_lowers_coupling(tle_file, tmp_path):
    a = _run(tle_file, tmp_path, "fs1", "--receiver-coupling", "field_stop", "--fov", "20")
    b = _run(tle_file, tmp_path, "fs2", "--receiver-coupling", "field_stop", "--fov", "20",
             "--rx-jitter", "3")
    assert all(y < x for x, y in zip(_col(a, "coupling_efficiency"), _col(b, "coupling_efficiency")))


def test_bad_receiver_coupling_rejected(tle_file, tmp_path):
    res = CliRunner().invoke(app, ["simulate", "--tle", str(tle_file), "-o", str(tmp_path / "x.csv"),
                                   *BASE, "--receiver-coupling", "pinhole"])
    assert res.exit_code != 0
