"""The API reference builds and covers every public module."""

import importlib.util
import sys
from pathlib import Path

import pytest

import orbitq

ROOT = Path(__file__).resolve().parents[1]


def _load_script():
    spec = importlib.util.spec_from_file_location("build_api_docs", ROOT / "scripts" / "build_api_docs.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["build_api_docs"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_submodule_list_covers_package():
    mods = _load_script().submodules()
    assert mods[0] == "orbitq"
    for name in ("channel", "finite_key", "turbulence", "presets", "cli"):
        assert f"orbitq.{name}" in mods


def test_every_public_name_has_a_docstring():
    missing = [n for n in orbitq.__all__
               if callable(getattr(orbitq, n)) and not (getattr(orbitq, n).__doc__ or "").strip()]
    assert missing == []


def test_build_api_docs(tmp_path):
    pytest.importorskip("pdoc")
    pages = _load_script().build(tmp_path / "api")
    names = {p.relative_to(tmp_path / "api").as_posix() for p in pages}
    assert {"index.html", "orbitq.html", "orbitq/finite_key.html", "orbitq/channel.html"} <= names
    html = (tmp_path / "api" / "orbitq" / "finite_key.html").read_text(encoding="utf-8")
    assert "bbm92_symmetric_finite_key" in html
    assert orbitq.__version__ in html


def test_no_pydantic_undefined_in_docs(tmp_path):
    """Required Pydantic fields must not render as ``= PydanticUndefined``."""
    pytest.importorskip("pdoc")
    out = tmp_path / "api"
    _load_script().build(out)
    offenders = [p.name for p in out.rglob("*") if p.is_file() and "PydanticUndefined" in p.read_text(encoding="utf-8")]
    assert offenders == []
    models = (out / "orbitq" / "models.html").read_text(encoding="utf-8")
    assert "&lt;factory&gt;" in models  # SimulationConfig.start_time_utc
