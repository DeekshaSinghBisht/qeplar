"""The API reference builds and covers every public module."""

import importlib.util
import sys
from pathlib import Path

import pytest

import qeplar

ROOT = Path(__file__).resolve().parents[1]


def _load_script():
    spec = importlib.util.spec_from_file_location("build_api_docs", ROOT / "scripts" / "build_api_docs.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules["build_api_docs"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_submodule_list_covers_package():
    mods = _load_script().submodules()
    assert mods[0] == "qeplar"
    for name in ("channel", "finite_key", "turbulence", "presets", "cli"):
        assert f"qeplar.{name}" in mods


def test_every_public_name_has_a_docstring():
    missing = [n for n in qeplar.__all__
               if callable(getattr(qeplar, n)) and not (getattr(qeplar, n).__doc__ or "").strip()]
    assert missing == []


def test_build_api_docs(tmp_path):
    pytest.importorskip("pdoc")
    pages = _load_script().build(tmp_path / "api")
    names = {p.relative_to(tmp_path / "api").as_posix() for p in pages}
    assert {"index.html", "qeplar.html", "qeplar/finite_key.html", "qeplar/channel.html"} <= names
    html = (tmp_path / "api" / "qeplar" / "finite_key.html").read_text(encoding="utf-8")
    assert "bbm92_symmetric_finite_key" in html
    assert qeplar.__version__ in html


def test_no_pydantic_undefined_in_docs(tmp_path):
    """Required Pydantic fields must not render as ``= PydanticUndefined``."""
    pytest.importorskip("pdoc")
    out = tmp_path / "api"
    _load_script().build(out)
    offenders = [p.name for p in out.rglob("*") if p.is_file() and "PydanticUndefined" in p.read_text(encoding="utf-8")]
    assert offenders == []
    models = (out / "qeplar" / "models.html").read_text(encoding="utf-8")
    assert "&lt;factory&gt;" in models  # SimulationConfig.start_time_utc
