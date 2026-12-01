#!/usr/bin/env python
"""Build the Qeplar API reference (static HTML) with pdoc.

Usage::

    pip install -e ".[docs]"
    python scripts/build_api_docs.py            # writes docs/api/
    python scripts/build_api_docs.py -o site/   # custom output directory

The package's ``__all__`` re-exports the public API at the top level, so
pdoc would otherwise document only ``qeplar`` itself. Each submodule is
therefore passed explicitly to get one page per module, plus a landing page
built from the package docstring.

pdoc (≤ 16) shows required Pydantic fields as ``= PydanticUndefined``
because it copies ``FieldInfo.default`` verbatim. :func:`_patch_pydantic_defaults`
makes required fields show no default and ``default_factory`` fields show
``<factory>``.
"""

from __future__ import annotations

import argparse
import pkgutil
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def submodules() -> list[str]:
    sys.path.insert(0, str(ROOT / "src"))
    import qeplar

    return ["qeplar"] + sorted(
        f"qeplar.{m.name}" for m in pkgutil.iter_modules(qeplar.__path__) if not m.name.startswith("_")
    )


class _Factory:
    """Placeholder rendered for ``default_factory`` fields."""

    def __repr__(self) -> str:
        return "<factory>"


def _patch_pydantic_defaults() -> None:
    """Hide ``PydanticUndefined`` defaults in pdoc output (see module docstring)."""
    import inspect

    from pdoc import _pydantic

    if getattr(_pydantic.default_value, "_qeplar_patched", False):
        return

    def default_value(parent, name, obj):  # type: ignore[no-untyped-def]
        if _pydantic.is_pydantic_model(parent):
            field = parent.__pydantic_fields__.get(name)
            if field is None:
                return obj
            if field.default_factory is not None:
                return _Factory()
            if field.is_required():
                return inspect.Parameter.empty
            return field.default
        return obj

    default_value._qeplar_patched = True  # type: ignore[attr-defined]
    _pydantic.default_value = default_value


def build(output: Path) -> list[Path]:
    try:
        import pdoc
        import pdoc.render
    except ImportError as exc:  # pragma: no cover - exercised only without the docs extra
        raise SystemExit("pdoc is not installed: pip install -e '.[docs]'") from exc
    import qeplar

    _patch_pydantic_defaults()
    if output.exists():
        shutil.rmtree(output)
    pdoc.render.configure(
        docformat="numpy",
        footer_text=f"Qeplar {qeplar.__version__} · MIT licence",
        search=True,
        show_source=True,
    )
    pdoc.pdoc(*submodules(), output_directory=output)
    return sorted(output.rglob("*.html"))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("-o", "--output", type=Path, default=ROOT / "docs" / "api")
    args = ap.parse_args()
    pages = build(args.output)
    print(f"wrote {len(pages)} pages to {args.output}")


if __name__ == "__main__":
    main()
