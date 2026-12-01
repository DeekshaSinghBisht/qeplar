#!/usr/bin/env python
"""Build the OrbitQ API reference (static HTML) with pdoc.

Usage::

    pip install -e ".[docs]"
    python scripts/build_api_docs.py            # writes docs/api/
    python scripts/build_api_docs.py -o site/   # custom output directory

The package's ``__all__`` re-exports the public API at the top level, so
pdoc would otherwise document only ``orbitq`` itself. Each submodule is
therefore passed explicitly to get one page per module, plus a landing page
built from the package docstring.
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
    import orbitq

    return ["orbitq"] + sorted(
        f"orbitq.{m.name}" for m in pkgutil.iter_modules(orbitq.__path__) if not m.name.startswith("_")
    )


def build(output: Path) -> list[Path]:
    try:
        import pdoc
        import pdoc.render
    except ImportError as exc:  # pragma: no cover - exercised only without the docs extra
        raise SystemExit("pdoc is not installed: pip install -e '.[docs]'") from exc
    import orbitq

    if output.exists():
        shutil.rmtree(output)
    pdoc.render.configure(
        docformat="numpy",
        footer_text=f"OrbitQ {orbitq.__version__} · MIT licence",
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
