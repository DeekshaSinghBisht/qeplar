#!/usr/bin/env python
"""Write a coverage badge (self-contained SVG plus a shields.io endpoint JSON) from ``coverage.xml``.

Usage::

    pytest --cov=qeplar --cov-report=xml
    python scripts/coverage_badge.py coverage.xml -o docs/badges

No network access or third-party service is needed: the SVG is drawn here,
and the JSON can feed ``https://img.shields.io/endpoint?url=...`` once the
docs site is published.
"""

from __future__ import annotations

import argparse
import json
import xml.etree.ElementTree as ET
from pathlib import Path


def colour(pct: float) -> str:
    for limit, c in ((95, "#4c1"), (90, "#97ca00"), (80, "#a4a61d"), (70, "#dfb317"), (60, "#fe7d37")):
        if pct >= limit:
            return c
    return "#e05d44"


def svg(pct: float) -> str:
    text = f"{pct:.0f}%"
    c = colour(pct)
    return f"""<svg xmlns="http://www.w3.org/2000/svg" width="104" height="20" role="img" aria-label="coverage: {text}">
<title>coverage: {text}</title>
<linearGradient id="s" x2="0" y2="100%"><stop offset="0" stop-color="#bbb" stop-opacity=".1"/><stop offset="1" stop-opacity=".1"/></linearGradient>
<clipPath id="r"><rect width="104" height="20" rx="3" fill="#fff"/></clipPath>
<g clip-path="url(#r)"><rect width="61" height="20" fill="#555"/><rect x="61" width="43" height="20" fill="{c}"/><rect width="104" height="20" fill="url(#s)"/></g>
<g fill="#fff" text-anchor="middle" font-family="Verdana,Geneva,DejaVu Sans,sans-serif" font-size="11">
<text x="30.5" y="15" fill="#010101" fill-opacity=".3">coverage</text><text x="30.5" y="14">coverage</text>
<text x="81.5" y="15" fill="#010101" fill-opacity=".3">{text}</text><text x="81.5" y="14">{text}</text></g>
</svg>
"""


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("xml", type=Path, nargs="?", default=Path("coverage.xml"))
    ap.add_argument("-o", "--output", type=Path, default=Path("docs/badges"))
    args = ap.parse_args()
    root = ET.parse(args.xml).getroot()
    pct = 100.0 * float(root.get("line-rate", 0.0))
    if root.get("branch-rate") is not None and float(root.get("branches-valid", 0) or 0) > 0:
        lines_valid, branches_valid = float(root.get("lines-valid", 0)), float(root.get("branches-valid", 0))
        covered = float(root.get("lines-covered", 0)) + float(root.get("branches-covered", 0))
        pct = 100.0 * covered / max(lines_valid + branches_valid, 1.0)
    args.output.mkdir(parents=True, exist_ok=True)
    (args.output / "coverage.svg").write_text(svg(pct), encoding="utf-8")
    (args.output / "coverage.json").write_text(json.dumps(
        {"schemaVersion": 1, "label": "coverage", "message": f"{pct:.0f}%", "color": colour(pct).lstrip("#")}),
        encoding="utf-8")
    print(f"coverage {pct:.1f}% → {args.output}/coverage.svg")


if __name__ == "__main__":
    main()
