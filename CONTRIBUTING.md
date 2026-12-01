# Contributing to Qeplar

Thanks for helping. Qeplar is a research tool, so **every physical model must be
traceable to a published source and covered by a test against a published number**.

## Development setup

```bash
git clone https://github.com/DeekshaSinghBisht/qeplar && cd qeplar
python -m venv .venv && source .venv/bin/activate
pip install -e ".[dev,qiskit,stim]"
pytest                       # ~370 tests, ~20 s
ruff check src tests examples scripts docs/examples paper
mypy src
```

## What a good pull request contains

1. **A reference.** Add the paper to `docs/physics.md` (numbered list at the end) and
   cite it in the docstring of the function that implements it.
2. **A physics test.** Reproduce at least one number from the paper (a table entry,
   a figure value or a closed-form limit) in `tests/`, with the tolerance justified
   in a comment. Property-based tests (`hypothesis`) are welcome for bounds and monotonicity.
3. **No silent behaviour changes.** If a default changes, add a `### Changed` line to
   `CHANGELOG.md` and update `paper/numbers.json` by running
   `python paper/make_figures.py`.
4. **Type hints and a NumPy-style docstring** for every public function. Public names
   are exported in `src/qeplar/__init__.py` (`__all__` is kept sorted; `ruff --fix` does it).

## Adding a validation experiment

Validation runs use **historical orbital elements**, not fitted orbits:

1. Add the event to `EVENTS` in `scripts/fetch_historical_tles.py` and run it. This
   regenerates `src/qeplar/data/historical_tles.json`.
2. Add measured values and link parameters to `src/qeplar/presets.py`, quoting the
   table or figure each number comes from.
3. Add a `_validate_<name>` branch in `cli.py` and tests in
   `tests/test_validation_*.py`.
4. State clearly which quantities are **calibrated** and which are **predicted**.

## Reporting bugs

Open an issue with the Qeplar version (`qeplar --version`), the full command or
script, and the expected versus observed output. For physics disagreements, include
the reference you are comparing against.

## Code of conduct

This project follows the [Contributor Covenant](CODE_OF_CONDUCT.md).
