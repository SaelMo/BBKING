# Contributing

## Development setup

Requires Python 3.12 or later.

    python -m venv .venv
    source .venv/bin/activate
    python -m pip install -e ".[dev,docs]"

## Required checks

    ruff format --check .
    ruff check .
    pytest
    sphinx-build -W -b html docs docs/_build/html

For local auto-fixes, run `ruff format .` and `ruff check --fix .` separately.

Physics changes must include:

- A source citation.
- Units and sign conventions in docstrings.
- A numerical regression test or a literature comparison.
- An explanation of any changed reference values, including their old and new values, units, and source.

Do not commit `o/`, RADIAL executables, Fortran module files, or local outputs. Numerical data needed by the code or tests must have documented provenance, units, and licensing.