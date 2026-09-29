# Contributing

## Development setup

    python -m venv .venv
    source .venv/bin/activate
    python -m pip install -e ".[dev,docs,plot]"

## Required checks

    ruff format .
    ruff check --fix .
    pytest
    sphinx-build -W -b html docs docs/_build/html

Physics changes must include:

- A source citation.
- Units and sign conventions in docstrings.
- A numerical regression test or literature comparison.
- Explicit discussion of changed reference values.

Do not commit `o/`, RADIAL executables, Fortran module files, local outputs, or undocumented numerical data.