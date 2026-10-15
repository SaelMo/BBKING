Development
===========

Contributions should preserve explicit units, sign conventions, and source
citations for physics changes.

Run the local checks before opening a pull request:

.. code-block:: bash

   ruff format --check .
   ruff check .
   pytest
   sphinx-build -W -b html docs docs/_build/html

Do not modify files under ``radial/`` as part of ordinary BBKING changes.
RADIAL is bundled third-party material with separate licensing and attribution.
Use the NumPy docstring format for public functions, including parameter
units, return values, relevant exceptions, and implementation limitations.