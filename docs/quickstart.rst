.. filepath: /home/saad/Desktop/BBKING/BBKING/docs/quickstart.rst

Quick start
===========

Install
-------

.. code-block:: bash

   python -m venv .venv
   source .venv/bin/activate
   python -m pip install -e ".[dev,docs]"

Run Xe-136
----------

.. code-block:: bash

   bbking --config examples/Xe136_Simko_2018.json

The positional form is also accepted:

.. code-block:: bash

   python main.py examples/Xe136_Simko_2018.json

The configured ``output_folder`` receives a subdirectory named by
``project_name``. The Xe-136 example writes ``summary.json``,
``phase_space_factors.json``, ``FnE.csv``, and ``dGamma_dTee.csv``.

Validation
----------

.. code-block:: bash

   pytest
   ruff format .
   ruff check .
   sphinx-build -W -b html docs docs/_build/html