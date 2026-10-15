Quick start
===========

Install
-------

From the repository root, install BBKING and its documentation/development
tools into the active Python environment:

.. code-block:: console

   python -m pip install -e ".[dev,docs]"

Run the Xe-136 example
----------------------

Before running, edit ``examples/Xe136_Simko_2018.json`` and set
``output_folder`` to a writable directory on your machine. From the
repository root, run:

.. code-block:: console

   python main.py --config examples/Xe136_Simko_2018.json

The installed command-line entry point is equivalent:

.. code-block:: console

   bbking --config examples/Xe136_Simko_2018.json

The calculation writes ``config_<project_name>.json``,
``scalars_<project_name>.json``, and
``spectrum_<project_name>.csv`` directly under ``output_folder``. Temporary
intermediate files are removed unless ``debug`` is set to ``true``.

Configuration and model limitations are described in
:doc:`configuration`. In particular, the current calculation pipeline
supports the ``"2nbb"`` interaction; see :doc:`api/nuclear/models` for the
status of the available nuclear-model functions.

Checks and documentation
------------------------

.. code-block:: console

   pytest
   ruff check .
   sphinx-build -W -b html docs docs/_build/html

The generated site is available at ``docs/_build/html/index.html``.
