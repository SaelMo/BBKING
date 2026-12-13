Input module
============

**Module:** ``helpers.io.input``

.. module:: helpers.io.input
   :no-index:

.. currentmodule:: helpers.io.input

The input module reads the JSON configuration and validates its keys,
types, ranges, and custom-file formats. Run BBKING from the repository root
and provide the configuration file using ``--config``:

.. code-block:: console

   python main.py --config examples/Xe136_Simko_2018.json

Relative paths in the JSON file are interpreted relative to the current
working directory. The validated configuration is updated in place:
defaults are applied, ``project_name`` is inferred from the JSON filename
if omitted, and ``output_folder`` is expanded and resolved.

The validator accepts some model and observable labels that do not yet
have complete calculation pathways. See :doc:`../configuration` for the
distinction between validation and runtime support.
