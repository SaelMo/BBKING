Output utilities
================

**Module:** ``helpers.io.output``

.. module:: helpers.io.output
   :no-index:
   
.. currentmodule:: helpers.io.output

This module manages the temporary calculation directory, creates and saves
the electron kinetic-energy grid, and writes numerical :math:`F` and
:math:`E` factors for diagnostic inspection. Persistent result files are
written by ``helpers.io.plot_generator``.

The temporary directory is ``o/`` at the repository root. It contains
intermediate files used by the numerical electrostatic pipeline and is
removed after a successful run unless ``debug`` is enabled.

Functions
---------

.. automodule:: helpers.io.output
   :members:
   :member-order: bysource

Persistent result files
-----------------------

The plotting and serialization module writes the resolved configuration,
scalar observables, and summed-electron spectrum. Its plotting helper also
supports normalized or year-scaled PDF plots when called directly.

.. automodule:: helpers.io.plot_generator
   :members:
   :member-order: bysource
