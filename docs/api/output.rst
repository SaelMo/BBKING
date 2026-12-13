Output utilities
================

**Module:** ``helpers.io.output``

.. module:: helpers.io.output
   :no-index:

.. currentmodule:: helpers.io.output

This module manages the temporary calculation directory, creates and saves
the electron kinetic-energy grid, and writes numerical :math:`F` and
:math:`E` factors for diagnostic inspection.

The temporary directory is ``o/`` at the repository root. It contains
intermediate files used by the numerical electrostatic pipeline and is
removed after a successful run unless ``debug`` is enabled.

Persistent result files
-----------------------

The plotting and serialization module writes the resolved configuration,
scalar observables, and summed-electron spectrum. When called directly, its
plotting helper can also create PDF plots that are normalised or scaled to
years.


.. autofunction:: save_scalars

.. autofunction:: save_spectrum