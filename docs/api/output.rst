Output utilities
================

**Module:** ``helpers.io.output``

.. module:: helpers.io.output
   :no-index:
   
.. currentmodule:: helpers.io.output

This module manages the temporary calculation directory, creates and saves
the electron kinetic-energy grid, writes diagnostic :math:`F` and
:math:`E` factors, and serializes persistent configuration, scalar, and
spectrum results.

The temporary directory is ``o/`` at the repository root. It contains
intermediate files used by the numerical electrostatic pipeline and is
removed after a successful run unless ``debug`` is enabled.

Functions
---------

.. automodule:: helpers.io.output
   :members:
   :member-order: bysource

Plotting
--------

The plotting module saves and displays normalised or year-scaled PDF
spectra when called directly.

.. automodule:: helpers.io.plot_generator
   :members:
   :member-order: bysource
