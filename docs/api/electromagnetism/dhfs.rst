DHFS atomic potentials
======================

**Module:** ``helpers.electromagnetics.dhfs``

.. module:: helpers.electromagnetics.dhfs
   :no-index:
.. currentmodule:: helpers.electromagnetics.dhfs

This module prepares and runs the Dirac-Hartree-Fock-Slater (DHFS) atomic
calculation used to generate bound-state orbitals and the daughter-atom
potential. The potential can be used by the numerical Fermi-function
workflow (see :doc:`numerical`); the bound and continuum orbitals are also
used by the atomic-exchange calculation (see :doc:`exchange`).

The DHFS workflow builds input text for the neutral parent and the
doubly-ionized daughter, runs the DHFS executable, and reads the resulting
radial wavefunctions. Neutral-atom input templates are read from
``radial/DHFS/Zfiles/``. The wavefunction reader returns orbitals keyed by
``(n, kappa)`` with radius and radial-component arrays in atomic units.

The numerical Fermi-function setup obtains the daughter potential through
:func:`~helpers.electromagnetics.electrostatic_numerical.dhfs_pot`, converts
it to RADIAL's input format, and uses RADIAL to calculate :math:`F` and
:math:`E`. Selecting ``electrostatic_model: "DHFS"`` invokes this path
automatically; see :doc:`numerical` for configuration details.

.. rubric:: Functions

.. automodule:: helpers.electromagnetics.dhfs
   :members:
   :member-order: bysource