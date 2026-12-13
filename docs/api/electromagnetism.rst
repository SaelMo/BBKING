Electromagnetic modules
=======================

The electromagnetic step computes the electrostatic and radiative
corrections (see chapter X.X of the accompanying theory document) and
atomic-exchange correction that enter the differential decay rate evaluated
in the integration module.

Electrostatic corrections are encoded in the charge-density factor
:math:`F` and current-density factor :math:`E`, which are passed
directly to the integration module :cite:`nitescu2021angular`. Two
approaches are available depending on the electrostatic potential:

- **Analytical Fermi functions** evaluate :math:`F` and :math:`E` from
  Dirac-Coulomb wavefunctions for potentials that admit an analytical
  solution :cite:`behrens1982electron,rose1961relativistic`.
- **Numerical Fermi functions** compute :math:`F` and :math:`E` for
  arbitrary potentials by solving the Dirac equation numerically using
  the Fortran RADIAL package :cite:`salvat1995accurate`, accessed
  through the RADIAL interface module.

Radiative corrections incorporate the leading-order
:math:`\mathcal{O}(\alpha)` contribution through the Sirlin function
:cite:`de2026radiative,hayen2018high`.

.. toctree::
   :maxdepth: 1

   Analytical Fermi functions <electromagnetism/analytical>
   Numerical Fermi functions <electromagnetism/numerical>
   DHFS atomic potentials <electromagnetism/dhfs>
   Atomic exchange correction <electromagnetism/exchange>
   RADIAL interface <electromagnetism/radial>
   Radiative corrections <electromagnetism/radiative>
