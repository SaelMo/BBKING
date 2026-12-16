Electromagnetic modules
=======================

The electromagnetic step computes the electrostatic and radiative
corrections described in section 4 of the manual.

Electrostatic corrections are represented by the charge-density factor
:math:`F` and the current-density factor :math:`E`, which are passed to
the integration module :cite:`nitescu2021angular`. Two approaches are
available:

- **Analytical Fermi functions** calculate :math:`F` and :math:`E` using
  Dirac-Coulomb wavefunctions for a point-Coulomb potential
  :cite:`behrens1982electron,rose1961relativistic`.
- **Numerical Fermi functions** calculate :math:`F` and :math:`E` for
  radial electrostatic potentials by solving the Dirac equation with the
  RADIAL Fortran package :cite:`salvat1995accurate`. The package is
  accessed through the RADIAL interface module.

The analytical approach is fast and provides a useful reference. The
numerical approach allows more detailed potentials, including finite-size,
screened, and user-supplied potentials, to be included.

Radiative corrections include the leading-order :math:`\mathcal{O}(\alpha)`
Sirlin contribution and running-coupling factors
:cite:`de2026radiative,hayen2018high`.

.. toctree::
   :maxdepth: 1

   Analytical Fermi functions <electromagnetism/analytical>
   Numerical Fermi functions <electromagnetism/numerical>
   DHFS atomic potentials <electromagnetism/dhfs>
   Atomic exchange correction <electromagnetism/exchange>
   RADIAL interface <electromagnetism/radial>
   Radiative corrections <electromagnetism/radiative>