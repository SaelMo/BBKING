Numerical Fermi functions
=========================

**Module:** ``helpers.electromagnetics.electrostatic_numerical``

.. module:: helpers.electromagnetics.electrostatic_numerical
   :no-index:
.. currentmodule:: helpers.electromagnetics.electrostatic_numerical

This module calculates the electron factors :math:`F` and :math:`E` using
Dirac wavefunctions computed by the RADIAL package (see :doc:`radial`). Unlike
the analytical point-Coulomb treatment in
:mod:`helpers.electromagnetics.electrostatic_analytical`, the numerical
calculation uses a radial electrostatic potential.

The main interface is :func:`num_pot`. It runs RADIAL on an internal energy
grid and interpolates the resulting factors onto the requested energy grid.
Energies are supplied in MeV and the nuclear radius in MeV\ :sup:`-1`.

.. _electrostatic-models:

Potential models
----------------

The ``model`` argument selects how the potential is supplied or constructed:

- ``"radial_fermi"``: point-Coulomb potential.
- ``"finite_size_tf_fermi"``: finite-size nuclear potential with
  Thomas–Fermi screening. A dense inner radial mesh resolves the nuclear
  region; a geometric outer mesh extends to larger radii. The screening
  function is calculated by :func:`thomas_fermi` using the Majorana expansion
  :cite:`salvat1995accurate`.
- ``"DHFS"``: uses an exported DHFS bound-state potential. Its radial
  coordinate, given in atomic units, is converted to MeV\ :sup:`-1`.
- ``"custom_potential"``: uses a user-supplied potential file.

.. _custom-input-files:

Custom and DHFS input files
---------------------------

For ``"custom_potential"``, pass the potential file as
``custom_potential``. It must be a CSV with one header row followed by columns
``r`` [MeV\ :sup:`-1`] and dimensionless ``rV(r)``. An optional
``customcsv_mesh`` file supplies a radial mesh as a one-column CSV with one
header row. The validator and RADIAL reader skip the header. Converted input
files are written to the output directory used by RADIAL's batch files.

For ``"DHFS"``, pass the exported ``bound_potential.dat`` file as
``custom_potential``. The file must contain radial-coordinate and ``rV``
columns; the radial coordinate is read in atomic units and converted to
MeV\ :sup:`-1`.

Energy grid and interpolation
-----------------------------

RADIAL is evaluated at 80 internal energies. The grid is logarithmic for
positive energies; if the requested grid includes zero, zero is included as
an additional internal point. Cubic splines interpolate :math:`F` and
:math:`E` to the requested energies. Extrapolation is disabled.

Supporting functions
--------------------

- :func:`thomas_fermi`: returns the dimensionless Thomas–Fermi coordinate
  and screening function.
- :func:`example_pot`: creates or selects a radial potential file for the
  requested model.
- :func:`dhfs_pot`: runs the DHFS workflow and returns the exported potential
  path.
- :func:`num_pot`: runs RADIAL and returns the interpolated factors
  :math:`(F, E)`.

.. automodule:: helpers.electromagnetics.electrostatic_numerical
   :members:
   :member-order: bysource