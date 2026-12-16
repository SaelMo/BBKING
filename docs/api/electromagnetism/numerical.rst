Numerical Electrostatics
=========================

**Module:** ``helpers.electromagnetics.electrostatic_numerical``

.. module:: helpers.electromagnetics.electrostatic_numerical
   :no-index:
.. currentmodule:: helpers.electromagnetics.electrostatic_numerical

This module calculates the electron factors :math:`F` and :math:`E` using
Dirac wavefunctions computed by the RADIAL package (see :doc:`radial`). Unlike
the analytical point-Coulomb treatment in
:mod:`electrostatic_analytical`, the numerical
calculation uses a radial electrostatic potential.

The main interface is :func:`num_pot`, which constructs the radial and energy grids for the electron wavefunction calculations. 
The energy grid determined by the user, the radial mesh constructed by the script itself.
A potential file is setup and together with the mesh is fed into RADIAL which outputs the electron wavefunctions from which the Fermi functions
are derived and outputted.

.. _electrostatic-models:

The ``"DHFS"`` electrostatic model runs DHFS to generate the daughter
atom's bound-state potential, converts that potential to the format used by
RADIAL, and then uses RADIAL to calculate :math:`F` and :math:`E`.
The neutral-atom input files under ``radial/DHFS/`` must be available. See
:doc:`dhfs` for the DHFS interface and :doc:`radial` for the numerical
Dirac solver.

For ``"custom_potential"``, provide ``custom_input["custom_pot"]`` as a
CSV with one header row followed by columns ``r`` [MeV\ :sup:`-1`] and
dimensionless ``rV(r)``. An optional ``custom_input["custom_mesh"]`` file
uses the same one-header-row convention and contains one radial-coordinate
column [MeV\ :sup:`-1`]. The validator and RADIAL reader both skip the
header. The converted potential and optional mesh are written to the
temporary ``o/`` directory, matching the locations referenced by RADIAL's
batch input files. See :ref:`custom-input-files` for the complete format
and :doc:`radial` for the solver interface.

Potential models
----------------

The ``model`` argument selects how the potential is supplied or constructed:

- ``"radial_fermi"``: point-Coulomb potential. Can be compared to analytical expression.
- ``"finite_size_tf_fermi"``: popular potential in double beta decay. Solve for potential of a solid nuclear sphere, and scale the charge by the Thomas-Fermi screening function which only needs to be calculated once.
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


Supporting functions
--------------------

- :func:`thomas_fermi`: returns the dimensionless Thomas-Fermi coordinate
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